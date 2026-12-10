"""Targeted SBF13I blocked-source enclosure on the frozen SBF window."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.special import gammaincinv, gammaln
from scipy.signal import fftconvolve
from scipy.ndimage import maximum_filter, distance_transform_edt
from numpy.polynomial.legendre import leggauss

N=512
INPUT='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
RECOVERY='fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d'
EXTENDED='7bd93cc47d407da1a660a8766efa512e83e56e06256381b032f0f54b1bcb1c68'


def profile(row):
    j=np.array(row['jacobian'],float); n=float(row['sersic_index']); re=float(row['shape_r_arcsec'])
    e1,e2=float(row['shape_e1']),float(row['shape_e2']); e=np.hypot(e1,e2)
    if not np.isfinite([n,re,e]).all() or not (0<=e<1 and re>0 and .2<=n<=8) or j.shape!=(2,2) or not np.isfinite(j).all() or abs(np.linalg.det(j))==0:
        raise ValueError('Invalid analytic profile')
    q=(1-e)/(1+e); pa=-.5*np.arctan2(e2,e1); bn=gammaincinv(2*n,.5)
    A=np.array([[np.sin(pa),np.cos(pa)],[np.cos(pa)/q,-np.sin(pa)/q]])@j/re
    ln=2*n*np.log(bn)-np.log(2*np.pi*q*n*re**2)-gammaln(2*n)+np.log(abs(np.linalg.det(j)))
    return A,ln,bn,n,j,re


def enclosure(x,y,A,ln,bn,n,sub):
    """Mathematical enclosure in exact arithmetic using radial extrema bounds.

    x,y offsets of pixel centers; equal subcells, no profile renormalization.
    Floating-point evaluation is not directed-rounding interval arithmetic.
    """
    corners=np.array([[i,j] for i in (-.5,.5) for j in (-.5,.5)])
    dr=np.max(np.linalg.norm(corners@A.T,axis=1))/sub
    lo=np.zeros_like(x,float);hi=lo.copy()
    for dx in (np.arange(sub)+.5)/sub-.5:
        for dy in (np.arange(sub)+.5)/sub-.5:
            r=np.hypot(A[0,0]*(x+dx)+A[0,1]*(y+dy),A[1,0]*(x+dx)+A[1,1]*(y+dy))
            lo+=np.exp(ln-bn*(r+dr)**(1/n));hi+=np.exp(ln-bn*np.maximum(r-dr,0.)**(1/n))
    return lo/sub**2,hi/sub**2


def gauss(x,y,A,ln,bn,n,order):
    z=np.zeros_like(x,float);t,w=leggauss(order);t*=.5;w*=.5
    for dx,wx in zip(t,w):
        for dy,wy in zip(t,w):
            r=np.hypot(A[0,0]*(x+dx)+A[0,1]*(y+dy),A[1,0]*(x+dx)+A[1,1]*(y+dy))
            z+=wx*wy*np.exp(ln-bn*r**(1/n))
    return z


def remote_bound(row,pad):
    A,ln,bn,n,j,re=profile(row)
    # pad contains the half support in each coordinate, plus half a native pixel.
    d=max(0.,float(row['screen_distance_pix'])-np.hypot(*np.asarray(pad,float)))
    r=d*np.linalg.svd(j,compute_uv=False)[-1]/re
    return float(r),np.array(row['flux_nMgy'])*np.exp(ln-bn*r**(1/n))


def spectral_bound(err,mask,counts):
    """Per-bin upper bound for masked mean-projected error autos."""
    e=np.asarray(err)[:,mask];n=mask.sum()
    return np.minimum(N*N*np.sum(e**2,axis=1)[:,None]/(n*counts),4*np.sum(e,axis=1)[:,None]**2/n)


def run(d,ev,prior):
    from benchmark_bk5n_sbf04h_masks import spectra,SEL,COUNT
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2
    sy,sx=cy-N//2,cx-N//2;sl=np.s_[sy:sy+N,sx:sx+N]
    base=d['target_common_support']&(rad>=5)&(rad<35);veto=d['target_catalogue_stratum'].copy()
    models=[];res=[];kernels=[]
    for b in ('g','r'):
        q='target_'+b+'_';iv=d[q+'ivar_nMgy2'];g=d[q+'convolved_model_nMgy']
        base &= d[q+'valid']&(iv>0)&np.isin(d[q+'nexp'],[3,4])&(g>0);veto |= d[q+'compact_veto']
        models.append(g[sl]);res.append((d[q+'image_nMgy']-g-d[q+'compact_model_nMgy']-d[q+'sky_model_nMgy'])[sl])
        k=d[q+'psf_kernel'];np.testing.assert_array_equal(k,ev['psf_'+b]);kernels.append(k)
        if k.shape!=(31,31) or np.any(k<0) or not np.isclose(k.sum(),1,rtol=0,atol=1e-12):raise ValueError('Expected nonnegative unit PSF')
    dist=distance_transform_edt(~veto);masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925]:raise ValueError('Mask census differs')
    root=np.sqrt(np.maximum(models,1e-100));res=np.array(res);obs=np.array([spectra(res/root,m)[:,SEL] for m in masks])
    np.testing.assert_allclose(obs,ev['observed'],rtol=2e-8,atol=2e-11);np.testing.assert_allclose(obs,prior['observed'],rtol=2e-8,atol=2e-11)
    byid={v['objid']:v for v in prior['sources']};a,b=byid[3233],byid[3675]
    if a['status']!='BLOCKED_PROFILE' or b['status']!='BLOCKED_QUADRATURE':raise ValueError('Blocked census differs')
    # Recompute source-to-bounding-rectangle distance on actual mask.
    yy,xx=np.where(masks[0]);u,v=np.array(a['xy'])-[sx,sy]
    delta=np.hypot(max(xx.min()-u,0,u-xx.max()),max(yy.min()-v,0,v-yy.max()))
    np.testing.assert_allclose(delta,a['screen_distance_pix'],rtol=0,atol=1e-8)
    rho,raw=remote_bound(a,(15.5,15.5));raw*=np.array([k.sum() for k in kernels])
    # Exact preimage of retained mask under rectangular finite PSF support.
    pad=15;union=np.pad(masks[0]|masks[1],pad);support=maximum_filter(union,size=31,mode='constant',cval=0)
    iy,ix=np.where(support);u,v=np.array(b['xy'])-[sx,sy];X=ix-pad-u;Y=iy-pad-v
    A,ln,bn,n,_,_=profile(b);flux=np.array(b['flux_nMgy'])
    low,high=enclosure(X,Y,A,ln,bn,n,16);low2,high2=enclosure(X,Y,A,ln,bn,n,32)
    if np.any(low2<low-1e-14) or np.any(high2>high+1e-14):raise ValueError('Non-nested enclosure')
    low,high=np.maximum(low,low2),np.minimum(high,high2)
    if np.any(low>high+1e-14):raise ValueError('Empty enclosure')
    est=gauss(X,Y,A,ln,bn,n,8);est4=gauss(X,Y,A,ln,bn,n,4)
    if np.any(est<low-1e-14) or np.any(est>high+1e-14):raise ValueError('Gauss estimate outside enclosure')
    def convolve(z):
        im=np.zeros(support.shape);im[iy,ix]=z
        return np.array([np.maximum(fftconvolve(im,k,mode='same')[pad:-pad,pad:-pad],0.) for k in kernels])
    lo,hi,p,p4=map(convolve,(low,high,est,est4))
    counts=np.asarray(COUNT)[SEL];rows=[]
    for i,m in enumerate(masks):
        # Only the retained mask is a valid output of this support-limited renderer.
        if np.any(p[:,m]<lo[:,m]-1e-14) or np.any(p[:,m]>hi[:,m]+1e-14):raise ValueError('Convolved enclosure differs')
        err=(np.maximum(abs(p-lo),abs(hi-p))+1e-14)*flux[:,None,None]/root
        image=p*flux[:,None,None]/root;s=spectra(image,m)[:,SEL];s4=spectra(p4*flux[:,None,None]/root,m)[:,SEL]
        e=spectral_bound(err,m,counts);upper=(np.sqrt(s[:2])+np.sqrt(e))**2
        rb=spectral_bound(np.broadcast_to(raw[:,None,None],root.shape)/root,m,counts)
        old=np.array(prior['coherent_full_flux_spectra']['all_noncentral'][i])[:2]
        total=(np.sqrt(old)+np.sqrt(upper)+np.sqrt(rb))**2
        plus=spectra(res/root+image,m)[:,SEL];minus=spectra(res/root-image,m)[:,SEL]
        np.testing.assert_allclose((plus+minus)/2,obs[i]+s,rtol=1e-9,atol=1e-12)
        rows.append(dict(mask=2*i,model_min_nMgy=np.min(np.array(models)[:,m],axis=1).tolist(),
            retained_unit_flux=p[:,m].sum(axis=1).tolist(),retained_unit_flux_lower=lo[:,m].sum(axis=1).tolist(),retained_unit_flux_upper=hi[:,m].sum(axis=1).tolist(),
            gauss_order4_order8_l1=np.abs(p4[:,m]-p[:,m]).sum(axis=1).tolist(),
            dev_spectrum=s.tolist(),dev_gauss4_spectrum=s4.tolist(),dev_error_auto_bound=e.tolist(),dev_auto_upper=upper.tolist(),
            remote_auto_upper=rb.tolist(),combined_noncentral_auto_upper=total.tolist(),
            max_combined_fraction_observed=np.max(total/obs[i,:2],axis=1).tolist(),
            observed=obs[i].tolist(),plus=plus.tolist(),minus=minus.tolist()))
    return dict(mask_pixels=[int(m.sum()) for m in masks],preimage_pixels=int(support.sum()),mode_counts=counts.tolist(),remote_minimum_radius_Re=rho,remote_max_pixel_flux_nMgy=raw.tolist(),rows=rows)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('sbf-inputs','recovery','extended','output-dir'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args();out=a.output_dir/'BK5N_SBF13I_blocked.json'
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing directory and unused output')
    for path,want in ((a.sbf_inputs,INPUT),(a.recovery,RECOVERY),(a.extended,EXTENDED)):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=want:raise ValueError('Frozen input differs: '+path.name)
    def arrays(path,member):
        with zipfile.ZipFile(path) as z:
            with np.load(io.BytesIO(z.read(member)),allow_pickle=False) as ar:return {k:ar[k] for k in ar.files if member!='arrays.npz' or k.startswith('target_')}
    d=arrays(a.sbf_inputs,'arrays.npz');ev=arrays(a.recovery,'BK5N_SBF12B_evidence.npz');prior=json.loads(a.extended.read_text())
    report=dict(status='BLOCKED_SOURCE_ENCLOSURE_DIAGNOSTIC_NOT_ADOPTED',science_adopted=False,distance_measured=False,input_sha256=INPUT,recovery_sha256=RECOVERY,extended_sha256=EXTENDED,**run(d,ev,prior),limitations=['Enclosures are analytic for exact arithmetic; floating-point results not directed-rounded certified bounds.','Local affine catalogue Sersic hypotheses and finite native PSFs, full flux; no bounds on incorrect catalogue geometry, far PSF wings, missed sources or diffuse-model error.','Combined bound uses previously computed coherent model as fixed numerical template, not a bound on its rendering error or true contaminant amplitudes.','No refit or new masks, no change to original residual or science adoption.'])
    payload=json.dumps(report,indent=2,allow_nan=False)
    with out.open('x',encoding='utf8') as f:f.write(payload)
    print(out,hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':main()
