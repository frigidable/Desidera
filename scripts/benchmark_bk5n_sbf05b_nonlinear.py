"""Conditional nonlinear fixed-geometry target refit on frozen BK5N operands.

Independent diagnostic: same group soft-L1 objective family as production,
not the shared-free geometry/external-sky solver. No science adoption.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import gammaincinv
from scipy.optimize import least_squares
from scipy.ndimage import find_objects
from benchmark_bk5n_sbf05b_refit import group_mean
from benchmark_bk5n_sbf04h_masks import N, SEL, spectra, read_npz, HASHES, Q


def intensity(r,p):
    i0,re,n=p
    return i0*np.exp(-gammaincinv(2*n,.5)*(r/re)**(1/n))


def effective_radius(image,p):
    i0,re,n=p
    r=re*(np.maximum(-np.log(image/i0),0)/gammaincinv(2*n,.5))**n
    np.testing.assert_allclose(intensity(r,p),image,rtol=1e-12,atol=1e-15)
    return r


def radial_response(labels,radius,kernel,step=.05):
    """Localized adjoint convolution; no renormalization at image edges."""
    counts=np.bincount(labels[labels>=0]); boxes=find_objects(labels+1)
    nodes=np.arange(int(np.ceil(radius.max()/step))+2)*step
    response=np.zeros((len(counts),len(nodes)))
    hy,hx=np.array(kernel.shape)//2
    for i,(sy,sx) in enumerate(boxes):
        mask=labels[sy,sx]==i
        adj=fftconvolve(mask.astype(float),kernel[::-1,::-1],mode='full')
        # Suppress only FFT roundoff; keep physical positive tails.
        if adj.min() < -1e-12:raise ValueError('Negative adjoint weight')
        adj=np.maximum(adj,0)
        ya,yb=sy.start-hy,sy.stop+hy;xa,xb=sx.start-hx,sx.stop+hx
        y0,y1=max(0,ya),min(labels.shape[0],yb);x0,x1=max(0,xa),min(labels.shape[1],xb)
        a=adj[y0-ya:y1-ya,x0-xa:x1-xa].ravel()/counts[i]
        t=radius[y0:y1,x0:x1].ravel()/step;j=np.floor(t).astype(int);u=t-j
        response[i]=np.bincount(j,weights=a*(1-u),minlength=len(nodes))+np.bincount(j+1,weights=a*u,minlength=len(nodes))
    return nodes,response


def fit(data,sigma,ops,compact,initial):
    lo=np.r_[np.log([.0001,5.,.35]*2),0.,0.];hi=np.r_[np.log([2.,120.,4.]*2),100.,100.]
    def residual(z):
        p=np.exp(z[:6].reshape(2,3))
        model=np.column_stack([a@intensity(n,v) for (n,a),v in zip(ops,p)])+compact*z[6:]
        r=(model-data)/sigma;s=np.sum(r*r,axis=1)/4
        return (r*np.sqrt(2/(np.sqrt(1+s)+1))[:,None]).ravel()
    f=least_squares(residual,initial,bounds=(lo,hi),ftol=1e-8,xtol=1e-8,gtol=1e-8,max_nfev=250)
    if not f.success or np.any(np.minimum(f.x-lo,hi-f.x)<1e-6):raise ValueError('Blocked diagnostic fit: '+f.message)
    return f.x,float(2*f.cost)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','psf-audit','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--draws',type=int,default=32);a=p.parse_args()
    if a.draws<16 or a.draws%2:raise ValueError('Even draws >=16 required')
    for path,h in zip((a.sbf_inputs,a.psf_audit),(HASHES[0],HASHES[2])):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=h:raise ValueError('Frozen input differs')
    with zipfile.ZipFile(a.sbf_inputs) as z:r=json.loads(z.read('result.json'));d=read_npz(z,'arrays.npz')
    with zipfile.ZipFile(a.psf_audit) as z:k=read_npz(z,'kernels.npz')
    labels=d['target_group_labels'];counts=np.bincount(labels[labels>=0]);use=labels>=0
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2;sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    m=d['target_common_support']&~d['target_catalogue_stratum']&(rad>=5)&(rad<35)
    params=np.array(r['model_parameters']);cf=np.array(r['compact_flux_nMgy']);radii=[];psfs=[];emp=[];intr=[];compact=[];data=[];sig=[];ops=[];errors=[];raw=[]
    for j,b in enumerate(('g','r')):
        q='target_'+b+'_';i=d[q+'intrinsic_model_nMgy'];g=d[q+'convolved_model_nMgy'];iv=d[q+'ivar_nMgy2'];ps=d[q+'psf_kernel']
        m &= ~d[q+'compact_veto']&d[q+'valid']&(iv>0)&(g>0)&np.isin(d[q+'nexp'],[3,4])
        radius=effective_radius(i,params[j]);nodes,A=radial_response(labels,radius,ps)
        ref=group_mean(g,labels,counts);delta=A@intensity(nodes,params[j])-ref
        err=float(np.max(np.abs(delta)));np.testing.assert_allclose(A@intensity(nodes,params[j]),ref,rtol=2e-4,atol=1e-9)
        errors.append(err);ops.append((nodes,A));radii.append(radius);psfs.append(ps);emp.append(k[b+'_empirical']);intr.append(i);compact.append(d[q+'compact_model_nMgy']/cf[j]);raw.append(d[q+'image_nMgy']-d[q+'sky_model_nMgy'])
        data.append(group_mean(raw[-1],labels,counts));var=np.bincount(labels[use],weights=1/iv[use],minlength=len(counts))/counts**2
        sig.append(np.sqrt(var+r['parent_recipe']['coherent_floor_nMgy_pix'][j]**2))
    m=m[sl];assert m.sum()==19248
    data=np.array(data).T;sig=np.array(sig).T;ct=np.column_stack([group_mean(v,labels,counts) for v in compact]);start=np.r_[np.log(params).ravel(),cf]
    z0,cost=fit(data,sig,ops,ct,start)
    def scene(z):
        gal=np.stack([fftconvolve(intensity(rr,p),ps,mode='same')[sl] for rr,p,ps in zip(radii,np.exp(z[:6].reshape(2,3)),psfs)])
        c=np.stack([im[sl]*f for im,f in zip(compact,z[6:])]);return gal,c
    g0,c0=scene(z0);root=np.sqrt(np.maximum(g0,1e-100));raw=np.stack([v[sl] for v in raw]);res0=raw-g0-c0
    rng=np.random.default_rng(70503);chol=np.linalg.cholesky(Q);rows=[];shifts=[]
    for j in range(a.draws):
        u=np.einsum('ij,jyx->iyx',chol,rng.normal(size=(2,*labels.shape)))
        field=np.stack([fftconvolve(z*np.sqrt(i),ps,mode='same') for z,i,ps in zip(u,intr,emp)])
        means=np.column_stack([group_mean(v,labels,counts) for v in field]);z,costj=fit(data+means,sig,ops,ct,z0);g,c=scene(z);inj=field[:,sl[0],sl[1]];res=res0+inj-(g-g0)-(c-c0)
        rows.append([spectra(inj/root,m),spectra((res-res0)/root,m),spectra(res/np.sqrt(np.maximum(g,1e-100))-res0/root,m)])
        shifts.append(z-z0)
    v=np.array(rows);out=[]
    for i,name in ((1,'fixed_denominator'),(2,'updated_denominator')):
        for c,ch in enumerate(('gg','rr','gr')):
            den=v[:,0,c,SEL].sum(1);num=v[:,i,c,SEL].sum(1);ratio=num.mean()/den.mean();err=(num-ratio*den)/den.mean()
            out.append(dict(policy=name,channel=ch,ratio=float(ratio),mcse=float(err.std(ddof=1)/np.sqrt(a.draws))))
    result=dict(status='NONLINEAR_FIXED_GEOMETRY_TARGET_REFIT_NOT_ADOPTED',draws=a.draws,seed=70503,groups=len(counts),group_pixels=int(counts.sum()),sbf_pixels=int(m.sum()),group_prediction_max_abs_error=errors,parent_parameters=params.tolist(),baseline_parameters=np.exp(z0[:6].reshape(2,3)).tolist(),baseline_compact_flux=z0[6:].tolist(),baseline_objective=cost,parameter_shift_sd=np.std(shifts,axis=0,ddof=1).tolist(),rows=out,science_adopted=False,distance_measured=False,limitations=['Target-only independent nonlinear soft-L1 diagnostic, not production shared-free solver replay.','Effective radii reconstructed from archived interpolated profiles; response approximated with .05 arcsec radial interpolation.','Fixed original sky, geometry, grouping and masks; only Sersic and compact flux refit.','Gaussian stellar injection on real residuals; no added photon noise, contamination, source selection or external-sky refit.','Transfer of incremental power, not an amplitude correction.'])
    with a.output.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
