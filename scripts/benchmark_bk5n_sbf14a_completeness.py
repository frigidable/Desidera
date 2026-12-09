"""SBF14A: frozen-scene injection recovery of a new diagnostic detector.

Not Tractor completeness; no changed masks, deblending or photometric refits.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve, correlate
from scipy.ndimage import maximum_filter, distance_transform_edt, gaussian_filter
from scipy.spatial import cKDTree

INPUT_SHA='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
RECOVERY_SHA='fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d'
N=512
MAGS=np.arange(21.,26.01,.5)
COLORS=np.array([0.,.75,1.5,2.])
SIGMAS=(0.,.75,1.5)
THRESHOLDS=(4.,5.)
SEED=140109
H=5
R=15
T=128
GUARD=40
MATCH=np.log(1.25)
NE=((3,3),(3,4),(4,3),(4,4))


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(1024*1024),b''):h.update(b)
    return h.hexdigest()


def maps(res,ivar,valid,k):
    """PSF-weighted flux score with exact local inverse-variance weights."""
    k=np.asarray(k,float)
    if k.shape!=(31,31) or not np.isfinite(k).all() or np.any(k<0) or not np.isclose(k.sum(),1,rtol=0,atol=1e-8):
        raise ValueError('Expected frozen nonnegative 31-square PSF')
    ok=valid&np.isfinite(res)&np.isfinite(ivar)&(ivar>0)
    w=np.where(ok,ivar,0.)
    precision=fftconvolve(w,k[::-1,::-1]**2,mode='same')
    support=fftconvolve(ok.astype(float),k[::-1,::-1]**2,mode='same')/np.sum(k*k)
    eligible=ok&(support>=.8)&(precision>0)
    sigma=np.divide(1.,np.sqrt(np.maximum(precision,0.)),out=np.zeros_like(w),where=eligible)
    score=fftconvolve(np.where(ok,res,0.)*w,k[::-1,::-1],mode='same')*sigma
    return dict(score=score,sigma=sigma,eligible=eligible,weight=w,k=k)


def make_field(res,ivar,valid,kernels,center,nexp):
    bands=[maps(a,b,c,k) for a,b,c,k in zip(res,ivar,valid,kernels)]
    ok=np.logical_and.reduce([b['eligible'] for b in bands])
    # All local score positions in the 11x11 recovery patch must be defined.
    ok=~maximum_filter(~ok,size=2*H+1,mode='constant',cval=1)
    pad=R+H
    ok[:pad]=ok[-pad:]=False;ok[:,:pad]=ok[:,-pad:]=False
    ok &= center&np.isin(nexp[0],[3,4])&np.isin(nexp[1],[3,4])
    return dict(bands=bands,eligible=ok,nexp=np.asarray(nexp),
                score=np.array([b['score'] for b in bands]),
                sigma=np.array([b['sigma'] for b in bands]))


def train_selector(shape,brick):
    y,x=np.ogrid[:shape[0],:shape[1]]
    inside=(y%T>=GUARD)&(y%T<T-GUARD)&(x%T>=GUARD)&(x%T<T-GUARD)
    complete=(y//T<shape[0]//T)&(x//T<shape[1]//T)
    train=((y//T+x//T+brick)%2==0)
    return inside&complete&train&(y%4==0)&(x%4==0),inside&complete&~train


def calibration(fields):
    blocks=[];census=[]
    for i,f in enumerate(fields):
        tr,te=train_selector(f['eligible'].shape,i)
        x=f['score'][:,tr&f['eligible']].T
        if len(x)<100:raise ValueError('Insufficient training sky')
        blocks.append(x);census.append(dict(brick=i,training_pixels=len(x),heldout_eligible=int((te&f['eligible']).sum())))
    z=np.concatenate(blocks);mu=np.median(z,axis=0);mad=1.4826*np.median(abs(z-mu),axis=0)
    good=np.all(abs(z-mu)<=4*mad,axis=1)
    if min(mad)<=0 or good.sum()<100:raise ValueError('Invalid score calibration')
    C=np.cov(z[good].T);np.linalg.cholesky(C)
    return mu,np.linalg.inv(C),dict(mu=mu.tolist(),covariance=C.tolist(),samples=len(z),kept=int(good.sum()),bricks=census)


def injected_kernel(k,sigma,dx,dy):
    """Centered fractional-pixel translation using bilinear deposition."""
    if not (-.5<=dx<=.5 and -.5<=dy<=.5):raise ValueError('Invalid subpixel offset')
    a=np.pad(k,7)
    if sigma>0:a=gaussian_filter(a,sigma,mode='constant',truncate=4.)
    p=np.pad(a,2);out=np.zeros_like(a)
    ix=int(np.floor(dx));iy=int(np.floor(dy));fx=dx-ix;fy=dy-iy
    for i,wx in ((ix,1-fx),(ix+1,fx)):
        for j,wy in ((iy,1-fy),(iy+1,fy)):
            out+=wx*wy*p[2-j:47-j,2-i:47-i]
    if not np.isclose(out.sum(),1,rtol=0,atol=1e-8):raise ValueError('Injection flux lost')
    return out


def delta_patch(field,y,x,sigma,dx,dy):
    out=[]
    for b in field['bands']:
        inj=injected_kernel(b['k'],sigma,dx,dy)[2:43,2:43]
        w=b['weight'][y-R-H:y+R+H+1,x-R-H:x+R+H+1]
        response=correlate(w*inj,b['k'],mode='valid',method='direct')
        out.append(response*b['sigma'][y-H:y+H+1,x-H:x+H+1])
    return np.array(out)


def joint(score,sigma,mu,ci):
    """Maximized one-sided two-band template score; color scan fixed."""
    # score shape (...,2,11,11); sigma shape (2,11,11)
    z=score-mu[:,None,None];best=np.full(z.shape[:-3]+z.shape[-2:],-np.inf)
    for c in COLORS:
        t=np.array([10**(-.4*c),1.])[:,None,None]/sigma
        w=np.einsum('ij,jyx->iyx',ci,t)
        best=np.maximum(best,np.sum(z*w,axis=-3)/np.sqrt(np.sum(t*w,axis=0)))
    return best


def recover(s):
    """Local peak, 5x5 neighborhood, within 7x7 match box."""
    a=np.asarray(s);p=a==maximum_filter(a,size=(1,)*(a.ndim-2)+(5,5),mode='constant',cval=-np.inf)
    return np.max(np.where(p,a,-np.inf)[...,2:9,2:9],axis=(-1,-2))


def evaluate(field,y,x,mu,ci,dx,dy):
    sl=np.s_[y-H:y+H+1,x-H:x+H+1]
    z=field['score'][:,sl[0],sl[1]];s=field['sigma'][:,sl[0],sl[1]]
    if np.any(s<=0):raise ValueError('Incomplete score patch')
    base=float(recover(joint(z,s,mu,ci)))
    rows=[]
    for width in SIGMAS:
        delta=delta_patch(field,y,x,width,dx,dy)
        for c in COLORS:
            f=10**(.4*(22.5-MAGS))
            flux=f[:,None]*np.array([10**(-.4*c),1.])[None,:]
            scores=joint(z[None]+delta[None]*flux[:,:,None,None],s,mu,ci)
            peak=recover(scores)
            rows.append(dict(intrinsic_sigma_pix=width,color=float(c),peak_score=[float(v) if np.isfinite(v) else None for v in peak],
                  recovered=[[bool(v>t) for v in peak] for t in THRESHOLDS]))
    return dict(baseline_peak=float(base) if np.isfinite(base) else None,baseline_match=[bool(base>t) for t in THRESHOLDS],trials=rows)


def match_centers(target,sky,rad,model,rng,per_cell):
    pools=[]
    for i,f in enumerate(sky):
        _,te=train_selector(f['eligible'].shape,i);p={}
        for g,r in NE:
            yx=np.argwhere(te&f['eligible']&(f['nexp'][0]==g)&(f['nexp'][1]==r))
            if len(yx):
                log=np.log(f['sigma'][:,yx[:,0],yx[:,1]].T);p[g,r]=(yx,cKDTree(log))
        pools.append(p)
    used=[set(),set()];sites=[];census=[]
    for lo,hi in ((5,20),(20,35)):
        for g,r in NE:
            eligible=np.argwhere(target['eligible']&(rad>=lo)&(rad<hi)&(target['nexp'][0]==g)&(target['nexp'][1]==r))
            ids=rng.permutation(len(eligible))[:per_cell];counts=[0,0]
            for y,x in eligible[ids]:
                sig=target['sigma'][:,y,x];site=dict(ring=[lo,hi],nexp=[g,r],target_yx=[int(y),int(x)],target_sigma_nMgy=sig.tolist(),
                    target_model_nMgy=model[:,y,x].tolist(),offset_xy=rng.uniform(-.5,.5,2).tolist(),controls=[])
                for b,p in enumerate(pools):
                    if (g,r) not in p:continue
                    yx,tree=p[g,r];cand=tree.query_ball_point(np.log(sig),MATCH,p=np.inf)
                    rng.shuffle(cand)
                    for j in cand:
                        yy,xx=map(int,yx[j])
                        if (yy,xx) in used[b]:continue
                        used[b].add((yy,xx));counts[b]+=1
                        site['controls'].append(dict(brick=b,yx=[yy,xx],sigma_nMgy=sky[b]['sigma'][:,yy,xx].tolist()))
                        break
                sites.append(site)
            census.append(dict(ring=[lo,hi],nexp=[g,r],eligible=len(eligible),sampled=len(ids),matched=counts))
    return sites,census


def run(d,ev,summary,per_cell):
    from benchmark_bk5n_sbf04h_masks import spectra,SEL
    from astropy.io.fits import Header
    from astropy.wcs import WCS
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2
    sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    base=d['target_common_support']&(rad>=5)&(rad<35);veto=d['target_catalogue_stratum'].copy()
    models=[];res=[];iv=[];valid=[];ne=[];kernels=[]
    for b in ('g','r'):
        q='target_'+b+'_';i=d[q+'ivar_nMgy2'];g=d[q+'convolved_model_nMgy'];ok=d[q+'valid']&(i>0)
        base &= ok&np.isin(d[q+'nexp'],[3,4])&(g>0);veto |= d[q+'compact_veto']
        models.append(g[sl]);res.append((d[q+'image_nMgy']-g-d[q+'compact_model_nMgy']-d[q+'sky_model_nMgy'])[sl])
        iv.append(i[sl]);valid.append(ok[sl]);ne.append(d[q+'nexp'][sl]);k=d[q+'psf_kernel'];np.testing.assert_array_equal(k,ev['psf_'+b]);kernels.append(k)
    dist=distance_transform_edt(~veto);masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925]:raise ValueError('Mask census differs')
    model=np.array(models);res=np.array(res);root=np.sqrt(np.maximum(model,1e-100))
    obs=np.array([spectra(res/root,m)[:,SEL] for m in masks]);np.testing.assert_allclose(obs,ev['observed'],rtol=2e-8,atol=2e-11)
    target=make_field(res,iv,valid,kernels,masks[0],ne);sky=[];meta=[]
    for b in range(2):
        rs=[];vs=[];ms=[];ks=[];ns=[];ww=[];names=[]
        for band in ('g','r'):
            p=f'sky_{band}_{b}_';i=d[p+'ivar_nMgy2'];ok=d[p+'safe']&(i>0)&(d[p+'fit_group_labels']>=0)
            rs.append(d[p+'residual_nMgy']);vs.append(i);ms.append(ok);ks.append(d[p+'psf_kernel']);ns.append(d[p+'nexp'])
            m=next(r for r in summary['sky_pieces'] if r['prefix']==p);ww.append(WCS(Header.fromstring(m['wcs_header'],sep='\n')).celestial);names.append(m['brick'])
            if list(i.shape)!=m['shape']:raise ValueError('Sky shape metadata differs')
        if rs[0].shape!=rs[1].shape or names[0]!=names[1]:raise ValueError('Sky grid differs')
        h,w=rs[0].shape;xx,yy=np.meshgrid(np.linspace(0,w-1,5),np.linspace(0,h-1,5));u,v=ww[1].world_to_pixel_values(*ww[0].pixel_to_world_values(xx,yy))
        mismatch=float(np.max(np.hypot(u-xx,v-yy)))
        if not np.isfinite(mismatch) or mismatch>1e-4:raise ValueError('Sky WCS differs')
        sky.append(make_field(rs,vs,ms,ks,ms[0]&ms[1],ns));meta.append(dict(brick=b,name=names[0],wcs_max_pix=mismatch))
    mu,ci,cal=calibration(sky);rng=np.random.default_rng(SEED)
    sites,census=match_centers(target,sky,rad[sl],model,rng,per_cell)
    for j,s in enumerate(sites):
        xoff,yoff=s['offset_xy'];y,x=s['target_yx'];s['target_in_dilation2']=bool(masks[1][y,x])
        s['target']=evaluate(target,y,x,mu,ci,xoff,yoff)
        for c in s['controls']:
            y,x=c['yx'];c['result']=evaluate(sky[c['brick']],y,x,mu,ci,xoff,yoff)
        if (j+1)%24==0:print('sites',j+1,'/',len(sites),flush=True)
    return dict(mask_pixels=[int(m.sum()) for m in masks],observed=obs.tolist(),sky=meta,calibration=cal,census=census,sites=sites)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('sbf-inputs','recovery','output-dir'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--pilot',action='store_true');a=p.parse_args()
    out=a.output_dir/('BK5N_SBF14A_PILOT.json' if a.pilot else 'BK5N_SBF14A_completeness.json')
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing directory and unused output name')
    for path,want in ((a.sbf_inputs,INPUT_SHA),(a.recovery,RECOVERY_SHA)):
        if sha(path)!=want:raise ValueError('Frozen input differs: '+path.name)
    with zipfile.ZipFile(a.sbf_inputs) as z:
        summary=json.loads(z.read('result.json'))
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as ar:d={k:ar[k] for k in ar.files}
    with zipfile.ZipFile(a.recovery) as z:
        with np.load(io.BytesIO(z.read('BK5N_SBF12B_evidence.npz')),allow_pickle=False) as ar:ev={k:ar[k] for k in ('observed','psf_g','psf_r')}
    n=6 if a.pilot else 24
    report=dict(status='FROZEN_DETECTOR_INJECTION_DIAGNOSTIC_NOT_ADOPTED',science_adopted=False,distance_measured=False,tractor_completeness_measured=False,
      input_sha256=INPUT_SHA,recovery_sha256=RECOVERY_SHA,seed=SEED,per_cell=n,magnitudes=MAGS.tolist(),colors=COLORS.tolist(),intrinsic_sigma_pix=SIGMAS,thresholds=THRESHOLDS,
      **run(d,ev,summary,n),limitations=['New fixed PSF-score detector, not Tractor, no source deblending or refit. Source photon noise omitted.','Native sky PSFs and partial safe support differ from target; matched center NEXP and formal PSF flux error within 25%, not complete match of selection functions.','Training and heldout sky centers separated by checkerboard tile margins, but all sky used in parent scene fit; spatial dependence and overlapping exposures remain.','Centers sampled only on original retained target mask and eligible score windows; no completeness extrapolation to rejected pixels.','Recovery can be chance alignment with preexisting peak; baseline matches reported separately. Gaussian morphology proxies, no empirical luminosity function or residual contamination bound.','No changed masks or input photometry; injections only in detector score space, not production images.'])
    payload=json.dumps(report,indent=2,allow_nan=False)
    with out.open('x',encoding='utf8') as f:f.write(payload)
    print(out,sha(out),flush=True)

if __name__=='__main__':main()
