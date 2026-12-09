"""SBF14C: frozen peak census and conditional Gaussian null simulations."""
import argparse, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter, label, distance_transform_edt
from scipy.signal import fftconvolve
from benchmark_bk5n_sbf14a_completeness import (N,H,R,NE,THRESHOLDS,COLORS,INPUT_SHA,RECOVERY_SHA,
    sha,make_field,calibration,train_selector,joint)
from benchmark_bk5n_sbf12j_null import SHAPE_SHA,factor,read_receipt

COMPLETENESS_SHA='275a0c0c9129226cb3dd15125e48ecf725e18e7949d0d7adaea2909a4fa3cabe'
SEED=140309
SCALES=np.array([(g,r) for g in (.8,1.,1.2) for r in (.8,1.,1.2)])
BIN=np.log(1.25)


def peak_map(score,sigma,mu,ci):
    valid=np.all(np.isfinite(score)&np.isfinite(sigma)&(sigma>0),axis=0)
    s=joint(score,np.where(valid,sigma,1.),mu,ci)
    s=np.where(valid,s,-np.inf)
    # Match the 14A patch detector: neighbors do not have to belong to
    # the center search mask, but their scores must be defined.
    full=~maximum_filter(~valid,size=5,mode='constant',cval=1)
    peak=full&(s==maximum_filter(s,size=5,mode='constant',cval=-np.inf))
    return np.where(peak,s,-np.inf)


def unique_peaks(p,threshold=4.):
    """Collapse exactly tied, connected local-maximum plateaus globally."""
    lab,n=label(p>threshold,structure=np.ones((3,3),int))
    out=np.zeros(p.shape,bool)
    if n:
        ids=np.flatnonzero(lab);_,j=np.unique(lab.ravel()[ids],return_index=True)
        out.ravel()[ids[j]]=True
    return out


def counts(p,regions):
    keep=unique_peaks(p)
    return np.array([[np.count_nonzero(keep&m&(p>t)) for t in THRESHOLDS] for m in regions],dtype=int)


def baseline_check(p,yx,rec):
    y,x=yx;v=float(np.max(p[y-3:y+4,x-3:x+4]))
    expected=rec['baseline_peak']
    if expected is None:
        if np.isfinite(v):raise ValueError('Baseline null differs')
    else:np.testing.assert_allclose(v,expected,rtol=1e-9,atol=1e-10)
    if [bool(v>t) for t in THRESHOLDS]!=rec['baseline_match']:raise ValueError('Baseline threshold differs')
    return v


def depth_cells(field,region,peak):
    """Fixed cells, no extrapolation or interpolation of unsupported depth."""
    y,x=np.where(region);s=field['sigma'][:,y,x].T
    if not np.isfinite(s).all() or np.any(s<=0):raise ValueError('Invalid formal depth')
    k=np.column_stack([field['nexp'][:,y,x].T,np.floor(np.log(s)/BIN)]).astype(int)
    keys,inv,n=np.unique(k,axis=0,return_inverse=True,return_counts=True)
    keep=unique_peaks(peak)
    return {tuple(map(int,key)):dict(pixels=int(n[i]),peaks=[int(np.count_nonzero((inv==i)&keep[y,x]&(peak[y,x]>t))) for t in THRESHOLDS]) for i,key in enumerate(keys)}


def matched(target,control):
    keys=[k for k in target if k in control and control[k]['pixels']>=128]
    area=sum(target[k]['pixels'] for k in keys);full=sum(v['pixels'] for v in target.values())
    observed=sum((np.asarray(target[k]['peaks']) for k in keys),np.zeros(2,int))
    expected=sum((np.asarray(control[k]['peaks'])*target[k]['pixels']/control[k]['pixels'] for k in keys),np.zeros(2))
    return dict(target_pixels=full,matched_pixels=area,observed=observed.tolist(),expected=expected.tolist(),
        cells=[dict(key=list(k),target=target[k],control=control[k]) for k in keys],
        unmatched=[dict(key=list(k),target=target[k]) for k in target if k not in keys])


def describe(field,peak,regions,names):
    keep=unique_peaks(peak);union=np.logical_or.reduce(regions)
    rows=[]
    for y,x in np.argwhere(keep&union):
        rows.append(dict(yx=[int(y),int(x)],score=float(peak[y,x]),
            nexp=field['nexp'][:,y,x].astype(int).tolist(),formal_sigma_nMgy=field['sigma'][:,y,x].tolist(),
            formal_psf_flux_nMgy=(field['score'][:,y,x]*field['sigma'][:,y,x]).tolist(),
            regions=[name for name,m in zip(names,regions) if m[y,x]]))
    return dict(regions=[dict(name=name,pixels=int(m.sum()),counts=c.tolist()) for name,m,c in zip(names,regions,counts(peak,regions))],
        peaks=rows)


def prepare(d,ev,summary):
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

    return target,sky,model,masks,rad[sl],obs,meta


def null_bank(target,regions,mu,ci,sh,draws,observed):
    from benchmark_bk5n_sbf04h_masks import draw_noise
    streams=np.random.SeedSequence(SEED).spawn(8);rows=[]
    # Noise is in residual*sqrt(IVAR) units. Matched-filter numerator
    # for raw residual is convolution of noise*sqrt(IVAR) with PSF.
    weights=[np.sqrt(b['weight']) for b in target['bands']]
    sig=target['sigma']
    for b in range(2):
        for m in range(4):
            key=f'b{b}_m{m}';model=factor(sh[key+'_psd_half'])
            rng=np.random.default_rng(streams[4*b+m])
            bank=np.empty((draws,len(SCALES),len(regions),2),np.int32)
            for i in range(draws):
                noise=draw_noise(model,rng)
                score=np.array([fftconvolve(z*w,k['k'][::-1,::-1],mode='same')*s
                    for z,w,k,s in zip(noise,weights,target['bands'],sig)])
                for j,scale in enumerate(SCALES):
                    p=peak_map(score*np.sqrt(scale)[:,None,None],sig,mu,ci)
                    bank[i,j]=counts(p,regions)
                if (i+1)%64==0:print(key,i+1,'/',draws,flush=True)
            # Marginal upper-tail diagnostic only, common random numbers
            # across scales; not independent draws across configurations.
            rows.append(dict(brick=b,model_index=m,counts=bank.tolist(),
                mean=bank.mean(axis=0).tolist(),p_upper=((1+(bank>=observed).sum(axis=0))/(draws+1)).tolist()))
    return rows


def run(d,ev,sh,summary,prior,draws):
    target,sky,model,masks,rad,obs,meta=prepare(d,ev,summary)
    np.testing.assert_allclose(obs,prior['observed'],rtol=2e-8,atol=2e-11)
    np.testing.assert_allclose(obs,sh['observed'],rtol=2e-8,atol=2e-11)
    np.testing.assert_array_equal(sh['mask_pixels'],ev['mask_pixels'])
    mu,ci,cal=calibration(sky)
    for k in ('mu','covariance'):np.testing.assert_allclose(cal[k],prior['calibration'][k],rtol=1e-10,atol=1e-12)
    for k in ('samples','kept','bricks'):
        if cal[k]!=prior['calibration'][k]:raise ValueError('Calibration census differs')
    fields=[target]+sky;pm=[peak_map(f['score'],f['sigma'],mu,ci) for f in fields]
    checked=0
    for s in prior['sites']:
        baseline_check(pm[0],s['target_yx'],s['target']);checked+=1
        for c in s['controls']:
            baseline_check(pm[c['brick']+1],c['yx'],c['result']);checked+=1
    if checked!=486:raise ValueError('Unexpected baseline census')
    names=['annulus','dilation2','inner','outer']
    base=target['eligible'];regions=[base,base&masks[1],base&(rad<20),base&(rad>=20)]
    if [int(m.sum()) for m in regions]!=[19248,16925,5286,13962]:raise ValueError('Search area differs')
    held=[f['eligible']&train_selector(f['eligible'].shape,b)[1] for b,f in enumerate(sky)]
    if [int(m.sum()) for m in held]!=[20645,9511]:raise ValueError('Control area differs')
    real=describe(target,pm[0],regions,names)
    controls=[dict(brick=b,**describe(f,pm[b+1],[held[b]],['heldout'])) for b,f in enumerate(sky)]
    compare=[]
    for name,m in zip(names,regions):
        t=depth_cells(target,m,pm[0])
        for b,f in enumerate(sky):
            compare.append(dict(region=name,brick=b,**matched(t,depth_cells(f,held[b],pm[b+1]))))
    light=[dict(region=name,mean_nMgy=model[:,m].mean(axis=1).tolist(),sum_nMgy=model[:,m].sum(axis=1).tolist(),
        minimum_nMgy=model[:,m].min(axis=1).tolist()) for name,m in zip(names,regions)]
    o=counts(pm[0],regions)
    bank=null_bank(target,regions,mu,ci,sh,draws,o)
    return dict(mask_pixels=[int(m.sum()) for m in masks],observed=obs.tolist(),calibration=cal,baseline_checks=checked,
        sky=meta,target=real,controls=controls,matched_depth=compare,galaxy_light=light,
        region_order=names,null_rows=bank)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('sbf-inputs','recovery','shape','completeness','output-dir'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--pilot',action='store_true');a=p.parse_args()
    out=a.output_dir/('BK5N_SBF14C_PILOT.json' if a.pilot else 'BK5N_SBF14C_peaks.json')
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing directory and unused output')
    for path,want in ((a.sbf_inputs,INPUT_SHA),(a.recovery,RECOVERY_SHA),(a.shape,SHAPE_SHA),(a.completeness,COMPLETENESS_SHA)):
        if sha(path)!=want:raise ValueError('Frozen input differs: '+path.name)
    prior=json.loads(a.completeness.read_text(encoding='utf8'))
    ev=read_receipt(a.recovery,'BK5N_SBF12B_native_psf.json','BK5N_SBF12B_evidence.npz')
    sh=read_receipt(a.shape,'BK5N_SBF12H_summary.json','BK5N_SBF12H_evidence.npz')
    with zipfile.ZipFile(a.sbf_inputs) as z:
        summary=json.loads(z.read('result.json'))
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as ar:d={k:ar[k] for k in ar.files}
    draws=32 if a.pilot else 256
    report=dict(status='FROZEN_PEAK_CENSUS_CONDITIONAL_NULL_NOT_ADOPTED',science_adopted=False,distance_measured=False,
        input_sha256=INPUT_SHA,recovery_sha256=RECOVERY_SHA,shape_sha256=SHAPE_SHA,completeness_sha256=COMPLETENESS_SHA,
        seed=SEED,draws_per_shape=draws,thresholds=THRESHOLDS,noise_variance_scales=SCALES.tolist(),
        depth_log_bin_width=float(BIN),minimum_control_pixels=128,**run(d,ev,sh,summary,prior,draws),
        limitations=['Diagnostic detector, not Tractor; peak centers within unchanged search regions only. Formal PSF flux is not a deblended or background-refitted measurement.',
        'Counts of global 5x5 maxima, ties collapsed by connected plateau; baseline 7x7 match may lie outside the search mask.',
        'Depth matching in discrete joint formal flux error and NEXP cells; unsupported cells excluded, not a complete match of peak selection.',
        'Gaussian stationary IVAR-standardized sky PSDs, fixed score calibration and observed windows; no refit, photon noise or SBF in null. Scales are discrete variance factors, not a confidence region.',
        'Marginal count upper tails conditional on each assumed PSD and scale; no joint or globally calibrated p-value, common random numbers and spatial dependence.',
        'No measured unresolved LF, no empirical contamination bound or source removal.'])
    payload=json.dumps(report,indent=2,allow_nan=False)
    with out.open('x',encoding='utf8') as f:f.write(payload)
    print(out,sha(out),flush=True)

if __name__=='__main__':main()
