"""SBF14E: paired compound-Poisson and Gaussian signal hypotheses, fixed scene."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from benchmark_bk5n_sbf14c_peaks import (prepare,peak_map,counts,calibration,sha,
    INPUT_SHA,RECOVERY_SHA,SHAPE_SHA,factor,read_receipt)
from benchmark_bk5n_sbf04h_masks import N,SEL,spectra,draw_noise

PEAK_SHA='d11ebec5aeddf14747f9d3a35770f2adb9051027d1f6a51fb09d3cefbcdb0765'
SOURCE_SHA='e0b37675c8fa0c15b0a846790112b4f40a5326055aa1cf9ecae00920dffddcbb'
SEED=140510
MAGS=np.arange(23.,26.01,.5)
SCALES=np.array([[1.,1.],[.8,1.2],[1.2,.8],[1.2,1.2]])
NAMES=['null','star_fitted_gaussian','star_MIST_gaussian','uniform_gaussian']+['poisson_r%.1f'%m for m in MAGS]
MIST=np.array([.004108154873782973,.015,.007616229944968543])


def matrix(q):
    g,r,c=np.asarray(q,float)
    Q=np.array([[g,c],[c,r]])
    v,u=np.linalg.eigh(Q)
    if not np.isfinite(Q).all() or v[0]<-1e-12*max(v[-1],1e-100):
        raise ValueError('Non-PSD moments')
    return u@np.diag(np.sqrt(np.maximum(v,0.)))


def gaussian(q,rng,kernels,intrinsic=None):
    z=np.einsum('ij,jyx->iyx',matrix(q),rng.normal(size=(2,N,N)))
    if intrinsic is not None:z*=np.sqrt(intrinsic)
    return np.array([fftconvolve(v,k,mode='same') for v,k in zip(z,kernels)])


def poisson(q,m,rng,kernels):
    g,r,c=q
    if min(g,r,c)<=0 or not np.isclose(c,np.sqrt(g*r),rtol=1e-10,atol=0):
        raise ValueError('Mono-color Poisson requires rank-one positive Q')
    f=10**(.4*(22.5-m))*np.array([np.sqrt(g/r),1.])
    lam=r/f[1]**2
    n=rng.poisson(lam,size=(N,N))
    centered=n-lam
    z=np.array([fftconvolve(centered*kf,k,mode='same') for kf,k in zip(f,kernels)])
    return z,n,lam,f


def moments(x,m):
    a=x[:,m];a=a-a.mean(axis=1,keepdims=True)
    v=np.mean(a*a,axis=1)
    if np.any(v<=0):raise ValueError('Degenerate variance')
    z=a/np.sqrt(v[:,None])
    return np.stack([v,np.mean(z**3,axis=1),np.mean(z**4,axis=1)-3],axis=1)


def score_image(x,target):
    return np.array([fftconvolve(np.where(b['weight']>0,z,0.)*b['weight'],b['k'][::-1,::-1],mode='same')*b['sigma']
        for z,b in zip(x,target['bands'])])


def stat(x,score,root,target,masks,regions,mu,ci):
    v=x/root
    s=np.array([spectra(v,m)[:,SEL] for m in masks])
    p=counts(peak_map(score,target['sigma'],mu,ci),regions)
    h=np.array([moments(v,m) for m in masks])
    if not np.isfinite(s).all() or not np.isfinite(h).all():raise ValueError('Nonfinite statistics')
    return s,p,h


def run(d,ev,sh,summary,prior,source,draws):
    target,sky,model,masks,rad,obs,meta=prepare(d,ev,summary)
    np.testing.assert_allclose(obs,prior['observed'],rtol=2e-8,atol=2e-11)
    np.testing.assert_allclose(obs,sh['observed'],rtol=2e-8,atol=2e-11)
    np.testing.assert_array_equal(sh['mask_pixels'],ev['mask_pixels'])
    mu,ci,cal=calibration(sky)
    for k in ('mu','covariance'):np.testing.assert_allclose(cal[k],prior['calibration'][k],rtol=1e-10,atol=1e-12)
    for k in ('samples','kept','bricks'):
        if cal[k]!=prior['calibration'][k]:raise ValueError('Calibration census differs')
    base=target['eligible'];regions=[base,base&masks[1],base&(rad<20),base&(rad>=20)]
    if [int(m.sum()) for m in regions]!=[19248,16925,5286,13962]:raise ValueError('Search area differs')
    rr=d['target_reference_radius_arcsec'];y,x=np.where(rr<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2
    sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    intrinsic=[];res=[];rawsigma=[];kernels=[]
    for b in ('g','r'):
        p='target_'+b+'_';iv=d[p+'ivar_nMgy2'][sl];valid=d[p+'valid'][sl]&(iv>0)
        gi=d[p+'intrinsic_model_nMgy'][sl]
        if not np.isfinite(gi).all() or np.any(gi<0):raise ValueError('Invalid intrinsic model')
        intrinsic.append(gi);rawsigma.append(np.sqrt(np.divide(1.,iv,out=np.zeros_like(iv),where=valid)))
        res.append((d[p+'image_nMgy']-d[p+'convolved_model_nMgy']-d[p+'compact_model_nMgy']-d[p+'sky_model_nMgy'])[sl])
        kernels.append(d[p+'psf_kernel'])
    intrinsic=np.array(intrinsic);res=np.array(res);rawsigma=np.array(rawsigma)
    root=np.sqrt(np.maximum(model,1e-100))
    # Detector uses PSF support beyond search centers. Guard against crop truncation of uniform source response.
    yy,xx=np.where(base)
    if min(yy.min(),xx.min(),N-1-yy.max(),N-1-xx.max())<32:raise ValueError('Insufficient convolution guard')
    os,op,oh=stat(res,target['score'],root,target,masks,regions,mu,ci)
    np.testing.assert_allclose(os,obs,rtol=2e-8,atol=2e-11)
    np.testing.assert_array_equal(op,[r['counts'] for r in prior['target']['regions']])
    light=np.array([model[:,m].sum(axis=1) for m in masks])
    np.testing.assert_allclose(light[0],prior['galaxy_light'][0]['sum_nMgy'],rtol=1e-10)
    bank=dict(schema=np.array('DESIDERA_SBF14E_JOINT_V1'),names=np.array(NAMES),scales=SCALES,
        magnitudes=MAGS,observed=os,observed_counts=op,observed_moments=oh,model_light=light,mask_pixels=ev['mask_pixels'])
    meta_rows=[];streams=np.random.SeedSequence(SEED).spawn(2)
    for b in range(2):
        row=next(r for r in source['rows'] if r['key']==[b,0,.1,True])
        star=np.array(row['star']['parameters'][:3]);q=np.array(row['source']['parameters'][:3])
        # One predeclared row per brick, not refitting any simulated observations.
        fac=factor(sh[f'b{b}_m2_psd_half'])
        rnoise,rsignal=[np.random.default_rng(v) for v in streams[b].spawn(2)]
        shape=(draws,len(NAMES),len(SCALES))
        sp=np.empty(shape+(2,3,8));pe=np.empty(shape+(4,2),np.int32);hi=np.empty(shape+(2,2,3))
        lt=np.empty((draws,len(MAGS),2,2));ns=np.empty((draws,len(MAGS),2),np.int32)
        for i in range(draws):
            noise=draw_noise(fac,rnoise)*rawsigma
            nz=score_image(noise,target)
            signals=[np.zeros_like(noise),gaussian(star,rsignal,kernels,intrinsic),
                gaussian(MIST,rsignal,kernels,intrinsic),gaussian(q,rsignal,kernels)]
            for j,m in enumerate(MAGS):
                signal,n,lam,f=poisson(q,m,rsignal,kernels)
                signals.append(signal)
                # Convolved *uncentered* light in the same fixed masks.
                pos=np.array([fftconvolve(n*kf,k,mode='same') for kf,k in zip(f,kernels)])
                for u,mask in enumerate(masks):
                    lt[i,j,u]=pos[:,mask].sum(axis=1)/light[u]
                    ns[i,j,u]=n[mask].sum()
            for j,sig in enumerate(signals):
                ss=score_image(sig,target)
                for k,scale in enumerate(SCALES):
                    a=np.sqrt(scale)[:,None,None]
                    x=noise*a+sig;z=nz*a+ss
                    sp[i,j,k],pe[i,j,k],hi[i,j,k]=stat(x,z,root,target,masks,regions,mu,ci)
            if (i+1)%16==0:print('brick',b,'draw',i+1,'/',draws,flush=True)
        key=f'b{b}'
        for name,a in [('spectra',sp),('counts',pe),('moments',hi),('light_fraction',lt),('centers',ns)]:bank[key+'_'+name]=a
        flux=10**(.4*(22.5-MAGS))
        meta_rows.append(dict(brick=b,shape_index=2,reference_key=row['key'],star_Q=star.tolist(),MIST_Q=MIST.tolist(),
            source_Q=q.tolist(),source_color=float(-1.25*np.log10(q[0]/q[1])),
            expected_centers=(q[1]/flux**2*masks[0].sum()).tolist(),
            expected_r_light_fraction=(q[1]/flux/model[1,masks[0]].mean()).tolist()))
    return bank,meta_rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('sbf-inputs','recovery','shape','peaks','source-audit','output-dir'):p.add_argument('--'+k,type=Path,required=True)
    p.add_argument('--pilot',action='store_true');a=p.parse_args()
    tag='BK5N_SBF14E_PILOT' if a.pilot else 'BK5N_SBF14E'
    out=a.output_dir/(tag+'_RETURN.zip')
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing output directory and unused output name')
    for path,want in ((a.sbf_inputs,INPUT_SHA),(a.recovery,RECOVERY_SHA),(a.shape,SHAPE_SHA),(a.peaks,PEAK_SHA),(a.source_audit,SOURCE_SHA)):
        if sha(path)!=want:raise ValueError('Frozen input differs: '+path.name)
    ev=read_receipt(a.recovery,'BK5N_SBF12B_native_psf.json','BK5N_SBF12B_evidence.npz')
    sh=read_receipt(a.shape,'BK5N_SBF12H_summary.json','BK5N_SBF12H_evidence.npz')
    with zipfile.ZipFile(a.sbf_inputs) as z:
        summary=json.loads(z.read('result.json'))
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as ar:d={k:ar[k] for k in ar.files}
    prior=json.loads(a.peaks.read_text(encoding='utf8'));source=json.loads(a.source_audit.read_text(encoding='utf8'))
    draws=16 if a.pilot else 128
    bank,rows=run(d,ev,sh,summary,prior,source,draws)
    buf=io.BytesIO();np.savez_compressed(buf,**bank);raw=buf.getvalue()
    report=dict(status='PAIRED_SIGNAL_POPULATION_BANK_NOT_ADOPTED',science_adopted=False,distance_measured=False,
        seed=SEED,draws_per_brick=draws,pilot=a.pilot,names=NAMES,scales=SCALES.tolist(),magnitudes=MAGS.tolist(),
        input_sha256=INPUT_SHA,recovery_sha256=RECOVERY_SHA,shape_sha256=SHAPE_SHA,peaks_sha256=PEAK_SHA,source_sha256=SOURCE_SHA,
        rows=rows,evidence_sha256=hashlib.sha256(raw).hexdigest(),
        limitations=['Only two L32 cosine PSDs and four discrete scales, not an exhaustive nuisance set.',
          'Gaussian stellar approximation, fixed fitted moments and one MIST test ray, not discrete stellar population realization or population likelihood.',
          'Uniform mono-flux mono-color Poisson populations on native grid centers, entire crop including masked centers, finite PSFs. Mean removed in expectation; no refit or adaptive masking. No subpixel offset, clustering, extended morphology, LF mixtures or additional source photon noise.',
          'Shared noise across hypotheses and scales; no independence of statistics. Conditional on selected fixed windows and fitted input moments; no calibrated model selection, confidence region or distance.',
          'Light fraction is hypothetical full convolved positive flux over fixed galaxy model, not observed separate light; a signed target-sky excess is not modeled. No source subtraction.'])
    with zipfile.ZipFile(out,'x',compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr(tag+'_summary.json',json.dumps(report,indent=2,allow_nan=False))
        z.writestr(tag+'_evidence.npz',raw)
    print(out,sha(out),flush=True)

if __name__=='__main__':main()
