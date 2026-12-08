"""SBF12B: native frozen scene PSF recovery, NOT historical archive replay.

Reuses SBF01's exact observed residuals and the SBF05A fixed-window
experiment. The lost SBF04 PSF kernels are not assumed identical.
"""
import argparse
import hashlib
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.ndimage import distance_transform_edt
from scipy.fft import fft2, ifft2
from benchmark_bk5n_sbf04h_masks import (
    N, SEL, Q, HASHES, BANDS, read_npz, noise_model, draw_noise,
    spectra, fftconvolve,
)
from benchmark_bk5n_sbf05a_joint import expected_pair, estimator
from lsbpipe.photometry.sbf_joint_statistics import conditional_gls
from lsbpipe.photometry.sbf_psd_solver import certified_projection
from scipy.linalg import solve_triangular

REFERENCE_SHA = '5c8fe7f9d0af85c87e05c19f5274782ab06c3810c59d0c9454db2d125c341dd9'


def sha(path):
    h = hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024), b''):
            h.update(chunk)
    return h.hexdigest()


def native_kernels(d):
    kernels = []
    metadata = []
    for b in BANDS:
        name = 'target_'+b+'_psf_kernel'
        k = np.asarray(d[name])
        if (k.ndim != 2 or not k.size or any(n % 2 != 1 or n > N for n in k.shape)
            or k.dtype.kind != 'f' or not np.isfinite(k).all()
            or not np.isclose(k.sum(dtype=float), 1., rtol=1e-6, atol=1e-9)):
            raise ValueError('Invalid frozen native PSF: '+name)
        # Retain source dtype, signed values and normalization unchanged.
        kernels.append(k)
        metadata.append(dict(band=b,source_key=name,shape=list(k.shape),
            dtype=k.dtype.str,sum=float(k.sum(dtype=float)),minimum=float(k.min()),
            maximum=float(k.max()),array_bytes_sha256=hashlib.sha256(
                np.ascontiguousarray(k).tobytes()).hexdigest()))
    return kernels,metadata


def compare_fit(detail, obs, heldout, noise, reference):
    X,C,scale = (detail[k] for k in ('design','covariance','parameter_scale'))
    y = np.vstack([obs.ravel(),heldout.reshape(len(heldout),-1)])
    signed, chi, pcov = conditional_gls(X,C,y,noise.ravel())
    Z = solve_triangular(np.linalg.cholesky(C),X*scale,lower=True)
    H = Z.T@Z
    center = signed/scale
    p,gap,it = certified_projection(center,H)
    physical = p*scale
    delta = p-center
    obj = chi+np.einsum('ij,ij->i',delta@H,delta)
    np.testing.assert_allclose(pcov,detail['linear_parameter_covariance'],rtol=2e-8,atol=2e-11)
    old_u = np.asarray(reference['unconstrained'])
    old_p = np.asarray(reference['physical'])
    def close(a,b):
        return bool(np.allclose(a,b,rtol=2e-8,atol=2e-11))
    summary = dict(unconstrained=signed[0].tolist(),physical=physical[0].tolist(),
        chi2_unconstrained=float(chi[0]),chi2_physical=float(obj[0]),
        validation_sd=physical[1:].std(0,ddof=1).tolist(),
        validation_mean=physical[1:].mean(0).tolist(),
        validation_unconstrained_mean=signed[1:].mean(0).tolist(),
        covariance_condition=float(np.linalg.cond(C)),
        historical_unconstrained=old_u.tolist(),historical_physical=old_p.tolist(),
        signed_delta=(signed[0]-old_u).tolist(),
        physical_delta=(physical[0]-old_p).tolist(),
        signed_match=close(signed[0],old_u),
        signed_objective_match=close(chi[0],reference['chi2_unconstrained']),
        signed_holdout_mean_match=close(signed[1:].mean(0),reference['validation_unconstrained_mean']),
        covariance_condition_match=close(np.linalg.cond(C),reference['covariance_condition']),
        physical_match=close(physical[0],old_p),
        max_gap=float(gap.max()),max_iterations=int(it.max()))
    detail.update(signed=signed,physical=physical,signed_chi2=chi,
                  physical_chi2=obj,gap=gap,iterations=it)
    return summary


def run(d,reference):
    k,meta = native_kernels(d)
    rad=d['target_reference_radius_arcsec']
    y,x=np.where(rad<=50)
    cy=(y.min()+y.max())//2; cx=(x.min()+x.max())//2
    sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    base=d['target_common_support']&(rad>=5)&(rad<35)
    veto=d['target_catalogue_stratum'].copy()
    residual=[];iv=[];valid=[];g=[];gi=[]
    for b in BANDS:
        q='target_'+b+'_'; i=d[q+'ivar_nMgy2']
        ok=d[q+'valid']&(i>0); model=d[q+'convolved_model_nMgy']
        r=d[q+'image_nMgy']-model-d[q+'compact_model_nMgy']-d[q+'sky_model_nMgy']
        base &= ok&np.isin(d[q+'nexp'],[3,4])&(model>0)
        veto |= d[q+'compact_veto']
        residual.append(r[sl]);iv.append(i[sl]);valid.append(ok[sl])
        g.append(model[sl]);gi.append(d[q+'intrinsic_model_nMgy'][sl])
    dist=distance_transform_edt(~veto)
    masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925] or any(m.shape!=(N,N) for m in masks):
        raise ValueError('Frozen window census differs')
    root=np.sqrt(np.maximum(g,1e-100))
    sigma=np.sqrt(np.divide(1.,iv,out=np.zeros_like(root),
        where=np.asarray(valid)&(np.asarray(iv)>0)))/root
    def field(u):
        return np.stack([fftconvolve(z*np.sqrt(h),kk,mode='same')
                         for z,h,kk in zip(u,gi,k)])/root
    def spec(z):return np.stack([spectra(z,m)[:,SEL] for m in masks])
    observed=spec(np.asarray(residual)/root);rng=np.random.default_rng(70501)
    tm=np.array([spec(field(np.broadcast_to(rng.normal(size=(N,N)),(2,N,N)))) for _ in range(96)])
    E=tm.mean(0); chol=np.linalg.cholesky(Q); truth=Q[[0,1,0],[0,1,1]]
    template_rel=np.linalg.norm(tm[:48].mean(0)-tm[48:].mean(0),axis=-1)/np.linalg.norm(E,axis=-1)
    ev=dict(schema=np.array('DESIDERA_SBF12B_NATIVE_PSF_V1'),channel_order=np.array(['gg','rr','gr']),
        truth=truth,seed=np.array(70501),training_draws=np.array(64),
        selected_bins=np.flatnonzero(SEL),mask_pixels=np.array([m.sum() for m in masks]),
        templates=tm,observed=observed,psf_g=k[0],psf_r=k[1])
    refs={(r['brick'],r['dilation'],r['shrink'],r['free_noise']):r for r in reference['rows']}
    if len(refs)!=16:raise ValueError('Reference fit census differs')
    rows=[]
    print('native templates complete',flush=True)
    for brick in range(2):
        model=noise_model(d,brick);aa,bb,ee=model
        def full(p):return np.concatenate([p,p[(-np.arange(N))%N,1:-1][:,::-1]],axis=1)
        ps=[full(aa*aa),full(bb*bb+ee*ee),full(aa*bb)]
        pred=np.array([[expected_pair(sigma[i],sigma[j],m,p)[SEL]
                       for (i,j),p in zip(((0,0),(1,1),(0,1)),ps)] for m in masks])
        null=[];mixed=[]
        for j in range(128):
            z=draw_noise(model,rng)*sigma
            h=field(np.einsum('ij,jyx->iyx',chol,rng.normal(size=(2,N,N))))
            null.append(spec(z));mixed.append(spec(z+h))
        null=np.array(null);mixed=np.array(mixed)
        ev.update({f'brick{brick}_noise_prediction':pred,f'brick{brick}_null':null,f'brick{brick}_mixed':mixed})
        for i,m in enumerate(masks):
            for shrink in (.1,.3):
                for free in (False,True):
                    detail={}
                    estimator(E[i],pred[i],mixed[:64,i].reshape(64,-1),shrink,free,evidence=detail)
                    key=(brick,2*i,shrink,free)
                    row=compare_fit(detail,observed[i],mixed[64:,i],pred[i],refs[key])
                    detail['key']=np.array(key,dtype=float)
                    ev.update({f'fit{len(rows):02d}_{name}':value for name,value in detail.items()})
                    rows.append(dict(brick=brick,dilation=2*i,shrink=shrink,free_noise=free,**row))
        print('brick',brick,'done',flush=True)
    report=dict(status='NATIVE_SCENE_PSF_RECOVERY_DIAGNOSTIC_NOT_ADOPTED',
        historical_exact_replay=False,science_adopted=False,distance_measured=False,
        seed=70501,draws_per_brick=128,templates=96,truth=truth.tolist(),
        psf_metadata=meta,template_half_relative_difference=template_rel.tolist(),
        historical_template_half_relative_difference=reference['template_half_relative_difference'],
        template_summary_match=bool(np.allclose(template_rel,reference['template_half_relative_difference'],rtol=2e-8,atol=2e-11)),
        match_counts={name:sum(r[name] for r in rows) for name in ('signed_match','signed_objective_match','signed_holdout_mean_match','covariance_condition_match','physical_match')},
        rows=rows,limitations=['Frozen SBF01 scene PSF only; lost SBF04 kernel identity not proven even if numerical summaries agree.',
        'Physical fits use SBF10C convex optimizer, not historical SLSQP.',
        'Fixed scene, masks, Gaussian signal and sky; one fiducial covariance per configuration.',
        'No calibrated significance, population rejection or distance.'])
    return report,ev


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','reference','output-dir'):
        p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    paths={k:a.output_dir/('BK5N_SBF12B'+v) for k,v in
           dict(report='_native_psf.json',evidence='_evidence.npz',bundle='_RETURN.zip').items()}
    if not a.output_dir.is_dir() or any(p.exists() for p in paths.values()):
        raise ValueError('Need existing output directory and unused output filenames')
    if sha(a.sbf_inputs)!=HASHES[0] or sha(a.reference)!=REFERENCE_SHA:
        raise ValueError('Frozen input or historical reference differs')
    ref=json.loads(a.reference.read_text(encoding='utf8'))
    if (ref['draws_per_brick'],ref['templates'],ref['seed'],len(ref['rows']))!=(128,96,70501,16):
        raise ValueError('Historical reference census differs')
    with zipfile.ZipFile(a.sbf_inputs) as z:
        d=read_npz(z,'arrays.npz')
    report,ev=run(d,ref)
    report['input_sha256']=dict(sbf_inputs=HASHES[0],reference=REFERENCE_SHA)
    with paths['evidence'].open('xb') as f:np.savez_compressed(f,**ev)
    report['evidence_sha256']=sha(paths['evidence'])
    with paths['report'].open('x',encoding='utf8') as f:json.dump(report,f,indent=2,allow_nan=False)
    with zipfile.ZipFile(paths['bundle'],'x',compression=zipfile.ZIP_DEFLATED) as z:
        for key in ('report','evidence'):z.write(paths[key],paths[key].name)
    print(report['status'],report['match_counts'],paths['bundle'],sha(paths['bundle']),flush=True)


if __name__=='__main__':main()
