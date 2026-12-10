"""SBF12D: independent fixed-scene image-level spectral simulation banks.
No new observations, no adoption. Only predeclared noise-scale hypotheses.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile
import numpy as np

INPUT_SHA='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
RECOVERY_SHA='fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d'
SEED=120410
# SBF11A predeclared reference injections, not fits to the observed spectrum.
NAMES=('null','PARSEC_reference','MIST_reference','weak_g_control')
TRUTHS=np.array([[0.,0.,0.],
    [.0044276405113253346,.015,.007979769795223177],
    [.004108154873782973,.015,.007616229944968543],
    [.0015,.015,.004648548160447517]])
SCALES=np.array([(g,r) for g in (.8,.9,1.,1.1,1.2) for r in (.8,.9,1.,1.1,1.2)])
TERMS=('Ngg','Nrr','Ngr','Sgg','Srr','Sgr','2NgSg','2NrSr','NgSr','SgNr')


def combine(terms, scales):
    """Exact spectrum of sqrt(a_b)*noise_b + signal_b, from quadratic terms.

    terms shape (...,10,bins), scales (2,), output (...,3,bins).
    The mixed terms are signed and must not be clipped.
    """
    t=np.asarray(terms); a=np.asarray(scales,float)
    if t.ndim<2 or t.shape[-2]!=10 or a.shape!=(2,) or not np.isfinite(a).all() or np.any(a<0):
        raise ValueError('Invalid spectral terms or noise scale')
    g,r=a; sg,sr=np.sqrt(a)
    return np.stack([g*t[...,0,:]+t[...,3,:]+sg*t[...,6,:],
                     r*t[...,1,:]+t[...,4,:]+sr*t[...,7,:],
                     sg*sr*t[...,2,:]+t[...,5,:]+sg*t[...,8,:]+sr*t[...,9,:]],axis=-2)


def spectral_terms(noise,signal,mask,radial,sel):
    """Mean-project both fields, FFT separately, retain auto and cross terms."""
    from scipy.fft import fft2
    def transform(a):
        z=np.where(mask,a,0.);z-=mask*z.sum(axis=(-2,-1),keepdims=True)/mask.sum()
        return fft2(z,axes=(-2,-1))
    n=transform(noise);s=transform(signal)
    def cross(a,b):return radial((a*b.conj()).real)[sel]/mask.sum()
    return np.array([cross(n[0],n[0]),cross(n[1],n[1]),cross(n[0],n[1]),
                     cross(s[0],s[0]),cross(s[1],s[1]),cross(s[0],s[1]),
                     2*cross(n[0],s[0]),2*cross(n[1],s[1]),cross(n[0],s[1]),cross(s[0],n[1])])


def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()


def main():
    from scipy.ndimage import distance_transform_edt
    from benchmark_bk5n_sbf04h_masks import N,SEL,BANDS,read_npz,noise_model,draw_noise,spectra,fftconvolve,radial
    from benchmark_bk5n_sbf12b_native_psf import native_kernels
    from benchmark_bk5n_sbf05a_joint import expected_pair
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','recovery','output-dir'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--pilot',action='store_true');a=p.parse_args()
    tag='BK5N_SBF12D_PILOT' if a.pilot else 'BK5N_SBF12D'
    out=a.output_dir/(tag+'_RETURN.zip')
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing output directory and unused output name')
    if sha(a.sbf_inputs)!=INPUT_SHA or sha(a.recovery)!=RECOVERY_SHA:raise ValueError('Frozen input differs')
    with zipfile.ZipFile(a.recovery) as z:
        j=json.loads(z.read('BK5N_SBF12B_native_psf.json'));raw=z.read('BK5N_SBF12B_evidence.npz')
    if hashlib.sha256(raw).hexdigest()!=j['evidence_sha256'] or j['science_adopted']:raise ValueError('Recovery evidence differs')
    with np.load(io.BytesIO(raw),allow_pickle=False) as zz:ev={k:zz[k] for k in zz.files}
    if ev['schema'].item()!='DESIDERA_SBF12B_NATIVE_PSF_V1':raise ValueError('Unexpected recovery schema')
    with zipfile.ZipFile(a.sbf_inputs) as z:d=read_npz(z,'arrays.npz')
    k,meta=native_kernels(d)
    for band,psf in zip(BANDS,k):np.testing.assert_array_equal(psf,ev['psf_'+band])
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2
    sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    base=d['target_common_support']&(rad>=5)&(rad<35);veto=d['target_catalogue_stratum'].copy()
    residual=[];iv=[];valid=[];g=[];gi=[]
    for b in BANDS:
        q='target_'+b+'_';i=d[q+'ivar_nMgy2'];ok=d[q+'valid']&(i>0);model=d[q+'convolved_model_nMgy']
        r=d[q+'image_nMgy']-model-d[q+'compact_model_nMgy']-d[q+'sky_model_nMgy']
        base &= ok&np.isin(d[q+'nexp'],[3,4])&(model>0);veto |= d[q+'compact_veto']
        residual.append(r[sl]);iv.append(i[sl]);valid.append(ok[sl]);g.append(model[sl]);gi.append(d[q+'intrinsic_model_nMgy'][sl])
    dist=distance_transform_edt(~veto);masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925] or any(m.shape!=(N,N) for m in masks):raise ValueError('Frozen mask census differs')
    root=np.sqrt(np.maximum(g,1e-100));sigma=np.sqrt(np.divide(1.,iv,out=np.zeros_like(root),where=np.asarray(valid)&(np.asarray(iv)>0)))/root
    observed=np.stack([spectra(np.asarray(residual)/root,m)[:,SEL] for m in masks])
    np.testing.assert_allclose(observed,ev['observed'],rtol=2e-8,atol=2e-11)
    def field(u):return np.stack([fftconvolve(z*np.sqrt(h),kk,mode='same') for z,h,kk in zip(u,gi,k)])/root
    counts=[(64,32)]*4 if a.pilot else [(2048,512)]+[(256,128)]*3
    bank=dict(schema=np.array('DESIDERA_SBF12D_TERMS_V1'),names=np.array(NAMES),truths=TRUTHS,scales=SCALES,term_order=np.array(TERMS),counts=np.array(counts),seed=np.array(SEED),observed=observed)
    # Independent RNG stream per brick, truth and split, paired across nuisance scales and masks.
    streams=np.random.SeedSequence(SEED).spawn(16);rows=[]
    for brick in range(2):
        noise=noise_model(d,brick);aa,bb,ee=noise
        def full(p):return np.concatenate([p,p[(-np.arange(N))%N,1:-1][:,::-1]],axis=1)
        ps=[full(aa*aa),full(bb*bb+ee*ee),full(aa*bb)]
        pred=np.array([[expected_pair(sigma[i],sigma[j],m,p)[SEL] for (i,j),p in zip(((0,0),(1,1),(0,1)),ps)] for m in masks])
        np.testing.assert_allclose(pred,ev[f'brick{brick}_noise_prediction'],rtol=2e-8,atol=2e-11)
        for node,(truth,(nc,nt)) in enumerate(zip(TRUTHS,counts)):
            chol=np.linalg.cholesky([[truth[0],truth[2]],[truth[2],truth[1]]]) if node else None
            for split,n in enumerate((nc,nt)):
                rng=np.random.default_rng(streams[brick*8+node*2+split]);terms=[]
                for i in range(n):
                    z=draw_noise(noise,rng)*sigma
                    h=field(np.einsum('ij,jyx->iyx',chol,rng.normal(size=(2,N,N)))) if node else np.zeros_like(z)
                    if node:
                        t=np.stack([spectral_terms(z,h,m,radial,SEL) for m in masks])
                    else:
                        t=np.zeros((2,10,int(SEL.sum())))
                        t[:,:3]=np.stack([spectra(z,m)[:,SEL] for m in masks])
                    if i==0:
                        for scale in ((1.,1.),(.8,1.2)):
                            direct=np.stack([spectra(z*np.sqrt(scale)[:,None,None]+h,m)[:,SEL] for m in masks])
                            np.testing.assert_allclose(combine(t,scale),direct,rtol=2e-8,atol=2e-11)
                    if not np.isfinite(t).all():raise ValueError('Nonfinite bank terms')
                    terms.append(t)
                    if (i+1)%128==0:print('brick',brick,NAMES[node],split,i+1,'/',n,flush=True)
                bank[f'b{brick}_q{node}_s{split}']=np.array(terms)
                rows.append(dict(brick=brick,node=node,split=split,draws=n))
                print('bank complete',brick,NAMES[node],split,n,flush=True)
    summary=dict(status='FIXED_SCENE_SIGNAL_DEPENDENT_BANK_NOT_ADOPTED',science_adopted=False,distance_measured=False,pilot=a.pilot,seed=SEED,names=NAMES,truths=TRUTHS.tolist(),scales=SCALES.tolist(),counts=counts,rows=rows,input_sha256=INPUT_SHA,recovery_sha256=RECOVERY_SHA,limitations=['Fixed native scene, PSF, masks, Gaussian sky and stellar field, no photon noise or contaminants.','True noise scales varied independently in g/r, correlations unchanged. Grid not a measured nuisance range.','Same fixed training metric from SBF12B; new independent draws.','No real-sky exchangeability, continuous nuisance or selection guarantee.'])
    buf=io.BytesIO();np.savez_compressed(buf,**bank);raw=buf.getvalue();summary['evidence_sha256']=hashlib.sha256(raw).hexdigest()
    with zipfile.ZipFile(out,'x',compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr(tag+'_summary.json',json.dumps(summary,indent=2,allow_nan=False));z.writestr(tag+'_evidence.npz',raw)
    print(summary['status'],out,sha(out),flush=True)

if __name__=='__main__':main()
