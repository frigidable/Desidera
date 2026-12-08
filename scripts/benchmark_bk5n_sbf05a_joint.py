"""Joint fixed-window g/r GLS with nonnegative PSD stellar moments; diagnostic."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from scipy.optimize import minimize
from scipy.ndimage import distance_transform_edt
from scipy.fft import fft2,ifft2
from benchmark_bk5n_sbf04h_masks import N,SEL,Q,HASHES,BANDS,read_npz,noise_model,draw_noise,spectra,fftconvolve,radial


def expected_pair(a,b,m,p):
    """Exact mean-projected expectation for symmetric circular stationary PSD."""
    a=np.where(m,a,0.);b=np.where(m,b,0.);n=m.sum();A=fft2(a);B=fft2(b);W=fft2(m.astype(float))
    c=ifft2(p).real;raw=fft2(ifft2(A*B.conj()).real*c).real
    ca=a*ifft2(p*B).real;cb=b*ifft2(p*A).real
    return radial((raw-(W.conj()*fft2(ca)+W*fft2(cb).conj()).real/n+abs(W)**2*ca.sum()/n**2)/n)


def estimator(e,noise,samples,shrink,free=False,*,evidence=None):
    C=np.cov(samples,rowvar=False);C=(1-shrink)*C+shrink*np.diag(np.diag(C));L=np.linalg.cholesky(C)
    X=np.zeros((e.size,3+int(free)))
    for j in range(3):X[j*e.shape[1]:(j+1)*e.shape[1],j]=e[j]
    if free:X[:,3]=noise.ravel()
    scale=np.r_[np.full(3,.01),1.] if free else np.full(3,.01)
    Z=solve_triangular(L,X*scale,lower=True);W=np.linalg.pinv(Z);H=Z.T@Z
    if evidence is not None:
        evidence.update(covariance=C.copy(),design=X.copy(),parameter_scale=scale.copy(),
                        covariance_unshrunk=np.cov(samples,rowvar=False),
                        linear_parameter_covariance=(scale[:,None]*W)@(scale[:,None]*W).T)
    def fit(y,physical=True):
        v=solve_triangular(L,y.ravel()-noise.ravel(),lower=True);u=W@v
        def feasible(x):return min(x[:3])>=0 and x[0]*x[1]>=x[2]**2-1e-12 and (not free or x[3]>=-1)
        x=u.copy()
        if physical and not feasible(x):
            x[:2]=np.maximum(x[:2],1e-6);x[2]=np.clip(x[2],0,np.sqrt(x[0]*x[1]))
            if free:x[3]=max(x[3],-1.)
            def obj(t):d=t-u;return float(d@H@d)
            sol=minimize(obj,x,jac=lambda t:2*H@(t-u),method='SLSQP',bounds=[(0,None)]*3+([(-1,None)] if free else []),constraints=[{'type':'ineq','fun':lambda t:t[0]*t[1]-t[2]**2,'jac':lambda t:np.r_[t[1],t[0],-2*t[2],0.] if free else np.array([t[1],t[0],-2*t[2]])}],options={'ftol':1e-10,'maxiter':300})
            if not sol.success and (not feasible(sol.x) or obj(sol.x)>obj(x)+1e-6):raise ValueError('Constrained GLS failed: '+sol.message)
            x=sol.x
            if min(x[:3]) < -1e-8 or x[0]*x[1]-x[2]**2 < -1e-7:raise ValueError('Unphysical solution')
        return x*scale,float(np.sum((v-Z@x)**2))
    return fit,C


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','psf-audit','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--draws',type=int,default=192);p.add_argument('--templates',type=int,default=128);p.add_argument('--evidence-output',type=Path,help='Optional full conditional spectral/fit NPZ receipt');a=p.parse_args()
    if a.evidence_output is not None:
        if a.evidence_output.resolve()==a.output.resolve():p.error('Evidence and JSON output must differ')
        if a.evidence_output.exists() or a.output.exists():p.error('Output exists; use new names')
    if a.draws<128 or a.draws%2 or a.templates<64 or a.templates%2:raise ValueError('Even draws >=128 and even templates >=64 required')
    for path,h in zip((a.sbf_inputs,a.psf_audit),(HASHES[0],HASHES[2])):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=h:raise ValueError('Frozen input differs: '+str(path))
    with zipfile.ZipFile(a.sbf_inputs) as z:d=read_npz(z,'arrays.npz')
    with zipfile.ZipFile(a.psf_audit) as z:K=read_npz(z,'kernels.npz')
    k=[K[b+'_empirical'] for b in BANDS]
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2;sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    base=d['target_common_support']&(rad>=5)&(rad<35);veto=d['target_catalogue_stratum'].copy()
    residual=[];iv=[];valid=[];g=[];gi=[]
    for b in BANDS:
        q='target_'+b+'_';i=d[q+'ivar_nMgy2'];ok=d[q+'valid']&(i>0);model=d[q+'convolved_model_nMgy'];r=d[q+'image_nMgy']-model-d[q+'compact_model_nMgy']-d[q+'sky_model_nMgy']
        base &= ok&np.isin(d[q+'nexp'],[3,4])&(model>0);veto |= d[q+'compact_veto']
        residual.append(r[sl]);iv.append(i[sl]);valid.append(ok[sl]);g.append(model[sl]);gi.append(d[q+'intrinsic_model_nMgy'][sl])
    dist=distance_transform_edt(~veto);masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925]:raise ValueError('Observed mask census differs')
    root=np.sqrt(np.maximum(g,1e-100));sigma=np.sqrt(np.divide(1.,iv,out=np.zeros_like(root),where=np.asarray(valid)&(np.asarray(iv)>0)))/root
    def field(u):return np.stack([fftconvolve(z*np.sqrt(h),kk,mode='same') for z,h,kk in zip(u,gi,k)])/root
    def spec(z):return np.stack([spectra(z,m)[:,SEL] for m in masks])
    observed=spec(np.asarray(residual)/root);rng=np.random.default_rng(70501)
    tm=np.array([spec(field(np.broadcast_to(rng.normal(size=(N,N)),(2,N,N)))) for _ in range(a.templates)])
    E=tm.mean(0);half=a.draws//2;rows=[];chol=np.linalg.cholesky(Q);truth=Q[[0,1,0],[0,1,1]]
    evidence=None
    if a.evidence_output is not None:
        evidence=dict(schema=np.array('DESIDERA_SBF05A_EVIDENCE_V1'),channel_order=np.array(['gg','rr','gr']),
                      truth=truth,seed=np.array(70501),training_draws=np.array(half),
                      selected_bins=np.flatnonzero(SEL) if np.asarray(SEL).dtype.kind=='b' else np.asarray(SEL),
                      mask_pixels=np.array([m.sum() for m in masks]),templates=tm,observed=observed,
                      input_sha256=np.array([HASHES[0],HASHES[2]]))
    print('templates complete',flush=True)
    for brick in range(2):
        model=noise_model(d,brick);aa,bb,ee=model
        def full(p):return np.concatenate([p,p[(-np.arange(N))%N,1:-1][:,::-1]],axis=1)
        ps=[full(aa*aa),full(bb*bb+ee*ee),full(aa*bb)]
        pred=np.array([[expected_pair(sigma[i],sigma[j],m,p)[SEL] for (i,j),p in zip(((0,0),(1,1),(0,1)),ps)] for m in masks])
        null=[];mixed=[]
        for j in range(a.draws):
            z=draw_noise(model,rng)*sigma;h=field(np.einsum('ij,jyx->iyx',chol,rng.normal(size=(2,N,N))))
            null.append(spec(z));mixed.append(spec(z+h))
        null=np.array(null);mixed=np.array(mixed)
        if evidence is not None:
            evidence.update({f'brick{brick}_noise_prediction':pred,f'brick{brick}_null':null,
                             f'brick{brick}_mixed':mixed})
        for i,m in enumerate(masks):
            for shrink in (.1,.3):
                for free in (False,True):
                    detail={} if evidence is not None else None
                    fit,C=estimator(E[i],pred[i],mixed[:half,i].reshape(half,-1),shrink,free,evidence=detail)
                    u,cu=fit(observed[i],False);p0,cp=fit(observed[i]);val=np.array([fit(y)[0] for y in mixed[half:,i]]);vu=np.array([fit(y,False)[0] for y in mixed[half:,i]])
                    if evidence is not None:
                        detail.update(key=np.array([brick,[0,2][i],shrink,int(free)]),
                                      observed_unconstrained=u,observed_physical=p0,
                                      validation_unconstrained=vu,validation_physical=val)
                        evidence.update({f'fit{len(rows):02d}_{k}':v for k,v in detail.items()})
                    rows.append(dict(brick=brick,dilation=[0,2][i],pixels=int(m.sum()),shrink=shrink,free_noise=free,unconstrained=u.tolist(),physical=p0.tolist(),chi2_unconstrained=cu,chi2_physical=cp,nominal_dof=int(E[i].size-len(p0)),validation_mean=val.mean(0).tolist(),validation_unconstrained_mean=vu.mean(0).tolist(),validation_q16_q84=np.quantile(val,[.16,.84],axis=0).tolist(),validation_sd=val.std(0,ddof=1).tolist(),covariance_condition=float(np.linalg.cond(C))))
        print('brick',brick,'done',flush=True)
    out=dict(status='JOINT_CONDITIONAL_PSD_GLS_NOT_ADOPTED',draws_per_brick=a.draws,templates=a.templates,seed=70501,truth=truth.tolist(),template_half_relative_difference=(np.linalg.norm(tm[:a.templates//2].mean(0)-tm[a.templates//2:].mean(0),axis=-1)/np.linalg.norm(E,axis=-1)).tolist(),rows=rows,science_adopted=False,distance_measured=False,limitations=['Fixed Gaussian signal and sky, fixed scene and catalogue masks; no adaptive selection correction.','Covariance estimated at one fiducial signal matrix; shrinkage sensitivity, not calibrated likelihood.','Symmetric clipped sky cross PSD; no photon noise or explicit differential contamination.','Common noise scale, if free (reported as scale minus one); no independent brick measurements.','Nonnegative PSD constraint and boundary estimates not calibrated detection significance.'])
    if evidence is not None:
        from lsbpipe.photometry.sbf_joint_statistics import audit_evidence
        out['input_sha256']=[HASHES[0],HASHES[2]]
        audit_evidence(evidence, out)
        with a.evidence_output.open('xb') as f:np.savez_compressed(f,**evidence)
        out['evidence']={'schema':'DESIDERA_SBF05A_EVIDENCE_V1',
                         'filename':a.evidence_output.name,
                         'sha256':hashlib.sha256(a.evidence_output.read_bytes()).hexdigest(),
                         'scope':'conditional fixed-fiducial only'}
    with a.output.open('x',encoding='utf-8') as f:json.dump(out,f,indent=2,allow_nan=False)
if __name__=='__main__':main()
