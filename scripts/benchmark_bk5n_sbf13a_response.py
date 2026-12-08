"""SBF13A: fixed-window response identifiability, not contaminant subtraction."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from scipy.fft import fft2

N=512
INPUT_SHA='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
RECOVERY_SHA='fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d'
SHAPE_SHA='1385a9242e875d885932fa3430f28b26d5a7ec3a7723ca5e124b10dd192088f3'
NAMES=('uniform_source_gg','uniform_source_rr','uniform_source_gr','white_photon_g','white_photon_r')


def sha(p):
    h=hashlib.sha256()
    with p.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()


def stationary_psd(kernels):
    """Stationary independent pre-PSF point-source covariance response.
    Real centrosymmetric aligned kernels only; no cross phase discarded.
    """
    if len(kernels)!=2:raise ValueError('Need two kernels')
    out=[]
    for k in kernels:
        k=np.asarray(k,float)
        if (k.ndim!=2 or any(n%2!=1 or n>N for n in k.shape)
            or not np.isfinite(k).all() or not np.isclose(k.sum(),1,rtol=1e-6)
            or not np.allclose(k,k[::-1,::-1],rtol=1e-10,atol=1e-14)):
            raise ValueError('Invalid centrosymmetric kernel')
        a=np.zeros((N,N));ny,nx=k.shape
        a[N//2-ny//2:N//2+ny//2+1,N//2-nx//2:N//2+nx//2+1]=k
        f=fft2(np.fft.ifftshift(a))
        if np.max(abs(f.imag))>1e-10:raise ValueError('Unexpected cross phase')
        out.append(f.real)
    g,r=out
    return np.stack([g*g,r*r,g*r])


def geometry(X,C,U):
    """Whitened subspace diagnostics; no physical or statistical fit.

    X: stellar gg,rr,gr and common noise; U: five nuisance responses.
    Bias map is signed omitted-variable GLS sensitivity in input units.
    """
    X,C,U=map(lambda a:np.asarray(a,float),(X,C,U))
    if (X.shape!=(24,4) or C.shape!=(24,24) or U.shape!=(24,5)
        or not all(np.isfinite(a).all() for a in (X,C,U))
        or not np.allclose(C,C.T,rtol=1e-12,atol=0)):
        raise ValueError('Invalid response geometry')
    L=np.linalg.cholesky(C);W=solve_triangular(L,X,lower=True);V=solve_triangular(L,U,lower=True)
    wn=np.linalg.norm(W,axis=0);vn=np.linalg.norm(V,axis=0)
    if min(wn.min(),vn.min())<=0:raise ValueError('Zero response column')
    def basis(a):
        q,s,_=np.linalg.svd(a,full_matrices=False);rank=int(np.sum(s>s[0]*1e-12))
        return q[:,:rank],s,rank
    Q,_,rank=basis(W/wn)
    if rank!=4:raise ValueError('Rank-deficient baseline')
    R=V-Q@(Q.T@V)
    # Condition numbers in normalized response coordinates, not physical units.
    A=np.column_stack([W/wn,V/vn]);_,ss,ra=basis(A)
    n=W[:,3]/wn[3];S=W[:,:3]-n[:,None]*(n@W[:,:3]);B=V-n[:,None]*(n@V)
    QS,_,rs=basis(S);QB,_,rb=basis(B[:,:3]);QP,_,rp=basis(B[:,3:])
    def angles(q):
        return np.degrees(np.arccos(np.clip(np.linalg.svd(QS.T@q,compute_uv=False),0,1))).tolist()
    # Project the normalized stellar columns out of all nuisance directions.
    J=np.column_stack([W[:,3]/wn[3],V/vn]);QJ,_,rj=basis(J)
    S0=W[:,:3]/wn[:3];Sv=S0-QJ@(QJ.T@S0)
    _,sv,rv=basis(Sv)
    return dict(nuisance_names=NAMES,baseline_rank=rank,combined_rank=ra,
        combined_normalized_singular_values=ss.tolist(),
        combined_normalized_condition=float(ss[0]/ss[-1]) if ra==9 else None,
        nuisance_residual_fraction=(np.linalg.norm(R,axis=0)/vn).tolist(),
        source_stellar_principal_angles_deg=angles(QB),
        photon_stellar_principal_angles_deg=angles(QP),
        nuisance_rank=rj,remaining_stellar_rank=rv,
        remaining_stellar_singular_values=sv.tolist(),
        signed_omitted_variable_map=(np.linalg.pinv(W/wn,rcond=1e-12)@V/wn[:,None]).tolist())


def run(d,ev,sh):
    from scipy.ndimage import distance_transform_edt
    from benchmark_bk5n_sbf04h_masks import SEL,spectra
    from benchmark_bk5n_sbf05a_joint import expected_pair
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2
    sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    base=d['target_common_support']&(rad>=5)&(rad<35);veto=d['target_catalogue_stratum'].copy()
    g=[];iv=[];valid=[];res=[]
    for b in ('g','r'):
        q='target_'+b+'_';i=d[q+'ivar_nMgy2'];ok=d[q+'valid']&(i>0);model=d[q+'convolved_model_nMgy']
        base &= ok&np.isin(d[q+'nexp'],[3,4])&(model>0);veto |= d[q+'compact_veto']
        g.append(model[sl]);iv.append(i[sl]);valid.append(ok[sl]);res.append((d[q+'image_nMgy']-model-d[q+'compact_model_nMgy']-d[q+'sky_model_nMgy'])[sl])
    dist=distance_transform_edt(~veto);masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925]:raise ValueError('Mask census changed')
    root=np.sqrt(np.maximum(g,1e-100));sigma=np.sqrt(np.divide(1.,iv,out=np.zeros_like(root),where=np.asarray(valid)&(np.asarray(iv)>0)))/root
    obs=np.stack([spectra(np.asarray(res)/root,m)[:,SEL] for m in masks]);np.testing.assert_allclose(obs,ev['observed'],rtol=2e-8,atol=2e-11)
    def transfer(p):return np.array([[expected_pair(sigma[i],sigma[j],m,pp)[SEL] for (i,j),pp in zip(((0,0),(1,1),(0,1)),p)] for m in masks])
    kernels=[d['target_'+b+'_psf_kernel'] for b in ('g','r')]
    for b,k in zip(('g','r'),kernels):np.testing.assert_array_equal(k,ev['psf_'+b])
    p=stationary_psd(kernels)
    np.testing.assert_allclose(obs,sh['observed'],rtol=2e-8,atol=2e-11)
    arrays={'observed':obs,'mask_pixels':ev['mask_pixels']};rows=[]
    for mi,m in enumerate(masks):
        yy,xx=np.where(m)
        # No circular alias of finite-kernel correlations on this mask.
        extent=np.array([yy.max()-yy.min()+1,xx.max()-xx.min()+1])
        support=np.max(np.array([k.shape for k in kernels]),axis=0)-1
        if np.any(extent+support>N):raise ValueError('Circular source covariance may wrap')
        weight=np.where(m,1/root,0.)
        source=np.array([expected_pair(weight[i],weight[j],m,pp)[SEL]
            for (i,j),pp in zip(((0,0),(1,1),(0,1)),p)])
        # If Var(image_b)=c_b*convolved_model_b, white and independent
        # on the delivered coadd, Var(normalized residual)=c_b.
        # This is a limiting proxy, not an instrument gain model.
        one=np.ones((N,N));white=expected_pair(one,one,m,one)[SEL]
        if np.any(source[:2]<=0) or np.any(white<=0):raise ValueError('Invalid template')
        U=np.zeros((24,5))
        for ch in range(3):U[ch*8:(ch+1)*8,ch]=source[ch]
        U[:8,3]=white;U[8:16,4]=white
        arrays[f'm{mi}_nuisance_design']=U
        for i in range(16):
            pre=f'fit{i:02d}_';b,dil,shrink,free=ev[pre+'key']
            if not bool(free) or int(dil)//2!=mi:continue
            b=int(b);C=ev[pre+'covariance'];X=ev[pre+'design'].copy()
            pred=sh[f'b{b}_m2_target_prediction'][mi]
            X[:,3]=pred.ravel()
            rows.append(dict(key=[b,int(dil),float(shrink),True],**geometry(X,C,U)))
    if len(rows)!=8:raise ValueError('Reference fit census')
    return rows,arrays


def read(path,report,member):
    with zipfile.ZipFile(path) as z:
        j=json.loads(z.read(report));raw=z.read(member)
    if hashlib.sha256(raw).hexdigest()!=j['evidence_sha256'] or j['science_adopted']:
        raise ValueError('Receipt differs')
    with np.load(io.BytesIO(raw),allow_pickle=False) as ar:return {k:ar[k] for k in ar.files}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','recovery','shape','output-dir'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();out=a.output_dir/'BK5N_SBF13A_RETURN.zip'
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing directory and unused output')
    for path,want in ((a.sbf_inputs,INPUT_SHA),(a.recovery,RECOVERY_SHA),(a.shape,SHAPE_SHA)):
        if sha(path)!=want:raise ValueError('Frozen input differs: '+path.name)
    ev=read(a.recovery,'BK5N_SBF12B_native_psf.json','BK5N_SBF12B_evidence.npz')
    sh=read(a.shape,'BK5N_SBF12H_summary.json','BK5N_SBF12H_evidence.npz')
    with zipfile.ZipFile(a.sbf_inputs) as z:
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as ar:
            d={k:ar[k] for k in ar.files if k.startswith('target_')}
    rows,arrays=run(d,ev,sh)
    report=dict(status='RESPONSE_IDENTIFIABILITY_DIAGNOSTIC_NOT_ADOPTED',science_adopted=False,distance_measured=False,
        input_sha256=INPUT_SHA,recovery_sha256=RECOVERY_SHA,shape_sha256=SHAPE_SHA,rows=rows,
        limitations=['Uniform unclustered independent point sources before the frozen PSF, no luminosity function or amplitude bound.',
        'White independent target photon noise is a limiting proxy on delivered coadd; actual gain and resampling transfer unknown.',
        'Fixed covariance and original stellar response; no physical joint fit, confidence interval, correction or calibrated detection.',
        'Same masks and scene; no new imaging or target fitting.'])
    buf=io.BytesIO();np.savez_compressed(buf,**arrays);raw=buf.getvalue()
    report['evidence_sha256']=hashlib.sha256(raw).hexdigest();payload=json.dumps(report,indent=2,allow_nan=False)
    with zipfile.ZipFile(out,'x',compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr('BK5N_SBF13A_summary.json',payload);z.writestr('BK5N_SBF13A_evidence.npz',raw)
    print(out,sha(out),flush=True)

if __name__=='__main__':main()
