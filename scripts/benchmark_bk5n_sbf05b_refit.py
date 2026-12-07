"""Linearized target-group refit transfer. Not a replay of the joint solver."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from scipy.special import gammaincinv
from scipy.signal import fftconvolve
from benchmark_bk5n_sbf04h_masks import N, MID, SEL, spectra, read_npz, HASHES


def group_mean(v, labels, counts):
    m=labels>=0
    return np.bincount(labels[m],weights=v[m],minlength=len(counts))/counts


def basis(intrinsic, model, compact, params, kernel):
    """Fixed-geometry log I0/Re/n tangent at effective archived radii."""
    i0,re,n=params; bn=gammaincinv(2*n,.5)
    z=-np.log(intrinsic/i0)
    radius=re*(np.maximum(z,0)/bn)**n
    def profile(p):
        a,r,s=p
        return a*np.exp(-gammaincinv(2*s,.5)*(radius/r)**(1/s))
    np.testing.assert_allclose(profile(params),intrinsic,rtol=1e-12,atol=1e-15)
    out=[model]
    for j in (1,2):
        dp=np.zeros(3);dp[j]=1e-4
        out.append(fftconvolve((profile(params*np.exp(dp))-profile(params*np.exp(-dp)))/2e-4,kernel,mode='same'))
    out.append(compact)
    yy,xx=np.indices(model.shape,dtype=float)
    out.extend([np.full_like(model,.001),.001*(xx-xx.mean())/400,.001*(yy-yy.mean())/400])
    return np.stack(out)


def operator(B,labels,ivar,floor,sl,sky,area):
    counts=np.bincount(labels[labels>=0]); m=labels>=0
    if np.any(counts==0) or np.any(ivar[m]<=0):raise ValueError('Invalid group support')
    var=np.bincount(labels[m],weights=1/ivar[m],minlength=len(counts))/counts**2
    w=np.sqrt((counts if area else np.ones_like(counts))/(var+floor**2))
    b=B[:7 if sky else 4]
    X=np.column_stack([group_mean(v,labels,counts) for v in b]);A=X*w[:,None]
    if np.linalg.matrix_rank(A)!=len(b):raise ValueError('Rank deficient tangent')
    inverse=np.linalg.pinv(A)*w[None,:]
    return inverse,b[:,sl[0],sl[1]],counts,float(np.linalg.cond(A))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','psf-audit','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--draws',type=int,default=64);a=p.parse_args()
    if a.draws<32 or a.draws%2:raise ValueError('Even draws >=32')
    for path,h in zip((a.sbf_inputs,a.psf_audit),(HASHES[0],HASHES[2])):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=h:raise ValueError('Frozen input differs')
    with zipfile.ZipFile(a.sbf_inputs) as z:
        r=json.loads(z.read('result.json'));d=read_npz(z,'arrays.npz')
    with zipfile.ZipFile(a.psf_audit) as z:k=read_npz(z,'kernels.npz')
    labels=d['target_group_labels'];counts=np.bincount(labels[labels>=0]);rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2;sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    base=d['target_common_support']&~d['target_catalogue_stratum']&(rad>=5)&(rad<35)
    operators=[];intrinsic=[];model=[];meta=[];kernels=[];policies=[(False,False),(False,True),(True,False),(True,True)]
    for j,b in enumerate(('g','r')):
        q='target_'+b+'_';i=d[q+'intrinsic_model_nMgy'];g=d[q+'convolved_model_nMgy'];iv=d[q+'ivar_nMgy2'];psf=d[q+'psf_kernel']
        base &= ~d[q+'compact_veto']&d[q+'valid']&(iv>0)&(g>0)&np.isin(d[q+'nexp'],[3,4])
        np.testing.assert_allclose(fftconvolve(i,psf,mode='same'),g,rtol=1e-8,atol=1e-12)
        B=basis(i,g,d[q+'compact_model_nMgy'],np.array(r['model_parameters'][j]),psf)
        ops=[operator(B,labels,iv,r['parent_recipe']['coherent_floor_nMgy_pix'][j],sl,*p) for p in policies]
        operators.append(ops);intrinsic.append(np.sqrt(i));model.append(g[sl]);kernels.append(k[b+'_empirical']);meta.append([v[3] for v in ops])
    m=base[sl];assert m.sum()==19248;root=np.sqrt(model);rng=np.random.default_rng(70502);samples=[];params=[]
    for n in range(a.draws):
        u=rng.standard_normal(labels.shape);z=np.stack([fftconvolve(u*i,ps,mode='same') for i,ps in zip(intrinsic,kernels)])
        means=[group_mean(v,labels,counts) for v in z];original=z[:,sl[0],sl[1]];s=[spectra(original/root,m)];p=[]
        for j,policy in enumerate(policies):
            coefficients=[op[j][0]@mean for op,mean in zip(operators,means)]
            prediction=np.stack([np.einsum('i,iyx->yx',c,op[j][1]) for c,op in zip(coefficients,operators)])
            s.append(spectra((original-prediction)/root,m));p.append([c.tolist() for c in coefficients])
        samples.append(s);params.append(p)
    v=np.array(samples);mean=v.mean(0);rows=[]
    for j,(sky,area) in enumerate(policies,1):
        for c,ch in enumerate(('gg','rr','gr')):
            den=v[:,0,c,SEL].sum(1);num=v[:,j,c,SEL].sum(1);ratio=num.mean()/den.mean();diff=(num-ratio*den)/den.mean()
            rows.append(dict(free_target_plane=sky,area_weight=area,channel=ch,ratio=float(ratio),mcse=float(diff.std(ddof=1)/np.sqrt(len(diff))),half_ratio=[float(num[:a.draws//2].sum()/den[:a.draws//2].sum()),float(num[a.draws//2:].sum()/den[a.draws//2:].sum())],per_bin_ratio=(mean[j,c,SEL]/mean[0,c,SEL]).tolist()))
    result=dict(status='LINEARIZED_TARGET_REFIT_NOT_ADOPTED',draws=a.draws,seed=70502,groups=len(counts),group_pixels=int(counts.sum()),sbf_pixels=int(m.sum()),bins=MID[SEL].tolist(),condition=meta,rows=rows,science_adopted=False,distance_measured=False,limitations=['Fixed geometry and parent PSF for tangent; empirical PSF for injections.','Target groups only; external sky not refit.','Illustrative diagonal variance plus frozen coherent floor weights, not exact robust parent objective.','Full image paired shared unit Gaussian fields, no source shot noise, mask or denominator update.','Transfer ratios are frequency-integrated response, not final fitted amplitude corrections.','No nonlinear fit or calibrated confidence interval.'])
    with a.output.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps(result,indent=2))
if __name__=='__main__':main()
