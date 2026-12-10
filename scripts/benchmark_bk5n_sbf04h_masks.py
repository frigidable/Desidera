"""Conditional fixed mask and paired adaptive-mask bias test, not a distance."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from scipy.ndimage import distance_transform_edt
from scipy.signal import fftconvolve
from scipy.fft import fft2,rfft2,irfft2
from benchmark_bk5n_sbf04g_blind import HASHES,BANDS,read_npz,filters,templates,score,joint,peaks,disk
N=512;L=16;T=128
EDGES=np.arange(0,.501,.02);MID=(EDGES[:-1]+EDGES[1:])/2;SEL=(MID>=.04)&(MID<=.20)
f=np.fft.fftfreq(N);IDX=np.digitize(np.hypot(f[:,None],f[None,:]).ravel(),EDGES)-1;OK=(IDX>=0)&(IDX<25);COUNT=np.bincount(IDX[OK],minlength=25)
POLICIES=((4,8),(4,12),(5,8),(5,12));Q=np.array([[.003,.0045],[.0045,.012]])
def radial(a):return np.bincount(IDX[OK],weights=a.ravel()[OK],minlength=25)/COUNT

def spectra(x,m):
    z=np.where(m,x,0.);z-=m*z.sum(axis=(-2,-1),keepdims=True)/m.sum();f=fft2(z,axes=(-2,-1))
    return np.array([radial(abs(f[0])**2),radial(abs(f[1])**2),radial((f[0]*f[1].conj()).real)])/m.sum()

def lag(a):
    h,w=a.shape;return fftconvolve(a,a[::-1,::-1],mode='full')[h-1-L:h+L,w-1-L:w+L]

def covar(x,m):
    num=np.zeros((2*L+1,)*2);den=num.copy()
    for y in range(0,m.shape[0]-T+1,T):
        for z in range(0,m.shape[1]-T+1,T):
            s=np.s_[y:y+T,z:z+T];mm=m[s]
            if mm.sum()<.1*T*T:continue
            num+=lag(np.where(mm,x[s],0.));den+=lag(mm.astype(float))
    if den.min()<100:raise ValueError('Insufficient sky lag pairs')
    return num/den

def raw_psd(c):
    a=np.zeros((N,N));a[N//2-L:N//2+L+1,N//2-L:N//2+L+1]=c;return fft2(np.fft.ifftshift(a)).real

def noise_model(d,i):
    x=[];m=[]
    for b in BANDS:
        p=f'sky_{b}_{i}_';iv=d[p+'ivar_nMgy2'];x.append(d[p+'residual_nMgy']*np.sqrt(iv));m.append(d[p+'safe']&(iv>0)&(d[p+'fit_group_labels']>=0)&np.isin(d[p+'nexp'],[3,4]))
    c=[covar(z,w) for z,w in zip(x,m)];common=m[0]&m[1];cc=(covar(x[0]+x[1],common)-covar(x[0]-x[1],common))/4
    p=[np.maximum(raw_psd(v),0) for v in c];p=[v*cv[L,L]/v.mean() for v,cv in zip(p,c)];pc=np.clip(raw_psd(cc),-np.sqrt(p[0]*p[1]),np.sqrt(p[0]*p[1]));a=np.sqrt(p[0][:,:N//2+1]);b=np.divide(pc[:,:N//2+1],a,out=np.zeros_like(a),where=a>0);e=np.sqrt(np.maximum(p[1][:,:N//2+1]-b*b,0));return a,b,e

def draw_noise(model,rng):
    a,b,e=model;u=rfft2(rng.normal(size=(N,N)));v=rfft2(rng.normal(size=(N,N)));return np.stack([irfft2(a*u,s=(N,N)),irfft2(b*u+e*v,s=(N,N))])

def weight(response,samples):
    c=np.cov(samples[:,SEL],rowvar=False);e=response[SEL];w=np.linalg.solve(c,e);return w/(w@e)

def mask_set(base,j,v):
    out=[base]
    for t in (4,5):
        p=peaks(j,v,t)
        dist=distance_transform_edt(~p) if p.any() else np.full(p.shape,np.inf)
        out.extend(base&(dist>r) for r in (8,12))
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','sources','psf-audit','blind','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--draws',type=int,default=48);a=p.parse_args()
    if a.draws<48 or a.draws%2:raise ValueError('Even draws >=48 required')
    for path,h in zip((a.sbf_inputs,a.sources,a.psf_audit),HASHES):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=h:raise ValueError('Frozen input differs')
    if hashlib.sha256(a.blind.read_bytes()).hexdigest()!='be9d8b1b7bc9f4f267cab56898cce619b804200d49fead35402d00186293448c':raise ValueError('Frozen detector receipt differs')
    rec=json.loads(a.blind.read_text());mu=np.array(rec['mu']);ci=np.linalg.inv(rec['covariance'])
    with zipfile.ZipFile(a.sbf_inputs) as z:d=read_npz(z,'arrays.npz')
    with zipfile.ZipFile(a.sources) as z:ds=[read_npz(z,f'target_{b}.npz') for b in BANDS]
    with zipfile.ZipFile(a.psf_audit) as z:K=read_npz(z,'kernels.npz')
    k=[K[b+'_empirical'] for b in BANDS];f=[filters(templates(v),np.ones((21,21),bool))[4].reshape(21,21) for v in k]
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2;sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    base=d['target_common_support']&~d['target_catalogue_stratum']&(rad>=5)&(rad<35)
    residual=[];iv=[];valid=[];g=[];gi=[];s=[];n=[];v=[]
    for b,di,ff in zip(BANDS,ds,f):
        q='target_'+b+'_';r=di['image_nMgy']-d[q+'convolved_model_nMgy']-d[q+'compact_model_nMgy']-d[q+'sky_model_nMgy'];ok=di['valid']&di['owned'];i=di['invvar_nMgy2'];ss,nn,vv=score(r,i,ok,ff)
        base &= ~d[q+'compact_veto']&np.isin(di['nexp'],[3,4])&(d[q+'convolved_model_nMgy']>0)
        residual.append(r[sl]);iv.append(i[sl]);valid.append(ok[sl]);g.append(d[q+'convolved_model_nMgy'][sl]);gi.append(d[q+'intrinsic_model_nMgy'][sl]);s.append(ss);n.append(nn);v.append(vv)
    masks=[m[sl] for m in mask_set(base,joint(np.stack(s),np.stack(n),mu,ci),v[0]&v[1])];base=masks[0]
    if [int(m.sum()) for m in masks]!=[19248,18070,16772,19056,18879]:raise ValueError('Observed mask census differs')
    g=np.stack(g);gi=np.stack(gi);iv=np.stack(iv);valid=np.stack(valid);root=np.sqrt(np.maximum(g,1e-100));sigma=np.sqrt(np.divide(1.,iv,out=np.zeros_like(iv),where=valid&(iv>0)))
    observed=np.stack([spectra(np.stack(residual)/root,m) for m in masks]);rng=np.random.default_rng(70408)
    def field(u):return np.stack([fftconvolve(z*np.sqrt(h),kk,mode='same') for z,h,kk in zip(u,gi,k)])
    def allspec(z):return np.stack([spectra(z/root,m) for m in masks])
    response=np.mean([allspec(field(np.broadcast_to(rng.normal(size=(N,N)),(2,N,N)))) for _ in range(32)],axis=0)
    nv=[score(np.zeros((N,N)),i,ok,ff)[1:] for i,ok,ff in zip(iv,valid,f)];nn=np.stack([a[0] for a in nv]);vv=nv[0][1]&nv[1][1]
    def dynamic(z):
        ss=np.stack([np.divide(fftconvolve(np.where(ok,x,0),ff[::-1,::-1],mode='same'),n,out=np.zeros_like(n),where=v) for x,ok,ff,n,v in zip(z,valid,f,nn,[a[1] for a in nv])]);return mask_set(base,joint(ss,nn,mu,ci),vv)
    rows=[];half=a.draws//2;chol=np.linalg.cholesky(Q)
    for brick in range(2):
        model=noise_model(d,brick);noise=[];mixed=[];diff=[];areas=[];last=None
        for j in range(a.draws):
            z=draw_noise(model,rng)*sigma;signal=field(np.einsum('ij,jyx->iyx',chol,rng.normal(size=(2,N,N))));h=z+signal
            noise.append(allspec(z));mixed.append(allspec(h))
            if j%2==0:last=h
            else:
                dm=dynamic(last);areas.append([int(m.sum()) for m in dm]);diff.append([spectra(last/root,m)-spectra(h/root,m) for m in dm])
        noise=np.array(noise);mixed=np.array(mixed);diff=np.array(diff);areas=np.array(areas)
        for i,m in enumerate(masks):
            for ch,label in enumerate(('gg','rr','gr')):
                E=response[i,ch];W=weight(E,mixed[:half,i,ch]);pred=noise[:half,i,ch].mean(0);fit=float((observed[i,ch,SEL]-pred[SEL])@W);test=(mixed[half:,i,ch][:,SEL]-pred[SEL])@W;rel=(diff[:,i,ch]-diff[:,0,ch])[:,SEL]@W
                rows.append(dict(brick=brick,policy='prior' if i==0 else list(POLICIES[i-1]),channel=label,pixels=int(m.sum()),p0=fit,conditional_sigma=float(test.std(ddof=1)),recovery_mean=float(test.mean()),adaptive_delta=float(rel.mean()),adaptive_delta_mcse=float(rel.std(ddof=1)/np.sqrt(len(rel))),simulated_retained_fraction=float(areas[:,i].mean()/base.sum())))
        print('brick',brick,'done',flush=True)
    out=dict(status='FIXED_MASK_AND_ADAPTIVE_BIAS_DIAGNOSTIC_NOT_ADOPTED',draws_per_brick=a.draws,independent_pairs_per_brick=half,seed=70408,injected_matrix=Q.tolist(),rows=rows,science_adopted=False,distance_measured=False,limitations=['Conditional fixed-window transfer, not bias corrected.','Adaptive pairs contain Gaussian sky and stellar fields only; no explicit contaminants or refit.','Adaptive delta projected on fixed observed-mask GLS weights, not a correction.','Pooled NEXP, raw symmetric cross PSD clipped to PSD cone, fixed PSF.','Real masks and brick fits not independent.'])
    with a.output.open('x',encoding='utf-8') as f:json.dump(out,f,indent=2,allow_nan=False)
if __name__=='__main__':main()
