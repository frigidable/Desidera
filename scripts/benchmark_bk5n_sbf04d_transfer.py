"""SBF04E: conditional r-band uniform source power already in sky transfer.
No correction or inference of the actual luminosity function is made.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve

N,T,L=512,128,16
EDGES=np.arange(0,.501,.02)
CENTERS=(EDGES[1:]+EDGES[:-1])/2
SEL=(CENTERS>=.04)&(CENTERS<=.20)
PARENT_SHA='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
SBF03_SHA='fe140046bf491c4588619563f488dbd458828b4f8a259182b8f78e49eb5d469b'
LF_SHA='ed3b2982760b98eb7ed8cac4559e9a09c463e3e382cbe3a4b3be0a913d905414'

def sha(path):return hashlib.sha256(path.read_bytes()).hexdigest()

def lag(a):
    h,w=a.shape
    return fftconvolve(a,a[::-1,::-1],mode='full')[h-1-L:h+L,w-1-L:w+L]

def covariance(x,m):
    num=np.zeros((2*L+1,)*2); den=num.copy()
    for y in range(0,x.shape[0]-T+1,T):
        for z in range(0,x.shape[1]-T+1,T):
            s=np.s_[y:y+T,z:z+T]; mm=m[s]
            if mm.sum()<.10*T*T:continue
            num+=lag(np.where(mm,x[s],0.));den+=lag(mm.astype(float))
    if den.min()<100:raise ValueError('Insufficient lag pairs')
    return num/den

def embed(c,n=N):
    h,w=np.array(c.shape)//2; a=np.zeros((n,n)); mid=n//2
    a[mid-h:mid+h+1,mid-w:mid+w+1]=c
    return np.fft.fft2(np.fft.ifftshift(a)).real

def regularized_psd(c,taper):
    l=np.arange(-L,L+1); win=.5+.5*np.cos(np.pi*l/(L+1)) if taper else np.ones_like(l)
    raw=embed(c*win[:,None]*win[None,:]); pos=np.maximum(raw,0)
    if c[L,L]<=0 or pos.mean()<=0:raise ValueError('Nonpositive variance')
    return pos*c[L,L]/pos.mean(),float(np.maximum(-raw,0).sum()/pos.sum())

def radial(a):
    f=np.fft.fftfreq(a.shape[0]);r=np.hypot(f[:,None],f[None,:]);idx=np.digitize(r.ravel(),EDGES)-1; ok=(idx>=0)&(idx<25)
    return np.bincount(idx[ok],weights=a.ravel()[ok],minlength=25)/np.bincount(idx[ok],minlength=25)

def expected(a,m,p):
    # Masked mean projection, circular stationary input covariance.
    s=m.sum(); A=np.fft.fft2(a); W=np.fft.fft2(m.astype(float))
    ac=np.fft.ifft2(abs(A)**2).real; c=np.fft.ifft2(p).real
    raw=np.fft.fft2(ac*c).real; cs=a*np.fft.ifft2(p*A).real
    q=(raw-2*np.real(W.conj()*np.fft.fft2(cs))/s+abs(W)**2*cs.sum()/s**2)/s
    return radial(q)

def projection(delta,response,cov):
    e=np.asarray(response)[SEL]; d=np.asarray(delta)[SEL]; C=np.asarray(cov)[np.ix_(SEL,SEL)]
    w=np.linalg.solve(C,e);return float(w@d/(w@e))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','sbf03','lf','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    if (sha(a.sbf_inputs),sha(a.sbf03),sha(a.lf))!=(PARENT_SHA,SBF03_SHA,LF_SHA):raise ValueError('Frozen inputs differ')
    with zipfile.ZipFile(a.sbf_inputs) as z:
        if z.testzip() is not None:raise ValueError('CRC failure')
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as d:D={k:d[k] for k in d.files}
    with zipfile.ZipFile(a.sbf03) as z:
        if z.testzip() is not None:raise ValueError('CRC failure')
        prior=json.loads(z.read('sbf03_results.json'))
    lf=json.loads(a.lf.read_text()); rad=D['target_reference_radius_arcsec']; ys,xs=np.where(rad<=50);cy=(ys.min()+ys.max())//2;cx=(xs.min()+xs.max())//2
    sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]; q='target_r_';g=D[q+'convolved_model_nMgy'][sl];iv=D[q+'ivar_nMgy2'][sl]
    m=D['target_common_support'][sl]&D[q+'valid'][sl]&(iv>0)&(g>0)&np.isin(D[q+'nexp'][sl],[3,4])&~(D['target_catalogue_stratum'][sl]|D[q+'compact_veto'][sl])&(rad[sl]>=5)&(rad[sl]<35)
    # Exact full autocorrelation for the assumed fixed point-source kernel.
    k=D[q+'psf_kernel']; h=fftconvolve(k,k[::-1,::-1],mode='full');p0=embed(h)
    target=expected(np.where(m,1/np.sqrt(g),0),m,p0)
    amp=np.zeros_like(g);amp[m]=1/np.sqrt(iv[m]*g[m]);rows=[]
    for i in range(2):
        q=f'sky_r_{i}_'; k2=D[q+'psf_kernel'];np.testing.assert_array_equal(k,k2)
        ivs=D[q+'ivar_nMgy2'];root=np.sqrt(np.maximum(ivs,0));train=D[q+'safe']&(ivs>0)&(D[q+'fit_group_labels']>=0)&np.isin(D[q+'nexp'],[3,4])
        obs=covariance(D[q+'residual_nMgy']*root,train)
        # Expected standardized source covariance per unit intrinsic variance.
        hh=h[30-L:31+L,30-L:31+L]; source=hh*covariance(root,train)
        for tag in ('raw','taper'):
            base,neg=regularized_psd(obs,tag=='taper');base_s=expected(amp,m,base)
            ref=prior['results']['r']['sky'][i]['holdout'][tag]['target_spectra']
            np.testing.assert_allclose(base_s,ref['noise'],rtol=1e-8,atol=1e-12)
            for scenario in lf['scenarios']:
                if scenario['cut']!=24 or scenario['faint']!=30:continue
                v=scenario['gross_nMgy2']; resid=obs-v*source
                if resid[L,L]<=0:
                    rows.append(dict(brick=i,psd=tag,slope=scenario['slope'],status='NONPOSITIVE_RESIDUAL_VARIANCE'));continue
                rest,neg2=regularized_psd(resid,tag=='taper');transferred=base_s-expected(amp,m,rest);actual=v*target;delta=actual-transferred
                rows.append(dict(brick=i,psd=tag,slope=scenario['slope'],gross_reference=scenario['gross_at_reference_nMgy'],gross_projection=projection(actual,ref['response'],ref['cov_injected']),already_transferred_projection=projection(transferred,ref['response'],ref['cov_injected']),differential_projection=projection(delta,ref['response'],ref['cov_injected']),transferred_bandpower_fraction=float(transferred[SEL].sum()/actual[SEL].sum()),sky_variance_fraction=float(v*source[L,L]/obs[L,L]),negative_psd_fraction_before=neg,negative_psd_fraction_after=neg2,status='CONDITIONAL'))
    result=dict(status='DIFFERENTIAL_TRANSFER_STRESS_NOT_ADOPTED',pixels=int(m.sum()),source_sha256=PARENT_SHA,sbf03_sha256=SBF03_SHA,lf_sha256=LF_SHA,rows=rows,science_adopted=False,distance_measured=False,limitations=['Fixed identical PSF and homogeneous Poisson point-source variance on target and sky.','Same retained source population assumed; mask selection and galaxy photon noise not modeled.','Conditional fixed-noise GLS projection, not a new fit.','PSD regularization is nonlinear; estimated transferred component is a scenario difference, not a measurement.'])
    with a.output.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps(result,indent=2))

if __name__=='__main__':main()
