"""Synthetic detection calibration; fixed metric, independent RNG splits."""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
from scipy.stats import chi2
from lsbpipe.photometry.sbf_calibration import truth_grid,synthetic_design,draw_spectra,FIDUCIAL
from lsbpipe.photometry.sbf_detection import detection_statistic,monte_carlo_p


def run(seed=100410, ntrain=512, nnull=16384, ntest=8192, npower=512):
    e,b,m=synthetic_design(); scales=[.8,.9,1.,1.1,1.2]; alpha=[.05,.01,.001]
    cases=truth_grid(); streams=np.random.SeedSequence(seed).spawn(1+2*len(scales)+len(cases)-1)
    tr=draw_spectra(np.random.default_rng(streams[0]),FIDUCIAL,e,b,m,ntrain).reshape(ntrain,-1)
    C=np.cov(tr,rowvar=False); C=.9*C+.1*np.diag(np.diag(C))
    null_cal=[draw_spectra(np.random.default_rng(streams[1+i]),np.zeros(3),e,b*s,m,nnull).reshape(nnull,-1) for i,s in enumerate(scales)]
    null_test=[draw_spectra(np.random.default_rng(streams[1+len(scales)+i]),np.zeros(3),e,b*s,m,ntest).reshape(ntest,-1) for i,s in enumerate(scales)]
    signals=[draw_spectra(np.random.default_rng(stream),t,e,b,m,npower).reshape(npower,-1) for stream,(*_,t) in zip(streams[1+2*len(scales):],cases[1:])]
    rows=[]
    for free in (False,True):
        X=np.zeros((e.size,3+int(free)))
        for j in range(3):X[j*e.shape[1]:(j+1)*e.shape[1],j]=e[j]
        if free:X[:,3]=b.ravel()
        def fit(y):return detection_statistic(X,C,y,b.ravel(),free_noise=free)
        bank=[fit(y)['upper'] for y in null_cal]
        def summarize(y):
            f=fit(y); d=f['lower']; ps=np.array([monte_carlo_p(a,d) for a in bank]); p=ps[2]; env=ps.max(0)
            return dict(n=len(y),nominal_rejections=[int((p<=a).sum()) for a in alpha],grid_rejections=[int((env<=a).sum()) for a in alpha],naive_chi2_3_rejections=[int((chi2.sf(d,3)<=a).sum()) for a in alpha],median_statistic=float(np.median(d)),max_gap=float(f['gap'].max()))
        rows.append(dict(free_noise=free, null_quantiles=[np.quantile(a,[.95,.99,.999]).tolist() for a in bank],null=[dict(noise_scale=s,**summarize(y)) for s,y in zip(scales,null_test)],power=[dict(Prr=r,auto_ratio=ratio,rho=rho,**summarize(y)) for (r,ratio,rho,t),y in zip(cases[1:],signals)]))
    return dict(status='SYNTHETIC_NULL_CALIBRATION_NOT_ADOPTED',science_adopted=False,distance_measured=False,seed=seed,ntrain=ntrain,nnull=nnull,ntest=ntest,npower=npower,alpha=alpha,noise_scales=scales,rows=rows,limitations=['Independent real-mode Wishart bins, not BK5N.','Fixed single training metric, shrink=.1; conditional on it.','Nominal rank uses noise scale 1; grid envelope covers only five simulated nuisance values, not a continuum.','Global nonzero matrix test only, not band-specific or population-model rejection.','No observational trials or adaptive selection calibration.'])


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=run()
    with a.output.open('x',encoding='utf8') as f:json.dump(result,f,indent=2,allow_nan=False)
    print(hashlib.sha256(a.output.read_bytes()).hexdigest())
