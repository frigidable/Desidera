"""SBF10E discrete confidence-set coverage, conditional synthetic only."""
import argparse, hashlib, json
from pathlib import Path
import numpy as np
from lsbpipe.photometry.sbf_calibration import truth_grid, synthetic_design, draw_spectra, FIDUCIAL
from lsbpipe.photometry.sbf_confidence import profile_statistics, grid_envelope_p
from lsbpipe.photometry.sbf_detection import monte_carlo_p


def run(seed=100510,ntrain=512,ncal=128,ntest=128):
    e,b,m=synthetic_design(); cases=truth_grid(); nodes=np.array([t for *_,t in cases]); scales=[.8,.9,1.,1.1,1.2]; alpha=[.32,.10,.05,.01]
    streams=np.random.SeedSequence(seed).spawn(1+len(nodes)*len(scales)+3)
    tr=draw_spectra(np.random.default_rng(streams[0]),FIDUCIAL,e,b,m,ntrain).reshape(ntrain,-1)
    C=np.cov(tr,rowvar=False); C=.9*C+.1*np.diag(np.diag(C)); X=np.zeros((e.size,4))
    for j in range(3): X[j*e.shape[1]:(j+1)*e.shape[1],j]=e[j]
    X[:,3]=b.ravel()
    banks=np.empty((len(nodes),len(scales),ncal)); check=np.empty((len(nodes),len(scales),ntest)); maxgap=0.; maxit=0
    def fit(y,q):
        nonlocal maxgap,maxit
        f=profile_statistics(X,C,y.reshape(len(y),-1),b.ravel(),q)
        maxgap=max(maxgap,float(f['gap'].max())); maxit=max(maxit,int(f['iterations'].max())); return f
    for j,t in enumerate(nodes):
        for k,s in enumerate(scales):
            a,d=streams[1+j*len(scales)+k].spawn(2)
            cal=draw_spectra(np.random.default_rng(a),t,e,b*s,m,ncal)
            test=draw_spectra(np.random.default_rng(d),t,e,b*s,m,ntest)
            banks[j,k]=fit(cal,t[None,:])['upper'][:,0]
            check[j,k]=fit(test,t[None,:])['lower'][:,0]
    rows=[]
    for j,(r,ratio,rho,t) in enumerate(cases):
        for k,s in enumerate(scales):
            z=check[j,k]; nominal=monte_carlo_p(banks[j,2],z); exact=monte_carlo_p(banks[j,k],z); env=grid_envelope_p(banks[j:j+1],z[:,None])[:,0]
            rows.append(dict(node=j,Prr=r,auto_ratio=ratio,rho=rho,noise_scale=s,n=ntest,nominal_covered=[int((nominal>a).sum()) for a in alpha],known_scale_covered=[int((exact>a).sum()) for a in alpha],envelope_covered=[int((env>a).sum()) for a in alpha]))
    examples=[]; ex_obs=[]; ex_p=[]
    for i,key in enumerate([(0.,None,None),(.015,.10,.98),(.015,.30,.95)]):
        j=next(k for k,x in enumerate(cases) if tuple(x[:3])==key)
        y=draw_spectra(np.random.default_rng(streams[-3+i]),nodes[j],e,b,m,1)
        f=fit(y,nodes); p=grid_envelope_p(banks,f['lower'])[0]; ex_obs.append(y[0]); ex_p.append(p)
        sets=[]
        for a in alpha:
            ix=np.flatnonzero(p>a); positive=ix[ix!=0]; ratios=[cases[k][1] for k in positive]
            sets.append(dict(alpha=a,n=len(ix),indices=ix.tolist(),truth_included=bool(j in ix),null_included=bool(0 in ix),ratio_range=[min(ratios),max(ratios)] if ratios else None))
        examples.append(dict(truth_node=j,truth=list(key),sets=sets))
    report=dict(status='SYNTHETIC_DISCRETE_CONFIDENCE_NOT_ADOPTED',science_adopted=False,distance_measured=False,seed=seed,ntrain=ntrain,ncal=ncal,ntest=ntest,alpha=alpha,noise_scales=scales,nodes=nodes.tolist(),rows=rows,examples=examples,max_gap=maxgap,max_iterations=maxit,limitations=['Finite signal and nuisance grid only; no continuous confidence region or interpolation guarantee.','Conditional on one independently estimated fiducial covariance; artificial Wishart bins.','Examples predeclared single draws; not ensemble power to separate model libraries.','No BK5N image-level simulation or distance.'])
    evidence=dict(nodes=nodes,noise_scales=np.array(scales),calibration_upper=banks,test_lower=check,design=X,covariance=C,offset=b.ravel(),example_spectra=np.array(ex_obs),example_p=np.array(ex_p))
    return report,evidence


if __name__=='__main__':
    p=argparse.ArgumentParser(); p.add_argument('--output',type=Path,required=True); p.add_argument('--evidence',type=Path,required=True); a=p.parse_args()
    if a.output.resolve()==a.evidence.resolve() or a.output.exists() or a.evidence.exists():p.error('Choose distinct new outputs')
    report,evidence=run()
    with a.evidence.open('xb') as f:np.savez_compressed(f,**evidence)
    report['evidence_sha256']=hashlib.sha256(a.evidence.read_bytes()).hexdigest()
    with a.output.open('x',encoding='utf8') as f:json.dump(report,f,indent=2,allow_nan=False)
    print(hashlib.sha256(a.output.read_bytes()).hexdigest(),flush=True)
