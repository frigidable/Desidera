"""Pair legacy and convex PSD fits on the frozen SBF10B synthetic grid."""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import solve_triangular
from lsbpipe.photometry.sbf_calibration import truth_grid, synthetic_design, draw_spectra, FIDUCIAL, _summary
from lsbpipe.photometry.sbf_psd_solver import certified_projection
from benchmark_bk5n_sbf05a_joint import estimator


def compare(draws=128, seed=100210, pilot=False):
    e,b,m=synthetic_design(); cases=truth_grid(pilot); streams=np.random.SeedSequence(seed).spawn(1+len(cases))
    fixed=draw_spectra(np.random.default_rng(streams[0]),FIDUCIAL,e,b,m,draws)
    rows=[]
    for (r,ratio,rho,t),stream in zip(cases,streams[1:]):
        train,cal,test=[draw_spectra(np.random.default_rng(s),t,e,b,m,draws) for s in stream.spawn(3)]
        for policy,training in [('fiducial',fixed),('matched_truth',train)]:
            for free in (False,True):
                detail={}; fit,C=estimator(e,b,training.reshape(draws,-1),.1,free,evidence=detail)
                scale=detail['parameter_scale']; Z=solve_triangular(np.linalg.cholesky(C),detail['design']*scale,lower=True); H=Z.T@Z
                signed=np.array([fit(y,False)[0] for y in np.concatenate([cal,test])]); center=signed/scale
                p,gap,it=certified_projection(center,H); result=p*scale
                theta=np.r_[t,0.] if free else t
                summary=_summary(result[:draws],result[draws:],theta,physical=True)
                legacy=np.full((draws,len(theta)),np.nan)
                for i,y in enumerate(test):
                    try: legacy[i]=fit(y,True)[0]
                    except (ValueError,FloatingPointError,np.linalg.LinAlgError): pass
                ok=np.isfinite(legacy).all(1); delta=(legacy[ok]-signed[draws:][ok])/scale; new=p[draws:][ok]-center[draws:][ok]
                obj_delta=np.einsum('ij,ij->i',delta@H,delta)-np.einsum('ij,ij->i',new@H,new)
                old=legacy[ok]/scale
                feas=(old[:,:3].min(1)>=-1e-12)&(old[:,0]*old[:,1]>=old[:,2]**2-1e-12)
                if free: feas &= old[:,3]>=-1-1e-12
                rows.append(dict(Prr=r,auto_ratio=ratio,rho=rho,covariance_policy=policy,free_noise=free,truth=theta.tolist(),legacy_failed=int((~ok).sum()),legacy_strict_feasible=int(feas.sum()),max_gap=float(gap.max()),max_iterations=int(it.max()),max_feasible_legacy_objective_excess=float(obj_delta[feas].max()) if feas.any() else None,min_feasible_legacy_objective_excess=float(obj_delta[feas].min()) if feas.any() else None,max_parameter_difference=float(np.max(abs(legacy[ok]-result[draws:][ok]))) if ok.any() else None,**summary))
    return dict(status='SYNTHETIC_PSD_CERTIFICATE_NOT_ADOPTED',science_adopted=False,distance_measured=False,seed=seed,draws=draws,pilot=pilot,rows=rows)


if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--pilot',action='store_true');p.add_argument('--draws',type=int,default=128);p.add_argument('--output',type=Path,required=True);a=p.parse_args()
    result=compare(a.draws,pilot=a.pilot)
    with a.output.open('x') as f: json.dump(result,f,indent=2,allow_nan=False)
    print(a.output,hashlib.sha256(a.output.read_bytes()).hexdigest(),flush=True)
