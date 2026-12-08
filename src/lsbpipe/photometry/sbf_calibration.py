"""Conditional synthetic SBF calibration, not a BK5N noise model."""
from __future__ import annotations

import numpy as np

CHANNELS = ('gg', 'rr', 'gr')
FIDUCIAL = np.array([.003, .012, .0045])


def truth_grid(pilot=False):
    """One null plus 120 nonzero PSD truths; pilot covers seven regimes."""
    cases = [(0., None, None)]
    if pilot:
        cases += [(r, ratio, rho) for r, ratio, rho in
                  [(.005,.05,.95),(.015,.10,.98),(.015,.30,.95),
                   (.015,.30,0.),(.020,.40,1.),(.010,.20,.75)]]
    else:
        cases += [(r, ratio, rho) for r in (.005,.010,.015,.020)
                  for ratio in (.05,.10,.20,.30,.40)
                  for rho in (0.,.50,.75,.95,.98,1.)]
    return [(r, ratio, rho, np.array([0.,0.,0.]) if r == 0 else
             np.array([r*ratio,r,r*rho*np.sqrt(ratio)])) for r,ratio,rho in cases]


def synthetic_design():
    """Eight independent bins, fixed arbitrary transfer and noise in nMgy."""
    k=np.arange(8,dtype=float)
    g=np.exp(-.10*k); r=np.exp(-.14*k)
    response=np.stack([g*g,r*r,g*r])
    ng=.018+.002*k; nr=.037+.003*k
    noise=np.stack([ng,nr,.20*np.sqrt(ng*nr)])
    modes=np.arange(48,112,8)
    return response,noise,modes


def draw_spectra(rng, truth, response, noise, modes, draws):
    """Exact real-mode Wishart surrogate via Bartlett decomposition.

    Each bin's expectation is noise + response * truth. Bins are independent;
    this does not simulate a masked coadd, Fourier leakage or PSF uncertainty.
    """
    t=np.asarray(truth,float); e=np.asarray(response,float); b=np.asarray(noise,float)
    m=np.asarray(modes)
    if (t.shape!=(3,) or e.ndim!=2 or e.shape[0]!=3 or b.shape!=e.shape or
            m.shape!=(e.shape[1],) or m.dtype.kind not in 'iu' or
            np.any(m<2) or not isinstance(draws,(int,np.integer)) or draws<1):
        raise ValueError('Invalid synthetic spectral shapes/counts')
    if not all(np.isfinite(v).all() for v in (t,e,b)) or np.any(t<0) or np.any(e<0):
        raise ValueError('Invalid truth or response')
    if t[2] > np.sqrt(t[0])*np.sqrt(t[1])*(1+1e-12):
        raise ValueError('Non-PSD truth')
    gg,rr,gr=b+e*t[:,None]
    if np.any(gg<=0) or np.any(rr<=0) or np.any(abs(gr)>=np.sqrt(gg)*np.sqrt(rr)):
        raise ValueError('Total spectral covariance must be positive definite')
    shape=(draws,len(m))
    a=np.sqrt(rng.chisquare(m,size=shape)); d=np.sqrt(rng.chisquare(m-1,size=shape))
    z=rng.standard_normal(shape)
    l0=np.sqrt(gg); l1=gr/l0; l2=np.sqrt(rr-l1*l1)
    x=l0*a; y=l1*a+l2*z; w=l2*d
    return np.stack([x*x/m,(y*y+w*w)/m,x*y/m],axis=1)


def _fit_batch(fit, spectra, physical, p):
    out=np.full((len(spectra),p),np.nan)
    for i,y in enumerate(spectra):
        try:
            value,obj=fit(y,physical)
            if np.isfinite(value).all() and np.isfinite(obj):
                out[i]=value
        except (ValueError, FloatingPointError, np.linalg.LinAlgError):
            # Failed numerical trials remain in the denominator.
            pass
    return out


def _summary(cal,test,truth,nominal_sd=None,physical=False):
    good=np.isfinite(test).all(axis=1); ref=np.isfinite(cal).all(axis=1)
    total=len(test); valid=test[good]; errors=valid-truth
    result=dict(n_test=total,n_failed=int((~good).sum()),n_calibration=len(cal),
                n_calibration_failed=int((~ref).sum()))
    if len(valid)<2 or ref.sum()<2:
        return result
    # Oracle error quantiles are calibrated at the *known* synthetic truth.
    # These are not intervals usable on unknown astronomical truth.
    lo,hi=np.quantile(cal[ref]-truth,[.16,.84],axis=0)
    result.update(bias=errors.mean(0).tolist(),sd=valid.std(0,ddof=1).tolist(),
                  rmse=np.sqrt(np.mean(errors**2,axis=0)).tolist(),
                  oracle_error_quantiles=[lo.tolist(),hi.tolist()],
                  oracle_coverage=(np.sum((errors>=lo)&(errors<=hi),axis=0)/total).tolist())
    if nominal_sd is not None:
        result['nominal_1sd_coverage']=(np.sum(abs(errors)<=nominal_sd,axis=0)/total).tolist()
    v=valid[:,:3]/.01
    q=np.stack([v[:,[0,2]],v[:,[2,1]]],axis=1)
    eig=np.linalg.eigvalsh(q)[:,0]
    tol=1e-6*np.maximum(1.,np.max(abs(v),axis=1))
    result['non_psd_fraction']=float(np.sum(eig < -tol)/total)
    if physical:
        result['psd_boundary_fraction']=float(np.sum(abs(eig)<=tol)/total)
        result['zero_cross_fraction']=float(np.sum(abs(v[:,2])<=tol)/total)
    return result


def run_calibration(estimator, *, draws=128, seed=100210, pilot=False, shrink=.1):
    """Paired covariance policies and noise fits; disjoint train/cal/test RNGs."""
    if not isinstance(draws,int) or draws<32 or not 0<shrink<=1:
        raise ValueError('At least 32 draws per split and positive shrinkage required')
    e,b,m=synthetic_design(); cases=truth_grid(pilot)
    streams=np.random.SeedSequence(seed).spawn(1+len(cases))
    fixed=draw_spectra(np.random.default_rng(streams[0]),FIDUCIAL,e,b,m,draws)
    rows=[]
    for (r,ratio,rho,t),stream in zip(cases,streams[1:]):
        train,cal,test=[draw_spectra(np.random.default_rng(s),t,e,b,m,draws)
                        for s in stream.spawn(3)]
        for policy,training in [('fiducial',fixed),('matched_truth',train)]:
            for free in (False,True):
                detail={}
                fit,c=estimator(e,b,training.reshape(draws,-1),shrink,free,evidence=detail)
                theta=np.r_[t,0.] if free else t
                for physical in (False,True):
                    a=_fit_batch(fit,cal,physical,len(theta)); z=_fit_batch(fit,test,physical,len(theta))
                    sd=None if physical else np.sqrt(np.diag(detail['linear_parameter_covariance']))
                    rows.append(dict(Prr=r,auto_ratio=ratio,rho=rho,truth=theta.tolist(),
                                     covariance_policy=policy,free_noise=free,physical=physical,
                                     covariance_condition=float(np.linalg.cond(c)),
                                     **_summary(a,z,theta,sd,physical)))
    return dict(status='SYNTHETIC_CONDITIONAL_CALIBRATION_NOT_ADOPTED',science_adopted=False,
                distance_measured=False,covariance_calibrated=False,seed=seed,draws_per_split=draws,
                shrink=shrink,pilot=pilot,cases=len(cases),channel_order=list(CHANNELS),
                response=e.tolist(),noise=b.tolist(),real_modes=m.tolist(),rows=rows,
                limitations=['Artificial independent real-mode bins; not BK5N coadd spectra.',
                             'Known-truth covariance and error quantiles are oracle diagnostics.',
                             'One training covariance per case/policy, not marginal over covariance estimation.',
                             'Noise nuisance truth zero; fixed scene, no selection/contamination/PSF errors.',
                             'Coverage is conditional; failures counted as noncoverage. No detection claim.'])
