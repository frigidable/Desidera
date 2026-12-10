"""Conditional SBF detection statistic and finite Monte Carlo ranks."""
import numpy as np
from scipy.linalg import solve_triangular
from .sbf_psd_solver import certified_projection


def detection_statistic(design, covariance, observations, offset, *, free_noise=False):
    """Nested fixed-metric GLS improvement, with the same noise nuisance.

    Columns gg, rr, gr [, noise minus one]. Returns floating-point
    lower/upper improvement bounds from the numerical solver certificate.
    No astronomical detection or distance adoption follows.
    """
    x,c,y,b=map(lambda a:np.asarray(a,float),(design,covariance,observations,offset))
    p=3+int(free_noise)
    if (x.ndim!=2 or x.shape[1]!=p or y.ndim!=2 or y.shape[1]!=len(x)
        or not len(y) or c.shape!=(len(x),len(x)) or b.shape!=(len(x),)
        or not all(np.isfinite(a).all() for a in (x,c,y,b))):
        raise ValueError('Invalid detection inputs')
    if free_noise and not np.array_equal(x[:,3],b):
        raise ValueError('Noise nuisance column must equal offset')
    if not np.allclose(c,c.T,rtol=1e-12,atol=0):
        raise ValueError('Covariance not symmetric')
    L=np.linalg.cholesky(c)
    scale=np.array([.01]*3+([1.] if free_noise else []))
    Z=solve_triangular(L,x*scale,lower=True)
    v=solve_triangular(L,(y-b).T,lower=True).T
    if np.linalg.matrix_rank(Z)!=p: raise ValueError('Rank-deficient design')
    u=v@np.linalg.pinv(Z).T
    H=Z.T@Z
    q,gap,it=certified_projection(u,H)
    null=np.zeros_like(q)
    if free_noise: null[:,3]=np.maximum(-1.,v@Z[:,3]/(Z[:,3]@Z[:,3]))
    d0=null-u; d1=q-u
    f0=np.einsum('ij,ij->i',d0@H,d0)
    f1=np.einsum('ij,ij->i',d1@H,d1)
    raw=f0-f1
    if np.any(raw < -2*gap-1e-9*np.maximum(1.,f0)):
        raise ValueError('Alternative worse than nested null beyond certificate')
    lo=np.maximum(0.,raw)
    hi=np.maximum(lo,raw+2*gap)
    return dict(lower=lo,upper=hi,physical=q*scale,null=null*scale,gap=gap,iterations=it)


def monte_carlo_p(null_upper, observed_lower):
    """Conservative upper-tail rank, with ties counted against rejection.

    Null draws must be exchangeable with observations under the specified
    null conditional on training. Upper null/lower observed bounds protect
    against the computed solver tolerance, not all floating-point error.
    """
    a=np.asarray(null_upper,float); b=np.asarray(observed_lower,float)
    if a.ndim!=1 or not len(a) or not np.isfinite(a).all() or not np.isfinite(b).all() or np.any(a<0) or np.any(b<0):
        raise ValueError('Invalid null calibration or observed statistic')
    return (1+len(a)-np.searchsorted(np.sort(a),b,side='left'))/(len(a)+1)
