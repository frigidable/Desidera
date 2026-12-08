"""Finite-grid conditional SBF confidence sets; no science adoption."""
import numpy as np
from scipy.linalg import solve_triangular
from .sbf_psd_solver import certified_projection
from .sbf_detection import monte_carlo_p


def profile_statistics(design, covariance, observations, offset, candidates):
    """Profile common nonnegative noise scale for each fixed PSD candidate.

    Design columns gg,rr,gr,noise-minus-one. Output arrays (draw,candidate)
    bound the fixed-metric objective excess over the convex alternative.
    Bounds are numerical, not interval-arithmetic certificates.
    """
    x,c,y,b,t=map(lambda a:np.asarray(a,float),(design,covariance,observations,offset,candidates))
    if (x.ndim!=2 or x.shape[1]!=4 or y.ndim!=2 or y.shape[1]!=len(x) or not len(y)
        or c.shape!=(len(x),len(x)) or b.shape!=(len(x),) or t.ndim!=2 or t.shape[1]!=3 or not len(t)
        or not all(np.isfinite(a).all() for a in (x,c,y,b,t))):
        raise ValueError('Invalid profile shapes or values')
    if not np.array_equal(x[:,3],b): raise ValueError('Noise column must equal offset')
    if np.any(t<0) or np.any(t[:,2]>np.sqrt(t[:,0])*np.sqrt(t[:,1])*(1+1e-12)):
        raise ValueError('Candidate must be nonnegative PSD')
    if not np.allclose(c,c.T,rtol=1e-12,atol=0): raise ValueError('Covariance not symmetric')
    L=np.linalg.cholesky(c); scale=np.array([.01,.01,.01,1.])
    Z=solve_triangular(L,x*scale,lower=True)
    v=solve_triangular(L,(y-b).T,lower=True).T
    if np.linalg.matrix_rank(Z)!=4: raise ValueError('Rank-deficient design')
    u=v@np.linalg.pinv(Z).T; H=Z.T@Z
    p,gap,it=certified_projection(u,H)
    d=p-u; best=np.einsum('ij,ij->i',d@H,d)
    lower=[]; upper=[]
    for q in t:
        d=np.empty_like(u); d[:,:3]=q/scale[:3]-u[:,:3]
        d[:,3]=np.maximum(-1.-u[:,3],-d[:,:3]@H[:3,3]/H[3,3])
        f=np.einsum('ij,ij->i',d@H,d); raw=f-best
        if np.any(raw < -2*gap-1e-9*np.maximum(1.,f)):
            raise ValueError('Candidate improves alternative beyond certificate')
        lo=np.maximum(0.,raw); lower.append(lo); upper.append(np.maximum(lo,raw+2*gap))
    return dict(lower=np.stack(lower,axis=1),upper=np.stack(upper,axis=1),gap=gap,iterations=it)


def grid_envelope_p(banks, lower):
    """Maximum rank over predeclared discrete noise hypotheses per node.

    banks: (candidate,noise hypothesis,calibration draw); lower:
    (observation,candidate). Valid only at covered nuisance grid points,
    conditional on independent training and exchangeable simulations.
    """
    a=np.asarray(banks,float); z=np.asarray(lower,float)
    if a.ndim!=3 or any(n==0 for n in a.shape) or z.ndim!=2 or z.shape[1]!=a.shape[0]:
        raise ValueError('Invalid bank or statistic shape')
    return np.column_stack([np.maximum.reduce([monte_carlo_p(bank,z[:,j]) for bank in a[j]]) for j in range(len(a))])
