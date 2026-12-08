"""Experimental population moment rays and fixed-metric joint GLS profiles."""
import numpy as np
from scipy.linalg import solve_triangular


def moment_ray(first, second, extinction=(0.,0.)):
    """First and second moments in AB flux at 10 pc -> (gg,rr,gr) nMgy at 1 Mpc.

    Same stellar selection and moment normalization in both bands required.
    Leading dimensions are allowed; mix moments before calling this function.
    """
    s,q,a=map(lambda v:np.asarray(v,float),(first,second,extinction))
    if s.ndim<1 or s.shape[-1]!=2 or q.shape!=s.shape[:-1]+(2,2) or a.shape!=(2,):
        raise ValueError('Invalid moment shapes')
    if not all(np.isfinite(v).all() for v in (s,q,a)) or np.any(s<=0) or np.any(q<0):
        raise ValueError('Invalid moments')
    if not np.allclose(q,q.swapaxes(-1,-2),rtol=1e-12,atol=0):
        raise ValueError('Asymmetric moments')
    gg,rr,gr=q[...,0,0],q[...,1,1],q[...,0,1]
    if np.any(gg<=0) or np.any(rr<=0) or np.any(gr>np.sqrt(gg)*np.sqrt(rr)*(1+1e-12)):
        raise ValueError('Non-PSD or degenerate moments')
    ext=10**(-.4*a)
    ray=.1*np.stack([gg/s[...,0]*ext[0],rr/s[...,1]*ext[1],gr/np.sqrt(s[...,0]*s[...,1])*np.sqrt(ext.prod())],axis=-1)
    if not np.isfinite(ray).all() or np.any(ray[...,:2]<=0):raise ValueError('Nonfinite or underflowed ray')
    return ray


def profile_rays(design,covariance,observations,offset,rays,*,free_noise=True):
    """Exact two-variable NNLS via interior and both axes, per ray.

    Ray units nMgy at 1 Mpc; distance coefficient a=(D/Mpc)^-2 >=0.
    Free noise coefficient is total scale >=0 (not scale minus one).
    Zero a represents infinity, not a finite distance. No p-value returned.
    """
    x,c,y,b,r=map(lambda v:np.asarray(v,float),(design,covariance,observations,offset,rays))
    if (x.ndim!=2 or x.shape[1]!=3 or c.shape!=(len(x),len(x)) or b.shape!=(len(x),)
        or y.ndim!=2 or y.shape[1]!=len(x) or not len(y) or r.ndim!=2 or r.shape[1]!=3 or not len(r)
        or not all(np.isfinite(v).all() for v in (x,c,y,b,r))):raise ValueError('Invalid profile input')
    if np.any(r<0) or np.any(r[:,1]<=0) or np.any(r[:,2]>np.sqrt(r[:,0])*np.sqrt(r[:,1])*(1+1e-12)):
        raise ValueError('Invalid PSD rays')
    if not np.allclose(c,c.T,rtol=1e-12,atol=0):raise ValueError('Covariance not symmetric')
    L=np.linalg.cholesky(c); z=solve_triangular(L,x@r.T,lower=True).T
    v=solve_triangular(L,(y if free_noise else y-b).T,lower=True).T
    norm=np.linalg.norm(z,axis=1)
    if np.any(norm<=0):raise ValueError('Zero ray response')
    z=z/norm[:,None]; d=v@z.T
    u=np.maximum(d,0.); w=np.zeros_like(u); score=u*u
    if free_noise:
        noise=solve_triangular(L,b,lower=True); nn=np.linalg.norm(noise)
        if nn<=0:raise ValueError('Zero noise response')
        noise=noise/nn; h=z@noise; det=1-h*h
        if np.any(det<=1e-12):raise ValueError('Degenerate signal/noise direction')
        f=(v@noise)[:,None]; w0=np.maximum(f,0.); better=w0*w0>score
        u=np.where(better,0.,u); w=np.where(better,w0,w); score=np.maximum(score,w0*w0)
        ui=(d-f*h)/det; wi=(f-d*h)/det; si=ui*d+wi*f
        better=(ui>=0)&(wi>=0)&(si>score)
        u=np.where(better,ui,u); w=np.where(better,wi,w); score=np.where(better,si,score)
        noise_scale=w/nn
    else:noise_scale=np.ones_like(u)
    a=u/norm
    # Stable direct objectives in the small whitened spectral dimension.
    # Avoid a (draw,candidate,bin) temporary: use the expanded quadratic.
    obj=np.sum(v*v,axis=1)[:,None]-score
    if np.any(obj < -1e-10*np.maximum(1.,np.sum(v*v,axis=1)[:,None])):raise ValueError('Negative objective')
    return dict(chi2=np.maximum(obj,0.),inverse_distance_squared=a,noise_scale=noise_scale)
