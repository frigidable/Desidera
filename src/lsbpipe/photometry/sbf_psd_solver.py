"""Certified convex two-band SBF projection; conditional GLS only."""
import numpy as np


def project_cone(z):
    """Euclidean projection: t>=hypot(x,y), y>=0, optional h>=0."""
    z=np.array(z,dtype=float,copy=True)
    z[...,2]=np.maximum(z[...,2],0.)
    t=z[...,0].copy(); r=np.hypot(z[...,1],z[...,2])
    a=np.maximum(0.,.5*t+.5*r)
    outside=t<r
    factor=np.divide(a,r,out=np.zeros_like(r),where=r>0)
    z[...,0]=np.where(outside,a,t)
    z[...,1:3]*=np.where(outside,factor,1.)[...,None]
    if z.shape[-1]==4:
        z[...,3]=np.maximum(z[...,3],0.)
    return z


def certified_projection(center, metric, *, tolerance=1e-10, maxiter=5000):
    """Minimize (p-center)^T metric (p-center)/2 in scaled GLS units.

    Input order gg,rr,gr[,noise_minus_one]; noise >= -1. Returns feasible
    estimates and per-row primal-dual gap in original objective units.
    Raises on non-SPD metric or failure to certify; no fallback/clipping.
    Gap tolerance is relative to max(1, objective at initial feasible point).
    """
    u=np.asarray(center,float); H=np.asarray(metric,float)
    if u.ndim!=2 or not len(u) or u.shape[1] not in (3,4) or H.shape!=(u.shape[1],)*2:
        raise ValueError('Invalid center or metric shape')
    if not np.isfinite(u).all() or not np.isfinite(H).all() or not 0<tolerance<1 or maxiter<1:
        raise ValueError('Invalid projection inputs')
    if not np.allclose(H,H.T,rtol=1e-12,atol=1e-14):
        raise ValueError('Metric must be symmetric')
    p=u.shape[1]; T=np.eye(p); T[:3,:3]=[[1,1,0],[1,-1,0],[0,0,1]]
    shift=np.zeros(p)
    if p==4: shift[3]=-1
    c=(u-shift)@np.linalg.inv(T).T
    A=T.T@(.5*H+.5*H.T)@T
    eig=np.linalg.eigvalsh(A)
    if eig[0]<=0 or not np.isfinite(eig).all(): raise ValueError('Metric must be SPD')
    L=eig[-1]; A=A/L
    mu=eig[0]/L
    if mu<1e-12: raise ValueError('Metric condition outside solver contract')
    inv=np.linalg.inv(A); momentum=(1-np.sqrt(mu))/(1+np.sqrt(mu))
    x=project_cone(c); v=x.copy()
    initial=.5*np.einsum('ij,ij->i',(x-c)@A,x-c)*L
    target=tolerance*np.maximum(1.,initial)
    done=np.zeros(len(u),bool); gaps=np.full(len(u),np.inf); iterations=np.zeros(len(u),int)
    for k in range(maxiter+1):
        ix=np.flatnonzero(~done)
        d=x[ix]-c[ix]; g=d@A
        s=g+project_cone(-g)  # Moreau: projection onto dual cone
        residual=g-s
        gap=(np.einsum('ij,ij->i',s,x[ix])+.5*np.einsum('ij,ij->i',residual@inv,residual))*L
        # Roundoff may make the nonnegative mathematical gap slightly negative.
        gap=np.maximum(gap,0.)
        accept=gap<=target[ix]
        j=ix[accept]; done[j]=True; gaps[j]=gap[accept]; iterations[j]=k
        if done.all(): break
        ix=ix[~accept]
        nxt=project_cone(v[ix]-(v[ix]-c[ix])@A)
        v[ix]=nxt+momentum*(nxt-x[ix]); x[ix]=nxt
    if not done.all(): raise ValueError(f'Uncertified projection: {(~done).sum()} rows')
    out=x@T.T+shift
    return out,gaps,iterations
