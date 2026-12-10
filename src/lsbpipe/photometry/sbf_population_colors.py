"""Linear flux feasibility for population mixtures, not a likelihood."""
import numpy as np
from scipy.optimize import linprog


def color_constraints(flux, colors=(), fractions=()):
    """Return A with A@w<=0; flux is (SSP,band), w>=0.

    colors: (blue,red,lower_mag,upper_mag), same magnitude system.
    fractions: (band, boolean SSP subset, lower,upper), light fractions.
    """
    s=np.asarray(flux,float)
    if s.ndim!=2 or not s.size or not np.isfinite(s).all() or np.any(s<=0):
        raise ValueError('Expected strictly positive finite fluxes')
    A=[]
    for g,r,lo,hi in colors:
        if not np.isfinite([lo,hi]).all() or lo>hi:raise ValueError('Invalid color range')
        A.extend([s[:,g]-10**(-.4*lo)*s[:,r],10**(-.4*hi)*s[:,r]-s[:,g]])
    for band,subset,lo,hi in fractions:
        subset=np.asarray(subset)
        if subset.dtype.kind!='b' or subset.shape!=(len(s),) or not 0<=lo<=hi<=1:
            raise ValueError('Invalid light fraction')
        v=s[:,band]; part=v*subset
        A.extend([lo*v-part,part-hi*v])
    return np.array(A).reshape(-1,len(s))


def _linear_bounds(flux, red, f, colors, fractions):
    s=np.asarray(flux,float); A=color_constraints(s,colors,fractions)
    A=A/s[:,red]; f=np.asarray(f,float)
    if f.shape!=(len(s),) or not np.isfinite(f).all():raise ValueError('Invalid objective')
    # Normalize constraint rows to reduce sensitivity to band zero points.
    if len(A):
        norm=np.max(abs(A),axis=1); A=A[norm>0]/norm[norm>0,None]
    kw=dict(A_ub=A if len(A) else None,b_ub=np.zeros(len(A)) if len(A) else None,
            A_eq=np.ones((1,len(s))),b_eq=[1.],bounds=(0,None),method='highs',
            options={'primal_feasibility_tolerance':1e-9,'dual_feasibility_tolerance':1e-9})
    sols=[linprog(sign*f,**kw) for sign in (1.,-1.)]
    if all(sol.status==2 for sol in sols):return None
    if not all(sol.success for sol in sols):raise ValueError('Mixture LP failed: '+str([sol.message for sol in sols]))
    for sol in sols:
        if abs(sol.x.sum()-1)>1e-8 or np.any(sol.x<-1e-9) or (len(A) and np.max(A@sol.x)>1e-8):
            raise ValueError('LP witness fails constraints')
    return [(float(f@sol.x),sol.x.tolist()) for sol in sols]


def color_bounds(flux, blue, red, *, colors=(), fractions=()):
    """Exact linear-program extrema of a color over arbitrary mixtures.

    Normalize total red flux to one. Return infeasible explicitly, or
    extrema and red-light weights witnessing them. No confidence claim.
    """
    s=np.asarray(flux,float); color_constraints(s)
    sols=_linear_bounds(s,red,s[:,blue]/s[:,red],colors,fractions)
    if sols is None:return dict(feasible=False)
    return dict(feasible=True,range_mag=[float(-2.5*np.log10(sols[1][0])),float(-2.5*np.log10(sols[0][0]))],
                red_light_weights=[sols[1][1],sols[0][1]])


def light_fraction_bounds(flux, band, subset, *, colors=(), fractions=()):
    """Exact min/max of one band light fraction over admissible mixtures."""
    s=np.asarray(flux,float); color_constraints(s); subset=np.asarray(subset)
    if subset.dtype.kind!='b' or subset.shape!=(len(s),):raise ValueError('Invalid SSP subset')
    sols=_linear_bounds(s,band,subset.astype(float),colors,fractions)
    if sols is None:return dict(feasible=False)
    return dict(feasible=True,range_fraction=[sols[0][0],sols[1][0]],band_light_weights=[sols[0][1],sols[1][1]])
