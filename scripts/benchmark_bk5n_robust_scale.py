"""T02c: separate precision scales from bandwise robust transition scales.
Fixed P5 support and geometry, T02a joint-loss replay; no covariance adoption.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.optimize import least_squares
from benchmark_bk5n_weight_audit import conditional_sigma, assert_same, replay_fit, POLICIES
from benchmark_bk5n_spatial_target import (
    read, TARGET, BRICK, RELEASE, REGION, BANDS, FIT_BANDS, DOWNLOAD_SHA,
    SCENE_SHA, AP_SHA, MOFFAT_SHA, GEO_SHA, FROZEN_BLOB, THRESHOLDS,
    TARGET_ID, ident, sha, clean)
from benchmark_bk5n_scene_sky import BRICKS, offsets
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from benchmark_kdg61_spatial_injection import (
    block_system, verify_partition, fit_blocks, self_test, ellipse, total,
    TILE, NS, annular_support, sersic_intensity, tile_sky)
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.survey import named_bit

P4_SHA="9f3751f4863490fd01714d30c721404c8bc7a4213517c386436c16cbdc0ba479"
P4_COMMIT="f64880cf95a5d8f64ddbc51b43e76481d708e490"
CENTERS=(600,1800,3000)
CROP=125.
TARGET_GUARD=120.
SKY_INNER=95.
SKY_OUTER=120.
EDGES=np.arange(0.,80.,5.)
TRUTHS=(("compact",20.,.7,17.),("reference",26.,.7,17.),
        ("extended",35.,1.,17.),("faint",26.,.7,18.))
COLOR=.65
MODES=("signal_only","zero","local_constant")
P5_SHA="f602309e5f62f7695981bf2de97cd3cdafe3370bc0f14f4d7e6f2a8548b27e75"
WEIGHT_SHA="fe4e97e2cfc6569b6c4d734dd194c1545da01855caf1691ebfba4da11e532362"
HOLDOUT_SHA="a7d060d05f558c22e048d75ccb4b3d3df707e06f09bad74608af1118015634df"

def transformed(r,precision_sigma,transition):
    # Squared residual equals 2*(transition/precision_sigma)^2*
    # (sqrt(1+(r/transition)^2)-1). Stable at small residual.
    return (r/precision_sigma)*np.sqrt(2./(np.hypot(1.,r/transition)+1.))

def fit_separable(data,precision_sigma,transition,response,nodes):
    if any(not np.isfinite(v).all() or np.any(v<=0) or v.shape!=data.shape
           for v in (precision_sigma,transition)):
        raise ValueError("Invalid scale arrays")
    def raw(z):
        p=np.exp(z.reshape(2,3))
        return np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])-data
    def objective(z):return transformed(raw(z),precision_sigma,transition).ravel()
    lower=np.log([.0001,5.,.35]*2);upper=np.log([2.,120.,4.]*2)
    f=least_squares(objective,np.log([[.015,45.,1.],[.028,45.,1.]]).ravel(),
        bounds=(lower,upper),max_nfev=250,ftol=1e-8,xtol=1e-8,gtol=1e-8)
    rank=int(np.linalg.matrix_rank(f.jac))
    boundary=bool(np.any(f.active_mask) or np.any(np.minimum(f.x-lower,upper-f.x)<1e-5))
    r=raw(f.x);influence=1/np.hypot(1.,r/transition)
    return dict(recovery_status="INTERIOR_FULL_RANK" if f.success and rank==6 and not boundary else "BLOCKED_FIT",
        success=bool(f.success),boundary=boundary,jacobian_rank=rank,nfev=f.nfev,
        message=str(f.message),recovered_parameters=np.exp(f.x.reshape(2,3)),
        conditional_objective=float(2*f.cost),raw_residuals_nMgy_pix=r,
        bandwise_influence=influence,conditional_covariance=None)

def scale_self_test():
    r=np.array([[-.8,0.],[.3,1.4],[2.,-3.]])
    s=np.array([[.4,.8],[.9,.7],[1.,2.]])
    t=2*s
    q=transformed(r,s,t)
    np.testing.assert_allclose(q*q,8*(np.hypot(1.,r/t)-1.),atol=1e-14)
    np.testing.assert_allclose(transformed(r,3*s,t),q/3.,rtol=1e-14,atol=1e-14)
    # Influence is fixed at given physical residual and transition, irrespective of precision.
    h=1e-6
    numerical=(transformed(r+h,s,t)**2-transformed(r-h,s,t)**2)/(4*h)
    np.testing.assert_allclose(numerical,r/s**2/np.hypot(1.,r/t),rtol=1e-7,atol=1e-9)


# CORE-05d2a: local influence at archived separable soft-L1 solutions.
ROBUST_SHA="3d833c22235a147a26792b66f7119fa29ac14da959e5b7f8ef679682c8470aa5"
RECOVERY_SHA="794c4cce31e66c557ee30201b6d6e1b9c332a0cce9f95e6338c8a0fd4d7ce765"
SENSITIVITY_KEYS=tuple("separable:frozen:"+t+":"+m for t in
                       ("frozen","white_only") for m in ("zero","local_constant"))
ERROR_ORDER=("delta_g","delta_r","delta_gr","relative_re_g","relative_re_r","delta_n_g","delta_n_r")


def model_jacobian(model,z,h=1e-5):
    steps=np.eye(len(z))*h
    return np.column_stack([(model(z+step)-model(z-step))/(2*h) for step in steps])


def score_response(model,z,data,sigma,tau):
    """Implicit derivative of the robust score, not inverse least-squares J^T J.

    Includes model-curvature term via numerical score Hessian. The noise
    model and robust scale are fixed. No residual-based variance inflation.
    """
    z,data,sigma,tau=map(lambda a:np.asarray(a,float),(z,data,sigma,tau))
    if (z.ndim!=1 or data.ndim!=1 or sigma.shape!=data.shape or tau.shape!=data.shape
            or not all(np.isfinite(a).all() for a in (z,data,sigma,tau))
            or np.any(sigma<=0) or np.any(tau<=0)):
        raise ValueError("Invalid local sensitivity inputs")
    def score(p):
        r=model(p)-data
        return model_jacobian(model,p).T@(r/sigma**2/np.hypot(1.,r/tau))
    def hessian(h):
        steps=np.eye(len(z))*h
        raw=np.column_stack([(score(z+step)-score(z-step))/(2*h) for step in steps])
        return (raw+raw.T)/2, float(np.linalg.norm(raw-raw.T)/max(np.linalg.norm(raw),np.finfo(float).tiny))
    H,asym=hessian(1e-4)
    H2,asym2=hessian(5e-5)
    J=model_jacobian(model,z)
    r=model(z)-data
    D=1/sigma**2/np.hypot(1.,r/tau)**3
    scale=np.linalg.norm(H-H2)/max(np.linalg.norm(H2),np.finfo(float).tiny)
    eig=np.linalg.eigvalsh(H2)
    result=dict(status="BLOCKED_LOCAL_SCORE_HESSIAN",
                hessian_relative_step_difference=float(scale),
                hessian_relative_asymmetry=max(asym,asym2),
                hessian_eigenvalues=eig)
    if not np.isfinite(eig).all() or eig[0]<=0:
        return result
    cond=float(eig[-1]/eig[0])
    step=np.linalg.solve(H2,score(z))
    result.update(hessian_condition=cond,newton_stationarity_step=step)
    if cond>1e10 or scale>1e-3 or max(asym,asym2)>1e-3 or np.max(abs(step))>1e-3:
        return result
    A=np.linalg.solve(H2,J.T*D)
    result.update(status="LOCAL_SCORE_RESPONSE_DIAGNOSTIC",jacobian_log_parameters=J,
                  score_hessian=H2,score_slope_per_measurement=D,
                  log_parameter_influence=A,log_parameter_response_to_sky_offset=-A.sum(axis=1))
    return result


def median_sky_formal(safe,xx,yy,data,ivar,archived):
    """Derivative of the exact archived tile median for fixed tile ordering."""
    ids=np.column_stack((xx[safe]//TILE,yy[safe]//TILE))
    keys,inv=np.unique(ids,axis=0,return_inverse=True)
    count=np.bincount(inv)
    use=count>=.5*TILE*TILE
    means=np.bincount(inv,weights=data[safe])/count
    v=np.bincount(inv,weights=1./ivar[safe])/count**2
    keys,means,v,count=keys[use],means[use],v[use],count[use]
    np.testing.assert_array_equal(keys,archived["tile_ids"])
    np.testing.assert_allclose(means,archived["means"],rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose(np.median(means),archived["offset"],rtol=1e-10,atol=1e-12)
    if len(means)!=archived["n_tiles"] or not np.isfinite(v).all() or np.any(v<=0):
        raise ValueError("Invalid sky tile variance or inventory")
    order=np.argsort(means,kind="stable")
    middle=order[(len(order)-1)//2:len(order)//2+1]
    result=dict(status="BLOCKED_MEDIAN_TIE",tile_ids=keys,tile_means=means,
                tile_counts=count,formal_mean_variance=v)
    if any(np.sum(means==means[i])>1 for i in middle):
        return result
    weights=np.zeros(len(means))
    weights[middle]=1./len(middle)
    result.update(status="FIXED_ORDER_MEDIAN_DERIVATIVE_ONLY",influence=weights,
                  formal_offset_variance=float((weights**2)@v),
                  median_tile_ids=keys[middle])
    return result


def parameter_sensitivity(fit,blocks,nodes,data,sigma,tau,truth,node,area,sky_formal,mode):
    from lsbpipe.photometry.uncertainty_budget import linear_sigma
    if fit["recovery_status"]!="INTERIOR_FULL_RANK" or fit["conditional_covariance"] is not None:
        raise ValueError("Archived fit status differs")
    p=np.asarray(fit["recovered_parameters"],float)
    z=np.log(p)
    raw=np.column_stack([blocks["response"][j]@sersic_intensity(nodes,*p[j])
                         for j in range(2)])-data
    np.testing.assert_allclose(raw,fit["raw_residuals_nMgy_pix"],rtol=1e-8,atol=1e-11)
    np.testing.assert_allclose(1/np.hypot(1.,raw/tau),fit["bandwise_influence"],rtol=1e-8,atol=1e-11)
    np.testing.assert_allclose(np.sum(transformed(raw,sigma,tau)**2),fit["conditional_objective"],rtol=1e-8,atol=1e-10)
    bands=[]
    out=dict(status="BLOCKED_LOCAL_RESPONSE",science_adopted=False,covariance_calibrated=False,
             archived_parameters=p,archived_fit_replay_pass=True,mode=mode,bands=bands)
    cw=np.zeros((6,6))
    cs=np.zeros((6,6))
    sky_ok=True
    for j in range(2):
        def model(a):
            return blocks["response"][j]@sersic_intensity(nodes,*np.exp(a))
        q=score_response(model,z[j],data[:,j],sigma[:,j],tau[:,j])
        bands.append(q)
        if q["status"]!="LOCAL_SCORE_RESPONSE_DIAGNOSTIC":
            continue
        a=q["log_parameter_influence"]; sl=np.s_[3*j:3*j+3]
        white=(a*blocks["formal"][:,j])@a.T
        cw[sl,sl]=(white+white.T)/2
        if mode=="local_constant":
            if sky_formal[j]["status"]!="FIXED_ORDER_MEDIAN_DERIVATIVE_ONLY":
                sky_ok=False
            else:
                qsky=q["log_parameter_response_to_sky_offset"]
                cs[sl,sl]=np.outer(qsky,qsky)*sky_formal[j]["formal_offset_variance"]
    if any(q["status"]!="LOCAL_SCORE_RESPONSE_DIAGNOSTIC" for q in bands):
        return out
    def observables(zflat):
        pars=np.exp(zflat.reshape(2,3))
        mags=np.array([22.5-2.5*np.log10(total(*v,node[2],area)) for v in pars])
        return np.r_[mags,mags[0]-mags[1],pars[:,1]/truth[:,1]-1,pars[:,2]-truth[:,2]]
    T=model_jacobian(observables,z.ravel())
    c1=T@cw@T.T
    c2=T@(cw+cs)@T.T if sky_ok else None
    def checked(c):
        c=(c+c.T)/2
        sd=np.array([linear_sigma(c,row) for row in np.eye(7)])
        np.testing.assert_allclose(sd[2],linear_sigma(c,np.array([1.,-1.,0.,0.,0.,0.,0.])),rtol=1e-8,atol=1e-12)
        return c,sd
    c1,sd1=checked(c1)
    if c2 is not None:
        c2,sd2=checked(c2)
    else:
        sd2=None
    error=np.r_[fit["delta_magnitude"],fit["delta_color_gr"],fit["relative_re_error"],fit["delta_n"]]
    out.update(status="CONDITIONAL_WHITE_INFLUENCE_ONLY" if not sky_ok else "CONDITIONAL_WHITE_AND_FIXED_SKY_INFLUENCE",
               error_order=list(ERROR_ORDER),observable_jacobian=T,signed_recovery_error=error,
               log_parameter_white_covariance=cw,
               log_parameter_sky_covariance=cs if sky_ok else None,
               observable_white_covariance=c1,observable_white_sigma=sd1,
               observable_white_plus_sky_covariance=c2,observable_white_plus_sky_sigma=sd2,
               white_nominal95_covered=abs(error)<=1.96*sd1,
               white_plus_sky_nominal95_covered=(abs(error)<=1.96*sd2) if sd2 is not None else None)
    return out


def influence_self_test():
    x=np.linspace(0,4,50)
    def model(z): return np.exp(z[0]-x*np.exp(z[1]))
    rng=np.random.default_rng(42)
    sigma=np.full(50,.04);tau=2*sigma
    data=model(np.array([.3,-.4]))+rng.normal(0,sigma)
    def fit(y):
        return least_squares(lambda z:transformed(model(z)-y,sigma,tau),
                             [.3,-.4],gtol=1e-13,ftol=1e-13,xtol=1e-13).x
    q=score_response(model,fit(data),data,sigma,tau)
    assert q["status"]=="LOCAL_SCORE_RESPONSE_DIAGNOSTIC"
    direction=rng.normal(size=len(data));h=1e-4
    observed=(fit(data+h*direction)-fit(data-h*direction))/(2*h)
    np.testing.assert_allclose(q["log_parameter_influence"]@direction,observed,rtol=2e-4,atol=1e-5)
    # Exact median derivative on four disjoint, fully valid synthetic tiles.
    yy,xx=np.mgrid[0:TILE,0:4*TILE]
    safe=np.ones_like(xx,dtype=bool);image=(xx//TILE).astype(float)
    archive=dict(tile_ids=[[i,0] for i in range(4)],means=[0.,1.,2.,3.],offset=1.5,n_tiles=4)
    a=median_sky_formal(safe,xx,yy,image,np.full_like(image,4.),archive)
    assert a["status"]=="FIXED_ORDER_MEDIAN_DERIVATIVE_ONLY"
    np.testing.assert_allclose(a["influence"],[0.,.5,.5,0.])
    np.testing.assert_allclose(a["formal_offset_variance"],.125/TILE**2)
    return True


# SCENE-06a: catalogue-aligned positive nuisance versus matched random controls.
SCENE_CONTRAST_SHA="0ea9bd2366ebdeb69c5fa4139f64002ea30325dc0f5e843edd7a5b630d5ed120"
SCENE_BASE_KEY="separable:frozen:frozen:local_constant"


def fit_scene_strata(data,sigma,tau,response,nodes,flags,counts,policy):
    """Fixed-support experimental nuisance, not physical source subtraction.

    Positive profile: analytically minimize each flagged stratum's loss
    over an independent nonnegative additive mean. Negative observed
    residuals cannot be explained by that nuisance. Free nuisance can
    absorb genuine galaxy substructure; keep this as a sensitivity trial.
    """
    data,sigma,tau,counts=map(lambda a:np.asarray(a,float),(data,sigma,tau,counts))
    flags=np.asarray(flags)
    if (data.ndim!=2 or data.shape[1]!=2 or sigma.shape!=data.shape or
            tau.shape!=data.shape or flags.shape!=(len(data),) or flags.dtype.kind!="b" or
            counts.shape!=(len(data),) or not all(np.isfinite(a).all() for a in (data,sigma,tau,counts)) or
            np.any(sigma<=0) or np.any(tau<=0) or np.any(counts<=0) or
            policy not in ("complement_only","shared_positive","profile_positive")):
        raise ValueError("Invalid scene stratum inputs")
    if min(flags.sum(),(~flags).sum())<3:
        return dict(recovery_status="BLOCKED_STRATUM_SUPPORT",policy=policy)
    use=~flags if policy=="complement_only" else np.ones(len(flags),bool)
    scale=np.median(sigma,axis=0)
    shared=policy=="shared_positive"
    lo=np.r_[np.log([.0001,5.,.35]*2),[0.,0.] if shared else []]
    hi=np.r_[np.log([2.,120.,4.]*2),[np.inf,np.inf] if shared else []]
    z0=np.r_[np.log([.015,45.,1.,.028,45.,1.]),[0.,0.] if shared else []]
    def predict(z):
        p=np.exp(z[:6].reshape(2,3))
        gal=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        nuisance=np.zeros_like(gal)
        if shared:
            nuisance[flags]=scale*z[6:]
        elif policy=="profile_positive":
            nuisance[flags]=np.maximum(data[flags]-gal[flags],0.)
        return gal,nuisance
    def objective(z):
        gal,nuisance=predict(z)
        return transformed((gal+nuisance-data)[use],sigma[use],tau[use]).ravel()
    f=least_squares(objective,z0,bounds=(lo,hi),max_nfev=250,ftol=1e-8,xtol=1e-8,gtol=1e-8)
    gal,nuisance=predict(f.x)
    J=f.jac
    # Rank of diffuse columns conditional on shared nuisance columns;
    # rank of the full active profile objective for profiled fit.
    norm=np.linalg.norm(J,axis=0)
    scaled=J/np.where(norm>0,norm,1.)
    singular=np.linalg.svd(scaled,compute_uv=False)
    rank=int(np.linalg.matrix_rank(scaled))
    boundary=bool(np.any(f.active_mask[:6]) or np.any(np.minimum(f.x[:6]-lo[:6],hi[:6]-f.x[:6])<1e-5))
    # For shared component, a zero amplitude is meaningful but its
    # column must remain identifiable. No scientific likelihood claim.
    status="INTERIOR_FULL_RANK" if f.success and rank==len(f.x) and not boundary else "BLOCKED_FIT"
    raw=gal+nuisance-data
    np.testing.assert_allclose((counts[:,None]*(gal+nuisance-raw)).sum(axis=0),
                               counts@data,rtol=1e-10,atol=1e-9)
    return dict(recovery_status=status,policy=policy,success=bool(f.success),boundary=boundary,
                jacobian_rank=rank,n_parameters=len(f.x),nfev=f.nfev,
                scaled_singular_values=singular,scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                recovered_parameters=np.exp(f.x[:6].reshape(2,3)),conditional_objective=float(2*f.cost),
                conditional_covariance=None,used_rows=use,n_used_rows=int(use.sum()),
                n_used_pixels=int(counts[use].sum()),
                model_galaxy_mean_nMgy_pix=gal,nuisance_mean_nMgy_pix=nuisance,
                raw_residuals_nMgy_pix=raw,conditional_nuisance_flux_nMgy=counts@nuisance,
                active_positive_rows_by_band=np.sum(nuisance>0,axis=0),
                shared_amplitude_at_zero=(f.active_mask[6:]<0) if shared else None)


def scene_metrics(fit,truth,truthflux,node,area):
    if fit["recovery_status"]!="INTERIOR_FULL_RANK":
        return fit
    p=np.asarray(fit["recovered_parameters"])
    recovered=np.array([total(*v,node[2],area) for v in p])
    dm=-2.5*np.log10(recovered/truthflux)
    dc=float(dm[0]-dm[1]);dre=p[:,1]/truth[:,1]-1;dn=p[:,2]-truth[:,2]
    fit.update(delta_magnitude=dm,delta_color_gr=dc,relative_re_error=dre,delta_n=dn,
               joint_engineering_pass=bool(np.all(abs(dm)<=.10) and abs(dc)<=.05 and
                                           np.all(abs(dre)<=.10) and np.all(abs(dn)<=.15)))
    return fit


def scene_strata_self_test():
    nodes=np.linspace(0,100,101)
    response=[np.repeat(np.eye(len(nodes)),2,axis=0)]*2
    flag=np.tile([False,True],len(nodes)); count=np.ones(len(flag))
    truth=np.array([[.018,26.,.7],[.032,26.,.7]])
    signal=np.column_stack([response[j]@sersic_intensity(nodes,*truth[j]) for j in range(2)])
    sigma=np.full_like(signal,.0005);tau=2*sigma
    data=signal+flag[:,None]*np.array([.001,.002])
    for policy in ("complement_only","shared_positive","profile_positive"):
        q=fit_scene_strata(data,sigma,tau,response,nodes,flag,count,policy)
        if q["recovery_status"]!="INTERIOR_FULL_RANK":
            raise RuntimeError("Scene synthetic positive control blocked: "+policy)
        np.testing.assert_allclose(q["recovered_parameters"],truth,rtol=1e-5,atol=1e-8)
    q=fit_scene_strata(signal,sigma,tau,response,nodes,flag,count,"profile_positive")
    if q["recovery_status"]!="INTERIOR_FULL_RANK":
        raise RuntimeError("Scene synthetic null blocked")
    np.testing.assert_allclose(q["recovered_parameters"],truth,rtol=1e-5,atol=1e-8)
    assert not np.any(q["nuisance_mean_nMgy_pix"][~flag])
    assert fit_scene_strata(data,sigma,tau,response,nodes,np.ones_like(flag),count,
                            "profile_positive")["recovery_status"]=="BLOCKED_STRATUM_SUPPORT"
    # Negative source-stratum excursion must remain in the residual, not be
    # removed by the nonnegative nuisance.
    negative=signal-flag[:,None]*np.array([.001,.002])
    q=fit_scene_strata(negative,sigma,tau,response,nodes,flag,count,"profile_positive")
    if "nuisance_mean_nMgy_pix" in q:
        assert np.all(q["nuisance_mean_nMgy_pix"]>=0)
        np.testing.assert_allclose(q["model_galaxy_mean_nMgy_pix"]+q["nuisance_mean_nMgy_pix"]-negative,
                                   q["raw_residuals_nMgy_pix"])
    return True


def scene_trials(blocks,nodes,noise,off,truth,truthflux,node,area,archive,partition_name):
    sigma=conditional_sigma(blocks["counts"],blocks["formal"],noise,TILE,"frozen")
    tau=2*sigma
    data=blocks["signal"]+blocks["blank"]-off
    flags=blocks["keys"][:,2]==1
    base=scene_metrics(fit_separable(data,sigma,tau,blocks["response"],nodes),truth,truthflux,node,area)
    if partition_name=="P5.3":
        # Reproduce T02c before using the same precision/transition.
        replay_fit(base,archive)
        assert_same(base["conditional_objective"],archive["conditional_objective"])
    result={"baseline":base}
    policies=("complement_only","shared_positive","profile_positive") if partition_name=="P5.3" else ("profile_positive",)
    for policy in policies:
        fit=fit_scene_strata(data,sigma,tau,blocks["response"],nodes,flags,blocks["counts"],policy)
        result[policy]=scene_metrics(fit,truth,truthflux,node,area)
    return result


# SCENE-06b: same photons, two possible memberships, known-position compact knot.
SCENE_NUISANCE_SHA="b9e0e29e36f1b0d61498af6072149a6dd747a1b3a1d757402dce5454d001e4f4"
KNOT_FRACTION=.05
KNOT_METHODS=("baseline","complement_only","profile_positive","explicit_compact")


def knot_locations(rad,use,partition,kernels):
    """Geometry-only paired locations; fixed radial bins, no intensity ranking."""
    candidates={}
    for name,mask in (("catalog",use&partition),("complement",use&~partition)):
        ok=mask.copy()
        for b in FIT_BANDS:
            k=kernels[b]
            ok &= fftconvolve(use.astype(float),k[::-1,::-1],mode="same")>=1.-1e-10
            ok &= fftconvolve(mask.astype(float),k[::-1,::-1],mode="same")>=.90
        candidates[name]=ok
    for lo,hi in ((20.,25.),(25.,30.),(15.,20.),(30.,35.)):
        selection={}
        for name,ok in candidates.items():
            yy,xx=np.nonzero(ok&(rad>=lo)&(rad<hi))
            if not len(xx):
                break
            j=int(np.argmin(abs(rad[yy,xx]-(lo+hi)/2)))
            selection[name]=dict(xy_local_pix=[int(xx[j]),int(yy[j])],
                                 radius_arcsec=float(rad[yy[j],xx[j]]))
        if len(selection)==2:
            return dict(status="PAIRED_GEOMETRIC_SUPPORT",radial_bin_arcsec=[lo,hi],locations=selection)
    return dict(status="BLOCKED_PAIRED_GEOMETRIC_SUPPORT",locations={},
                eligible_centers={name:int((ok&(rad>=15.)&(rad<35.)).sum()) for name,ok in candidates.items()})


def knot_block_template(blocks,use,partition,kernels,origin,location,name):
    """Exact mean on each retained stratum, from a finite unit-mass native PSF."""
    lookup={tuple(k):i for i,k in enumerate(blocks["keys"])}
    x,y=location["xy_local_pix"]
    sums=np.zeros((len(lookup),2))
    masses=[]
    for j,b in enumerate(FIT_BANDS):
        k=np.asarray(kernels[b],float)
        hy,hx=np.array(k.shape)//2
        if not (x-hx>=0 and y-hy>=0 and x+hx<use.shape[1] and y+hy<use.shape[0]):
            raise ValueError("Knot outside native crop")
        yy,xx=np.nonzero(k>0)
        values=k[yy,xx]
        yy+=y-hy;xx+=x-hx
        if float(values[~use[yy,xx]].sum())>1e-10:
            raise ValueError("Knot support mismatch")
        keep=use[yy,xx];yy,xx,values=yy[keep],xx[keep],values[keep]
        flag=partition[yy,xx].astype(int)
        mass=float(values[flag==int(name=="catalog")].sum())
        if mass<.90-1e-10:
            raise ValueError("Knot stratum mass mismatch")
        masses.append(mass)
        for xp,yp,st,v in zip(xx,yy,flag,values):
            index=lookup[((int(xp)+origin[0])//TILE,(int(yp)+origin[1])//TILE,int(st))]
            sums[index,j]+=v
    np.testing.assert_allclose(sums.sum(axis=0),1.,rtol=0,atol=1e-10)
    return sums/blocks["counts"][:,None],masses


def fit_explicit_knot(data,sigma,tau,response,nodes,template):
    """Known position and finite PSF; nonnegative compact amplitude per band."""
    if (template.shape!=data.shape or np.any(template<0) or
            not np.isfinite(template).all() or np.any(template.max(axis=0)<=0)):
        raise ValueError("Invalid compact template")
    scale=np.median(sigma,axis=0)/template.max(axis=0)
    lo=np.r_[np.log([.0001,5.,.35]*2),0.,0.]
    hi=np.r_[np.log([2.,120.,4.]*2),np.inf,np.inf]
    z0=np.r_[np.log([.015,45.,1.,.028,45.,1.]),0.,0.]
    def model(z):
        p=np.exp(z[:6].reshape(2,3))
        gal=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        return gal,template*(scale*z[6:])
    def objective(z):
        gal,compact=model(z)
        return transformed(gal+compact-data,sigma,tau).ravel()
    f=least_squares(objective,z0,bounds=(lo,hi),max_nfev=250,ftol=1e-8,xtol=1e-8,gtol=1e-8)
    norm=np.linalg.norm(f.jac,axis=0)
    j=f.jac/np.where(norm>0,norm,1.)
    rank=int(np.linalg.matrix_rank(j))
    singular=np.linalg.svd(j,compute_uv=False)
    boundary=bool(np.any(f.active_mask[:6]) or np.any(np.minimum(f.x[:6]-lo[:6],hi[:6]-f.x[:6])<1e-5))
    gal,compact=model(f.x)
    return dict(recovery_status="INTERIOR_FULL_RANK" if f.success and rank==8 and not boundary else "BLOCKED_FIT",
                success=bool(f.success),boundary=boundary,jacobian_rank=rank,nfev=f.nfev,
                scaled_singular_values=singular,compact_amplitude_at_zero=f.active_mask[6:]<0,
                recovered_parameters=np.exp(f.x[:6].reshape(2,3)),compact_flux_nMgy=scale*f.x[6:],
                conditional_objective=float(2*f.cost),conditional_covariance=None,
                model_galaxy_mean_nMgy_pix=gal,model_compact_mean_nMgy_pix=compact,
                raw_residuals_nMgy_pix=gal+compact-data)


def knot_self_test():
    nodes=np.linspace(0,100,101)
    response=[np.eye(len(nodes))]*2
    p=np.array([[.018,26.,.7],[.032,26.,.7]])
    gal=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
    template=np.zeros_like(gal);template[25]=1.
    flux=np.array([.005,.008])
    sigma=np.full_like(gal,.0005)
    fit=fit_explicit_knot(gal+template*flux,sigma,2*sigma,response,nodes,template)
    if fit["recovery_status"]!="INTERIOR_FULL_RANK":
        raise RuntimeError("Explicit knot synthetic fit blocked")
    np.testing.assert_allclose(fit["recovered_parameters"],p,rtol=1e-5,atol=1e-8)
    np.testing.assert_allclose(fit["compact_flux_nMgy"],flux,rtol=1e-5,atol=1e-8)
    # Exact stratum aggregation with native integer placement.
    use=np.ones((128,128),bool);part=np.zeros_like(use);part[:64,:64]=True
    keys=np.array([[0,0,1],[1,0,0],[0,1,0],[1,1,0]])
    blocks=dict(keys=keys,counts=np.full(4,4096))
    k=np.full((3,3),1/9)
    a,m=knot_block_template(blocks,use,part,{"g":k,"r":k},(0,0),
                            {"xy_local_pix":[30,30]},"catalog")
    np.testing.assert_allclose(a[0],[1/4096,1/4096])
    np.testing.assert_allclose(a[1:],0.)
    np.testing.assert_allclose(m,1.)
    return True


def knot_trials(blocks,nodes,noise,off,truth,truthflux,node,area,use,partition,kernels,origin,locations,prior):
    if locations["status"]!="PAIRED_GEOMETRIC_SUPPORT":
        return dict(status=locations["status"],placements={})
    sigma=conditional_sigma(blocks["counts"],blocks["formal"],noise,TILE,"frozen")
    tau=2*sigma
    flag=blocks["keys"][:,2]==1
    base=blocks["signal"]+blocks["blank"]-off
    placements={}
    for name,loc in locations["locations"].items():
        template,mass=knot_block_template(blocks,use,partition,kernels,origin,loc,name)
        flux=KNOT_FRACTION*np.asarray(truthflux)
        data=base+template*flux
        fits={"baseline":fit_separable(data,sigma,tau,blocks["response"],nodes)}
        for policy in ("complement_only","profile_positive"):
            fits[policy]=fit_scene_strata(data,sigma,tau,blocks["response"],nodes,flag,blocks["counts"],policy)
        fits["explicit_compact"]=fit_explicit_knot(data,sigma,tau,blocks["response"],nodes,template)
        for policy,fit in fits.items():
            scene_metrics(fit,truth,truthflux,node,area)
            if fit["recovery_status"]!="INTERIOR_FULL_RANK":
                continue
            recovered=np.array([total(*v,node[2],area) for v in fit["recovered_parameters"]])
            compact=np.asarray(fit.get("compact_flux_nMgy",[0.,0.]))
            # Nuisance excess is never counted as a recovered member flux.
            dm=-2.5*np.log10((recovered+compact)/(truthflux+flux))
            fit.update(member_total_delta_magnitude=dm,member_total_delta_color_gr=float(dm[0]-dm[1]),
                       member_total_estimate_nMgy=recovered+compact,
                       foreground_diffuse_estimate_nMgy=recovered)
            if policy=="explicit_compact":
                fit["compact_relative_flux_error"]=compact/flux-1.
            elif prior[policy]["recovery_status"]=="INTERIOR_FULL_RANK":
                fit["paired_diffuse_delta_magnitude_vs_smooth"]=np.asarray(fit["delta_magnitude"])-prior[policy]["delta_magnitude"]
        placements[name]=dict(location=loc,stratum_kernel_mass=mass,truth_compact_flux_nMgy=flux,
                              block_template_per_nMgy=template,fits=fits)
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",placements=placements)


# SCENE-06c: native known-position local PSF measurement, then diffuse fit.
MEMBER_KNOT_SHA="e10c2e114f909c6258b2e14c26522369ba40a70f914aa0bb80c7964fcab41bcf"
LOCAL_KNOT_RADIUS=24


def local_psf_fit(image,ivar,use,kernel,xy,sky_degree,added_flux=0.,*,radius=LOCAL_KNOT_RADIUS,min_mass=1.-1e-10):
    """Signed local PSF amplitude with constant/affine nuisance on native pixels.

    added_flux is only the synthetic injection; no truth used by the estimator.
    Positive part of the signed amplitude is a conditional correction candidate.
    Local sky nuisance includes diffuse galaxy light, not a pure sky measurement.
    """
    image,ivar,kernel=map(lambda a:np.asarray(a,float),(image,ivar,kernel))
    if (image.ndim!=2 or ivar.shape!=image.shape or use.shape!=image.shape or use.dtype.kind!="b" or
            kernel.ndim!=2 or any(k%2!=1 for k in kernel.shape) or
            not np.isfinite(kernel).all() or np.any(kernel<0) or not np.isclose(kernel.sum(),1.,atol=1e-12,rtol=0) or
            sky_degree not in (0,1) or not np.isfinite(added_flux)):
        raise ValueError("Invalid local PSF inputs")
    x,y=map(int,xy)
    r=radius
    if not isinstance(r,int) or r<1 or not 0.<min_mass<=1.:
        raise ValueError("Invalid local window or mass threshold")
    if min(x-r,y-r)<0 or x+r>=image.shape[1] or y+r>=image.shape[0]:
        return dict(status="BLOCKED_LOCAL_EDGE")
    sl=np.s_[y-r:y+r+1,x-r:x+r+1]
    yy,xx=np.mgrid[-r:r+1,-r:r+1]
    disk=xx**2+yy**2<=r*r
    m=disk&use[sl]
    template=np.zeros(disk.shape)
    hy,hx=np.array(kernel.shape)//2
    if np.hypot(hy,hx)>r:
        raise ValueError("Local window truncates finite PSF")
    template[r-hy:r+hy+1,r-hx:r+hx+1]=kernel
    mass=float(template[m].sum())
    quadrants=(xx>=0).astype(int)+2*(yy>=0).astype(int)
    quad_n=np.bincount(quadrants[m],minlength=4)
    out=dict(status="BLOCKED_LOCAL_SUPPORT",n_pixels=int(m.sum()),n_geometric=int(disk.sum()),
             quadrant_counts=quad_n,retained_kernel_mass=mass,sky_degree=sky_degree)
    if m.sum()<.5*disk.sum() or quad_n.min()<32 or mass<min_mass:
        return out
    d=image[sl][m]+added_flux*template[m]
    iv=ivar[sl][m]
    if not np.isfinite(d).all() or not np.isfinite(iv).all() or np.any(iv<=0):
        raise ValueError("Invalid local retained samples")
    cols=[template[m],np.ones(len(d))]
    if sky_degree==1:
        cols.extend((xx[m]/r,yy[m]/r))
    X=np.column_stack(cols)
    w=np.sqrt(iv)
    W=X*w[:,None]
    norms=np.linalg.norm(W,axis=0)
    if np.any(norms<=0):
        return dict(out,status="BLOCKED_LOCAL_RANK")
    Z=W/norms
    cond=float(np.linalg.cond(Z))
    if not np.isfinite(cond) or cond>1e6 or np.linalg.matrix_rank(Z)!=len(cols):
        return dict(out,status="BLOCKED_LOCAL_RANK")
    start=np.linalg.lstsq(Z,d*w,rcond=None)[0]
    f=least_squares(lambda a:Z@a-d*w,start,jac=lambda a:Z.copy(),loss="soft_l1",f_scale=2.,
                    max_nfev=100,ftol=1e-9,xtol=1e-9,gtol=1e-9)
    p=f.x/norms
    out.update(status="LOCAL_SIGNED_PSF_DIAGNOSTIC" if f.success and np.isfinite(p).all() else "BLOCKED_LOCAL_FIT",
               signed_flux_nMgy=float(p[0]),positive_flux_nMgy=float(max(p[0],0.)),
               local_background_coefficients_nMgy_pix=p[1:],scaled_design_condition=cond,
               conditional_objective=float(2*f.cost),nfev=f.nfev,
               native_residual_nMgy_pix=d-X@p)
    return out


def local_knot_self_test():
    yy,xx=np.mgrid[-40:41,-40:41]
    image=.001+.00002*xx-.00001*yy
    iv=np.full(image.shape,1e8)
    use=np.ones(image.shape,bool)
    ky,kx=np.mgrid[-15:16,-15:16]
    k=np.exp(-(kx*kx+ky*ky)/8.)
    k/=k.sum()
    for flux in (0.,.05,-.05):
        a=local_psf_fit(image,iv,use,k,(40,40),1,flux)
        assert a["status"]=="LOCAL_SIGNED_PSF_DIAGNOSTIC"
        np.testing.assert_allclose(a["signed_flux_nMgy"],flux,atol=1e-10)
        np.testing.assert_allclose(a["positive_flux_nMgy"],max(flux,0.),atol=1e-10)
    use[40,40]=False
    assert local_psf_fit(image,iv,use,k,(40,40),1,.05)["status"]=="BLOCKED_LOCAL_SUPPORT"
    return True


def native_knot_trials(blocks,nodes,noise,off,truth,truthflux,node,area,use,partition,kernels,origin,
                       locations,backgrounds,injected,ivars,archived,prior):
    if locations["status"]!="PAIRED_GEOMETRIC_SUPPORT":
        return dict(status=locations["status"],placements={})
    sigma=conditional_sigma(blocks["counts"],blocks["formal"],noise,TILE,"frozen")
    tau=2*sigma
    flag=blocks["keys"][:,2]==1
    base=blocks["signal"]+blocks["blank"]-off
    smooth_images=[backgrounds[j]+injected[j] for j in range(2)]
    placements={}
    for name,loc in locations["locations"].items():
        old=archived["placements"][name]
        template,mass=knot_block_template(blocks,use,partition,kernels,origin,loc,name)
        flux=KNOT_FRACTION*np.asarray(truthflux)
        assert_same(template,old["block_template_per_nMgy"])
        assert_same(mass,old["stratum_kernel_mass"])
        assert_same(flux,old["truth_compact_flux_nMgy"])
        if loc!=old["location"]:
            raise ValueError("Frozen knot position differs")
        result=dict(location=loc,truth_compact_flux_nMgy=flux,block_template_per_nMgy=template,recipes={})
        for degree in (0,1):
            pair={}
            for case,addition in (("smooth",np.zeros(2)),("injected",flux)):
                local=[local_psf_fit(smooth_images[j],ivars[j],use,kernels[b],loc["xy_local_pix"],degree,addition[j])
                       for j,b in enumerate(FIT_BANDS)]
                rec=dict(status="BLOCKED_LOCAL_COMPONENT",local=local)
                pair[case]=rec
                if any(v["status"]!="LOCAL_SIGNED_PSF_DIAGNOSTIC" for v in local):
                    continue
                amp=np.array([v["positive_flux_nMgy"] for v in local])
                d=base+template*addition
                # Conditional subtraction in block space ONLY; no FITS modification.
                fit=fit_scene_strata(d-template*amp,sigma,tau,blocks["response"],nodes,flag,blocks["counts"],"profile_positive")
                scene_metrics(fit,truth,truthflux,node,area)
                rec.update(status=fit["recovery_status"],applied_compact_flux_nMgy=amp,diffuse_fit=fit)
                if fit["recovery_status"]!="INTERIOR_FULL_RANK":
                    continue
                recovered=np.array([total(*v,node[2],area) for v in fit["recovered_parameters"]])
                dm=-2.5*np.log10((recovered+amp)/(truthflux+addition))
                rec.update(member_total_delta_magnitude=dm,member_total_delta_color_gr=float(dm[0]-dm[1]),
                           foreground_diffuse_estimate_nMgy=recovered,member_total_estimate_nMgy=recovered+amp)
                if case=="injected":
                    rec["compact_relative_flux_error"]=amp/flux-1.
                    rec["paired_diffuse_change_vs_06b_profile"]=np.asarray(fit["delta_magnitude"])-old["fits"]["profile_positive"]["delta_magnitude"]
                else:
                    rec["paired_diffuse_change_vs_06a_profile"]=np.asarray(fit["delta_magnitude"])-prior["profile_positive"]["delta_magnitude"]
            a,b=pair["smooth"],pair["injected"]
            if all(v["status"]=="LOCAL_SIGNED_PSF_DIAGNOSTIC" for q in (a,b) for v in q["local"]):
                av=np.array([v["signed_flux_nMgy"] for v in a["local"]])
                bv=np.array([v["signed_flux_nMgy"] for v in b["local"]])
                pair["paired_signed_flux_transfer"]=(bv-av)/flux
                pair["paired_positive_flux_transfer"]=(np.maximum(bv,0)-np.maximum(av,0))/flux
            if a["status"]==b["status"]=="INTERIOR_FULL_RANK":
                pair["paired_diffuse_delta_magnitude"]=np.asarray(b["diffuse_fit"]["delta_magnitude"])-a["diffuse_fit"]["delta_magnitude"]
            result["recipes"]["constant" if degree==0 else "plane"]=pair
        placements[name]=result
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",placements=placements)


# SCENE-06d: known-position finite extended-source morphology stress.
NATIVE_KNOT_SHA="a27c5fa5b17c16aa24bcded45d5cf265d4c7231a8589458f04d2453745c564f2"
EXTENDED_RE_ARCSEC=1.05
EXTENDED_RADIUS=64
EXTENDED_MIN_MASS=.90
EXTENDED_MODELS=("point","gaussian","exponential")


def morphology_kernels(core,scale):
    """Finite unit-mass discrete hypotheses, sampled intrinsic profiles.

    Not a rendered Tractor model, calibrated PSF or infinite Sersic total.
    Truncate both intrinsic extended profiles at 6 Re, then convolve.
    """
    if not np.isfinite(scale) or scale<=0:
        raise ValueError("Invalid pixel scale")
    re=EXTENDED_RE_ARCSEC/scale
    h=int(np.ceil(6*re))
    yy,xx=np.mgrid[-h:h+1,-h:h+1]
    rr=np.hypot(xx,yy)/re
    out={"point":{},"gaussian":{},"exponential":{}}
    for b in FIT_BANDS:
        k=np.asarray(core[b],float)
        if k.ndim!=2 or any(v%2!=1 for v in k.shape) or not np.isfinite(k).all() or np.any(k<0) or not np.isclose(k.sum(),1.,rtol=0,atol=1e-12):
            raise ValueError("Invalid frozen core")
        out["point"][b]=k
        for label,profile in (("gaussian",np.exp(-np.log(2.)*rr**2)),
                              ("exponential",np.exp(-1.67834699001666*rr))):
            a=np.where(rr<=6.,profile,0.)
            a/=a.sum()
            z=fftconvolve(a,k,mode="full")
            if z.min()<-1e-12:
                raise ValueError("Negative morphology convolution")
            z=np.maximum(z,0.)
            z/=z.sum()
            if np.hypot(*(np.array(z.shape)//2))>EXTENDED_RADIUS:
                raise ValueError("Finite morphology exceeds local radius")
            out[label][b]=z
    return out


def morphology_raster(shape,xy,k):
    x,y=map(int,xy)
    hy,hx=np.array(k.shape)//2
    if min(x-hx,y-hy)<0 or x+hx>=shape[1] or y+hy>=shape[0]:
        raise ValueError("Morphology outside native crop")
    a=np.zeros(shape)
    a[y-hy:y+hy+1,x-hx:x+hx+1]=k
    return a


def morphology_blocks(blocks,use,partition,origin,xy,kernels):
    """Sum exact sampled template on the observed strata; never renormalize holes."""
    lookup={tuple(k):i for i,k in enumerate(blocks["keys"])}
    counts=np.asarray(blocks["counts"])
    sums=np.zeros((len(counts),2))
    masses=[]
    for j,b in enumerate(FIT_BANDS):
        a=morphology_raster(use.shape,xy,kernels[b])
        yy,xx=np.nonzero(use&(a>0))
        v=a[yy,xx]
        idx=np.array([lookup[((int(x)+origin[0])//TILE,(int(y)+origin[1])//TILE,int(st))]
                      for x,y,st in zip(xx,yy,partition[yy,xx])],dtype=int)
        np.add.at(sums[:,j],idx,v)
        mass=float(v.sum())
        np.testing.assert_allclose(sums[:,j].sum(),mass,rtol=0,atol=1e-12)
        masses.append(mass)
    return sums/counts[:,None],np.array(masses)


def morphology_self_test():
    ky,kx=np.mgrid[-15:16,-15:16]
    k=np.exp(-(kx*kx+ky*ky)/8.)
    k/=k.sum()
    kernels=morphology_kernels({"g":k,"r":k},.262)
    shape=(160,160);xy=(80,80)
    yy,xx=np.indices(shape)
    image=.001+.000001*xx-.000002*yy
    use=np.ones(shape,bool)
    ivar=np.full(shape,1e8)
    true=kernels["exponential"]["g"]
    flux=.05
    d=image+flux*morphology_raster(shape,xy,true)
    for name in EXTENDED_MODELS:
        q=local_psf_fit(d,ivar,use,kernels[name]["g"],xy,1,
                        radius=EXTENDED_RADIUS,min_mass=EXTENDED_MIN_MASS)
        assert q["status"]=="LOCAL_SIGNED_PSF_DIAGNOSTIC"
        if name=="exponential":
            np.testing.assert_allclose(q["signed_flux_nMgy"],flux,atol=1e-10)
    # Exact retained support, with missing central pixel, no mass restoration.
    use[80,80]=False
    part=np.zeros(shape,bool);part[:,:80]=True
    keys=[];counts=[]
    for y in range(0,160,TILE):
        for x in range(0,160,TILE):
            sl=np.s_[y:y+TILE,x:x+TILE]
            for st in (0,1):
                n=int((use[sl]&(part[sl]==st)).sum())
                if n:
                    keys.append((x//TILE,y//TILE,st));counts.append(n)
    blocks=dict(keys=np.array(keys),counts=np.array(counts))
    t,m=morphology_blocks(blocks,use,part,(0,0),xy,kernels["exponential"])
    np.testing.assert_allclose(blocks["counts"]@t,m,atol=1e-12)
    np.testing.assert_allclose(m,1.-true[true.shape[0]//2,true.shape[1]//2],atol=1e-12)
    assert np.all(m<1.)
    return True


def extended_trials(blocks,nodes,noise,off,truth,truthflux,node,area,use,partition,origin,
                    locations,backgrounds,injected,ivars,morph,archived,member_prior):
    """Same exponential addition for all fitted morphology hypotheses."""
    if locations["status"]!="PAIRED_GEOMETRIC_SUPPORT":
        return dict(status=locations["status"],placements={})
    sigma=conditional_sigma(blocks["counts"],blocks["formal"],noise,TILE,"frozen")
    tau=2*sigma
    flag=blocks["keys"][:,2]==1
    base=blocks["signal"]+blocks["blank"]-off
    smooth_images=[backgrounds[j]+injected[j] for j in range(2)]
    placements={}
    for name,loc in locations["locations"].items():
        old=archived["placements"][name]
        member=member_prior["placements"][name]
        if loc!=old["location"] or loc!=member["location"]:
            raise ValueError("Frozen morphology position differs")
        xy=loc["xy_local_pix"]
        flux=KNOT_FRACTION*np.asarray(truthflux)
        assert_same(flux,old["truth_compact_flux_nMgy"])
        templates={label:morphology_blocks(blocks,use,partition,origin,xy,k)
                   for label,k in morph.items()}
        assert_same(templates["point"][0],member["block_template_per_nMgy"])
        target,tm=templates["exponential"]
        result=dict(location=loc,truth_extended_flux_nMgy=flux,
                    truth_observed_mass=tm,
                    templates={k:dict(block_template_per_nMgy=v[0],observed_mass=v[1]) for k,v in templates.items()},
                    recipes={})
        for label in EXTENDED_MODELS:
            template,mass=templates[label]
            pair={}
            result["recipes"][label]=pair
            # Common gate: do not compare a truncated truth or allow a
            # different model to bypass the fixed support requirement.
            gate=all(np.all(m>=EXTENDED_MIN_MASS) for _,m in templates.values())
            for case,addition in (("smooth",np.zeros(2)),("injected",flux)):
                if not gate:
                    pair[case]=dict(status="BLOCKED_COMMON_MORPHOLOGY_MASS")
                    continue
                local=[]
                for j,b in enumerate(FIT_BANDS):
                    image=smooth_images[j]+addition[j]*morphology_raster(use.shape,xy,morph["exponential"][b])
                    q=local_psf_fit(image,ivars[j],use,morph[label][b],xy,1,
                                    radius=EXTENDED_RADIUS,min_mass=EXTENDED_MIN_MASS)
                    # The next audit needs coefficients and fit metrics,
                    # not a copy of every individual residual pixel.
                    q.pop("native_residual_nMgy_pix",None)
                    local.append(q)
                rec=dict(status="BLOCKED_LOCAL_COMPONENT",local=local)
                pair[case]=rec
                if any(v["status"]!="LOCAL_SIGNED_PSF_DIAGNOSTIC" for v in local):
                    continue
                assert_same([q["retained_kernel_mass"] for q in local],mass)
                amp=np.array([v["positive_flux_nMgy"] for v in local])
                d=base+target*addition
                fit=fit_scene_strata(d-template*amp,sigma,tau,blocks["response"],nodes,flag,blocks["counts"],"profile_positive")
                scene_metrics(fit,truth,truthflux,node,area)
                rec.update(status=fit["recovery_status"],applied_component_flux_nMgy=amp,diffuse_fit=fit,
                           observed_component_correction_nMgy=amp*mass)
                if fit["recovery_status"]!="INTERIOR_FULL_RANK":
                    continue
                recovered=np.array([total(*v,node[2],area) for v in fit["recovered_parameters"]])
                dm=-2.5*np.log10((recovered+amp)/(truthflux+addition))
                rec.update(member_total_delta_magnitude=dm,member_total_delta_color_gr=float(dm[0]-dm[1]),
                           foreground_diffuse_estimate_nMgy=recovered,member_total_estimate_nMgy=recovered+amp)
                if case=="injected":
                    rec["extended_relative_flux_error"]=amp/flux-1.
            a,b=pair["smooth"],pair["injected"]
            if all("local" in q and all(v["status"]=="LOCAL_SIGNED_PSF_DIAGNOSTIC" for v in q["local"]) for q in (a,b)):
                av=np.array([v["signed_flux_nMgy"] for v in a["local"]])
                bv=np.array([v["signed_flux_nMgy"] for v in b["local"]])
                pair["paired_signed_flux_transfer"]=(bv-av)/flux
                pair["paired_positive_flux_transfer"]=(np.maximum(bv,0)-np.maximum(av,0))/flux
            if a["status"]==b["status"]=="INTERIOR_FULL_RANK":
                pair["paired_diffuse_delta_magnitude"]=np.asarray(b["diffuse_fit"]["delta_magnitude"])-a["diffuse_fit"]["delta_magnitude"]
        placements[name]=result
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",placements=placements)


# SKY-07b: matched real-background injection recovery with/without diffuse sky tail.
JOINT_SKY_SHA="29961788bdc3cf7f4bcb7b698a7914bf56e16e4b1b95ec57e31ad4c1e606dd0a"


def native_sky_design(use,partition,xx,yy,e,n,keys,counts):
    """Mean tangent-plane basis on exact retained pixels, aligned by tile ID."""
    columns=[xx[use]//TILE,yy[use]//TILE]
    if partition is not None:
        columns.append(partition[use].astype(int))
    u,inv=np.unique(np.column_stack(columns),axis=0,return_inverse=True)
    lookup={tuple(k):i for i,k in enumerate(u)}
    take=np.array([lookup[tuple(k)] for k in keys])
    c=np.bincount(inv)
    np.testing.assert_array_equal(c[take],counts)
    xy=np.column_stack([np.bincount(inv,weights=v[use])/c/100. for v in (e,n)])
    return np.column_stack((np.ones(len(take)),xy[take]))


def sky_recovery_trials(blocks,nodes,noise,truth,truthflux,node,area,
                        rad,use,partition,sky,xx,yy,e,n,backgrounds,injected,ivars,kernels,origin,local,prior):
    from benchmark_bk5n_joint_scene import joint_sky_fit
    from scipy.spatial import Delaunay,QhullError
    if np.any(use&sky) or any(v is None for v in local):
        raise ValueError("Invalid frozen sky recovery support")
    sb=block_system(rad,nodes,sky,backgrounds,injected,ivars,kernels,origin)
    keep=np.flatnonzero(sb["counts"]>=.5*TILE*TILE)
    lookup={tuple(sb["keys"][i]):i for i in keep}
    ids=[tuple(k) for k in local[0]["tile_ids"]]
    if set(ids)!=set(lookup) or len(ids)!=len(lookup):
        raise ValueError("Frozen median sky tile inventory differs")
    ix=np.array([lookup[k] for k in ids])
    Xs=native_sky_design(sky,None,xx,yy,e,n,sb["keys"][ix],sb["counts"][ix])
    X=native_sky_design(use,partition,xx,yy,e,n,blocks["keys"],blocks["counts"])
    quad=(Xs[:,1]>=0).astype(int)+2*(Xs[:,2]>=0).astype(int)
    # Check all observed target pixels against convex hull of sky block centers.
    try:
        hull=bool(np.all(Delaunay(Xs[:,1:]).find_simplex(np.column_stack((e[use],n[use]))/100.)>=0))
    except QhullError:
        hull=False
    ext={}
    info=dict(tile_ids=sb["keys"][ix],counts=sb["counts"][ix],design=Xs,quadrant=quad,
              full_target_hull=hull,bands={})
    for j,b in enumerate(FIT_BANDS):
        assert_same(sb["keys"][ix],local[j]["tile_ids"],exact=True)
        data=sb["blank"][ix,j]+sb["signal"][ix,j]
        assert_same(data,local[j]["means"])
        assert_same(np.median(data),local[j]["offset"])
        resp=sb["response"][j][ix]
        true_tail=resp@sersic_intensity(nodes,*truth[j])
        assert_same(true_tail,sb["signal"][ix,j])
        ext[b]=dict(data=data,variance=sb["formal"][ix,j],design=Xs,quadrant=quad,
                    nodes=nodes,response=resp,full_target_hull=hull)
        info["bands"][b]=dict(raw_mean_nMgy_pix=data,blank_mean_nMgy_pix=sb["blank"][ix,j],
                              truth_tail_mean_nMgy_pix=true_tail,formal_mean_variance=ext[b]["variance"],
                              truth_tail_median_nMgy_pix=float(np.median(true_tail)),
                              truth_tail_max_nMgy_pix=float(np.max(true_tail)),
                              truth_tail_observed_flux_nMgy=float(sb["counts"][ix]@true_tail))
    sigma=conditional_sigma(blocks["counts"],blocks["formal"],noise,TILE,"frozen")
    data=blocks["signal"]+blocks["blank"]
    core=np.zeros(len(data),bool)
    flag=blocks["keys"][:,2]==1
    fits={}
    # Predeclared generic starting point, not injected truth or archived best fit.
    start=np.array([[.015,45.,1.],[.028,45.,1.]])
    for name in ("symmetric","outer_profile"):
        mask=flag if name=="outer_profile" else core
        for degree in ("constant","plane"):
            for tail in (False,True):
                key=name+":"+degree+":"+("tail_model" if tail else "tail_omitted")
                f=joint_sky_fit(data,sigma,blocks["response"],nodes,None,start,blocks["counts"],
                                core,node,area,X,ext,noise,degree,mask,
                                target_separable=True,include_external_galaxy=tail)
                f["recovery_status"]="INTERIOR_FULL_RANK" if f["status"]=="DIAGNOSTIC_NOT_ADOPTED" else f["status"]
                if f["recovery_status"]=="INTERIOR_FULL_RANK":
                    f["recovered_parameters"]=f["parameters"]
                    scene_metrics(f,truth,truthflux,node,area)
                    f["predicted_external_tail_nMgy_pix"]=[ext[b]["response"]@sersic_intensity(nodes,*f["parameters"][j]) for j,b in enumerate(FIT_BANDS)]
                    old=prior["profile_positive" if name=="outer_profile" else "baseline"]
                    if old["recovery_status"]=="INTERIOR_FULL_RANK":
                        f["paired_delta_magnitude_vs_06a"]=np.asarray(f["delta_magnitude"])-old["delta_magnitude"]
                fits[key]=f
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",external=info,target_design=X,fits=fits)


def sky_recovery_self_test():
    from benchmark_bk5n_joint_scene import joint_sky_fit
    yy,xx=np.mgrid[0:128,0:128];use=np.ones(xx.shape,bool);use[0:7,0:9]=False
    part=xx%3==0
    keys=[];counts=[];expected=[]
    for y in range(0,128,TILE):
        for x in range(0,128,TILE):
            sl=np.s_[y:y+TILE,x:x+TILE]
            for st in (0,1):
                m=use[sl]&(part[sl]==st)
                keys.append((x//TILE,y//TILE,st));counts.append(m.sum())
                expected.append([1.,xx[sl][m].mean()/100.,yy[sl][m].mean()/100.])
    np.testing.assert_allclose(native_sky_design(use,part,xx,yy,xx,yy,keys,counts),expected,atol=1e-12)
    nodes=np.arange(0.,151.)
    R=np.eye(len(nodes));p=np.array([[.018,26.,.7],[.032,26.,.7]])
    c=np.array([.0002,-.0001])
    X=np.ones((80,3));X[:,1:]=0.
    phi=np.arange(40)*2*np.pi/40
    E=np.column_stack((np.ones(40),1.2*np.cos(phi),1.2*np.sin(phi)))
    q=(E[:,1]>=0).astype(int)+2*(E[:,2]>=0).astype(int)
    data=np.column_stack([R[:80]@sersic_intensity(nodes,*v) for v in p])+c
    ext={}
    for j,b in enumerate(FIT_BANDS):
        resp=R[90:130]
        ext[b]=dict(data=resp@sersic_intensity(nodes,*p[j])+c[j],variance=np.full(40,1e-10),
                    design=E,quadrant=q,nodes=nodes,response=resp,full_target_hull=True)
    f=joint_sky_fit(data,np.full_like(data,.0005),[R[:80]]*2,nodes,None,p,np.ones(80,int),
                    np.zeros(80,bool),[0.,0.,.7,0.],.262**2,X,ext,np.full(2,.0005),
                    "constant",np.zeros(80,bool),target_separable=True,include_external_galaxy=True)
    assert f["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(f["parameters"],p,rtol=1e-5,atol=1e-8)
    np.testing.assert_allclose(np.asarray(f["sky_coefficients_nMgy_pix"])[:,0],c,rtol=1e-5,atol=1e-9)
    return True


# GEOM-08b: fixed versus free geometry on matched native injections.
FREE_GEOMETRY_SHA="b6c1fef87188d3095c743cf5f4a2d6635d3cdc6a27e3b88dad072160c1ff23c8"
SKY_RECOVERY_SHA="095bdc7ab499592700515b5c03e5673a894c6fa7bd3d006bad0f26f38405335f"


def geom_recovery_groups(use,partition,xx,yy,keys,counts):
    columns=np.column_stack((xx[use]//TILE,yy[use]//TILE,partition[use].astype(int)))
    u,inv=np.unique(columns,axis=0,return_inverse=True)
    lookup={tuple(k):i for i,k in enumerate(keys)}
    if len(lookup)!=len(u) or set(lookup)!=set(map(tuple,u)):
        raise ValueError("Geometry group identity differs")
    groups=np.full(use.shape,-1,int)
    groups[use]=np.array([lookup[tuple(k)] for k in u])[inv]
    np.testing.assert_array_equal(np.bincount(groups[use],minlength=len(counts)),counts)
    return groups


def geometry_recovery_trials(blocks,nodes,noise,pars,truthflux,node,area,
                             use,partition,sky,xx,yy,e,n,backgrounds,injected,ivars,kernels,local,prior,operators):
    from benchmark_bk5n_joint_scene import variable_geometry_prediction,fit_variable_geometry,group_mean
    groups=geom_recovery_groups(use,partition,xx,yy,blocks["keys"],blocks["counts"])
    if np.any(use&sky) or any(v is None for v in local):
        raise ValueError("Invalid frozen geometry recovery support")
    counts=blocks["counts"]
    sigma=conditional_sigma(counts,blocks["formal"],noise,TILE,"frozen")
    flags=blocks["keys"][:,2]==1
    for j in range(2):
        assert_same(variable_geometry_prediction(operators[j],pars[j],node),blocks["signal"][:,j])
    # Deliberately displaced truth, same integrated diffuse flux and size/index.
    # No changing the fit mask, starting geometry or catalogue stratum.
    shifted=np.array(node,float)+np.array([3.,4.,.08,-20.])
    if not .25<shifted[2]<.95:
        raise ValueError("Shifted truth q outside experiment bounds")
    result={}
    for name,gtrue in (("reference",np.asarray(node,float)),("shifted",shifted)):
        truth=np.asarray(pars,float).copy()
        truth[:,0]*=node[2]/gtrue[2]
        if name=="reference":
            signal=injected
        else:
            rr,_=ellipse(e,n,gtrue)
            grid=np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
            signal=[fftconvolve(np.interp(rr,grid,sersic_intensity(grid,*truth[j])),kernels[b],mode="same")
                    for j,b in enumerate(FIT_BANDS)]
        # Same local median procedure as 06a; no truth subtraction in fit.
        measured=[tile_sky(v+im,sky,xx,yy,e,n) for v,im in zip(backgrounds,signal)]
        if any(v is None for v in measured):
            raise ValueError("Frozen sky support changed")
        for j in range(2):
            assert_same(measured[j]["tile_ids"],local[j]["tile_ids"],exact=True)
            if name=="reference":
                assert_same(measured[j]["means"],local[j]["means"])
        means=np.column_stack([group_mean(v,groups,counts) for v in signal])
        for j in range(2):
            assert_same(means[:,j],variable_geometry_prediction(operators[j],truth[j],gtrue))
        if name=="reference":
            assert_same(means,blocks["signal"])
        offsets=np.array([v["offset"] for v in measured])
        data=blocks["blank"]+means-offsets
        np.testing.assert_allclose([total(*v,gtrue[2],area) for v in truth],truthflux,rtol=1e-10,atol=1e-10)
        fits={}
        for free in (False,True):
            mode="free" if free else "fixed"
            fit=fit_variable_geometry(data,sigma,operators,None,np.array([.015,45.,1.,.028,45.,1.]),
                                      node,counts,flags,area,free,separable=True)
            fit["recovery_status"]="INTERIOR_FULL_RANK" if fit["status"]=="DIAGNOSTIC_NOT_ADOPTED" else fit["status"]
            if fit["recovery_status"]=="INTERIOR_FULL_RANK":
                pp=np.asarray(fit["parameters"]);gn=np.asarray(fit["geometry_node"])
                dm=-2.5*np.log10(np.asarray(fit["galaxy_total_nMgy"])/truthflux)
                dc=float(dm[0]-dm[1]);dre=pp[:,1]/truth[:,1]-1;dn=pp[:,2]-truth[:,2]
                dg=gn-gtrue;dg[3]=(dg[3]+90)%180-90
                fit.update(delta_magnitude=dm,delta_color_gr=dc,relative_re_error=dre,delta_n=dn,
                           signed_geometry_error=dg,center_error_arcsec=float(np.hypot(*dg[:2])),
                           joint_engineering_pass=bool(np.all(abs(dm)<=.10) and abs(dc)<=.05 and
                                                       np.all(abs(dre)<=.10) and np.all(abs(dn)<=.15)))
                if name=="reference" and prior["profile_positive"]["recovery_status"]=="INTERIOR_FULL_RANK":
                    fit["paired_delta_magnitude_vs_06a"]=dm-prior["profile_positive"]["delta_magnitude"]
            fits[mode]=fit
        result[name]=dict(truth_geometry=gtrue,truth_parameters=truth,truth_total_nMgy=truthflux,
                          block_injected_mean_nMgy_pix=means,local_sky=measured,fits=fits)
    return result


def geom_recovery_self_test():
    from benchmark_bk5n_joint_scene import native_geometry_adjoint,variable_geometry_prediction,fit_variable_geometry
    yy,xx=np.indices((61,63),dtype=float)
    e=(xx-31)*.8;n=(yy-30)*.8
    use=(np.hypot(e,n)<17)&((xx+yy)%7!=0)
    # Native disjoint four-pixel blocks for a small synthetic oracle.
    u,inv=np.unique(np.column_stack((xx[use].astype(int)//4,yy[use].astype(int)//4)),axis=0,return_inverse=True)
    groups=np.full(use.shape,-1,int);groups[use]=inv
    counts=np.bincount(inv)
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    op=native_geometry_adjoint(groups,counts,k,e,n)
    truth=np.array([1.3,-.9,.61,33.]);p=np.array([[.018,12.,.7],[.032,12.,.7]])
    data=np.column_stack([variable_geometry_prediction(op,v,truth) for v in p])
    fit=fit_variable_geometry(data,np.full_like(data,.0005),[op,op],None,p.ravel(),[0.,0.,.7,20.],
                              counts,np.zeros(len(counts),bool),.8**2,True,separable=True)
    assert fit["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(fit["geometry_node"],truth,rtol=1e-4,atol=1e-4)
    np.testing.assert_allclose(fit["parameters"],p,rtol=1e-4,atol=1e-7)
    return True


# RECOVERY-13a: fresh truth shapes on the nine previously screened native
# sites. This is a joint-engineering test, NOT blind field validation.
Z12_SHA="4f7ed1c82d0367a921d94dfc64781d1f3ff3d7fe2103e6ca97c0d735a59ef3e9"
TOTAL13_PARENT_SHA="82e303ff375228c8e91a6bde8de4f5e17a6f17a9cb681ac8070b8b76ab50cd41"
RECOVERY13_CASES=("shifted_sersic","band_gradient","asymmetric_envelope")
RECOVERY13A_SHA="9505ded7c5d2088fd2da143d50bfd90b89438e2b6fedd42c092dd7dc23d4ccf6"


def recovery13_groups(keep,xx,yy,ivar,e,n,kernels,area,*,fine=None,partition=None):
    from benchmark_bk5n_joint_scene import make_groups,group_mean,native_geometry_adjoint
    if fine is None:
        # External sky: full native 64-pixel groups with >=50% occupancy.
        ids,inv=np.unique(np.column_stack((xx[keep]//TILE,yy[keep]//TILE)),axis=0,return_inverse=True)
        cc=np.bincount(inv)
        selected=cc[inv]>=.5*TILE*TILE
        m=keep.copy();m[keep]=selected
        keys,groups,counts=make_groups(m,np.zeros_like(m),np.zeros_like(m),(int(xx[0,0]),int(yy[0,0])))
    else:
        keys,groups,counts=make_groups(keep,fine,partition,(int(xx[0,0]),int(yy[0,0])))
    m=groups>=0
    if len(counts)<12:
        return None
    variance=np.column_stack([np.bincount(groups[m],weights=1./v[m],minlength=len(counts))/counts**2 for v in ivar])
    X=np.column_stack((np.ones(len(counts)),group_mean(e,groups,counts)/100.,group_mean(n,groups,counts)/100.))
    ops=[native_geometry_adjoint(groups,counts,kernels[b],e,n) for b in FIT_BANDS]
    return keys,groups,counts,variance,X,ops


def recovery13_truth(label,e,n,node,area,kernels):
    # Independent direct analytic sampling, not the fitting interpolation.
    g=np.asarray(node,float)+np.array([2.5,-3.,-.06,17.])
    if label=="band_gradient":
        g=np.asarray(node,float)+np.array([-3.5,2.,.06,-13.])
    if label=="asymmetric_envelope":
        g=np.asarray(node,float)+np.array([4.,3.,-.08,23.])
    shapes={"shifted_sersic":([21.,24.],[.82,.73],[17.2,16.55]),
            "band_gradient":([33.,25.],[1.12,.62],[17.7,16.9]),
            "asymmetric_envelope":([23.,28.],[.65,.85],[17.4,16.65])}
    re,ind,mag=shapes[label];F=10**((22.5-np.array(mag))/2.5)
    rr,_=ellipse(e,n,g)
    # Odd angular modulation integrates to zero on every complete ellipse.
    pa=np.deg2rad(g[3]);u=(e-g[0])*np.sin(pa)+(n-g[1])*np.cos(pa)
    v=((e-g[0])*np.cos(pa)-(n-g[1])*np.sin(pa))/g[2]
    theta=np.arctan2(v,u)
    intrinsic=[]
    outer=np.array([.18,.10]) if label=="asymmetric_envelope" else np.zeros(2)
    for j in range(2):
        p=[F[j]*(1-outer[j])/total(1.,re[j],ind[j],g[2],area),re[j],ind[j]]
        model=sersic_intensity(rr,*p)
        if label=="asymmetric_envelope":
            model=model*(1.+[.30,.18][j]*np.cos(theta-.7))
            model+=sersic_intensity(rr,F[j]*outer[j]/total(1.,52.,1.,g[2],area),52.,1.)
        intrinsic.append(model)
    signal=np.stack([fftconvolve(v,kernels[b],mode="same") for v,b in zip(intrinsic,FIT_BANDS)],axis=-1)
    return dict(geometry=g,total_flux=F,inner_re=re,inner_n=ind,outer_fraction=outer,signal=signal)


def recovery13_score(estimate,truth):
    estimate=np.asarray(estimate,float);truth=np.asarray(truth,float)
    if not np.isfinite(estimate).all() or not np.isfinite(truth).all() or np.any(truth<=0):
        raise ValueError("Invalid recovery score")
    dm=-2.5*np.log10(estimate/truth) if np.all(estimate>0) else None
    return dict(estimate_nMgy=estimate,truth_nMgy=truth,relative_error=estimate/truth-1.,
                delta_mag=dm,delta_color_gr=float(dm[0]-dm[1]) if dm is not None else None,
                flux_color_pass=bool(dm is not None and np.all(abs(dm)<=.10) and abs(dm[0]-dm[1])<=.05))


def recovery13b_decompose(L,F,keep,truth,model,background,sky,compact_residual,true_cum,restored):
    """Exact fixed-estimator cumulative error partition, not a covariance model."""
    raw=L@background[keep]
    sky_sub=-L@np.broadcast_to(np.asarray(sky),background.shape)[keep]
    compact=L@compact_residual[keep]
    transfer=L@truth[keep]+np.array([truth[m].sum(axis=0) for m in F])-true_cum
    fallback=np.array([(model[m]-truth[m]).sum(axis=0) for m in F])
    reconstructed=raw+sky_sub+compact+transfer+fallback
    error=restored-true_cum
    np.testing.assert_allclose(reconstructed,error,rtol=1e-10,atol=1e-8)
    return dict(raw_field_nMgy=raw,sky_subtraction_nMgy=sky_sub,
                residual_field_nMgy=raw+sky_sub,compact_residual_nMgy=compact,
                truth_donor_transfer_nMgy=transfer,fallback_model_bias_nMgy=fallback,
                sum_nMgy=reconstructed,error_nMgy=error,closure_max_nMgy=float(np.max(abs(reconstructed-error))))


def recovery13b_self_test():
    keep=np.array([[True,False],[True,False]])
    truth=np.array([[[1.,2.],[3.,5.]],[[7.,11.],[13.,17.]]])
    model=truth+2.
    background=np.ones_like(truth)*3.
    sky=np.array([2.,4.])
    compact=np.ones_like(truth)*.5
    L=np.array([[2.,0.],[2.,1.]])
    F=[np.zeros_like(keep),np.array([[False,False],[False,True]])]
    true_cum=np.array([truth[0].sum(axis=0),truth.sum(axis=(0,1))])
    restored=L@(truth+background-sky+compact)[keep]+np.array([model[m].sum(axis=0) for m in F])
    v=recovery13b_decompose(L,F,keep,truth,model,background,sky,compact,true_cum,restored)
    np.testing.assert_allclose(v["truth_donor_transfer_nMgy"],[[-2.,-3.],[-2.,-3.]])
    np.testing.assert_allclose(v["fallback_model_bias_nMgy"],[[0.,0.],[2.,2.]])
    np.testing.assert_allclose(v["residual_field_nMgy"],[[2.,-2.],[3.,-3.]])
    np.testing.assert_allclose(v["compact_residual_nMgy"],[[1.,1.],[1.5,1.5]])
    return True


RECOVERY13B_SHA="2d693a896128038f0b7cc55fac07540d9323da94d73db6814be04028d21512bb"


def recovery13c_sky(X,y,sigma,quadrants,hull):
    """External-only conditional sky fits, four spatial holdouts, no truth selection."""
    X=np.asarray(X,float);y=np.asarray(y,float);sigma=np.asarray(sigma,float)
    quadrants=np.asarray(quadrants,int)
    if (X.shape!=(len(y),3) or sigma.shape!=y.shape or y.ndim!=2 or y.shape[1]!=2
        or quadrants.shape!=(len(y),) or not np.isfinite(X).all() or not np.isfinite(y).all()
        or not np.isfinite(sigma).all() or np.any(sigma<=0)):
        raise ValueError("Invalid external sky design")
    counts=np.bincount(quadrants,minlength=4)
    if len(counts)!=4:raise ValueError("Invalid sky quadrants")
    result=dict(quadrant_counts=counts,full_target_hull=bool(hull),models={})
    for name,p in (("constant",1),("plane",3)):
        if counts.min()<4 or (p==3 and not hull):
            result["models"][name]=dict(status="BLOCKED_SPATIAL_SUPPORT")
            continue
        def fit(m):
            A=X[m,:p]
            if np.linalg.matrix_rank(A)!=p:return None
            co=np.zeros((3,2))
            for j in range(2):
                Aw=A/sigma[m,j,None];yw=y[m,j]/sigma[m,j]
                if np.linalg.cond(Aw)>1e4:return None
                start=np.linalg.lstsq(Aw,yw,rcond=None)[0]
                f=least_squares(lambda v:Aw@v-yw,start,loss="soft_l1",f_scale=2.,
                                max_nfev=150,ftol=1e-10,xtol=1e-10,gtol=1e-10)
                if not f.success or not np.isfinite(f.x).all():return None
                co[:p,j]=f.x
            return co
        full=fit(np.ones(len(y),bool));fold=[]
        for q in range(4):
            test=quadrants==q; co=fit(~test)
            if co is None:break
            residual=y[test]-X[test]@co
            fold.append(dict(quadrant=q,coefficients=co,mae=np.mean(abs(residual),axis=0),
                             signed_mean=residual.mean(axis=0)))
        if full is None or len(fold)!=4:
            result["models"][name]=dict(status="BLOCKED_SKY_FIT");continue
        result["models"][name]=dict(status="DIAGNOSTIC_NOT_ADOPTED",coefficients=full,folds=fold,
            equal_quadrant_mae=np.mean([v["mae"] for v in fold],axis=0))
    return result


def recovery13c_self_test():
    e,n=np.meshgrid(np.array([-3.,-2.,1.,2.]),np.array([-2.,-1.,2.,3.]))
    X=np.column_stack((np.ones(e.size),e.ravel(),n.ravel()))
    q=(X[:,1]>=0).astype(int)+2*(X[:,2]>=0).astype(int)
    co=np.array([[.2,-.3],[.03,.04],[-.05,.02]])
    v=recovery13c_sky(X,X@co,np.ones((len(X),2))*.01,q,True)
    np.testing.assert_allclose(v["models"]["plane"]["coefficients"],co,atol=1e-12)
    np.testing.assert_allclose(v["models"]["plane"]["equal_quadrant_mae"],0.,atol=1e-12)
    assert np.all(v["models"]["constant"]["equal_quadrant_mae"]>0.)
    assert recovery13c_sky(X,X@co,np.ones((len(X),2)),q,False)["models"]["plane"]["status"]=="BLOCKED_SPATIAL_SUPPORT"
    return True


RECOVERY13C_SHA="35ca5e5bc246d7b47ee9b041a975af9dfa0b79eadad745b7a43947108e27d497"


def recovery13d_mask_stress(ring,geom,keep,fine,partition,area,background,sky,compact,truth,model,corrected,true_cum,baseline):
    """Fixed-scene source-neighborhood intervention; no causal sky attribution."""
    from scipy.ndimage import distance_transform_edt
    nr=len(true_cum)
    distance=distance_transform_edt(~partition,sampling=np.sqrt(area)) if partition.any() else np.full(geom.shape,np.inf)
    field=background-np.asarray(sky)
    def sums(image,mask):
        return np.column_stack([np.bincount(ring[mask],weights=image[...,j][mask],minlength=nr) for j in range(2)])
    def counts(mask):
        return np.bincount(ring[mask],minlength=nr)
    strata={"protected_core":keep&fine,"near_0_2":keep&~fine&(distance<=2.),
            "near_2_5":keep&~fine&(distance>2.)&(distance<=5.),"far_gt5":keep&~fine&(distance>5.)}
    stratum={k:dict(ring_count=counts(m),field_ring_nMgy=sums(field,m),
                   absolute_field_ring_nMgy=sums(abs(field),m)) for k,m in strata.items()}
    np.testing.assert_array_equal(sum(v["ring_count"] for v in stratum.values()),counts(keep))
    np.testing.assert_allclose(sum(v["field_ring_nMgy"] for v in stratum.values()),sums(field,keep),atol=1e-8,rtol=1e-10)
    base=np.cumsum(sums(corrected,keep)+sums(model,geom&~keep),axis=0)
    np.testing.assert_allclose(base,baseline,atol=1e-8,rtol=1e-10)
    out=dict(strata=stratum,baseline_ring_count=counts(keep),geometric_ring_count=counts(geom),candidates={})
    for width in (2.,5.):
        removed=keep&~fine&(distance<=width)
        retain=keep&~removed
        cov=counts(retain)/np.maximum(counts(geom),1)
        alt=np.cumsum(sums(corrected,retain)+sums(model,geom&~retain),axis=0)
        terms=dict(removed_field_nMgy=-np.cumsum(sums(field,removed),axis=0),
                   removed_compact_nMgy=-np.cumsum(sums(compact,removed),axis=0),
                   new_model_error_nMgy=np.cumsum(sums(model-truth,removed),axis=0))
        delta=sum(terms.values())
        np.testing.assert_allclose(alt-base,delta,atol=1e-8,rtol=1e-10)
        ok=bool(np.all(cov[counts(geom)>0]>=.30))
        out["candidates"][str(width)]=dict(status="DIAGNOSTIC_NOT_ADOPTED" if ok else "BLOCKED_RING_SUPPORT",
            removed_ring_count=counts(removed),retained_ring_count=counts(retain),ring_coverage=cov,
            retained_sha256=native_boolean_mask_sha256(retain),delta_nMgy=delta,terms=terms,
            restored_cumulative_nMgy=alt,
            finite_aperture_scores={str(cut):recovery13_score(alt[i],true_cum[i]) for i,cut in ((6,60.),(7,75.))} if ok else {})
    return out


def recovery13d_self_test():
    yy,xx=np.indices((33,33));ring=np.minimum(np.maximum(abs(xx-16),abs(yy-16))//2,7)
    geom=np.ones_like(ring,bool);fine=(ring==0)
    partition=(xx==24)&(yy==16);keep=geom&~partition
    truth=np.stack((np.ones_like(xx,dtype=float),2.*np.ones_like(xx)),axis=-1)
    model=truth.copy();sky=np.array([.1,.2])
    background=np.broadcast_to(sky,truth.shape).copy()
    background[16,25]+=[3.,4.]
    compact=np.zeros_like(truth);corrected=truth+background-sky
    def cum(v):
        return np.cumsum(np.column_stack([np.bincount(ring.ravel(),weights=v[...,j].ravel(),minlength=8) for j in range(2)]),axis=0)
    base=corrected.copy();base[~keep]=model[~keep]
    out=recovery13d_mask_stress(ring,geom,keep,fine,partition,1.,background,sky,compact,truth,model,corrected,cum(truth),cum(base))
    for v in out["candidates"].values():
        assert v["status"]=="DIAGNOSTIC_NOT_ADOPTED"
        np.testing.assert_allclose(v["delta_nMgy"][-1],[-3.,-4.],atol=1e-10)
        assert v["finite_aperture_scores"]["75.0"]["flux_color_pass"]
    return True


RECOVERY13D_SHA="57f1ae473199a46e56e695715e6448f34419d41bfc9f893289b0f4fc858cf6ac"


def recovery13e_moments(site_errors,held):
    """Leave-site-out uncentered ring-error second moments; equal site weights."""
    if held not in site_errors or len(site_errors)<3:raise ValueError("Insufficient site cohort")
    T=np.kron(np.tril(np.ones((8,8))),np.eye(2))
    D=np.kron(np.eye(8)-np.eye(8,k=-1),np.eye(2))
    training=[]
    for site,errors in sorted(site_errors.items()):
        if site==held:continue
        E=np.asarray(errors,float)
        if E.ndim!=3 or E.shape[1:]!=(8,2) or not np.isfinite(E).all() or len(E)==0:
            raise ValueError("Invalid training errors")
        R=E.reshape(-1,16)@D.T
        training.append(dict(site=list(site),n_cases=len(R),ring_second_moment=R.T@R/len(R)))
    M=np.mean([v["ring_second_moment"] for v in training],axis=0)
    if np.any(np.diag(M)<=0):raise ValueError("Degenerate empirical second moment")
    candidates={}
    for shrink in (.5,1.):
        S=(1-shrink)*M+shrink*np.diag(np.diag(M))
        C=T@S@T.T
        np.linalg.cholesky(C)
        np.testing.assert_allclose(D@C@D.T,S,rtol=1e-10,atol=1e-8)
        candidates[str(shrink)]=dict(ring_second_moment=S,cumulative_second_moment=C)
    return dict(held_site=list(held),training=training,raw_ring_second_moment=M,candidates=candidates)


def recovery13e_self_test():
    a=("a",1,2);b=("a",3,4);c=("b",5,6)
    u=np.arange(1.,17.).reshape(8,2)
    errors={a:[100*u],b:[u,2*u],c:[3*u]}
    r=recovery13e_moments(errors,a)
    errors[a]=[-999*u]
    t=recovery13e_moments(errors,a)
    np.testing.assert_array_equal(r["raw_ring_second_moment"],t["raw_ring_second_moment"])
    z=np.diff(u,axis=0,prepend=np.zeros((1,2))).ravel()
    np.testing.assert_allclose(r["raw_ring_second_moment"],5.75*np.outer(z,z),atol=1e-12)
    assert [v["n_cases"] for v in r["training"]]==[2,1]
    return True


RECOVERY13E_SHA="8805aee2b7626d6679e242fa2b884097f4659d67ee6e1f74a5639be71e09cbec"


def recovery13f_score_response(predict,z,y,sig,profile,linear,steps):
    """Implicit response of the actual profiled joint soft-L1 score.

    Parameter order: six log Sersic, two compact fluxes, two scaled
    constant skies, two center offsets, q, PA offset. The linear design
    is in the original group-data units. No inverse-GN shortcut.
    """
    z=np.asarray(z,float);y=np.asarray(y,float);sig=np.asarray(sig,float)
    nt=len(profile);n=len(z);linear=np.asarray(linear,float)
    if n!=14 or linear.shape!=(len(y),n) or y.shape!=sig.shape or np.any(sig<=0):
        raise ValueError("Invalid RECOVERY-13f score design")
    nonlinear=(0,1,2,3,4,5,10,11,12,13)
    mu=np.asarray(predict(z),float)
    def active(v):
        a=np.ones(len(y),bool)
        a[:2*nt]=(~profile[:,None]|((v-y)[:2*nt].reshape(nt,2)>0)).ravel()
        return a
    act=active(mu)
    r=np.where(act,(mu-y)/sig,0.)
    rt=r[:2*nt].reshape(nt,2)
    h=np.sqrt(1.+np.sum(rt**2,axis=1)/4.)
    w=r.copy();w[:2*nt]=(rt/h[:,None]).ravel()
    w[2*nt:]/=np.sqrt(1.+r[2*nt:]**2/4.)
    Dt=np.eye(2)[None,:,:]/h[:,None,None]-rt[:,:,None]*rt[:,None,:]/(4*h[:,None,None]**3)
    de=(1.+r[2*nt:]**2/4.)**(-1.5)
    contraction=w*act/sig
    def calculate(step):
        J=linear.copy();curv=np.zeros((n,n));switches=0
        plus={};minus={}
        def evaluate(d):
            nonlocal switches
            v=predict(z+d)
            switches+=int(np.sum(active(v)!=act))
            return v-mu
        for i in nonlinear:
            d=np.zeros(n);d[i]=step[i]
            plus[i]=evaluate(d);minus[i]=evaluate(-d)
            J[:,i]=(plus[i]-minus[i])/(2*step[i])
            curv[i,i]=contraction@(plus[i]+minus[i])/step[i]**2
        for ii,i in enumerate(nonlinear):
            for j in nonlinear[ii+1:]:
                d=np.zeros(n);d[i]=step[i];d[j]=step[j]
                u=evaluate(d)+evaluate(-d)
                d[j]*=-1
                v=evaluate(d)+evaluate(-d)
                curv[i,j]=curv[j,i]=contraction@(u-v)/(4*step[i]*step[j])
        # Linear compact/sky perturbations can also switch the profiled set.
        for i in (6,7,8,9):
            switches+=int(np.sum(active(mu+linear[:,i]*step[i])!=act)
                          +np.sum(active(mu-linear[:,i]*step[i])!=act))
        Js=J*act[:,None]/sig[:,None]
        Q=np.empty((n,len(y)))
        Q[:,:2*nt]=np.einsum("nik,nij->nkj",Js[:2*nt].reshape(nt,2,n),Dt).transpose(1,0,2).reshape(n,2*nt)
        Q[:,2*nt:]=Js[2*nt:].T*de
        Q*=act[None,:]/sig[None,:]
        H=Q@J+curv
        return H,Q,Js.T@w,J,switches
    a=calculate(np.asarray(steps));b=calculate(np.asarray(steps)*.5)
    H,Q,score,J,switches=b
    scale=np.sqrt(np.maximum(abs(np.diag(H)),1e-30))
    norm=H/scale[:,None]/scale[None,:];sym=(norm+norm.T)/2
    eigen=np.linalg.eigvalsh(sym)
    rel=float(np.linalg.norm((a[0]-H)/scale[:,None]/scale[None,:])/max(np.linalg.norm(sym),1e-30))
    asym=float(np.linalg.norm(norm-norm.T)/max(np.linalg.norm(sym),1e-30))
    info=dict(hessian_scaled_eigenvalues=eigen,relative_hessian_step_change=rel,
              relative_hessian_asymmetry=asym,active_switch_count=a[4]+switches,
              active_target_rows=act[:2*nt].reshape(nt,2).sum(axis=0),
              step=np.asarray(steps)*.5)
    if eigen[0]<=0 or eigen[-1]/eigen[0]>1e10 or asym>1e-8 or rel>.02 or a[4]+switches:
        return dict(status="BLOCKED_SCORE_HESSIAN",**info)
    H=(H+H.T)/2
    newton=np.linalg.solve(H,score)
    # Dimensionless stationarity on natural parameter scales.
    natural=np.array([1.]*6+[10.,10.,1.,1.,5.,5.,.1,15.])
    info["max_scaled_newton_step"]=float(np.max(abs(newton/natural)))
    if info["max_scaled_newton_step"]>1e-3:
        return dict(status="BLOCKED_SCORE_STATIONARITY",**info)
    A=np.linalg.solve(H,Q)
    return dict(status="CONDITIONAL_SCORE_RESPONSE",influence=A,hessian=H,score_data_response=Q,
                parameters_scaled=z,**info)


def recovery13f_self_test():
    from benchmark_bk5n_joint_scene import aperture_covariance_propagation,total10b_self_test
    rng=np.random.default_rng(1306)
    # Full-rank affine two-band problem with residual zero; the true implicit
    # derivative is the ordinary weighted linear inverse, including external rows.
    X=rng.normal(size=(48,14));z=rng.normal(size=14);sig=rng.uniform(.5,2.,48)
    lin=np.zeros_like(X);lin[:,6:10]=X[:,6:10]
    v=recovery13f_score_response(lambda t:X@t,z,X@z,sig,np.zeros(16,bool),lin,np.full(14,1e-3))
    assert v["status"]=="CONDITIONAL_SCORE_RESPONSE"
    oracle=np.linalg.solve((X/sig[:,None]).T@(X/sig[:,None]),(X/sig[:,None]**2).T)
    np.testing.assert_allclose(v["influence"],oracle,rtol=1e-8,atol=1e-9)
    # Nonzero residual and a nonlinear prediction. Compare the implicit
    # response with a fresh fit to perturbed observations.
    N=rng.normal(size=48)*.3
    def prediction(t):
        return X@t+N*t[0]**2
    obs=prediction(z)+rng.normal(size=48)*.25
    profile=np.zeros(16,bool);profile[::3]=True
    def residual(t,obs):
        r=(prediction(t)-obs)/sig
        rt=r[:32].reshape(16,2).copy()
        rt[profile]=np.maximum(rt[profile],0.)
        h=np.sqrt(1.+np.sum(rt**2,axis=1)/4.)
        return np.r_[(rt*np.sqrt(2/(h+1))[:,None]).ravel(),
                     r[32:]*np.sqrt(2/(np.hypot(1.,r[32:]/2)+1))]
    def solve(obs,start):
        f=least_squares(lambda t:residual(t,obs),start,ftol=1e-13,xtol=1e-13,gtol=1e-13)
        assert f.success
        return f.x
    zz=solve(obs,z)
    v=recovery13f_score_response(prediction,zz,obs,sig,profile,lin,np.full(14,1e-5))
    assert v["status"]=="CONDITIONAL_SCORE_RESPONSE"
    direction=rng.normal(size=len(obs));h=1e-3
    observed=(solve(obs+h*direction,zz)-solve(obs-h*direction,zz))/(2*h)
    np.testing.assert_allclose(v["influence"]@direction,observed,rtol=3e-3,atol=2e-5)
    assert total10b_self_test()
    return True


def recovery13f_scene(fit,node,data,var,templates,profile,ops,external,noise,e,n,area,kernels,
                      groups,counts,sg,sc,sv,keep,geometry,comp,model,corrected,baseline,ivars):
    from benchmark_bk5n_joint_scene import (variable_geometry_prediction,restoration_weights,
        aperture_covariance_propagation,group_mean)
    if np.any(fit["active_or_near_bounds"]):
        return dict(status="BLOCKED_PARAMETER_BOUND")
    nt=len(counts);ns=len(sc)
    units=np.maximum(noise,1e-8)
    g=np.asarray(fit["geometry_node"])
    z=np.r_[np.log(np.asarray(fit["parameters"])).ravel(),fit["compact_flux_nMgy"],
            np.asarray(fit["sky_coefficients_nMgy_pix"])[:,0]/units,
            g[0]-node[0],g[1]-node[1],g[2],(g[3]-node[3]+90)%180-90]
    steps=np.array([.0002]*6+[.01,.01,.0002,.0002,.005,.005,.0001,.01])
    def geom(t):
        return np.array([node[0]+t[10],node[1]+t[11],t[12],node[3]+t[13]])
    y=np.concatenate([data.ravel()]+[external[b]["data"] for b in FIT_BANDS])
    sig=np.concatenate([np.sqrt(var+noise[None,:]**2).ravel()]+[np.sqrt(sv[:,j]+noise[j]**2) for j in range(2)])
    formal=np.r_[var.ravel(),sv[:,0],sv[:,1]]
    linear=np.zeros((len(y),14))
    for j in range(2):
        linear[j:2*nt:2,6+j]=templates[:,j]
        linear[j:2*nt:2,8+j]=units[j]
        linear[2*nt+j*ns:2*nt+(j+1)*ns,8+j]=units[j]
    def predict(t):
        p=np.exp(t[:6].reshape(2,3));gn=geom(t)
        gal=np.column_stack([variable_geometry_prediction(ops[j],p[j],gn) for j in range(2)])
        ext=[variable_geometry_prediction(external[b]["geometry_operators"][0],p[j],gn)
             for j,b in enumerate(FIT_BANDS)]
        return np.concatenate([gal.ravel()]+ext)+linear@t
    expected=np.concatenate([(np.asarray(fit["target_galaxy_mean_nMgy_pix"])+fit["target_compact_mean_nMgy_pix"]+
                   fit["target_sky_mean_nMgy_pix"]).ravel()]+
                  [np.asarray(fit["external"][b]["galaxy_mean_nMgy_pix"])+fit["external"][b]["sky_mean_nMgy_pix"]
                    for b in FIT_BANDS])
    np.testing.assert_allclose(predict(z),expected,rtol=1e-10,atol=1e-12)
    out=recovery13f_score_response(predict,z,y,sig,profile,linear,steps)
    if out["status"]!="CONDITIONAL_SCORE_RESPONSE":return out
    # Model-only restoration: freeze measured aperture, keep and fallback masks.
    # Geometry is still fitted and its derivative changes the fallback model.
    L,F=restoration_weights(geometry,keep,"model")
    V=np.asarray(baseline["donor_white_covariance_nMgy2"])
    B=np.zeros((16,14));W=np.zeros((16,len(y)))
    gid=groups[keep]
    if np.any(gid<0) or np.any((groups>=0)&(sg>=0)):raise ValueError("Overlapping fit groups")
    def fallback(t):
        rr,_=ellipse(e,n,geom(t));nodes=np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
        p=np.exp(t[:6].reshape(2,3))
        im=np.stack([fftconvolve(np.interp(rr,nodes,sersic_intensity(nodes,*p[j])),kernels[b],mode="same")
                     for j,b in enumerate(FIT_BANDS)],axis=-1)
        return np.array([im[m].sum(axis=0) for m in F]).ravel()
    np.testing.assert_allclose(fallback(z),np.array([model[m].sum(axis=0) for m in F]).ravel(),rtol=1e-10,atol=1e-9)
    deriv=[]
    for step in (steps,steps*.5):
        H=np.zeros_like(B)
        for k in (0,1,2,3,4,5,10,11,12,13):
            d=np.zeros(14);d[k]=step[k]
            H[:,k]=(fallback(z+d)-fallback(z-d))/(2*step[k])
        deriv.append(H)
    drel=float(np.linalg.norm(deriv[0]-deriv[1])/max(np.linalg.norm(deriv[1]),1e-30))
    out["relative_fallback_step_change"]=drel
    if drel>.02:
        out["status"]="BLOCKED_FALLBACK_DERIVATIVE"
        return out
    for j in range(2):
        B[j::2,6+j]=L@comp[...,j][keep]
        B[j::2,8+j]=L.sum(axis=1)*units[j]
        vv=1./ivars[j][keep]
        for i in range(len(L)):
            W[2*i+j,j:2*nt:2]=np.bincount(gid,weights=L[i]*vv,minlength=nt)/counts
    B-=deriv[1]
    result=aperture_covariance_propagation(V,W,formal,out["influence"],B,np.zeros_like(W),{})
    out.update(status="CONDITIONAL_MODEL_WHITE_COVARIANCE",effective_subtraction_jacobian=B,
               fallback_jacobian=deriv[1],group_formal_variance=formal,raw_fit_white_cross=W,
               covariance=result)
    return out


RECOVERY13F_SHA="ecf99ce98dfaded557e09f938acc0ade7c67291934ee4066d2e9702da001959f"


def recovery13g_group_hypotheses(pos,band,noise):
    """Same predeclared group-offset stresses as TOTAL-10b, not calibrated."""
    from scipy.spatial.distance import cdist
    pos=np.asarray(pos,float);band=np.asarray(band,int);noise=np.asarray(noise,float)
    if (pos.shape!=(len(band),2) or not np.isfinite(pos).all()
        or noise.shape!=(2,) or not np.isfinite(noise).all() or np.any(noise<0)
        or np.any((band<0)|(band>1))):
        raise ValueError("Invalid coherent group design")
    same=band[:,None]==band[None,:]
    amplitude=noise[band,None]*noise[band][None,:]
    spatial=np.exp(-cdist(pos,pos)/33.536)
    return {"white_plus_group_independent":np.diag(noise[band]**2),
            "white_plus_exp33p5_rho0":amplitude*spatial*same,
            "white_plus_exp33p5_rho0p7":amplitude*spatial*np.where(same,1.,.7)}


def recovery13g_self_test():
    from benchmark_bk5n_joint_scene import aperture_covariance_propagation
    pos=np.array([[0.,0.],[0.,0.],[30.,0.],[30.,0.]])
    band=np.array([0,1,0,1]);noise=np.array([.1,.2])
    K=recovery13g_group_hypotheses(pos,band,noise)
    A=np.array([[.4,.1,.2,.3]])
    B=np.array([[1.],[2.]])
    # Four group means over disjoint one-pixel groups; raw aperture overlaps
    # fitted data. Here D=identity and M is the exact raw aperture operator.
    M=np.array([[1.,0.,0.,0.],[1.,0.,1.,0.]])
    var=np.array([.2,.3,.4,.5])
    V=(M*var)@M.T;W=M*var
    out=aperture_covariance_propagation(V,W,var,A,B,M,K)
    J=M-B@A
    for name,k in K.items():
        np.testing.assert_allclose(np.diag(k),noise[band]**2,atol=1e-14)
        assert np.linalg.eigvalsh(k)[0]>=-1e-12
        np.testing.assert_allclose(out[name],J@(np.diag(var)+k)@J.T,atol=1e-12)
    return True


def recovery13g_scene(prior,baseline,groups,counts,sg,sc,var,sv,X,S,noise,keep,geometry,ivars,comp,
                      response,g,area,start,truth):
    from benchmark_bk5n_joint_scene import restoration_weights,aperture_covariance_propagation,growth_curve_gls
    if prior["status"]!="CONDITIONAL_MODEL_WHITE_COVARIANCE":
        return dict(status="BLOCKED_PARENT_RESPONSE",parent_status=prior["status"],growth_fits={})
    nt=len(counts);ns=len(sc)
    formal=np.concatenate([var.ravel(),sv[:,0],sv[:,1]])
    np.testing.assert_allclose(formal,prior["group_formal_variance"],rtol=1e-10,atol=1e-12)
    pos=np.vstack((np.repeat(X[:,1:]*100.,2,axis=0),S[:,1:]*100.,S[:,1:]*100.))
    band=np.r_[np.tile([0,1],nt),np.zeros(ns,int),np.ones(ns,int)]
    A=np.asarray(prior["influence"]);B=np.asarray(prior["effective_subtraction_jacobian"])
    np.testing.assert_allclose(np.asarray(prior["hessian"])@A,prior["score_data_response"],rtol=1e-8,atol=1e-9)
    L,F=restoration_weights(geometry,keep,"model")
    gid=groups[keep]
    if np.any(gid<0) or np.any((groups>=0)&(sg>=0)):
        raise ValueError("Overlapping fit groups")
    M=np.zeros((16,len(formal)));W=np.zeros_like(M)
    V=np.zeros((16,16));sub=np.zeros_like(B);units=np.maximum(noise,1e-8)
    for j in range(2):
        vv=1./ivars[j][keep]
        V[j::2,j::2]=(L*vv)@L.T
        sub[j::2,6+j]=L@comp[...,j][keep]
        sub[j::2,8+j]=L.sum(axis=1)*units[j]
        for i in range(len(L)):
            M[2*i+j,j:2*nt:2]=np.bincount(gid,weights=L[i],minlength=nt)
            W[2*i+j,j:2*nt:2]=np.bincount(gid,weights=L[i]*vv,minlength=nt)/counts
    np.testing.assert_allclose(M.sum(axis=1),L.sum(axis=1).repeat(2),rtol=0,atol=1e-8)
    np.testing.assert_allclose(V,baseline["donor_white_covariance_nMgy2"],rtol=1e-10,atol=1e-9)
    np.testing.assert_allclose(W,prior["raw_fit_white_cross"],rtol=1e-10,atol=1e-9)
    np.testing.assert_allclose(sub-np.asarray(prior["fallback_jacobian"]),B,rtol=1e-10,atol=1e-9)
    K=recovery13g_group_hypotheses(pos,band,noise)
    cov=aperture_covariance_propagation(V,W,formal,A,B,M,K)
    for name,value in prior["covariance"].items():
        np.testing.assert_allclose(cov[name],value,rtol=1e-10,atol=1e-9)
    response_group=M-B@A
    parameter_white=(A*formal)@A.T
    parameter_cov={"corrected_white":parameter_white}
    for name,k in K.items():
        parameter_cov[name]=parameter_white+A@k@A.T
    cum=np.asarray(baseline["restored_cumulative_nMgy"])
    true_cum=np.cumsum(truth["ring"],axis=0)
    err=cum-true_cum
    trials={}
    for name in ("corrected_white",*K):
        C=cov[name]
        sd=np.sqrt(np.diag(C)).reshape(8,2)
        case=dict(aperture_sigma_nMgy=sd,aperture_inside_sigma=abs(err)<=sd,
                  growth_fits={})
        for cutoff in (60.,75.):
            gf=growth_curve_gls(cum,C,response,g[2],area,cutoff,None,start)
            case["growth_fits"][str(cutoff)]=gf
            if gf["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                gf["truth_score"]=recovery13_score(gf["total_flux_nMgy"],truth["total"])
        trials[name]=case
    return dict(status="CONDITIONAL_COHERENT_STRESS",group_positions_arcsec=pos,group_band=band,
                noise_floor_nMgy_pix=noise,raw_group_operator=M,net_group_operator=response_group,
                covariance=cov,parameter_covariance=parameter_cov,growth_fits=trials)


RECOVERY13G_SHA="7878856e08fdaddeefd08f93163acf31c3a4de96dde7d9e1a3eef7d19636f2e6"


def recovery13h_gls_response(forward,p,g,y,C,ps,gs):
    """Fixed-weight GLS implicit derivative wrt observed flux and scene geometry."""
    from scipy.linalg import cholesky,solve_triangular
    p=np.asarray(p,float);g=np.asarray(g,float);y=np.asarray(y,float)
    L=cholesky(C,lower=True)
    def whiten(v):return solve_triangular(L,v,lower=True)
    def score(p,g,h):
        mu=forward(p,g)
        J=np.column_stack([(forward(p+d,g)-forward(p-d,g))/(2*h[i])
                           for i,d in enumerate(np.diag(h))])
        Jw=whiten(J)
        return Jw.T@whiten(mu-y),Jw
    def calculate(h,k):
        score0,Jw=score(p,g,h)
        H=np.column_stack([(score(p+d,g,h)[0]-score(p-d,g,h)[0])/(2*h[i])
                           for i,d in enumerate(np.diag(h))])
        U=np.column_stack([(score(p,g+d,h)[0]-score(p,g-d,h)[0])/(2*k[i])
                           for i,d in enumerate(np.diag(k))])
        Q=solve_triangular(L.T,Jw,lower=False).T
        return H,U,Q,score0
    a=calculate(ps,gs);H,U,Q,score0=calculate(ps*.5,gs*.5)
    scale=np.sqrt(np.maximum(abs(np.diag(H)),1e-30))
    norm=H/scale[:,None]/scale[None,:];sym=(norm+norm.T)/2
    eigen=np.linalg.eigvalsh(sym)
    asym=float(np.linalg.norm(norm-norm.T)/max(np.linalg.norm(sym),1e-30))
    rel=float(np.linalg.norm((a[0]-H)/scale[:,None]/scale[None,:])/max(np.linalg.norm(sym),1e-30))
    urel=float(np.linalg.norm((a[1]-U)/scale[:,None])/max(np.linalg.norm(U/scale[:,None]),1e-30))
    info=dict(hessian_scaled_eigenvalues=eigen,hessian_asymmetry=asym,
              hessian_step_change=rel,mixed_step_change=urel)
    if eigen[0]<=0 or eigen[-1]/eigen[0]>1e10 or asym>1e-3 or rel>.02 or urel>.02:
        return dict(status="BLOCKED_GLS_RESPONSE",**info)
    H=(H+H.T)/2
    stationarity=float(np.max(abs(np.linalg.solve(H,score0))))
    info["max_abs_newton_step"]=stationarity
    if stationarity>1e-3:return dict(status="BLOCKED_GLS_STATIONARITY",**info)
    return dict(status="CONDITIONAL_GLS_RESPONSE",hessian=H,score_flux_response=Q,score_geometry_derivative=U,
                flux_influence=np.linalg.solve(H,Q),geometry_influence=-np.linalg.solve(H,U),**info)


def recovery13h_self_test():
    rng=np.random.default_rng(1308)
    X=rng.normal(size=(16,6));Z=rng.normal(size=(16,4));p=rng.normal(size=6);g=rng.normal(size=4)
    V=rng.normal(size=(16,16));C=V@V.T+np.eye(16)
    fun=lambda p,g:X@p+Z@g
    out=recovery13h_gls_response(fun,p,g,fun(p,g),C,np.full(6,1e-4),np.full(4,1e-4))
    assert out["status"]=="CONDITIONAL_GLS_RESPONSE"
    oracle=np.linalg.solve(X.T@np.linalg.solve(C,X),X.T@np.linalg.inv(C))
    np.testing.assert_allclose(out["flux_influence"],oracle,rtol=1e-8,atol=1e-9)
    np.testing.assert_allclose(out["geometry_influence"],-oracle@Z,rtol=1e-8,atol=1e-9)
    # Nonlinear, nonzero residual: compare implicit response with direct refits.
    N=rng.normal(size=16)*.2
    fun=lambda p,g:X@p+Z@g+N*p[0]*g[0]+.1*N*p[1]**2
    y=fun(p,g)+rng.normal(size=16)*.1
    L=np.linalg.cholesky(C)
    def solve(y,g,start):
        f=least_squares(lambda v:np.linalg.solve(L,fun(v,g)-y),start,ftol=1e-13,gtol=1e-13,xtol=1e-13)
        assert f.success
        return f.x
    p=solve(y,g,p)
    out=recovery13h_gls_response(fun,p,g,y,C,np.full(6,1e-4),np.full(4,1e-4))
    assert out["status"]=="CONDITIONAL_GLS_RESPONSE"
    dy=rng.normal(size=16);dg=rng.normal(size=4);step=1e-3
    fd=(solve(y+step*dy,g+step*dg,p)-solve(y-step*dy,g-step*dg,p))/(2*step)
    np.testing.assert_allclose(out["flux_influence"]@dy+out["geometry_influence"]@dg,fd,rtol=.003,atol=2e-5)
    return True


def recovery13h_scene(prior,stress,baseline,g,area,ap_ops,gc,response,formal,pos,band,noise):
    from benchmark_bk5n_joint_scene import radialize_adjoint
    if stress["status"]!="CONDITIONAL_COHERENT_STRESS":
        return dict(status="BLOCKED_PARENT_RESPONSE",fits={})
    A=np.asarray(prior["influence"]);B=np.asarray(prior["effective_subtraction_jacobian"])
    W=np.asarray(prior["raw_fit_white_cross"]);M=np.asarray(stress["raw_group_operator"])
    N=M-B@A
    np.testing.assert_allclose(formal,prior["group_formal_variance"],rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose(pos,stress["group_positions_arcsec"],rtol=1e-10,atol=1e-12)
    np.testing.assert_array_equal(band,stress["group_band"])
    np.testing.assert_allclose(noise,stress["noise_floor_nMgy_pix"],rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose(N,stress["net_group_operator"],rtol=1e-10,atol=1e-9)
    K=recovery13g_group_hypotheses(pos,band,noise)
    U=A[10:14];white=np.asarray(prior["covariance"]["corrected_white"])
    cross0=(W-(B@A)*formal)@U.T
    geom0=(U*formal)@U.T
    cached={tuple(g):response}
    def responses(gn):
        key=tuple(gn)
        if key not in cached:
            rr=[]
            for op in ap_ops:
                nd,R=radialize_adjoint(op,gn)
                rr.append((nd,np.cumsum(R*gc[:,None],axis=0)))
            cached[key]=rr
        return cached[key]
    def forward(p,gn):
        pp=np.exp(p.reshape(2,3))
        return np.column_stack([R@sersic_intensity(nd,F/total(1.,re,nn,gn[2],area),re,nn)
                      for (nd,R),(F,re,nn) in zip(responses(gn),pp)]).ravel()
    fits={};joint={}
    for name,cases in stress["growth_fits"].items():
        C=np.asarray(stress["covariance"][name])
        cross=cross0 if name=="corrected_white" else cross0+N@K[name]@U.T
        G=geom0 if name=="corrected_white" else geom0+U@K[name]@U.T
        expected=white if name=="corrected_white" else white+N@K[name]@N.T
        np.testing.assert_allclose(C,expected,rtol=1e-10,atol=1e-9)
        np.testing.assert_allclose(G,np.asarray(stress["parameter_covariance"][name])[10:14,10:14],rtol=1e-10,atol=1e-9)
        joint[name]=dict(flux_geometry_cross=cross,geometry_covariance=G)
        fits[name]={}
        for cut,f in cases["growth_fits"].items():
            if f["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                fits[name][cut]=dict(status="BLOCKED_PARENT_GLS");continue
            m=14 if float(cut)==60. else 16
            p=np.log(np.asarray(f["parameters_total_re_n"])).ravel()
            y=np.asarray(baseline["restored_cumulative_nMgy"]).ravel()[:m]
            np.testing.assert_allclose(forward(p,g),np.asarray(f["predicted_cumulative_flux_nMgy"]).ravel(),rtol=1e-10,atol=1e-8)
            out=recovery13h_gls_response(lambda p,g:forward(p,g)[:m],p,g,y,C[:m,:m],
                     np.full(6,2e-4),np.array([.005,.005,.0001,.01]))
            fits[name][cut]=out
            if out["status"]!="CONDITIONAL_GLS_RESPONSE":continue
            D=out["flux_influence"];E=out["geometry_influence"]
            J=np.hstack((D,E));CJ=np.block([[C[:m,:m],cross[:m]],[cross[:m].T,G]])
            scale=np.sqrt(np.diag(CJ))
            if np.linalg.eigvalsh(CJ/scale[:,None]/scale[None,:])[0]<-1e-8:
                out["status"]="BLOCKED_JOINT_COVARIANCE";continue
            fixed=D@C[:m,:m]@D.T;geom=E@G@E.T;co=D@cross[:m]@E.T
            cov=J@CJ@J.T
            np.testing.assert_allclose(cov,fixed+geom+co+co.T,rtol=1e-9,atol=1e-10)
            cov=(cov+cov.T)/2
            if np.linalg.eigvalsh(cov)[0]<-1e-10:
                out["status"]="BLOCKED_GLS_COVARIANCE";continue
            # Magnitudes depend linearly on log total flux.
            mag=cov[np.ix_([0,3],[0,3])]*(2.5/np.log(10.))**2
            col=np.array([1.,-1.]);sd=np.sqrt(np.maximum(np.diag(mag),0.))
            cs=float(np.sqrt(max(col@mag@col,0.)))
            truth_score=f["truth_score"]
            out.update(status="CONDITIONAL_GEOMETRY_GLS_COVARIANCE",fixed_geometry_covariance=fixed,
                       geometry_term=geom,flux_geometry_cross_term=co,parameter_covariance=cov,
                       total_mag_covariance=mag,total_mag_sd=sd,total_color_sd=cs,
                       inside_sigma=np.abs(np.r_[truth_score["delta_mag"],truth_score["delta_color_gr"]])<=np.r_[sd,cs])
    return dict(status="CONDITIONAL_GEOMETRY_GLS_STRESS",joint=joint,fits=fits)


RECOVERY13H_SHA="461451e660500be82672e83cec5ad0f13262a38cc4ca22f2e769a7975f49f5bb"


def recovery13i_switch(L,F,L1,F1,retained,model0,model1):
    """Separate smooth model change from discrete donor reassignment."""
    def measure(weights,masks,model):
        return weights@retained+np.array([model[m].sum(axis=0) for m in masks])
    base=measure(L,F,model0)
    fixed=measure(L,F,model1)
    switched=measure(L1,F1,model1)
    smooth=fixed-base
    jump=switched-fixed
    np.testing.assert_allclose(switched-base,smooth+jump,atol=1e-9,rtol=1e-10)
    return dict(smooth_delta_nMgy=smooth,donor_switch_delta_nMgy=jump,
                total_delta_nMgy=switched-base,
                changed_weight_counts=np.count_nonzero(abs(L1-L)>1e-12,axis=1),
                fallback_xor_counts=np.array([np.count_nonzero(a^b) for a,b in zip(F,F1)]))


def recovery13i_self_test():
    L=np.array([[1.,0.],[1.,2.]])
    L1=np.array([[1.,0.],[2.,1.]])
    F=[np.array([False,False,False]),np.array([False,False,True])]
    F1=[F[0].copy(),np.array([False,True,False])]
    retained=np.array([[3.,6.],[5.,7.]])
    m0=np.array([[0.,0.],[2.,4.],[1.,3.]])
    m1=m0+1.
    out=recovery13i_switch(L,F,L1,F1,retained,m0,m1)
    np.testing.assert_allclose(out["smooth_delta_nMgy"],[[0.,0.],[1.,1.]])
    np.testing.assert_allclose(out["donor_switch_delta_nMgy"],[[0.,0.],[-1.,0.]])
    np.testing.assert_array_equal(out["changed_weight_counts"],[0,2])
    np.testing.assert_array_equal(out["fallback_xor_counts"],[0,2])
    return True


def recovery13i_scene(prior,stress,restoration,rad,e,n,g,p,area,kernels,geometry,keep,
                       corrected,model,comp,groups,counts,ivars,noise,true_ring):
    from benchmark_bk5n_joint_scene import (restoration_weights,restoration_geometry,
        aperture_covariance_propagation)
    if prior["status"]!="CONDITIONAL_MODEL_WHITE_COVARIANCE":
        return dict(status="BLOCKED_PARENT_RESPONSE",methods={},switches=[])
    if stress["status"]!="CONDITIONAL_COHERENT_STRESS":
        raise ValueError("Unexpected RECOVERY-13g parent")
    methods=("model","isophote_then_model","symmetry_then_model")
    weights={name:restoration_weights(geometry,keep,name) for name in methods}
    z=np.asarray(prior["parameters_scaled"])
    np.testing.assert_allclose(z[:6],np.log(p).ravel(),rtol=1e-10,atol=1e-12)
    A=np.asarray(prior["influence"]);v=np.asarray(prior["group_formal_variance"])
    pos=np.asarray(stress["group_positions_arcsec"]);band=np.asarray(stress["group_band"])
    K=recovery13g_group_hypotheses(pos,band,noise)
    nt=len(counts);gid=groups[keep]
    if np.any(gid<0):raise ValueError("Missing fit support")
    retained=corrected[keep];units=np.maximum(noise,1e-8)
    for name,(L,F) in weights.items():
        pred=L@retained+np.array([model[m].sum(axis=0) for m in F])
        np.testing.assert_allclose(pred,restoration[name]["restored_cumulative_nMgy"],rtol=1e-10,atol=1e-9)
    def render(t,gn):
        rr,_=ellipse(e,n,gn);nd=np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
        pp=np.exp(t[:6].reshape(2,3))
        return np.stack([fftconvolve(np.interp(rr,nd,sersic_intensity(nd,*pp[j])),kernels[b],mode="same")
                         for j,b in enumerate(FIT_BANDS)],axis=-1)
    def perturbed(d):
        return render(z+d,g+d[10:14])
    steps=np.asarray(prior["step"])*2.
    derivatives=[]
    for step in (steps,steps*.5):
        dH={name:np.zeros((16,14)) for name in methods}
        for k in (0,1,2,3,4,5,10,11,12,13):
            d=np.zeros(14);d[k]=step[k]
            plus=perturbed(d);minus=perturbed(-d)
            for name,(_,F) in weights.items():
                a=np.array([plus[m].sum(axis=0) for m in F]).ravel()
                b=np.array([minus[m].sum(axis=0) for m in F]).ravel()
                dH[name][:,k]=(a-b)/(2*step[k])
        derivatives.append(dH)
    out={}
    for name,(L,F) in weights.items():
        H=derivatives[1][name]
        rel=float(np.linalg.norm(derivatives[0][name]-H)/max(np.linalg.norm(H),1e-30))
        if rel>.02:
            out[name]=dict(status="BLOCKED_FALLBACK_DERIVATIVE",relative_step_change=rel)
            continue
        B=np.zeros((16,14));M=np.zeros((16,len(v)));W=np.zeros_like(M)
        V=np.zeros((16,16))
        for j in range(2):
            vv=1./ivars[j][keep]
            V[j::2,j::2]=(L*vv)@L.T
            B[j::2,6+j]=L@comp[...,j][keep]
            B[j::2,8+j]=L.sum(axis=1)*units[j]
            for i in range(len(L)):
                M[2*i+j,j:2*nt:2]=np.bincount(gid,weights=L[i],minlength=nt)
                W[2*i+j,j:2*nt:2]=np.bincount(gid,weights=L[i]*vv,minlength=nt)/counts
        B-=H
        np.testing.assert_allclose(V,restoration[name]["donor_white_covariance_nMgy2"],rtol=1e-10,atol=1e-9)
        cov=aperture_covariance_propagation(V,W,v,A,B,M,K)
        N=M-B@A;U=A[10:14];cross0=(W-(B@A)*v)@U.T;G0=(U*v)@U.T
        cases={}
        flux=np.asarray(restoration[name]["restored_cumulative_nMgy"])
        error=flux-np.cumsum(true_ring,axis=0)
        for key in ("corrected_white",*K):
            C=cov[key]
            cross=cross0 if key=="corrected_white" else cross0+N@K[key]@U.T
            G=G0 if key=="corrected_white" else G0+U@K[key]@U.T
            CJ=np.block([[C,cross],[cross.T,G]])
            scale=np.sqrt(np.maximum(np.diag(CJ),0.))
            if np.any(scale<=0):
                cases[key]=dict(status="BLOCKED_JOINT_COVARIANCE");continue
            eigen=np.linalg.eigvalsh(CJ/scale[:,None]/scale[None,:])
            if eigen[0]<-1e-8:
                cases[key]=dict(status="BLOCKED_JOINT_COVARIANCE",minimum_scaled_eigenvalue=float(eigen[0]));continue
            sd=np.sqrt(np.diag(C)).reshape(8,2)
            cases[key]=dict(status="CONDITIONAL_APERTURE_COVARIANCE",flux_covariance=C,
                flux_geometry_cross=cross,geometry_covariance=G,minimum_scaled_eigenvalue=float(eigen[0]),
                aperture_sigma_nMgy=sd,aperture_inside_sigma=abs(error)<=sd)
        if name=="model":
            np.testing.assert_allclose(H,prior["fallback_jacobian"],rtol=1e-9,atol=1e-8)
            np.testing.assert_allclose(B,prior["effective_subtraction_jacobian"],rtol=1e-9,atol=1e-8)
            for key,case in cases.items():
                np.testing.assert_allclose(case["flux_covariance"],stress["covariance"][key],rtol=1e-9,atol=1e-8)
        out[name]=dict(status="CONDITIONAL_FIXED_DONOR_RESPONSE",relative_step_change=rel,
                fallback_jacobian=H,effective_subtraction_jacobian=B,raw_group_operator=M,
                raw_fit_white_cross=W,net_group_operator=N,covariance_components=cov,cases=cases)
    switches=[]
    for k,h in enumerate((.5,.5,.02,2.)):
        for sign in (-1.,1.):
            delta=np.zeros(4);delta[k]=sign*h;gn=g+delta
            if not .25<gn[2]<.95:
                switches.append(dict(status="BLOCKED_GEOMETRY_BOUND",geometry_delta=delta,methods={}))
                continue
            geom1=restoration_geometry(rad,e,n,gn,area)
            np.testing.assert_array_equal(geom1["geom"],geometry["geom"])
            np.testing.assert_array_equal(geom1["ring"],geometry["ring"])
            model1=render(z,gn)
            cases={}
            for name,(L,F) in weights.items():
                L1,F1=restoration_weights(geom1,keep,name)
                cases[name]=recovery13i_switch(L,F,L1,F1,retained,model,model1)
            switches.append(dict(status="DIAGNOSTIC_NOT_ADOPTED",geometry_delta=delta,methods=cases))
    return dict(status="CONDITIONAL_RESTORATION_STRESS",methods=out,switches=switches)


RECOVERY13I_SHA="53232bac726b66731522abab2e5a17dfa6f6b9fa6ae46eff47b677a568f1c945"


def recovery13j_objective(mu,y,sig,profile):
    """Exact RECOVERY-13a objective, with profiled positive excess."""
    from benchmark_kdg61_spatial_injection import joint_transform
    nt=2*len(profile)
    r=(mu-y)/sig
    rt=r[:nt].reshape(-1,2).copy()
    rt[profile]=np.maximum(rt[profile],0.)
    return np.concatenate([joint_transform(rt).ravel(),
                           transformed(r[nt:],np.ones_like(r[nt:]),2.)])


def recovery13j_refit(predict,z,y,sig,profile,lo,hi):
    return least_squares(lambda t:recovery13j_objective(predict(t),y,sig,profile),
                         z,bounds=(lo,hi),x_scale="jac",max_nfev=300,
                         ftol=1e-8,xtol=1e-8,gtol=1e-8)


def recovery13j_self_test():
    # One profiled two-band group and two unprofiled external observations.
    # A positive observation perturbation is absorbed by the profiled term.
    # A negative perturbation must change the fitted parameter.
    pred=lambda z:np.repeat(z[0],4)
    z=np.zeros(1);sig=np.ones(4);profile=np.array([True])
    lo=np.array([-5.]);hi=np.array([5.])
    plus=recovery13j_refit(pred,z,np.array([1.,0.,0.,0.]),sig,profile,lo,hi)
    minus=recovery13j_refit(pred,z,np.array([-1.,0.,0.,0.]),sig,profile,lo,hi)
    assert plus.success and minus.success
    np.testing.assert_allclose(plus.x,z,atol=1e-10)
    assert -1.<minus.x[0]<0.
    np.testing.assert_allclose(recovery13j_objective(pred(z),np.array([1.,0.,0.,0.]),sig,profile),0.)
    assert np.linalg.norm(recovery13j_objective(pred(z),np.array([-1.,0.,0.,0.]),sig,profile))>0.
    return True


def recovery13j_scene(fit,prior,stress,restoration,node,data,var,templates,profile,ops,external,noise,
                      rad,e,n,area,kernels,geometry,keep,corrected,model,comp,groups):
    from benchmark_bk5n_joint_scene import variable_geometry_prediction,restoration_weights
    units=np.maximum(noise,1e-8)
    g=np.asarray(fit["geometry_node"]);nt=len(data)
    z=np.r_[np.log(np.asarray(fit["parameters"])).ravel(),fit["compact_flux_nMgy"],
            np.asarray(fit["sky_coefficients_nMgy_pix"])[:,0]/units,
            g[0]-node[0],g[1]-node[1],g[2],(g[3]-node[3]+90)%180-90]
    lo=np.r_[np.log([.0001,5.,.35]*2),[0.,0.],[-np.inf,-np.inf],[-15.,-15.,.25,-90.]]
    hi=np.r_[np.log([2.,120.,4.]*2),[100.,100.],[np.inf,np.inf],[15.,15.,.95,90.]]
    y=np.concatenate([data.ravel()]+[external[b]["data"] for b in FIT_BANDS])
    sig=np.concatenate([np.sqrt(var+noise[None,:]**2).ravel()]+
                       [np.sqrt(external[b]["variance"]+noise[j]**2) for j,b in enumerate(FIT_BANDS)])
    def geom(t):
        return np.array([node[0]+t[10],node[1]+t[11],t[12],node[3]+t[13]])
    def predict(t):
        pp=np.exp(t[:6].reshape(2,3));gn=geom(t)
        sky=t[8:10]*units
        gal=np.column_stack([variable_geometry_prediction(ops[j],pp[j],gn) for j in range(2)])
        target=gal+templates*t[6:8]+sky
        ext=[variable_geometry_prediction(external[b]["geometry_operators"][0],pp[j],gn)+sky[j]
             for j,b in enumerate(FIT_BANDS)]
        return np.concatenate([target.ravel()]+ext)
    mu=predict(z)
    expected=np.concatenate([(np.asarray(fit["target_galaxy_mean_nMgy_pix"])+fit["target_compact_mean_nMgy_pix"]+
                              fit["target_sky_mean_nMgy_pix"]).ravel()]+
                             [np.asarray(fit["external"][b]["galaxy_mean_nMgy_pix"])+fit["external"][b]["sky_mean_nMgy_pix"]
                              for b in FIT_BANDS])
    np.testing.assert_allclose(mu,expected,rtol=1e-10,atol=1e-12)
    residual=recovery13j_objective(mu,y,sig,profile)
    np.testing.assert_allclose(residual@residual,fit["objective"],rtol=1e-9,atol=1e-8)
    eligible=np.flatnonzero(np.repeat(profile,2))
    if not len(eligible):
        return dict(status="BLOCKED_NO_PROFILE_GROUP",trials=[])
    # Select solely by the archived standardized margin to the kink,
    # not by injected truth, error, or whether the prior Hessian passed.
    row=int(eligible[np.argmin(abs((mu-y)[eligible]/sig[eligible]))])
    group,band=divmod(row,2)
    def active(pred,obs):
        return ((pred-obs)[eligible]>0)
    active0=active(mu,y)
    L,F=restoration_weights(geometry,keep,"model")
    base=L@corrected[keep]+np.array([model[m].sum(axis=0) for m in F])
    np.testing.assert_allclose(base,restoration["model"]["restored_cumulative_nMgy"],rtol=1e-10,atol=1e-9)
    linear=prior["status"]=="CONDITIONAL_MODEL_WHITE_COVARIANCE"
    if linear:
        np.testing.assert_allclose(z,prior["parameters_scaled"],rtol=1e-10,atol=1e-12)
        A=np.asarray(prior["influence"]);B=np.asarray(prior["effective_subtraction_jacobian"])
        M=np.asarray(stress["raw_group_operator"])
    retained_group=groups[keep]==group
    trials=[]
    for sign in (-1.,1.):
        delta=sign*sig[row]
        yy=y.copy();yy[row]+=delta
        rec=dict(sign=sign,perturbation_nMgy_pix=delta,
                 initial_switch_count=int(np.sum(active(mu,yy)!=active0)),
                 selected_active_before=bool(mu[row]>y[row]),
                 selected_active_after_input=bool(mu[row]>yy[row]))
        trials.append(rec)
        f=recovery13j_refit(predict,z,yy,sig,profile,lo,hi)
        r0=recovery13j_objective(mu,yy,sig,profile)
        norm=np.linalg.norm(f.jac,axis=0)
        rank=int(np.linalg.matrix_rank(f.jac/np.maximum(norm,1e-30)))
        near=(np.minimum(f.x-lo,hi-f.x)<1e-5)|(f.active_mask!=0)
        good=bool(f.success and rank==14 and not near.any() and
                  2*f.cost<=r0@r0+1e-8*max(1.,r0@r0))
        rec.update(status="DIAGNOSTIC_NOT_ADOPTED" if good else "BLOCKED_LOCAL_REFIT",
                   success=bool(f.success),rank=rank,near_bounds=near,nfev=f.nfev,
                   objective_before_refit=float(r0@r0),objective_after_refit=float(2*f.cost),
                   parameters_scaled=f.x,parameter_delta=f.x-z)
        if not good:continue
        mu1=predict(f.x)
        rr,_=ellipse(e,n,geom(f.x));nd=np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
        pp=np.exp(f.x[:6].reshape(2,3))
        model1=np.stack([fftconvolve(np.interp(rr,nd,sersic_intensity(nd,*pp[j])),kernels[b],mode="same")
                         for j,b in enumerate(FIT_BANDS)],axis=-1)
        retained=corrected[keep]-(f.x[8:10]-z[8:10])*units-comp[keep]*(f.x[6:8]-z[6:8])
        retained[retained_group,band]+=delta
        updated=L@retained+np.array([model1[m].sum(axis=0) for m in F])
        rec.update(final_switch_count=int(np.sum(active(mu1,yy)!=active0)),
                   selected_active_after_refit=bool(mu1[row]>yy[row]),
                   restored_cumulative_nMgy=updated,aperture_delta_nMgy=updated-base)
        if linear:
            dp=A[:,row]*delta
            df=(M[:,row]*delta-B@dp).reshape(8,2)
            rec.update(linear_parameter_delta=dp,linear_aperture_delta_nMgy=df,
                       nonlinear_parameter_remainder=f.x-z-dp,
                       nonlinear_aperture_remainder_nMgy=updated-base-df)
    return dict(status="CONDITIONAL_ACTIVE_SET_STRESS",selected_row=row,selected_group=group,
                selected_band=FIT_BANDS[band],standardized_margin=float((mu-y)[row]/sig[row]),
                retained_group_pixels=int(retained_group.sum()),linear_parent_available=linear,trials=trials)


RECOVERY13J_SHA="3ea336e6d6b7dbc23eb7dbcab97d69f2012dab4da6c8104004ddd215f9b8fbc3"


def native_fractional_measurement(design,keep,corrected,model,truth,ivars):
    """Signed observed flux; separate missing-model term and white covariance."""
    ids=design["flat_indices"];pa=design["pixel_area_arcsec2"]
    mask=np.asarray(keep,bool).ravel()[ids]
    values=corrected.reshape(-1,2)[ids];mod=model.reshape(-1,2)[ids]
    signal=truth.reshape(-1,2)[ids]
    if not np.isfinite(values[mask]).all() or not np.isfinite(mod).all() or not np.isfinite(signal).all():
        raise ValueError("Invalid fractional photometry inputs")
    variances=[]
    for iv in ivars:
        v=iv.ravel()[ids][mask]
        if not np.isfinite(v).all() or np.any(v<=0):raise ValueError("Invalid retained IVAR")
        variances.append(1./v)
    out={}
    for name,W in design["weights"].items():
        R=W[:,mask]
        observed=R@values[mask]
        missing=W[:,~mask]@mod[~mask]
        full=observed+missing
        truth_flux=W@signal
        valid_area=R@pa[mask];imaged_area=W@pa
        ag=design["geometric_area_arcsec2"]
        ann=np.diff(R,axis=0,prepend=np.zeros((1,R.shape[1])))
        ann_flux=ann@values[mask]
        ann_area=ann@pa[mask]
        np.testing.assert_allclose(np.cumsum(ann_flux,axis=0),observed,rtol=1e-10,atol=1e-9)
        np.testing.assert_allclose(np.cumsum(ann_area),valid_area,rtol=1e-10,atol=1e-9)
        C=np.zeros((2*len(W),2*len(W)))
        C_ann=np.zeros_like(C)
        for j,var in enumerate(variances):
            C[j::2,j::2]=(R*var)@R.T
            C_ann[j::2,j::2]=(ann*var)@ann.T
        T=np.kron(np.tril(np.ones((len(W),len(W)))),np.eye(2))
        np.testing.assert_allclose(T@C_ann@T.T,C,rtol=1e-10,atol=1e-9)
        intensity=np.divide(ann_flux,ann_area[:,None],out=np.full_like(ann_flux,np.nan),where=ann_area[:,None]>0)
        out[name]=dict(observed_cumulative_nMgy=observed,model_infill_cumulative_nMgy=missing,
            restored_cumulative_nMgy=full,truth_cumulative_nMgy=truth_flux,
            observed_ring_nMgy=ann_flux,valid_cumulative_area_arcsec2=valid_area,
            imaged_cumulative_area_arcsec2=imaged_area,geometric_cumulative_area_arcsec2=ag,
            valid_ring_area_arcsec2=ann_area,observed_ring_intensity_nMgy_arcsec2=intensity,
            observed_white_covariance_nMgy2=C,observed_ring_white_covariance_nMgy2=C_ann,
            restored_scores={str(cut):recovery13_score(full[i],truth_flux[i]) for i,cut in ((6,60.),(7,75.))})
    return out


def native_fractional_self_test():
    from lsbpipe.geometry import sky_fractional_aperture_weights
    yy,xx=np.indices((41,41),dtype=float)
    transform=lambda x,y:(x-20.2+.13*(y-20.3),.9*(y-20.3))
    e,n=transform(xx,yy);edges=np.array([0.,2.,3.,4.,5.,6.,7.,8.,9.])
    # Off-center rotated ellipse on an affine, non-square pixel grid.
    D=sky_fractional_aperture_weights(xx,yy,e,n,[0.,0.,.7,34.],edges,transform)
    np.testing.assert_allclose(D["pixel_area_arcsec2"],.9,rtol=0,atol=1e-12)
    W=D["weights"]["16"]
    np.testing.assert_allclose(W@D["pixel_area_arcsec2"],D["geometric_area_arcsec2"],rtol=.01,atol=.06)
    # Constant signed field with one invalid pixel, positive truth and model.
    keep=np.ones_like(xx,bool);keep[20,20]=False
    signal=np.stack((np.full_like(xx,-.9),np.full_like(xx,1.8)),axis=-1)
    model=np.abs(signal);ivar=[np.full_like(xx,4.),np.full_like(xx,2.)]
    out=native_fractional_measurement(D,keep,signal,model,model,ivar)
    for v in out.values():
        np.testing.assert_allclose(v["observed_cumulative_nMgy"][:,0],-v["valid_cumulative_area_arcsec2"],atol=1e-12)
        np.testing.assert_allclose(v["observed_cumulative_nMgy"][:,1],2*v["valid_cumulative_area_arcsec2"],atol=1e-12)
    return True


def recovery13_trials(base,use,partition,sky,xx,yy,e,n,backgrounds,ivars,kernels,node,area,noise,*,replay=None,field_test=False,mask_test=False,empirical=None,fit_cov=False,coherent_test=False,geometry_gls=False,restoration_cov=False,active_stress=False,fractional_wcs=None):
    from benchmark_bk5n_joint_scene import (group_mean,joint_sky_fit,restoration_geometry,
        recovery_ring_sum,restore_aperture,restoration_weights,native_geometry_adjoint,
        radialize_adjoint,growth_curve_gls,TOTAL_EDGES)
    from scipy.spatial import Delaunay,QhullError
    rad,_=ellipse(e,n,node);geom=rad<75.
    if not np.array_equal(use,base&geom) or np.any(use&sky):
        raise ValueError("Unexpected frozen recovery support")
    if np.any(geom[[0,-1]]) or np.any(geom[:,[0,-1]]):
        raise ValueError("Clipped injection aperture")
    # Compact nuisance position supplied by an external-position oracle only.
    # No truth amplitude, geometry, Sersic index or total flux in fit starts.
    point=np.zeros_like(e)
    point.ravel()[np.argmin((e-2.)**2+(n+2.)**2)]=1.
    comp=np.stack([fftconvolve(point,kernels[b],mode="same") for b in FIT_BANDS],axis=-1)
    amps=np.array([3.,5.])
    ext=recovery13_groups(sky,xx,yy,ivars,e,n,kernels,area)
    if ext is None:
        return {k:dict(status="BLOCKED_EXTERNAL_SKY_SUPPORT") for k in RECOVERY13_CASES}
    _,sg,sc,sv,S,sops=ext
    try:
        hull=bool(np.all(Delaunay(S[:,1:]).find_simplex(np.column_stack((e[use],n[use]))/100.)>=0))
    except QhullError:
        hull=False
    quadrants=(S[:,1]>=0).astype(int)+2*(S[:,2]>=0).astype(int)
    # Common finite-aperture truth on the original nominal ellipse;
    # neither truth nor fitted geometry changes aperture membership.
    result={}
    if fractional_wcs is not None:
        from lsbpipe.geometry import sky_fractional_aperture_weights
        w,ra0,dec0=fractional_wcs
        def pixel_to_offsets(x,y):
            ra,dec=w.all_pix2world(x,y,0)
            return (ra-ra0)*np.cos(np.deg2rad(dec0))*3600.,(dec-dec0)*3600.
        fractional=sky_fractional_aperture_weights(xx,yy,e,n,node,TOTAL_EDGES,pixel_to_offsets)
        ids=fractional["flat_indices"]
        for i,cut in enumerate(TOTAL_EDGES[1:]):
            np.testing.assert_array_equal(fractional["weights"]["center"][i]>0,rad.ravel()[ids]<cut)
    for label in RECOVERY13_CASES:
        truth=recovery13_truth(label,e,n,node,area,kernels)
        # One predeclared extra occultation for the asymmetric case.
        occult=(np.hypot(e-20.,n-15.)<12.) if label=="asymmetric_envelope" else np.zeros_like(use)
        train=use&~occult
        fine=np.hypot(e,n)<10.
        tg=recovery13_groups(train,xx,yy,ivars,e,n,kernels,area,fine=fine,partition=partition)
        if tg is None:
            result[label]=dict(status="BLOCKED_TARGET_SUPPORT");continue
        keys,groups,counts,var,X,ops=tg
        profile=(keys[:,0]==1)&(keys[:,3]==1)
        core=keys[:,0]==0
        # Coadd images already include real noise and source residuals.
        # Injection leaves IVAR/catalogue frozen; no new source Poisson noise.
        values=np.stack(backgrounds,axis=-1)+truth["signal"]+comp*amps
        data=np.column_stack([group_mean(values[...,j],groups,counts) for j in range(2)])
        templates=np.column_stack([group_mean(comp[...,j],groups,counts) for j in range(2)])
        if not np.all(np.any(templates>1e-10,axis=0)):
            result[label]=dict(status="BLOCKED_COMPACT_SUPPORT");continue
        external={b:dict(data=group_mean(values[...,j],sg,sc),variance=sv[:,j],
                         design=S,quadrant=quadrants,full_target_hull=hull,
                         geometry_operators=[sops[j]]) for j,b in enumerate(FIT_BANDS)}
        prior_row=None if replay is None else replay[label]
        if prior_row is None:
            fit=joint_sky_fit(data,np.sqrt(var+noise[None,:]**2),None,None,templates,
                np.array([[.015,45.,1.],[.028,45.,1.]]),counts,core,node,area,X,
                external,noise,"constant",profile,geometry_operators=ops)
        else:
            fit=prior_row["fit"]
        rec=dict(status=fit["status"],fit=fit,truth={k:v for k,v in truth.items() if k!="signal"},
                 truth_compact_flux_nMgy=amps,n_training_pixels=int(train.sum()),
                 n_training_groups=len(counts),n_sky_groups=len(sc),sky_hull=hull,
                 training_sha256=native_boolean_mask_sha256(train),n_extra_occulted=int((use&occult).sum()))
        result[label]=rec
        if prior_row is not None:
            for key in ("status","n_training_pixels","n_training_groups","n_sky_groups","sky_hull","training_sha256","n_extra_occulted"):
                if rec[key]!=prior_row[key]:raise ValueError("RECOVERY-13a replay differs: "+key)
            for key,v in rec["truth"].items():
                np.testing.assert_allclose(v,prior_row["truth"][key],rtol=1e-12,atol=1e-12)
            np.testing.assert_allclose(amps,prior_row["truth_compact_flux_nMgy"],rtol=0,atol=0)
        if fit["status"]!="DIAGNOSTIC_NOT_ADOPTED":continue
        g=np.asarray(fit["geometry_node"]);p=np.asarray(fit["parameters"]);rr,_=ellipse(e,n,g)
        nodes=np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
        model=np.stack([fftconvolve(np.interp(rr,nodes,sersic_intensity(nodes,*p[j])),kernels[b],mode="same")
                        for j,b in enumerate(FIT_BANDS)],axis=-1)
        np.testing.assert_allclose(np.column_stack([group_mean(model[...,j],groups,counts) for j in range(2)]),
                                   fit["target_galaxy_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
        corrected=values-np.asarray(fit["sky_coefficients_nMgy_pix"])[:,0]-comp*fit["compact_flux_nMgy"]
        # The profiled positive nuisance is a loss device, not physical flux.
        # Never subtract its group mean as a source model.
        keep=train&~(partition&~fine)
        geometry=restoration_geometry(rad,e,n,g,area)
        corrected[~keep]=np.nan
        archived=dict(corrected_ring_flux_nMgy=recovery_ring_sum(corrected,keep,geometry),
                      model_diffuse_ring_flux_nMgy=recovery_ring_sum(model,keep,geometry))
        restored=restore_aperture(geometry,keep,train,corrected,model,archived)
        true_ring=recovery_ring_sum(truth["signal"],geom,geometry)
        full_truth=true_ring.sum(axis=0)
        rec.update(truth_aperture_ring_nMgy=true_ring,scene_total_score=recovery13_score(fit["galaxy_total_nMgy"],truth["total_flux"]),
                   center_error_arcsec=float(np.linalg.norm(g[:2]-truth["geometry"][:2])),
                   q_error=float(g[2]-truth["geometry"][2]),pa_error_deg=float((g[3]-truth["geometry"][3]+90)%180-90),
                   compact_error_nMgy=np.asarray(fit["compact_flux_nMgy"])-amps,restoration_scores={})
        ring=geometry["ring"];gg=np.full(rad.shape,-1,int);gg[geom]=ring[geom]
        gc=np.bincount(gg[geom],minlength=8)
        response=[];ap_ops=[]
        for b in FIT_BANDS:
            op=native_geometry_adjoint(gg,gc,kernels[b],e,n)
            nd,R=radialize_adjoint(op,g)
            response.append((nd,np.cumsum(R*gc[:,None],axis=0)))
            if geometry_gls and not restoration_cov:ap_ops.append(op)
        start=np.column_stack((fit["galaxy_total_nMgy"],p[:,1:]))
        if prior_row is not None:
            np.testing.assert_allclose(true_ring,prior_row["truth_aperture_ring_nMgy"],rtol=1e-10,atol=1e-9)
        if field_test:
            # Subtract only the fitted galaxy and compact prediction from external
            # groups. The injected truth is never used in the candidate sky fit.
            compact_model=comp*np.asarray(fit["compact_flux_nMgy"])
            ext_data=np.column_stack([group_mean((values-model-compact_model)[...,j],sg,sc) for j in range(2)])
            ext_sigma=np.sqrt(sv+noise[None,:]**2)
            rec["external_sky_inputs"]=dict(design=S,residual_before_sky=ext_data,sigma=ext_sigma,quadrants=quadrants)
            if mask_test:
                for key,vv in rec["external_sky_inputs"].items():
                    np.testing.assert_allclose(vv,prior_row["external_sky_inputs"][key],rtol=1e-10,atol=1e-12)
                sky_test=prior_row["external_sky_test"]
            else:
                sky_test=recovery13c_sky(S,ext_data,ext_sigma,quadrants,hull)
            rec["external_sky_test"]=sky_test
            D=np.stack((np.ones_like(e),e/100.,n/100.),axis=-1)
            old_sky=np.asarray(fit["sky_coefficients_nMgy_pix"])[:,0]
        for method,v in restored["methods"].items():
            cum=np.asarray(v["restored_cumulative_flux_nMgy"])
            L,F=restoration_weights(geometry,keep,method)
            pred=L@corrected[keep]+np.array([model[m].sum(axis=0) for m in F])
            np.testing.assert_allclose(pred,cum,rtol=1e-10,atol=1e-9)
            # Conditional white donor-only covariance, including donor reuse.
            # Deliberately NOT the full TOTAL-10e joint-fit covariance.
            C=np.zeros((16,16))
            for j in range(2):
                C[j::2,j::2]=(L*(1./ivars[j][keep]))@L.T
            score=dict(finite_aperture=recovery13_score(cum[-1],full_truth),
                       restored_cumulative_nMgy=cum,donor_ring_counts=v["donor_ring_counts"],
                       fallback_ring_counts=v["model_ring_counts"],donor_white_covariance_nMgy2=C,
                       growth_fits={})
            if prior_row is None:
                for cutoff in (60.,75.):
                    gf=growth_curve_gls(cum,C,response,g[2],area,cutoff,None,start)
                    score["growth_fits"][str(cutoff)]=gf
                    if gf["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                        gf["truth_score"]=recovery13_score(gf["total_flux_nMgy"],truth["total_flux"])
            else:
                old=prior_row["restoration_scores"][method]
                for key in ("restored_cumulative_nMgy","donor_white_covariance_nMgy2"):
                    np.testing.assert_allclose(score[key],old[key],rtol=1e-10,atol=1e-9)
                for key in ("donor_ring_counts","fallback_ring_counts"):
                    np.testing.assert_array_equal(score[key],old[key])
                score["growth_fits"]=old["growth_fits"]
                score["error_decomposition"]=recovery13b_decompose(
                    L,F,keep,truth["signal"],model,np.stack(backgrounds,axis=-1),
                    np.asarray(fit["sky_coefficients_nMgy_pix"])[:,0],
                    comp*(amps-np.asarray(fit["compact_flux_nMgy"])),
                    np.cumsum(true_ring,axis=0),cum)
                if field_test:
                    for key,vv in score["error_decomposition"].items():
                        np.testing.assert_allclose(vv,old["error_decomposition"][key],rtol=1e-10,atol=1e-8)
                    score["external_sky_apertures"]={}
                    for name,ss in sky_test["models"].items():
                        if ss["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                            score["external_sky_apertures"][name]=dict(status=ss["status"]);continue
                        candidate=D@ss["coefficients"]
                        delta=L@(old_sky-candidate[keep])
                        alt=cum+delta
                        residual=score["error_decomposition"]["residual_field_nMgy"]+delta
                        score["external_sky_apertures"][name]=dict(status="DIAGNOSTIC_NOT_ADOPTED",
                            delta_sky_flux_nMgy=delta,restored_cumulative_nMgy=alt,
                            residual_field_nMgy=residual,
                            finite_aperture_scores={str(cut):recovery13_score(alt[i],np.cumsum(true_ring,axis=0)[i])
                                                    for i,cut in ((6,60.),(7,75.))})
            if mask_test:
                for name,ss in score["external_sky_apertures"].items():
                    prev=old["external_sky_apertures"][name]
                    if ss["status"]!=prev["status"]:raise ValueError("RECOVERY-13c status differs")
                    if ss["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                        for key in ("delta_sky_flux_nMgy","restored_cumulative_nMgy","residual_field_nMgy"):
                            np.testing.assert_allclose(ss[key],prev[key],rtol=1e-10,atol=1e-8)
            rec["restoration_scores"][method]=score
        if mask_test:
            rec["catalogue_mask_stress"]=recovery13d_mask_stress(
                ring,geom,keep,fine,partition,area,np.stack(backgrounds,axis=-1),
                np.asarray(fit["sky_coefficients_nMgy_pix"])[:,0],
                comp*(amps-np.asarray(fit["compact_flux_nMgy"])),truth["signal"],model,corrected,
                np.cumsum(true_ring,axis=0),rec["restoration_scores"]["model"]["restored_cumulative_nMgy"])
            np.testing.assert_allclose(np.cumsum(sum(
                v["field_ring_nMgy"] for v in rec["catalogue_mask_stress"]["strata"].values()),axis=0),
                rec["restoration_scores"]["model"]["error_decomposition"]["residual_field_nMgy"],rtol=1e-10,atol=1e-8)
        if empirical is not None:
            # No held-out truth or morphology label is used to construct the weights.
            # The uncentered empirical moment already includes real field/noise,
            # fitted sky and reconstruction errors; do not add donor IVAR again.
            baseline=rec["restoration_scores"]["model"]
            cum=np.asarray(baseline["restored_cumulative_nMgy"])
            trial={}
            for name,moment in empirical["candidates"].items():
                C=np.asarray(moment["cumulative_second_moment"])
                sd=np.sqrt(np.diag(C)).reshape(8,2)
                err=cum-np.cumsum(true_ring,axis=0)
                trial[name]=dict(aperture_rms_nMgy=sd,aperture_inside_rms=abs(err)<=sd,
                                 growth_fits={})
                if fit_cov:
                    prev=prior_row["empirical_moment_gls"][name]
                    np.testing.assert_allclose(sd,prev["aperture_rms_nMgy"],rtol=1e-10,atol=1e-9)
                    np.testing.assert_array_equal(trial[name]["aperture_inside_rms"],prev["aperture_inside_rms"])
                    trial[name]["growth_fits"]=prev["growth_fits"]
                else:
                    for cutoff in (60.,75.):
                        gf=growth_curve_gls(cum,C,response,g[2],area,cutoff,None,start)
                        trial[name]["growth_fits"][str(cutoff)]=gf
                        if gf["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                            gf["truth_score"]=recovery13_score(gf["total_flux_nMgy"],truth["total_flux"])
            rec["empirical_moment_gls"]=trial
        if fit_cov:
            if coherent_test:
                rec["full_fit_response"]=prior_row["full_fit_response"]
                if geometry_gls:
                    rec["coherent_stress"]=prior_row["coherent_stress"]
                    nt=len(counts);ns=len(sc)
                    formal=np.concatenate([var.ravel(),sv[:,0],sv[:,1]])
                    pos=np.vstack((np.repeat(X[:,1:]*100.,2,axis=0),S[:,1:]*100.,S[:,1:]*100.))
                    band=np.r_[np.tile([0,1],nt),np.zeros(ns,int),np.ones(ns,int)]
                    if restoration_cov:
                        rec["geometry_gls_response"]=prior_row["geometry_gls_response"]
                        if active_stress:
                            rec["restoration_covariance_stress"]=prior_row["restoration_covariance_stress"]
                            if fractional_wcs is not None:
                                rec["active_set_stress"]=prior_row["active_set_stress"]
                                # Extend the same hard/catalogue/occultation policy
                                # to the subpixel boundary beyond the center aperture.
                                keep_all=base&~occult&~(partition&~fine)
                                np.testing.assert_array_equal(keep_all&geom,keep)
                                raw_corrected=values-np.asarray(fit["sky_coefficients_nMgy_pix"])[:,0]-comp*fit["compact_flux_nMgy"]
                                cases=native_fractional_measurement(fractional,keep_all,raw_corrected,model,truth["signal"],ivars)
                                center=cases["center"]
                                np.testing.assert_allclose(center["restored_cumulative_nMgy"],
                                    rec["restoration_scores"]["model"]["restored_cumulative_nMgy"],rtol=1e-10,atol=1e-9)
                                np.testing.assert_allclose(center["truth_cumulative_nMgy"],np.cumsum(true_ring,axis=0),rtol=1e-10,atol=1e-9)
                                np.testing.assert_allclose(center["observed_white_covariance_nMgy2"],
                                    rec["restoration_scores"]["model"]["donor_white_covariance_nMgy2"],rtol=1e-10,atol=1e-9)
                                rec["native_fractional_apertures"]=dict(status="DIAGNOSTIC_NOT_ADOPTED",cases=cases,
                                    boundary_guard_arcsec=fractional["boundary_guard_arcsec"],
                                    max_sampled_radial_change_arcsec=fractional["max_sampled_radial_change_arcsec"],
                                    boundary_pixel_count=fractional["boundary_pixel_count"],
                                    pixel_area_range_arcsec2=[float(fractional["pixel_area_arcsec2"].min()),float(fractional["pixel_area_arcsec2"].max())],
                                    local_scalar_area_arcsec2=area)
                                print("APERTURE-F6a",label,"DIAGNOSTIC_NOT_ADOPTED",flush=True)
                            else:
                                rec["active_set_stress"]=recovery13j_scene(fit,rec["full_fit_response"],rec["coherent_stress"],
                                    rec["restoration_scores"],node,data,var,templates,profile,ops,external,noise,
                                    rad,e,n,area,kernels,geometry,keep,corrected,model,comp,groups)
                            print("RECOVERY-13j",label,rec["active_set_stress"]["status"],flush=True)
                        else:
                            rec["restoration_covariance_stress"]=recovery13i_scene(rec["full_fit_response"],rec["coherent_stress"],
                                rec["restoration_scores"],rad,e,n,g,p,area,kernels,geometry,keep,corrected,model,comp,
                                groups,counts,ivars,noise,true_ring)
                        print("RECOVERY-13i",label,rec["restoration_covariance_stress"]["status"],flush=True)
                    else:
                        rec["geometry_gls_response"]=recovery13h_scene(rec["full_fit_response"],rec["coherent_stress"],
                            rec["restoration_scores"]["model"],g,area,ap_ops,gc,response,formal,pos,band,noise)
                    print("RECOVERY-13h",label,rec["geometry_gls_response"]["status"],flush=True)
                else:
                    rec["coherent_stress"]=recovery13g_scene(rec["full_fit_response"],
                        rec["restoration_scores"]["model"],groups,counts,sg,sc,var,sv,X,S,noise,keep,
                        geometry,ivars,comp,response,g,area,start,dict(ring=true_ring,total=truth["total_flux"]))
                print("RECOVERY-13g",label,rec["coherent_stress"]["status"],flush=True)
            else:
                rec["full_fit_response"]=recovery13f_scene(fit,node,data,var,templates,profile,ops,external,noise,
                    e,n,area,kernels,groups,counts,sg,sc,sv,keep,geometry,comp,model,corrected,
                    rec["restoration_scores"]["model"],ivars)
            print("RECOVERY-13f",label,rec["full_fit_response"]["status"],flush=True)
        print("RECOVERY-13a",label,rec["status"],flush=True)
    return result


def recovery13_self_test():
    from benchmark_bk5n_joint_scene import geom08c_self_test,total10e_self_test,total10f_self_test
    assert geom08c_self_test() and total10e_self_test() and total10f_self_test()
    assert recovery13_score([12.,24.],[12.,24.])["flux_color_pass"]
    assert not recovery13_score([-1.,24.],[12.,24.])["flux_color_pass"]
    return True


APERTURE_F6A_SHA="81dc968842b6024c8e1f32447354c3321596f4ad6120e2e591b6e033db4247b5"


def f6b_pair(measurements,kind,gate=None):
    from lsbpipe.profiles import matched_flux_color
    keys=("cumulative","ring")
    out={}
    for k in keys:
        flux=np.column_stack([measurements[b][f"{k}_flux_nMgy"] for b in ("g","r")])
        C=np.zeros((2*len(flux),2*len(flux)))
        for j,b in enumerate(("g","r")):
            C[j::2,j::2]=measurements[b][f"{k}_white_covariance_nMgy2"]
        out[k]=matched_flux_color(flux,C,support_ok=None if gate is None else gate[k])
    return dict(kind=kind,**out)


def f6b_synthetic():
    """Actual TAN WCS; no measured BK5N pixels resampled onto synthetic grids."""
    from astropy.wcs import WCS
    from lsbpipe.profiles import measure_common_native_apertures,matched_flux_color
    ra0,dec0=150.,68.
    cosdec=np.cos(np.deg2rad(dec0))
    node=np.array([.4,-.7,.72,31.])
    edges=np.array([0.,5.,10.,20.,25.])
    bands={}
    for b,scale,theta,shape,crpix,ratio in (
        ("g",.8,13.,(91,93),[46.3,45.7],.5),
        ("r",1.1,-27.,(77,79),[40.1,38.6],1.)):
        w=WCS(naxis=2)
        w.wcs.ctype=["RA---TAN","DEC--TAN"]
        w.wcs.crval=[ra0,dec0];w.wcs.crpix=crpix
        t=np.deg2rad(theta)
        w.wcs.cd=scale/3600.*np.array([[-np.cos(t),np.sin(t)],[np.sin(t),np.cos(t)]])
        def forward(x,y,w=w):
            ra,dec=w.all_pix2world(x,y,0)
            return ((ra-ra0+180.)%360.-180.)*cosdec*3600.,(dec-dec0)*3600.
        def inverse(e,n,w=w):
            return w.all_world2pix((ra0+e/(cosdec*3600.))%360.,dec0+n/3600.,0)
        yy,xx=np.indices(shape,dtype=float)
        e,n=forward(xx,yy)
        # Positive smooth constant-color field sampled independently in
        # each WCS. Local projected area approximation is negligible on
        # this small field; area quadrature is separately tested by F6a.
        image=ratio*scale**2*(1.+.008*e-.004*n)
        mask=~((e>0)&(e<15)&(abs(n)<15)) if b=="g" else ~((e<-7)&(abs(n)<8))
        bands[b]=dict(corrected=image,valid=mask,inverse_variance=np.full(shape,100.),
                      pixel_to_offsets=forward,offsets_to_pixel=inverse)
    out={};truth=-2.5*np.log10(.5)
    for name in ("complete","different_masks"):
        inputs={b:dict(v,valid=np.ones_like(v["valid"]) if name=="complete" else v["valid"])
                for b,v in bands.items()}
        out[name]={}
        for k in (8,16):
            r=measure_common_native_apertures(inputs,node,edges,subpixels=k,common_area_rtol=.01)
            gate=dict(cumulative=r["common_cumulative_area_gate"],ring=r["common_ring_area_gate"])
            colors=f6b_pair({b:r["bands"][b]["common"] for b in ("g","r")},"COMMON_OBSERVED",gate)
            # Independent flux ratio deliberately not labelled a matched color.
            independent=f6b_pair({b:r["bands"][b]["independent"] for b in ("g","r")},"UNMATCHED_DIAGNOSTIC")
            out[name][str(k)]=dict(measurements=r,common_color=colors,unmatched_ratio=independent)
            if k==16:
                assert gate["cumulative"][-1]
                assert abs(colors["cumulative"]["color_ab"][-1]-truth)<.01
                if name=="different_masks":
                    assert abs(independent["cumulative"]["color_ab"][-1]-truth)>.05
                    for b in ("g","r"):
                        assert r["bands"][b]["common"]["cumulative_area_arcsec2"][-1]<r["bands"][b]["independent"]["cumulative_area_arcsec2"][-1]
    # Explicit shared input covariance and undefined-color oracle.
    F=np.array([[2.,4.],[-1.,2.]])
    C=np.eye(4);C[0,1]=C[1,0]=.5
    got=matched_flux_color(F,C)
    np.testing.assert_allclose(got["color_ab"][0],truth,atol=1e-12)
    np.testing.assert_allclose(got["color_sigma_mag"][0]**2,(2.5/np.log(10.))**2*(.25+.0625-.125),atol=1e-12)
    assert not got["color_defined"][1] and np.isnan(got["color_ab"][1])
    return out


def native_matched_main():
    """F6b: compact archive replay plus unequal-grid synthetic WCS tests."""
    from lsbpipe.profiles import matched_flux_color
    p=argparse.ArgumentParser(description="APERTURE-F6b matched native sky footprint")
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--aperture-f6a-report",type=Path,required=True)
    a=p.parse_args()
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    if sha(a.aperture_f6a_report)!=APERTURE_F6A_SHA:raise ValueError("Frozen APERTURE-F6a receipt differs")
    prior=read(a.aperture_f6a_report,"robust-scale.json")
    if (prior["git_commit"]!="cf90d786a034e8a27e479b7c55e0f1a714329a8e" or prior["git_dirty"]
        or prior["science_adopted"] or prior["covariance_calibrated"] or prior["independent_validation"]
        or not prior["originals_unchanged"] or not prior["native_fractional_self_test_pass"]
        or prior["native_fractional_attempts"]!=26 or prior["native_fractional_measurements"]!=104
        or prior["nonlinear_refits_performed"]):
        raise ValueError("Unexpected APERTURE-F6a receipt")
    rows=[]
    for site in prior["positions"]:
        for label,v in site.get("recovery13",{}).items():
            f=v.get("native_fractional_apertures")
            if f is None:continue
            cases={}
            for key,d in f["cases"].items():
                area=np.asarray(d["valid_cumulative_area_arcsec2"])
                geom=np.asarray(d["geometric_cumulative_area_arcsec2"])
                flux=np.asarray(d["observed_cumulative_nMgy"])
                ring=np.asarray(d["observed_ring_nMgy"])
                model=np.asarray(d["model_infill_cumulative_nMgy"])
                restored=np.asarray(d["restored_cumulative_nMgy"])
                np.testing.assert_allclose(flux+model,restored,atol=1e-9,rtol=1e-10)
                cases[key]=dict(observed_coverage_fraction=area/geom,
                    observed_common_cumulative=matched_flux_color(flux,d["observed_white_covariance_nMgy2"],support_ok=area>0),
                    observed_common_ring=matched_flux_color(ring,d["observed_ring_white_covariance_nMgy2"],
                                                           support_ok=np.asarray(d["valid_ring_area_arcsec2"])>0),
                    model_assisted_nominal_cumulative=matched_flux_color(restored),
                    full_aperture_truth_cumulative=matched_flux_color(d["truth_cumulative_nMgy"]))
            rows.append(dict(brick=site["brick"],center_xy_pix=site["center_xy_pix"],morphology=label,cases=cases))
    if len(rows)!=26 or sum(len(r["cases"]) for r in rows)!=104:raise ValueError("F6a census differs")
    synthetic=f6b_synthetic()
    if sha(a.aperture_f6a_report)!=APERTURE_F6A_SHA or git("status","--porcelain") or git("rev-parse","HEAD")!=commit:
        raise RuntimeError("Frozen receipt or checkout changed")
    out=dict(stage="APERTURE-F6b",git_commit=commit,git_dirty=False,
        parent_sha256={"aperture_f6a":APERTURE_F6A_SHA},science_adopted=False,
        covariance_calibrated=False,independent_validation=False,
        native_fits_read=False,nonlinear_refits_performed=False,
        native_matched_synthetic_test_pass=True,rows=rows,synthetic=synthetic,
        policy="Real BK5N F6a common native grid/identical retained mask archive replay, not a new native measurement; separate observed partial-footprint colors and model-assisted nominal-aperture colors, no model-assisted covariance. Unequal-grid TAN synthetic stress uses common sky intersection of native valid pixel footprints by midpoint quadrature, 8/16 subpixels, 1 percent area agreement diagnostic, no intensity reprojection, no PSF matching or scientific color adoption. Conditional white covariance only; signed flux preserved, nonpositive color undefined.")
    root=a.directory.resolve()
    if not root.is_dir():raise ValueError("Existing BK5N directory required")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"aperture-f6b-matched-native-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("matched-native.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0


APERTURE_F6B_SHA="0f9134da4309069bac5d5841d9194f53ead42db44f03e47bc439b9c06d4db8f3"
PSF_WINGS_SHA="f01d7a4f1b00caf5661a4fe440f206e0083748e0c0990fb7f91625a6e4243036"


def psf_f3a_self_test(kernels):
    from lsbpipe.profiles import cross_psf_native_apertures
    from lsbpipe.geometry import sky_fractional_aperture_weights
    yy,xx=np.indices((121,121),dtype=float)
    e=xx-60.2;n=yy-59.7
    des=sky_fractional_aperture_weights(xx,yy,e,n,[0.,0.,.8,31.],
        [0.,5.,10.,20.,30.],lambda x,y:(x-60.2,y-59.7),subpixels=(8,))
    intrinsic=np.exp(-np.hypot(e,n)/5.)
    x=np.stack([.5*fftconvolve(intrinsic,kernels[0],mode="same"),
                      fftconvolve(intrinsic,kernels[1],mode="same")],axis=-1)
    v=np.ones_like(x,bool);v[60,81,0]=False;v[39,62,1]=False
    iv=np.full_like(x,4.)
    r=cross_psf_native_apertures(des,x,v,iv,kernels,truth=x)
    good=r["matched"]["cumulative_color"]["color_defined"]
    assert good.any()
    np.testing.assert_allclose(r["matched"]["cumulative_color"]["color_ab"][good],
                               -2.5*np.log10(.5),atol=1e-10,rtol=0)
    # Arbitrary values in masked pixels must not affect valid flux.
    x2=x.copy();x2[~v]=1e12
    r2=cross_psf_native_apertures(des,x2,v,iv,kernels)
    np.testing.assert_allclose(r["matched"]["cumulative_flux_nMgy"],
                               r2["matched"]["cumulative_flux_nMgy"],atol=1e-10,rtol=0)
    # Independent tiny explicit matrix oracle, asymmetric kernels included.
    k1=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    k2=np.array([[.1,0.,.1],[0.,.4,.2],[.1,0.,.1]])
    small=np.arange(98,dtype=float).reshape(7,7,2)/10.-3.
    mask=np.ones_like(small,bool);mask[1,1,0]=False
    iv=np.full_like(small,4.)
    w=np.zeros((2,49));w[0,24]=.6;w[1]=w[0];w[1,25]=1.
    design=dict(flat_indices=np.arange(49),weights={"8":w},
                pixel_area_arcsec2=np.ones(49),geometric_area_arcsec2=np.array([.6,1.6]))
    r=cross_psf_native_apertures(design,small,mask,iv,[k1,k2])
    for j,k in enumerate((k2,k1)):
        L=np.zeros((2,49))
        for i in range(2):
            for out in np.flatnonzero(w[i]):
                oy,ox=divmod(int(out),7)
                for dy in range(-1,2):
                    for dx in range(-1,2):
                        L[i,(oy-dy)*7+ox-dx]+=w[i,out]*k[dy+1,dx+1]
        np.testing.assert_allclose(r["matched"]["cumulative_flux_nMgy"][:,j],L@small[...,j].ravel(),atol=1e-10)
        np.testing.assert_allclose(r["matched"]["cumulative_white_covariance_nMgy2"][j::2,j::2],L@L.T/4.,atol=1e-10)
    return True


def psf_f3a_main():
    """F3a: native finite-core cross matching, frozen injected scenes."""
    from lsbpipe.profiles import cross_psf_native_apertures
    from lsbpipe.geometry import sky_fractional_aperture_weights
    from benchmark_bk5n_joint_scene import TOTAL_EDGES
    p=argparse.ArgumentParser(description="PSF-F3a strict finite-core matched native profiles")
    for name in ("directory","download-report","aperture-report","moffat-report","psf-wing-report",
                 "psf-f6a-parent","psf-f6b-parent"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    inputs={"download":(a.download_report,DOWNLOAD_SHA),"aperture":(a.aperture_report,AP_SHA),
            "moffat":(a.moffat_report,MOFFAT_SHA),"wings":(a.psf_wing_report,PSF_WINGS_SHA),
            "aperture_f6a":(a.psf_f6a_parent,APERTURE_F6A_SHA),
            "aperture_f6b":(a.psf_f6b_parent,APERTURE_F6B_SHA)}
    for name,(path,digest) in inputs.items():
        if sha(path)!=digest:raise ValueError("Frozen receipt differs: "+name)
    prior=read(a.psf_f6a_parent,"robust-scale.json");f6b=read(a.psf_f6b_parent,"matched-native.json")
    wings=read(a.psf_wing_report,"psf-wings.json")
    ap=read(a.aperture_report,"aperture-report.json");ps=read(a.moffat_report,"psf0-report.json")
    if (prior["git_commit"]!="cf90d786a034e8a27e479b7c55e0f1a714329a8e"
        or f6b["git_commit"]!="4d44c9b981423a03f607a61dc9881288dd69e38d"
        or f6b["parent_sha256"]!={"aperture_f6a":APERTURE_F6A_SHA}
        or not f6b["native_matched_synthetic_test_pass"] or prior["native_fractional_attempts"]!=26
        or any(v["science_adopted"] or v["git_dirty"] for v in (prior,f6b,wings,ps))
        or not prior["originals_unchanged"] or wings["wings_validated"] or not ps["core_only"]):
        raise ValueError("Unexpected frozen parent state")
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22:raise ValueError("Unexpected originals census")
    for rel,d in entries.items():
        if d["state"]!="DOWNLOADED" or sha(root/rel)!=d["sha256"]:raise ValueError("Input differs: "+rel)
    def frame_for(brick,b):
        f=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b)
        for k,digest in f.source_evidence["local_hashes"].items():
            rel=Path(f.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest:raise ValueError("Quartet hash mismatch")
        return f
    catalog=[]
    for brick in BRICKS:
        f=frame_for(brick,"g")
        m=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=f,include_nonprimary=True)
        rel=Path(m.source_path).relative_to(root).as_posix()
        if m.source_sha256!=entries[rel]["sha256"]:raise ValueError("Tractor mismatch")
        catalog.extend(dict(s,source_brick=brick) for s in m.rows)
        del f,m
    if sum(ident(s)==TARGET_ID for s in catalog)!=1:raise ValueError("Target identity differs")
    cra=np.array([s["ra_deg"] for s in catalog]);cdec=np.array([s["dec_deg"] for s in catalog])
    sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in catalog])
    sig=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in catalog],bool)
    ordinary=np.array([s["brick_primary"] and ident(s)!=TARGET_ID for s in catalog],bool)
    width=float(ap["reference_common_core_fwhm_arcsec"]);node=np.asarray(prior["node"],float)
    kernels={}
    with zipfile.ZipFile(a.moffat_report) as z:
        for b in FIT_BANDS:
            raw=z.read(b+"-kernel.npy")
            if ps["bands"][b]["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(raw).hexdigest()!=ps["bands"][b]["kernel_sha256"]:
                raise ValueError("Frozen core mismatch")
            kernels[b]=np.load(io.BytesIO(raw),allow_pickle=False)
    assert psf_f3a_self_test([kernels[b] for b in FIT_BANDS])
    rows=[]
    for brick in BRICKS:
        frames={b:frame_for(brick,b) for b in BANDS}
        g=frames["g"];w=g.wcs;area=float(g.local_pixel_area_arcsec2);scale=np.sqrt(area)
        if any(f.native_grid_fingerprint!=g.native_grid_fingerprint for f in frames.values()):
            raise ValueError("Common grid differs")
        px,py=w.all_world2pix(cra,cdec,0);pos=np.column_stack((px,py))
        if not np.isfinite(pos).all():raise ValueError("Nonfinite catalogue position")
        for site in prior["positions"]:
            if site["brick"]!=brick or site["status"]!="EVALUATED_NOT_ADOPTED":continue
            cx,cy=site["center_xy_pix"];x0,y0,x1,y1=site["window_xyxy"]
            sl=np.s_[y0:y1,x0:x1];yy,xx=np.mgrid[y0:y1,x0:x1]
            ra0,dec0=map(float,w.all_pix2world(cx,cy,0))
            def forward(x,y):
                ra,dec=w.all_pix2world(x,y,0)
                return (ra-ra0)*np.cos(np.deg2rad(dec0))*3600.,(dec-dec0)*3600.
            e,n=forward(xx,yy);rad,_=ellipse(e,n,node);geom=rad<75.
            hard=np.logical_and.reduce([f.valid[sl] for f in frames.values()])
            own=~g.mask_reasons["NPRIMARY"][sl]
            if any(not np.array_equal(own,~f.mask_reasons["NPRIMARY"][sl]) for f in frames.values()):
                raise ValueError("Ownership mismatch")
            hard &= own;lp=pos-[x0,y0]
            base=hard&~circle_union(hard.shape,lp[sig],np.full(int(sig.sum()),3*width/scale))
            partition=circle_union(hard.shape,lp[ordinary],np.minimum(30.,np.maximum(3*width,3*sizes[ordinary]))/scale)
            if (native_boolean_mask_sha256(base&geom)!=site["support_sha256"]
                or native_boolean_mask_sha256(partition)!=site["partition_sha256"]
                or g.native_grid_fingerprint!=site["native_grid"]):
                raise ValueError("Frozen support differs")
            des=sky_fractional_aperture_weights(xx,yy,e,n,node,TOTAL_EDGES,forward,subpixels=(8,))
            ids=des["flat_indices"];W=des["weights"]["8"]
            point=np.zeros_like(e);point.ravel()[np.argmin((e-2.)**2+(n+2.)**2)]=1.
            comp=np.stack([fftconvolve(point,kernels[b],mode="same") for b in FIT_BANDS],axis=-1)
            bg=np.stack([frames[b].image_nMgy[sl] for b in FIT_BANDS],axis=-1)
            iv=np.stack([frames[b].invvar_nMgy2[sl] for b in FIT_BANDS],axis=-1)
            for label,rec in site["recovery13"].items():
                if "native_fractional_apertures" not in rec:continue
                truth=recovery13_truth(label,e,n,node,area,kernels)
                occult=(np.hypot(e-20.,n-15.)<12.) if label=="asymmetric_envelope" else np.zeros_like(geom)
                if native_boolean_mask_sha256(base&geom&~occult)!=rec["training_sha256"]:
                    raise ValueError("Frozen training support differs")
                keep=base&~occult&~(partition&~(np.hypot(e,n)<10.))
                fit=rec["fit"]
                corrected=bg+truth["signal"]+comp*np.asarray(rec["truth_compact_flux_nMgy"])-np.asarray(fit["sky_coefficients_nMgy_pix"])[:,0]-comp*np.asarray(fit["compact_flux_nMgy"])
                vk=keep.ravel()[ids];old=rec["native_fractional_apertures"]["cases"]["8"]
                np.testing.assert_allclose(W[:,vk]@corrected.reshape(-1,2)[ids][vk],old["observed_cumulative_nMgy"],rtol=1e-10,atol=1e-9)
                np.testing.assert_allclose(W[:,vk]@des["pixel_area_arcsec2"][vk],old["valid_cumulative_area_arcsec2"],rtol=1e-10,atol=1e-9)
                result=cross_psf_native_apertures(des,corrected,np.repeat(keep[...,None],2,axis=-1),iv,
                            [kernels[b] for b in FIT_BANDS],truth=truth["signal"])
                rows.append(dict(brick=brick,center_xy_pix=[cx,cy],morphology=label,result=result))
                print("PSF-F3a",brick,cx,cy,label,"area75",result["common_area_arcsec2"][-1],flush=True)
        del frames,g
    if len(rows)!=26:raise ValueError("Frozen scene census differs")
    for rel,d in entries.items():
        if sha(root/rel)!=d["sha256"]:raise ValueError("Original changed: "+rel)
    for name,(path,digest) in inputs.items():
        if sha(path)!=digest:raise ValueError("Receipt changed: "+name)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise ValueError("Checkout changed")
    out=dict(stage="PSF-F3a",git_commit=commit,git_dirty=False,originals_unchanged=True,
        parent_sha256={k:v[1] for k,v in inputs.items()},science_adopted=False,covariance_calibrated=False,
        independent_validation=False,wings_validated=False,spatial_transfer_validated=False,
        nonlinear_refits_performed=False,self_test_pass=True,rows=rows,
        wing_status={b:{k:wings["bands"][b][k]["status"] for k in ("p18","p20")} for b in BANDS},
        policy="Same verified native grid and frozen 26 injection scenes with real backgrounds; finite core cross convolution of signed corrected data, strict all-input footprint erosion, same output footprint before/after, 8x8 fractional aperture, exact adjoint white covariance of original pixels. No model infill, no deconvolution or mask renormalization, no PSF-wing calibration, no new fits, no z photometry, no physical adoption. Finite core used for both injection and matching; not independent PSF validation.")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"psf-f3a-cross-core-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("psf-cross-core.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0


PSF_F3A_SHA="84cc4abf13d3f5b90e70bf3e5bb84d8d9133f7aed0fdbe598422129f7f0b6ef9"
CCD_F9A_LINEAGE_SHA="2359b6e2fe6bb7f06dd7c88ff09c1c60d9e88c9d86b118389041ca18c2e02e36"
CCD_F9A_PREFLIGHT_SHA="ea9310b593727330e4549b426d2d0fcca61ec542ca64e526bbce32ad8db715df"


def ccd_f9a_rectangle(bounds,center,scale):
    """Catalogue rectangle only; no inference of valid detector coverage."""
    a,c,b,d=map(float,bounds);x,y=map(float,center)
    if not np.isfinite([a,c,b,d,x,y,scale]).all() or b<=a or d<=c or scale<=0:
        raise ValueError("Invalid CCD rectangle metadata")
    distance=float(np.hypot(max(a-x,x-b,0.),max(c-y,y-d,0.))*scale)
    margin=float(min(x-a,b-x,y-c,d-y)*scale)
    return dict(distance_arcsec=distance,signed_inside_margin_arcsec=margin,
                intersects_target75=distance<=75.,intersects_outer210=distance<=210.,
                rectangle_contains_target75=margin>=75.,rectangle_contains_outer210=margin>=210.)


def ccd_f9a_inventory(lineage):
    """Retain all nearby candidates and distinguish physical CCD/exposure IDs."""
    from benchmark_bk5n_ccd_lineage import key
    by_id={};census={}
    for brick in BRICKS:
        sample="dr11/"+brick
        meta=lineage["samples"][sample];tri=lineage["dr11_rectangle_triage"][sample]
        rows={key(row):row for row in meta["rows"]}
        boxes={tuple(row["identity"]):row for row in tri["rows"]}
        if len(rows)!=len(meta["rows"]) or len(boxes)!=len(tri["rows"]) or rows.keys()!=boxes.keys():
            raise ValueError("CCD lineage identity census differs")
        center=tri["target_xy_pix"];scale=tri["local_projected_pixel_scale_arcsec"]
        census[brick]={}
        for band in BANDS:
            census[brick][band]=dict(all_rows=0,target75=0,outer210=0,contains75=0,contains210=0)
        for ident,row in sorted(rows.items()):
            band=ident[3]
            if band not in census[brick]:raise ValueError("Unexpected CCD filter")
            b=boxes[ident];bounds=b["bounds_xyxy"]
            try:
                q=ccd_f9a_rectangle(bounds,center,scale)
            except ValueError:
                # Preserve malformed metadata; do not let a bad rectangle
                # quietly disappear from the candidate census.
                q=dict(status="BLOCKED_INVALID_RECTANGLE")
            if q.get("status") is None:
                np.testing.assert_allclose(q["distance_arcsec"],b["rectangle_distance_arcsec"],rtol=1e-10,atol=1e-8)
                if q["intersects_target75"]!=b["candidate_intersects_75arcsec_circle"]:
                    raise ValueError("Archived target rectangle flag differs")
            c=census[brick][band];c["all_rows"]+=1
            if q.get("status") is None:
                for name,flag in (("target75","intersects_target75"),("outer210","intersects_outer210"),
                                  ("contains75","rectangle_contains_target75"),("contains210","rectangle_contains_outer210")):
                    c[name]+=int(q[flag])
                if not q["intersects_outer210"]:continue
            else:
                c["blocked_rectangles"]=c.get("blocked_rectangles",0)+1
            rec=by_id.setdefault(ident,dict(physical_ccd_identity=ident,
                 exposure_identity=ident[:2],band=band,appearances=[]))
            rec["appearances"].append(dict(brick=brick,bounds_xyxy=bounds,rectangle=q,
                     metadata=row))
    result=[]
    for ident,rec in sorted(by_id.items()):
        a=rec["appearances"]
        # Only identity/processing fields must match across appearances;
        # coadd sky and brick clipping are allowed to differ.
        fields=("image_filename","image_hdu","width","height","plver","plprocid")
        conflicts=[name for name in fields if len({str(v["metadata"].get(name)) for v in a})>1]
        missing=[name for name in ("image_filename","image_hdu","width","height")
                 if any(v["metadata"].get(name) is None for v in a)]
        rec.update(metadata_conflicts=conflicts,missing_identity_fields=missing,
                   target75_candidate=any(v["rectangle"].get("intersects_target75",False) for v in a),
                   outer210_candidate=any(v["rectangle"].get("intersects_outer210",False) for v in a),
                   status="HOLD_METADATA_IDENTITY" if conflicts or missing else
                          "HOLD_RECTANGLE" if any(v["rectangle"].get("status") for v in a) else
                          "METADATA_CANDIDATE_NOT_VERIFIED")
        result.append(rec)
    summary={}
    for band in BANDS:
        rows=[v for v in result if v["band"]==band]
        target=[v for v in rows if v["target75_candidate"]]
        summary[band]=dict(nearby_unique_ccds=len(rows),target75_unique_ccds=len(target),
            target75_unique_exposures=len({tuple(v["exposure_identity"]) for v in target}),
            outer210_unique_ccds=sum(v["outer210_candidate"] for v in rows),
            metadata_blocked=sum(v["status"]!="METADATA_CANDIDATE_NOT_VERIFIED" for v in rows))
    return dict(brick_census=census,band_summary=summary,candidates=result)


def ccd_f9a_main():
    p=argparse.ArgumentParser(description="CCD-F9a offline metadata inventory; no FITS or archive requests")
    for name in ("directory","ccd-f9a-lineage-report","ccd11a-parent","psf-f3a-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    sources={"lineage":(a.ccd_f9a_lineage_report,CCD_F9A_LINEAGE_SHA),
             "ccd11a":(a.ccd11a_parent,CCD_F9A_PREFLIGHT_SHA),
             "psf_f3a":(a.psf_f3a_report,PSF_F3A_SHA)}
    for name,(path,digest) in sources.items():
        if sha(path)!=digest:raise ValueError("Frozen receipt differs: "+name)
    lineage=json.loads(a.ccd_f9a_lineage_report.read_text(encoding="utf-8-sig"))
    pre=json.loads(a.ccd11a_parent.read_text(encoding="utf-8-sig"))
    psf=read(a.psf_f3a_report,"psf-cross-core.json")
    if (not lineage["metadata_audit_complete"] or not lineage["originals_unchanged"]
        or lineage["parent_sha256"]!={"download":DOWNLOAD_SHA} or not lineage["metadata_only"]
        or pre["parent_sha256"]["lineage"]!=CCD_F9A_LINEAGE_SHA
        or pre["strict_exposures"]!=["77275"] or pre["quarantine_used"]
        or psf["git_commit"]!="246b878052083c40a917069f13498e671698ede5"
        or len(psf["rows"])!=26 or not psf["self_test_pass"] or psf["wings_validated"]
        or any(v["science_adopted"] or v["git_dirty"] for v in (lineage,pre,psf))):
        raise ValueError("Unexpected frozen receipt state")
    # Rectangle geometry oracle, including an anchor outside the box.
    q=ccd_f9a_rectangle([0,0,400,400],[200,200],1.)
    assert q["rectangle_contains_target75"] and not q["rectangle_contains_outer210"]
    q=ccd_f9a_rectangle([0,0,400,400],[430,440],1.)
    assert q["distance_arcsec"]==50. and q["intersects_target75"] and not q["rectangle_contains_target75"]
    assert not ccd_f9a_rectangle([0,0,400,400],[701,200],1.)["intersects_outer210"]
    inv=ccd_f9a_inventory(lineage)
    zmain={tuple(v["physical_ccd_identity"])[1:3] for v in inv["candidates"] if v["band"]=="z"
           and any(w["brick"]=="1508p682" and w["rectangle"].get("intersects_target75") for w in v["appearances"])}
    from benchmark_bk5n_ccd_archive import EXPECTED
    if zmain!=EXPECTED:raise ValueError("Historical z candidate census differs")
    for name,(path,digest) in sources.items():
        if sha(path)!=digest:raise RuntimeError("Receipt changed: "+name)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out=dict(stage="CCD-F9a",status="METADATA_INVENTORY_NOT_ADOPTED",git_commit=commit,git_dirty=False,
             parent_sha256={k:v[1] for k,v in sources.items()},science_adopted=False,independence_certified=False,
             calibration_adopted=False,psf_adopted=False,metadata_only=True,native_fits_read=False,
             archive_requests=False,downloads=False,synthetic_self_test_pass=True,
             historical_z_preflight=pre["exposures"],**inv,
             policy="Offline inventory of existing DR11 two-brick CCD lineage. Candidate distance to archived coadd bounding rectangle; 75 arcsec target and 210 arcsec outer radius triage only, not exact native CCD coverage. Deduplicate physical CCD and exposure identities, preserve all appearances and processing metadata, flag inconsistent or missing identity. No archive product discovery, no guessed URLs, no science adoption or quarantine use.")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"ccd-f9a-lineage-inventory-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:json.dump(clean(out),f,indent=2,allow_nan=False)
    print(json.dumps(inv["band_summary"],indent=2),flush=True)
    print("Report:",dest,flush=True)
    return 0


CCD_F9A_SHA="5319b864300b6a1f97f6d0fedab8a2819a366557226bcf4a1839fef45d993337"
CCD_F9B_OLD_DOWNLOAD_SHA="2de8cb0700416327050395cc0adba04378d0169c9cdff5cfff1ebe2fd8dba425"


def ccd_f9b_exposures(inv):
    import re
    groups={}
    for r in inv["candidates"]:
        cam,exp,ccd,band=r["physical_ccd_identity"]
        m=r["appearances"][0]["metadata"]
        if (r["status"]!="METADATA_CANDIDATE_NOT_VERIFIED" or r["metadata_conflicts"] or r["missing_identity_fields"]
            or tuple(r["exposure_identity"])!=(cam,exp) or str(m["expnum"])!=exp or m["ccdname"]!=ccd or m["filter"]!=band):
            raise ValueError("Candidate identity differs")
        name=Path(m["image_filename"]).name
        instrument="ksb" if cam=="90prime" and band in ("g","r") else "k4m" if cam=="mosaic" and band=="z" else None
        token="zd" if band=="z" else band
        match=re.fullmatch(r"("+str(instrument)+r"_\d{6}_\d{6})_ooi_"+token+r"_ls9\.fits\.fz",name)
        if instrument is None or not match:raise ValueError("Unrecognized frozen OOI basename: "+name)
        item=groups.setdefault((cam,exp),dict(camera=cam,expnum=exp,band=band,
            prefix=match.group(1),ooi_basename=name,ccds=[]))
        if item["ooi_basename"]!=name or item["band"]!=band:raise ValueError("Exposure filename conflict")
        if any(q["ccdname"]==ccd or q["image_hdu"]==m["image_hdu"] for q in item["ccds"]):
            raise ValueError("Duplicate detector or HDU")
        item["ccds"].append(dict(ccdname=ccd,image_hdu=m["image_hdu"],width=m["width"],height=m["height"],
            plver=m.get("plver"),plprocid=m.get("plprocid"),target75_candidate=r["target75_candidate"],
            rectangle_contains75=any(a["rectangle"].get("rectangle_contains_target75",False) for a in r["appearances"])))
    result=list(groups.values())
    if len(result)!=15 or len({q["prefix"] for q in result})!=15 or sum(len(q["ccds"]) for q in result)!=18:
        raise ValueError("Frozen F9a exposure census differs")
    return result


def ccd_f9b_match(item,receipts):
    from pathlib import PurePosixPath
    from benchmark_bk5n_ccd_archive import FIELDS,parse_response,API
    records={}
    for field in ("archive_filename","original_filename"):
        q=receipts.get(field,{})
        if q.get("parse_status")!="PARSED" or q.get("http_status")!=200 or q.get("limit_reached"):
            return dict(status="HOLD_QUERY",products={},inventory=[])
        spec=dict(outfields=FIELDS,search=[[field,item["prefix"],"contains"]])
        raw=q["response_body_utf8"].encode("utf-8")
        if (q["query"]!=spec or q["endpoint"]!=API or q["response_bytes"]!=len(raw)
            or q["response_sha256"]!=hashlib.sha256(raw).hexdigest()):
            raise ValueError("Archive receipt provenance differs")
        body=json.loads(raw);rows=parse_response(body,FIELDS)
        if (rows!=q["rows"] or body[0]!=q["response_metadata"] or len(rows)>=100
            or len(rows)!=q["raw_record_count"] or body[0].get("PARAMETERS",{}).get("json_payload")!=spec):
            raise ValueError("Archive response replay differs")
        for r in rows:
            digest=r["md5sum"].lower()
            if digest in records and records[digest]!=r:
                return dict(status="HOLD_CONFLICTING_ARCHIVE_RECORD",products={},inventory=list(records.values()))
            records[digest]=r
    products={}
    expected_instrument="90prime" if item["camera"]=="90prime" else "mosaic3"
    for role in ("ooi","oow","ood"):
        name=item["ooi_basename"].replace("_ooi_","_"+role+"_",1)
        matches=[r for r in records.values() if PurePosixPath(str(r["archive_filename"])).name==name]
        good=(len(matches)==1 and str(matches[0]["instrument"]).casefold()==expected_instrument
              and str(matches[0]["proc_type"]).casefold()=="instcal" and bool(matches[0]["original_filename"]))
        products[role]=dict(expected_basename=name,matching_records=matches,
            status="METADATA_EXACT_BASENAME_CANDIDATE" if good else "HOLD_MISSING_AMBIGUOUS_OR_INSTRUMENT")
    good=all(v["status"]=="METADATA_EXACT_BASENAME_CANDIDATE" for v in products.values())
    if good:
        rr=[v["matching_records"][0] for v in products.values()]
        good=(len({r["md5sum"].lower() for r in rr})==3
              and len({PurePosixPath(str(r["original_filename"])).name for r in rr})==1)
        if item["camera"]=="mosaic":
            good=good and PurePosixPath(str(rr[0]["original_filename"])).name=="mos3."+item["expnum"]+".fits"
    return dict(status="METADATA_TRIPLET_CANDIDATE_NOT_VERIFIED" if good else "HOLD_TRIPLET_METADATA",
                products=products,inventory=list(records.values()))


def ccd_f9b_main():
    from benchmark_bk5n_ccd_archive import query,self_test
    p=argparse.ArgumentParser(description="CCD-F9b exact basename archive metadata lookup only")
    for name in ("directory","ccd-f9a-report","ccd-f9b-old-download"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--query-metadata",action="store_true")
    a=p.parse_args();root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    sources={"ccd_f9a":(a.ccd_f9a_report,CCD_F9A_SHA),"historical_ccd_download":(a.ccd_f9b_old_download,CCD_F9B_OLD_DOWNLOAD_SHA)}
    for name,(path,digest) in sources.items():
        if sha(path)!=digest:raise ValueError("Frozen receipt differs: "+name)
    inv=json.loads(a.ccd_f9a_report.read_text(encoding="utf-8-sig"))
    old=json.loads(a.ccd_f9b_old_download.read_text(encoding="utf-8-sig"))
    if (inv["git_commit"]!="f143ee855bb1e6b3a9e4fd7c5149243666421fcc"
        or inv["git_dirty"] or inv["science_adopted"] or not inv["metadata_only"]
        or inv["downloads"] or len(inv["candidates"])!=18 or old["science_adopted"] or old["git_dirty"]
        or old["parent_sha256"]["lineage"]!=CCD_F9A_LINEAGE_SHA):
        raise ValueError("Unexpected parent receipt")
    selected=ccd_f9b_exposures(inv);self_test()
    old_by_key={(str(v["expnum"]),v["role"]):v for v in old["results"]}
    if len(old_by_key)!=12 or len(old["results"])!=12:raise ValueError("Historical product census differs")
    rows=[];control=None
    if a.query_metadata:
        try:control=query()
        except Exception as exc:control=dict(parse_status="BLOCKED_TRANSPORT",error=type(exc).__name__,message=str(exc))
    service_ok=bool(control and control.get("parse_status")=="PARSED" and control.get("http_status")==200 and len(control["rows"])==1)
    for item in selected:
        receipt={}
        if service_ok:
            for field in ("archive_filename","original_filename"):
                try:receipt[field]=query(field,item["prefix"])
                except Exception as exc:receipt[field]=dict(parse_status="BLOCKED_TRANSPORT",error=type(exc).__name__,message=str(exc))
        try:
            result=ccd_f9b_match(item,receipt) if service_ok else dict(status="HOLD_SERVICE_CONTROL" if a.query_metadata else "NOT_QUERIED",products={},inventory=[])
        except (ValueError,KeyError,TypeError) as exc:
            result=dict(status="HOLD_RESPONSE_REPLAY",products={},inventory=[],error=str(exc))
        history={}
        if item["camera"]=="mosaic":
            for role in ("ooi","oow","ood"):
                prior=old_by_key.get((item["expnum"],role))
                if prior is None:continue
                hits=result["products"].get(role,{}).get("matching_records",[])
                expected=prior["expected_md5"].lower()
                current=[r["md5sum"].lower() for r in hits]
                transfer=prior.get("transfer",{})
                quarantine=transfer.get("quarantine",{})
                actual=quarantine.get("actual_md5") or transfer.get("actual_md5")
                history[role]=dict(previous_status=prior["status"],previous_expected_md5=expected,
                    previous_quarantined_or_received_md5=actual,current_exact_basename_md5=current,
                    old_expected_still_listed=expected in current,
                    old_received_now_listed=bool(actual and actual.lower() in current),
                    prior_byte_status_unchanged=True)
        rows.append(dict(**item,queries=receipt,result=result,historical_comparison=history))
        print("CCD-F9b",item["camera"],item["expnum"],item["band"],result["status"],flush=True)
    for name,(path,digest) in sources.items():
        if sha(path)!=digest:raise RuntimeError("Receipt changed: "+name)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out=dict(stage="CCD-F9b",git_commit=commit,git_dirty=False,science_adopted=False,
        parent_sha256={k:v[1] for k,v in sources.items()},metadata_only=True,native_fits_read=False,downloads=False,
        queries_authorized=a.query_metadata,control_query=control,service_control_pass=service_ok,
        exact_cp_identity_verified=False,calibration_adopted=False,psf_adopted=False,independence_certified=False,
        synthetic_parser_self_test_pass=True,rows=rows,exposure_count=len(rows),
        triplet_metadata_candidates=sum(v["result"]["status"]=="METADATA_TRIPLET_CANDIDATE_NOT_VERIFIED" for v in rows),
        policy="15 unique exposure prefixes, two bounded metadata searches each plus service control. Exact basename role selection, instrument/InstCal and common raw filename consistency. Preserve raw response bodies, malformed/ambiguous/missing states and historical z expected/received digest comparisons. No FITS retrieval, archive byte acceptance, quarantine promotion or calibration.")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"ccd-f9b-archive-metadata-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:json.dump(clean(out),f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0


def main():
    import sys
    if "--ccd-f9a-report" in sys.argv[1:]:
        return ccd_f9b_main()
    if "--ccd-f9a-lineage-report" in sys.argv[1:]:
        return ccd_f9a_main()
    if "--psf-f6b-parent" in sys.argv[1:]:
        return psf_f3a_main()
    if "--aperture-f6a-report" in sys.argv[1:]:
        return native_matched_main()
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report","target-report"):
        p.add_argument("--"+name,type=Path,required=True)
    for name in ("injection-report","weight-report","holdout-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--robust-scale-report",type=Path,help="CORE-05d2a frozen T02c")
    p.add_argument("--recovery-error-report",type=Path,help="CORE-05d2a frozen CORE-05d1")
    p.add_argument("--scene-contrast-report",type=Path,help="SCENE-06a: source-associated nuisance experiment")
    p.add_argument("--scene-nuisance-report",type=Path,help="SCENE-06b: known-position compact substructure stress")
    p.add_argument("--member-knot-report",type=Path,help="SCENE-06c: native local PSF and diffuse recovery")
    p.add_argument("--native-knot-report",type=Path,help="SCENE-06d: extended-source morphology stress")
    p.add_argument("--joint-sky-report",type=Path,help="SKY-07b frozen SKY-07a")
    p.add_argument("--sky-recovery-report",type=Path,help="GEOM-08b frozen SKY-07b")
    p.add_argument("--free-geometry-report",type=Path,help="GEOM-08b frozen GEOM-08a")
    p.add_argument("--z-diagnostic-report",type=Path,help="RECOVERY-13a frozen CCD-11c; independent z HOLD")
    p.add_argument("--asymptotic-report",type=Path,help="RECOVERY-13a frozen TOTAL-10f")
    p.add_argument("--recovery13a-report",type=Path,help="RECOVERY-13b: frozen fit replay and error decomposition")
    p.add_argument("--recovery13b-report",type=Path,help="RECOVERY-13c: external sky spatial holdout and fixed-aperture sensitivity")
    p.add_argument("--recovery13c-report",type=Path,help="RECOVERY-13d: frozen catalogue-neighborhood mask stress")
    p.add_argument("--recovery13d-report",type=Path,help="RECOVERY-13e: leave-site-out empirical moment GLS")
    p.add_argument("--recovery13e-report",type=Path,help="RECOVERY-13f: conditional full fitted-data white covariance")
    p.add_argument("--recovery13f-report",type=Path,help="RECOVERY-13g: conditional coherent group stresses and GLS")
    p.add_argument("--recovery13g-report",type=Path,help="RECOVERY-13h: joint aperture and fitted geometry response in GLS")
    p.add_argument("--recovery13h-report",type=Path,help="RECOVERY-13i: alternative fixed-donor covariance and donor switching")
    p.add_argument("--recovery13i-report",type=Path,help="RECOVERY-13j: finite data perturbation and profiled active-set refits")
    p.add_argument("--recovery13j-report",type=Path,help="APERTURE-F6a: WCS native fractional aperture convergence")
    a=p.parse_args()
    recovery13=a.z_diagnostic_report is not None
    fractional_test=a.recovery13j_report is not None
    recovery13j=a.recovery13i_report is not None
    recovery13i=a.recovery13h_report is not None
    recovery13h=a.recovery13g_report is not None
    recovery13g=a.recovery13f_report is not None
    recovery13f=a.recovery13e_report is not None
    recovery13e=a.recovery13d_report is not None
    recovery13d=a.recovery13c_report is not None
    recovery13c=a.recovery13b_report is not None
    recovery13b=a.recovery13a_report is not None
    if recovery13b and not recovery13:p.error("RECOVERY-13b requires RECOVERY-13a inputs")
    if recovery13c and not recovery13b:p.error("RECOVERY-13c requires both RECOVERY-13a and 13b receipts")
    if recovery13d and not recovery13c:p.error("RECOVERY-13d requires RECOVERY-13a/b/c receipts")
    if recovery13e and not recovery13d:p.error("RECOVERY-13e requires RECOVERY-13a/b/c/d receipts")
    if recovery13f and not recovery13e:p.error("RECOVERY-13f requires RECOVERY-13a/b/c/d/e receipts")
    if recovery13g and not recovery13f:p.error("RECOVERY-13g requires RECOVERY-13a/b/c/d/e/f receipts")
    if recovery13h and not recovery13g:p.error("RECOVERY-13h requires RECOVERY-13a/b/c/d/e/f/g receipts")
    if recovery13i and not recovery13h:p.error("RECOVERY-13i requires RECOVERY-13a/b/c/d/e/f/g/h receipts")
    if recovery13j and not recovery13i:p.error("RECOVERY-13j requires RECOVERY-13a/b/c/d/e/f/g/h/i receipts")
    if fractional_test and not recovery13j:p.error("APERTURE-F6a requires all RECOVERY-13a through j receipts")
    if recovery13!=(a.asymptotic_report is not None):
        p.error("RECOVERY-13a requires both frozen z and asymptotic receipts")
    if recovery13 and any(v is not None for v in (a.robust_scale_report,a.recovery_error_report,a.scene_contrast_report,
            a.scene_nuisance_report,a.member_knot_report,a.native_knot_report,a.joint_sky_report,a.sky_recovery_report,a.free_geometry_report)):
        p.error("RECOVERY-13a is a separate mode, not a replay of earlier fitting modes")
    geometry_recovery=a.free_geometry_report is not None
    if geometry_recovery!=(a.sky_recovery_report is not None) or (geometry_recovery and a.joint_sky_report is None):
        raise ValueError("GEOM-08b requires SKY-07a/b and GEOM-08a")
    sky_recovery=a.joint_sky_report is not None
    if sky_recovery and (a.scene_nuisance_report is None or a.member_knot_report is not None or a.native_knot_report is not None):
        raise ValueError("SKY-07b requires SCENE-06a parents but not knot/morphology modes")
    extended=a.native_knot_report is not None
    local_knots=a.member_knot_report is not None
    if extended and not local_knots:
        raise ValueError("SCENE-06d requires SCENE-06c parents")
    knots=a.scene_nuisance_report is not None
    if local_knots and not knots:
        raise ValueError("SCENE-06c requires SCENE-06b parents")
    scene=a.scene_contrast_report is not None
    if knots and not scene:
        raise ValueError("SCENE-06b requires SCENE-06a parents")
    influence=a.robust_scale_report is not None
    if scene and not influence:
        raise ValueError("SCENE-06a also requires frozen robust-scale and recovery reports")
    if influence!=(a.recovery_error_report is not None):
        raise ValueError("Both CORE-05d2a archives are required")
    root=a.directory.resolve(strict=True)
    paths={k:getattr(a,k+"_report") for k in ("download","scene","aperture","moffat","geometry","target")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA,"geometry":GEO_SHA,"target":P4_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    if sha(a.injection_report)!=P5_SHA or sha(a.weight_report)!=WEIGHT_SHA or sha(a.holdout_report)!=HOLDOUT_SHA:
        raise ValueError("Frozen experiment receipt differs")
    previous=read(a.injection_report,"spatial-injection.json")
    weights=read(a.weight_report,"weight-audit.json")
    holdout=read(a.holdout_report,"scene-holdout.json")
    if (previous["parent_sha256"]!=hashes or weights["parent_sha256"]!=dict(hashes,injection=P5_SHA)
        or any(holdout["parent_sha256"][k]!=v for k,v in dict(hashes,injection=P5_SHA).items())
        or holdout["git_commit"]!="95e12e5485eacbef13993a8f5a35bc6f5090a16d"
        or not holdout["full_replay_pass"] or not weights["baseline_replay_pass"]
        or previous["position_counts"]!={"BLOCKED_COVERAGE":7,"BLOCKED_TARGET_PROXIMITY":2,"EVALUATED_NOT_ADOPTED":9}
        or weights["position_counts"]!=previous["position_counts"]
        or any(v["git_dirty"] or v["science_adopted"] or not v["originals_unchanged"] for v in (previous,weights,holdout))):
        raise ValueError("Unexpected parent lineage")
    oldsites={(v["brick"],*v["center_xy_pix"]):v for v in weights["positions"]}
    if len(oldsites)!=18:raise ValueError("Unexpected site census")
    if influence:
        if sha(a.robust_scale_report)!=ROBUST_SHA or sha(a.recovery_error_report)!=RECOVERY_SHA:
            raise ValueError("Frozen CORE-05d2a archive differs")
        archived=read(a.robust_scale_report,"robust-scale.json")
        recovery=read(a.recovery_error_report,"spatial-covariance.json")
        if (archived["git_commit"]!="9e209616512d0a7e331171471b7c98556310eef6" or
                archived["git_dirty"] or not archived["originals_unchanged"] or
                archived["science_adopted"] or archived["covariance_calibrated"] or
                archived["parent_sha256"]!=dict(hashes,injection=P5_SHA,weight=WEIGHT_SHA,holdout=HOLDOUT_SHA) or
                recovery["git_commit"]!="8a2bf8e4bf40c0ec22518d1d0849a88a44c5f829" or
                not recovery["core05c2_replay_pass"] or not recovery["recovery_self_test_pass"] or
                recovery["science_adopted"] or recovery["covariance_calibrated"] or
                recovery["recovery_parent_sha256"]!={"weight":WEIGHT_SHA,"robust":ROBUST_SHA}):
            raise ValueError("Unexpected CORE-05d2a lineage")
        archived_sites={(v["brick"],*v["center_xy_pix"]):v for v in archived["positions"]}
        if len(archived_sites)!=18:
            raise ValueError("Archived site inventory differs")
    if scene:
        if sha(a.scene_contrast_report)!=SCENE_CONTRAST_SHA:
            raise ValueError("Frozen CORE-05b source contrast differs")
        contrast=read(a.scene_contrast_report,"noise-transfer.json")
        if (contrast["git_commit"]!="20c4fcdf852f034a0b8b6b26f5407ba40a6f3b2b" or
                not contrast["core05a_replay_pass"] or contrast["science_adopted"] or
                contrast["covariance_calibrated"] or contrast["parent_sha256"]["weight"]!=WEIGHT_SHA):
            raise ValueError("Unexpected SCENE-06a lineage")
    if knots:
        if sha(a.scene_nuisance_report)!=SCENE_NUISANCE_SHA:
            raise ValueError("Frozen SCENE-06a differs")
        knot_prior=read(a.scene_nuisance_report,"robust-scale.json")
        if (knot_prior["git_commit"]!="afdb1483e996eb65d6c8e0988de5cad4e7c91764" or
                knot_prior["git_dirty"] or not knot_prior["originals_unchanged"] or
                not knot_prior["scene_baseline_replay_pass"] or knot_prior["n_scene_fits"]!=288 or
                knot_prior["science_adopted"] or knot_prior["covariance_calibrated"] or
                knot_prior["parent_sha256"]!=dict(hashes,injection=P5_SHA,weight=WEIGHT_SHA,
                    holdout=HOLDOUT_SHA,robust=ROBUST_SHA,recovery=RECOVERY_SHA,source_contrast=SCENE_CONTRAST_SHA)):
            raise ValueError("Unexpected SCENE-06b lineage")
        knot_sites={(v["brick"],*v["center_xy_pix"]):v for v in knot_prior["positions"]}
        if len(knot_sites)!=18:
            raise ValueError("Unexpected knot site inventory")
    if local_knots:
        if sha(a.member_knot_report)!=MEMBER_KNOT_SHA:
            raise ValueError("Frozen SCENE-06b differs")
        member=read(a.member_knot_report,"robust-scale.json")
        if (member["git_commit"]!="ca014fee62f1db0abda1c49fdd4b5098581ecbf9" or
                member["git_dirty"] or not member["originals_unchanged"] or
                not member["knot_self_test_pass"] or member["n_knot_fits"]!=288 or
                member["science_adopted"] or member["covariance_calibrated"] or
                member["parent_sha256"]!=dict(knot_prior["parent_sha256"],scene_nuisance=SCENE_NUISANCE_SHA)):
            raise ValueError("Unexpected SCENE-06c lineage")
        member_sites={(v["brick"],*v["center_xy_pix"]):v for v in member["positions"]}
        if len(member_sites)!=18:
            raise ValueError("Unexpected member site inventory")
    if extended:
        if sha(a.native_knot_report)!=NATIVE_KNOT_SHA:
            raise ValueError("Frozen SCENE-06c differs")
        native=read(a.native_knot_report,"robust-scale.json")
        if (native["git_commit"]!="2deef9d54242c5dd3fae97819a8c365aa006e169" or
                native["git_dirty"] or not native["originals_unchanged"] or
                not native["local_knot_self_test_pass"] or native["n_local_knot_records"]!=288 or
                native["science_adopted"] or native["covariance_calibrated"] or
                native["parent_sha256"]!=dict(member["parent_sha256"],member_knot=MEMBER_KNOT_SHA)):
            raise ValueError("Unexpected SCENE-06d lineage")
        native_sites={(v["brick"],*v["center_xy_pix"]):v for v in native["positions"]}
        if len(native_sites)!=18:
            raise ValueError("Unexpected native knot inventory")
    if sky_recovery:
        if sha(a.joint_sky_report)!=JOINT_SKY_SHA:
            raise ValueError("Frozen SKY-07a differs")
        sky_prior=read(a.joint_sky_report,"joint-scene.json")
        if (sky_prior["git_commit"]!="f0133d647a4668eea061ba090aff5465e2fa486f" or
                sky_prior["git_dirty"] or not sky_prior["originals_unchanged"] or
                not sky_prior["sky07_self_test_pass"] or not sky_prior["sky07_external_replay_pass"] or
                sky_prior["n_sky07_attempts"]!=40 or sky_prior["science_adopted"] or
                sky_prior["covariance_calibrated"] or tuple(sky_prior["target"])!=TARGET or
                (sky_prior["release"],sky_prior["region"])!=(RELEASE,REGION) or
                any(sky_prior["parent_sha256"][k]!=v for k,v in dict(hashes,target=P4_SHA,injection=P5_SHA).items())):
            raise ValueError("Unexpected SKY-07b lineage")
    if geometry_recovery:
        if sha(a.free_geometry_report)!=FREE_GEOMETRY_SHA or sha(a.sky_recovery_report)!=SKY_RECOVERY_SHA:
            raise ValueError("Frozen GEOM-08b parents differ")
        geom=read(a.free_geometry_report,"joint-scene.json")
        recovery=read(a.sky_recovery_report,"robust-scale.json")
        if (geom["git_commit"]!="a6e393f8e6634cc40e27e454d25e3b9df2dc3958" or
                geom["n_geom08_attempts"]!=16 or not geom["geom08_self_test_pass"] or not geom["geom08_baseline_response_pass"] or
                geom["parent_sha256"]["joint_sky"]!=JOINT_SKY_SHA or geom["parent_sha256"]["sky_recovery"]!=SKY_RECOVERY_SHA or
                recovery["git_commit"]!="a5f83ef46556267c6eac37adca33d6662170b21f" or
                recovery["n_sky_recovery_attempts"]!=288 or not recovery["sky_recovery_self_test_pass"] or
                recovery["parent_sha256"]!=dict(knot_prior["parent_sha256"],scene_nuisance=SCENE_NUISANCE_SHA,joint_sky=JOINT_SKY_SHA) or
                any(q["git_dirty"] or q["science_adopted"] or q["covariance_calibrated"] or not q["originals_unchanged"] for q in (geom,recovery))):
            raise ValueError("Unexpected GEOM-08b lineage")
        recovery_sites={(v["brick"],*v["center_xy_pix"]):v for v in recovery["positions"]}
        if len(recovery_sites)!=18:
            raise ValueError("Unexpected geometry site census")
    ap=read(a.aperture_report,"aperture-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    prior=read(a.target_report,"spatial-target.json")
    for parent in (ap,ps,prior):
        if (tuple(parent["target"])!=TARGET or parent["brick"]!=BRICK or parent["science_adopted"]
            or parent["git_dirty"] or not parent["originals_unchanged"]
            or (parent["release"],parent["region"])!=(RELEASE,REGION)):
            raise ValueError("Unexpected parent identity")
    if (prior["git_commit"]!=P4_COMMIT or prior["parent_sha256"]!={k:v for k,v in hashes.items() if k!="target"}
        or prior["frozen_estimator_blob"]!=FROZEN_BLOB or not prior["synthetic_self_test_pass"]
        or not prior["p21_replay_pass"] or prior["covariance_calibrated"]):
        raise ValueError("Unexpected P4 lineage")
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    if git("rev-parse","HEAD:scripts/benchmark_kdg61_spatial_injection.py")!=FROZEN_BLOB:
        raise ValueError("Frozen estimator changed")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_weight_audit.py")!="7083d1da17c8713860c0ecbb0ccce5acbbc7da2c":raise ValueError("Frozen T02a source differs")
    self_test()
    scale_self_test()
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Input differs: "+rel)
    def frame_for(brick,b):
        f=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b)
        for k,digest in f.source_evidence["local_hashes"].items():
            rel=Path(f.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest: raise ValueError("Quartet hash mismatch")
        return f
    catalog=[]
    for brick in BRICKS:
        f=frame_for(brick,"g")
        m=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=f,include_nonprimary=True)
        rel=Path(m.source_path).relative_to(root).as_posix()
        if m.source_sha256!=entries[rel]["sha256"]: raise ValueError("Tractor mismatch")
        catalog.extend(dict(s,source_brick=brick) for s in m.rows)
        del f,m
    if sum(ident(s)==TARGET_ID for s in catalog)!=1: raise ValueError("Target candidate identity")
    cra=np.array([s["ra_deg"] for s in catalog]);cdec=np.array([s["dec_deg"] for s in catalog])
    sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in catalog])
    sig=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in catalog],bool)
    ordinary=np.array([s["brick_primary"] and ident(s)!=TARGET_ID for s in catalog],bool)
    width=float(ap["reference_common_core_fwhm_arcsec"])
    kernels={}
    with zipfile.ZipFile(a.moffat_report) as z:
        for b in FIT_BANDS:
            raw=z.read(b+"-kernel.npy")
            if ps["bands"][b]["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(raw).hexdigest()!=ps["bands"][b]["kernel_sha256"]:
                raise ValueError("Frozen core mismatch")
            kernels[b]=np.load(io.BytesIO(raw),allow_pickle=False)
    node=np.array(prior["profiles"]["reference"]["node"],float);node[:2]=0.
    noise=np.array(prior["coherent_scale_hypothesis"],float)
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        target=TARGET,release=RELEASE,region=REGION,band_order=FIT_BANDS,
        git_commit=git("rev-parse","HEAD"),git_dirty=False,parent_sha256=dict(hashes,injection=P5_SHA,weight=WEIGHT_SHA,holdout=HOLDOUT_SHA),baseline_replay_fits=0,
        frozen_estimator_blob=FROZEN_BLOB,synthetic_self_test_pass=True,
        covariance_calibrated=False,masked_flux_reconstructed=False,
        design="18 fixed native grid positions in two existing bricks, no replacements, guard on entire crop against target anchor; shared field/exposures not independent. No residual-based site selection.",
        truth_policy="Known P4 q/PA, same finite main-brick Moffat PSF for generation and inversion; exact sampled radial interpolation; fixed catalogues and IVAR. No detection, deblending, source photon noise or upstream CCD recovery. Neighbor PSF transfer hypothetical.",
        mask_policy="P4 common grz hard validity + native primary + significant Gaia PSF disks; partition ordinary primary rows from both catalogues excluding explicit BK5N ID; capped 30arcsec.",
        sky_policy="Local paired tile median on injected image, 95–120 arcsec circle, same native hard and ownership, sky-only semantic bits and uncapped inclusive source veto. Retain zero and local constant controls.",
        scale_policy=prior["scale_policy"],coherent_scale_hypothesis=noise,
        truth_cases=TRUTHS,truth_color_gr=COLOR,node=node,edges_arcsec=EDGES,
        coverage_thresholds=THRESHOLDS,centers_pix=CENTERS,crop_arcsec=CROP,
        sky_annulus_arcsec=[SKY_INNER,SKY_OUTER],target_guard_arcsec=TARGET_GUARD,
        modes=MODES,positions=[],precision_policies=POLICIES,transition_policies=POLICIES,
        robust_policy="Bandwise separable soft-L1: sum 2*(tau/sigma)^2*(sqrt(1+(r/tau)^2)-1), tau=2*conditional_sigma of independently selected transition policy. Near zero precision=1/sigma^2; influence=1/sqrt(1+(r/tau)^2). Coupled joint soft-L1 replays retained as bridge; not equivalent to separable diagonal cells. Conditional loss, no likelihood or covariance calibration.")
    if recovery13:
        if sha(a.z_diagnostic_report)!=Z12_SHA or sha(a.asymptotic_report)!=TOTAL13_PARENT_SHA:
            raise ValueError("Frozen RECOVERY-13a parent differs")
        z12=json.loads(a.z_diagnostic_report.read_text(encoding="utf-8-sig"))
        if z12["science_adopted"] or z12["quarantine_used"] or z12["git_dirty"] or not z12["comparison"]["self_test_pass"] or z12["parent_sha256"]["asymptotic"]!=TOTAL13_PARENT_SHA:
            raise ValueError("Unexpected Z12 parent")
        t13=read(a.asymptotic_report,"joint-scene.json")
        if t13["science_adopted"] or t13["covariance_calibrated"] or not t13["total10f_self_test_pass"]:
            raise ValueError("Unexpected TOTAL-10f parent")
        if git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!="916a985f89e41038b03dc9306b548036e01ad2c7":
            raise ValueError("Frozen joint scene helper differs")
        out["parent_sha256"].update(z12=Z12_SHA,asymptotic=TOTAL13_PARENT_SHA)
        out.update(recovery13_self_test_pass=recovery13_self_test(),z_status="HOLD_NATIVE_DIFFUSE_PROFILE_ANOMALY",
                   independent_validation=False,recovery13_cases=RECOVERY13_CASES,
                   recovery13_policy="Nine pre-screened sites, three new analytic injected g/r truths per site; joint constant sky and free geometry, known compact position and fitted amplitude, positive outer nuisance, frozen masks plus fixed additional occultation for asymmetric envelope. Direct analytic truth samples, same finite core kernels. Three missing-light estimators; conditional donor-only white GLS at 60/75 arcsec, NOT TOTAL-10e full shared fit-data covariance. No detection, deblending, independent fields, calibrated covariance, or photometry adoption. Truth used for simulation and scoring, not fit initialization or shape selection.")
    if recovery13b:
        if sha(a.recovery13a_report)!=RECOVERY13A_SHA:raise ValueError("Frozen RECOVERY-13a receipt differs")
        old13=read(a.recovery13a_report,"robust-scale.json")
        if (old13["git_commit"]!="ec3a96d895fe6e70b072faca332f5c61f1cc846e" or old13["git_dirty"]
            or old13["science_adopted"] or old13["covariance_calibrated"] or old13["independent_validation"]
            or not old13["originals_unchanged"] or not old13["recovery13_self_test_pass"]
            or old13["parent_sha256"]!=out["parent_sha256"] or old13["n_recovery13_attempts"]!=27):
            raise ValueError("Unexpected RECOVERY-13a receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in old13["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13a site census")
        out["parent_sha256"]["recovery13a"]=RECOVERY13A_SHA
        out.update(recovery13b_self_test_pass=recovery13b_self_test(),recovery13b_policy=
            "Fixed archived nonlinear and GLS fits, exact native restoration replay. Signed cumulative error decomposed into real field minus fitted sky (includes contaminants and noise), compact residual, truth-only donor transfer, and fitted fallback-model bias. Not causal sky separation, new fitting, covariance calibration or independent validation.")
    if recovery13c:
        if sha(a.recovery13b_report)!=RECOVERY13B_SHA:raise ValueError("Frozen RECOVERY-13b receipt differs")
        oldb=read(a.recovery13b_report,"robust-scale.json")
        if (oldb["git_commit"]!="70edd3c49539cb8e62d9ebf1e549db8998dd9b6c" or oldb["git_dirty"]
            or oldb["science_adopted"] or oldb["covariance_calibrated"] or oldb["independent_validation"]
            or not oldb["originals_unchanged"] or not oldb["recovery13b_archived_fit_replay_pass"]
            or not oldb["recovery13b_self_test_pass"] or oldb["parent_sha256"]!=out["parent_sha256"]
            or oldb["recovery13b_decomposition_count"]!=78):
            raise ValueError("Unexpected RECOVERY-13b receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in oldb["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13b site census")
        out["parent_sha256"]["recovery13b"]=RECOVERY13B_SHA
        out.update(recovery13c_self_test_pass=recovery13c_self_test(),recovery13c_policy=
            "External-only robust constant/plane on archived fitted scene residual, four leave-quadrant-out predictions, fixed scene/masks/donors/fallback. Plane requires full target hull. No truth in candidate fitting or holdout; no automatic selection, no scene or GLS refits, no covariance calibration, no adoption.")
    if recovery13d:
        if sha(a.recovery13c_report)!=RECOVERY13C_SHA:raise ValueError("Frozen RECOVERY-13c receipt differs")
        oldc=read(a.recovery13c_report,"robust-scale.json")
        if (oldc["git_commit"]!="0f75a94d00e8bbb2032cf923a1bd591d2068538e" or oldc["git_dirty"]
            or oldc["science_adopted"] or oldc["covariance_calibrated"] or oldc["independent_validation"]
            or not oldc["originals_unchanged"] or not oldc["recovery13b_archived_fit_replay_pass"]
            or not oldc["recovery13c_self_test_pass"] or oldc["parent_sha256"]!=out["parent_sha256"]
            or oldc["recovery13c_sky_test_count"]!=26):
            raise ValueError("Unexpected RECOVERY-13c receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in oldc["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13c site census")
        out["parent_sha256"]["recovery13c"]=RECOVERY13C_SHA
        out.update(recovery13d_self_test_pass=recovery13d_self_test(),recovery13d_policy=
            "Fixed scene and sky, original model-only missing-pixel estimator, catalogue partition dilated by 2 and 5 arcsec using local sqrt(pixel area) metric. Protected core unchanged; no truth or residual selection. Four distance/core strata, signed field sums and counts. Minimum retained 30 percent per geometric ring, no GLS or sky refits; exact replacement error attribution. Not causal contamination identification, optimal masking, calibrated uncertainty or adoption.")
    if recovery13e:
        if sha(a.recovery13d_report)!=RECOVERY13D_SHA:raise ValueError("Frozen RECOVERY-13d receipt differs")
        oldd=read(a.recovery13d_report,"robust-scale.json")
        if (oldd["git_commit"]!="4ea6d19377956d8c3fe585d04cf410772f79a869" or oldd["git_dirty"]
            or oldd["science_adopted"] or oldd["covariance_calibrated"] or oldd["independent_validation"]
            or not oldd["originals_unchanged"] or not oldd["recovery13d_self_test_pass"]
            or oldd["parent_sha256"]!=out["parent_sha256"] or oldd["recovery13d_candidate_count"]!=52):
            raise ValueError("Unexpected RECOVERY-13d receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in oldd["positions"]}
        errors={}
        for site,v in sites13.items():
            for case in v.get("recovery13",{}).values():
                if case["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                    aerr=case["restoration_scores"]["model"]["error_decomposition"]["error_nMgy"]
                    errors.setdefault(site,[]).append(aerr)
        if len(errors)!=9 or sum(map(len,errors.values()))!=26:raise ValueError("Empirical training census differs")
        moments13={site:recovery13e_moments(errors,site) for site in errors}
        out["parent_sha256"]["recovery13d"]=RECOVERY13D_SHA
        out.update(recovery13e_self_test_pass=recovery13e_self_test(),
            recovery13e_policy="Model-only baseline, leave entire position out (all morphologies), equal weight per training site, signed ring-error uncentered second moment with fixed .5 and 1 diagonal shrinkage. No bias subtraction, no additional IVAR (already includes field noise), no truth-based model choice. Refit only GLS at 60/75 with same forward response, starts and fixed scene. Empirical risk weighting, NOT calibrated covariance, independent validation or Gaussian interval coverage. Nearby positions/bricks may share exposures.",
            recovery13e_training=[moments13[k] for k in sorted(moments13)])
    if recovery13f:
        if sha(a.recovery13e_report)!=RECOVERY13E_SHA:raise ValueError("Frozen RECOVERY-13e receipt differs")
        olde=read(a.recovery13e_report,"robust-scale.json")
        if (olde["git_commit"]!="93595b56382d7232bfb020637053b82b4c7a2910" or olde["git_dirty"]
            or olde["science_adopted"] or olde["covariance_calibrated"] or olde["independent_validation"]
            or not olde["originals_unchanged"] or not olde["recovery13e_self_test_pass"]
            or olde["parent_sha256"]!=out["parent_sha256"] or olde["recovery13e_attempts"]!=104):
            raise ValueError("Unexpected RECOVERY-13e receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in olde["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13e site census")
        out["parent_sha256"]["recovery13e"]=RECOVERY13E_SHA
        out.update(recovery13f_self_test_pass=recovery13f_self_test(),recovery13f_policy=
            "First conditional shared fit-data response: 14 parameters, actual joint target soft-L1 and external scalar soft-L1, fixed active set, two finite-difference steps incl nonlinear curvature; model-only frozen masks/donors, fitted geometry in fallback. Exact white overlap with fit groups. Block unstable or bound responses. No coherent calibration, discrete support derivative, new nonlinear/GLS refits or adoption.")
    if recovery13g:
        if sha(a.recovery13f_report)!=RECOVERY13F_SHA:raise ValueError("Frozen RECOVERY-13f receipt differs")
        oldf=read(a.recovery13f_report,"robust-scale.json")
        if (oldf["git_commit"]!="dcc9e51285f5b023da314bf5411f22e69d9df058" or oldf["git_dirty"]
            or oldf["science_adopted"] or oldf["covariance_calibrated"] or oldf["independent_validation"]
            or not oldf["originals_unchanged"] or not oldf["recovery13f_self_test_pass"]
            or oldf["parent_sha256"]!=out["parent_sha256"] or oldf["recovery13f_attempts"]!=26
            or oldf["recovery13f_status_counts"]!={"BLOCKED_SCORE_HESSIAN":1,"CONDITIONAL_MODEL_WHITE_COVARIANCE":25}):
            raise ValueError("Unexpected RECOVERY-13f receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in oldf["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13f site census")
        out["parent_sha256"]["recovery13f"]=RECOVERY13F_SHA
        out.update(recovery13g_self_test_pass=recovery13g_self_test(),recovery13g_policy=
            "Frozen RECOVERY-13f influence and model-only restoration, same TOTAL-10b uncalibrated group offset hypotheses: independent groups, exponential length 33.536 arcsec with gr rho=0 and .7. Rebuild exact raw group aperture operator and white overlap, propagate coherent response and parameter covariance; no empirical moment addition. Four conditional matrices incl corrected white, GLS at 60/75 with fixed archived response geometry, not full geometry-dependent GLS covariance. Preserve blocked parent, no scene refits or adoption.")
    if recovery13h:
        if sha(a.recovery13g_report)!=RECOVERY13G_SHA:raise ValueError("Frozen RECOVERY-13g receipt differs")
        oldg=read(a.recovery13g_report,"robust-scale.json")
        if (oldg["git_commit"]!="f7c51526dfcf3fdc372241d69fb64a70569e287c" or oldg["git_dirty"]
            or oldg["science_adopted"] or oldg["covariance_calibrated"] or oldg["independent_validation"]
            or not oldg["originals_unchanged"] or not oldg["recovery13g_self_test_pass"]
            or oldg["parent_sha256"]!=out["parent_sha256"] or oldg["recovery13g_gls_attempts"]!=200
            or oldg["recovery13g_gls_status_counts"]!={"BLOCKED_FIT":5,"DIAGNOSTIC_NOT_ADOPTED":195}):
            raise ValueError("Unexpected RECOVERY-13g receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in oldg["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13g site census")
        out["parent_sha256"]["recovery13g"]=RECOVERY13G_SHA
        out.update(recovery13h_self_test_pass=recovery13h_self_test(),recovery13h_policy=
            "Frozen model-only apertures, scene and GLS fits/weights; implicit exact-curvature GLS score response to flux and four geometry coordinates. Recompute native forward response at geometry perturbations, fixed aperture/donors/PSF/C. Carry flux-geometry cross covariance from shared raw and fit data; no independent geometry quadrature, no repeated science fits. Two step sizes, Hessian/stationarity/PSD gates, all blocks retained. No derivative of data-dependent covariance, discrete masks, PSF, calibrated errors or adoption.")
    if recovery13i:
        if sha(a.recovery13h_report)!=RECOVERY13H_SHA:raise ValueError("Frozen RECOVERY-13h receipt differs")
        oldh=read(a.recovery13h_report,"robust-scale.json")
        if (oldh["git_commit"]!="b63c60d1e39972cb79d4d5559809e69bb6aeed47" or oldh["git_dirty"]
            or oldh["science_adopted"] or oldh["covariance_calibrated"] or oldh["independent_validation"]
            or not oldh["originals_unchanged"] or not oldh["recovery13h_self_test_pass"]
            or oldh["parent_sha256"]!=out["parent_sha256"] or oldh["recovery13h_gls_attempts"]!=200
            or oldh["recovery13h_gls_status_counts"]!={"BLOCKED_PARENT_GLS":5,"CONDITIONAL_GEOMETRY_GLS_COVARIANCE":195}):
            raise ValueError("Unexpected RECOVERY-13h receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in oldh["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13h site census")
        out["parent_sha256"]["recovery13h"]=RECOVERY13H_SHA
        out.update(recovery13i_self_test_pass=recovery13i_self_test(),recovery13i_policy=
            "Frozen scene, fit influence, all prior GLS and geometry responses; model/isophote/symmetry fixed donor covariance with exact white overlap, coherent stresses and flux-geometry cross. Two 13f derivative scales for fallback. Eight finite one-axis geometry stresses (+/- .5 arcsec center, .02 q, 2 deg PA), fixed aperture and retained pixels; separate smooth model change and donor reassignment. No new GLS or scene fits, no active-set reoptimization, no covariance-weight derivative, no probability assigned to stress envelopes, no adoption.")
    if recovery13j:
        if sha(a.recovery13i_report)!=RECOVERY13I_SHA:raise ValueError("Frozen RECOVERY-13i receipt differs")
        oldi=read(a.recovery13i_report,"robust-scale.json")
        if (oldi["git_commit"]!="e9ebb57e9449a4e32ae89f88237b03a0546da885" or oldi["git_dirty"]
            or oldi["science_adopted"] or oldi["covariance_calibrated"] or oldi["independent_validation"]
            or not oldi["originals_unchanged"] or not oldi["recovery13i_self_test_pass"]
            or oldi["parent_sha256"]!=out["parent_sha256"] or oldi["recovery13i_method_attempts"]!=75
            or oldi["recovery13i_switch_attempts"]!=200):
            raise ValueError("Unexpected RECOVERY-13i receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in oldi["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13i site census")
        out["parent_sha256"]["recovery13i"]=RECOVERY13I_SHA
        out.update(recovery13j_self_test_pass=recovery13j_self_test(),recovery13j_policy=
            "Frozen earlier results; all 26 admissible original scene fits, including one blocked local Hessian. Select one profiled group-band nearest zero standardized pre-profile residual; perturb its data by +/- one fixed conditional scale. Exact original objective and bounds, warm start at archived fit, no truth selection. Fixed nominal aperture, model-only fallback and retained support, coherent offset within selected group. Count active-set switches before/after refit; compare exact finite parameter and aperture changes with archived local linear influence where available. Stress only, not probabilistic noise calibration, no global restart, no new GLS or adoption.")
    if fractional_test:
        if sha(a.recovery13j_report)!=RECOVERY13J_SHA:raise ValueError("Frozen RECOVERY-13j receipt differs")
        oldj=read(a.recovery13j_report,"robust-scale.json")
        if (oldj["git_commit"]!="762a006110993ad10392cb4803b285b234bfc3b7" or oldj["git_dirty"]
            or oldj["science_adopted"] or oldj["covariance_calibrated"] or oldj["independent_validation"]
            or not oldj["originals_unchanged"] or not oldj["recovery13j_self_test_pass"]
            or oldj["parent_sha256"]!=out["parent_sha256"] or oldj["recovery13j_refit_attempts"]!=52
            or oldj["recovery13j_refit_status_counts"]!={"DIAGNOSTIC_NOT_ADOPTED":52}):
            raise ValueError("Unexpected RECOVERY-13j receipt")
        sites13={(v["brick"],*v["center_xy_pix"]):v for v in oldj["positions"]}
        if len(sites13)!=18:raise ValueError("Unexpected RECOVERY-13j site census")
        out["parent_sha256"]["recovery13j"]=RECOVERY13J_SHA
        out.update(native_fractional_self_test_pass=native_fractional_self_test(),native_fractional_policy=
            "Fixed nominal sky ellipse on proven common native grz grid. Native WCS subpixel midpoints 4/8/16 vs center. Same hard and source masks, extended only over fractional boundary. Local angular plane as in archived scene; per-pixel angular quadrilateral area approximation, no intensity resampling or new fit. Separate signed measured, model-infill and truth fluxes; white observed ring and cumulative covariance includes shared boundary pixels. No claim of complete restored covariance, independent-band grids, exact spherical area, calibrated errors or science adoption.")
    if scene:
        out["parent_sha256"].update(robust=ROBUST_SHA,recovery=RECOVERY_SHA,source_contrast=SCENE_CONTRAST_SHA)
        out["scene_strata_self_test_pass"]=scene_strata_self_test()
        out["scene_strata_policy"]="Fixed P5.3 and count-matched random partitions, same frozen precision and transition, local constant sky, fixed geometry and PSF. Baseline, complement-only, shared positive and per-stratum profiled positive nuisance. Random seeds 1701/1702 baseline and profiled. Conditional mean excess, not physical source flux or membership. No altered masks or image pixels, no selected estimator, no covariance calibration."
    elif influence:
        out["parent_sha256"].update(robust=ROBUST_SHA,recovery=RECOVERY_SHA)
        out["local_influence_self_test_pass"]=influence_self_test()
        out["influence_policy"]="Fixed P5.3 archived separable soft-L1 solutions; frozen precision, frozen/white transition, zero/local constant sky. Numerical full score Hessian and implicit derivative in log parameters; formal independent native IVAR only, fixed-order median sky derivative. No spatial-kernel extrapolation, refit selection, bias correction, parameter covariance calibration or science adoption."
        out["sensitivity_keys"]=list(SENSITIVITY_KEYS)
    if geometry_recovery:
        out["parent_sha256"].update(scene_nuisance=SCENE_NUISANCE_SHA,joint_sky=JOINT_SKY_SHA,
                                    sky_recovery=SKY_RECOVERY_SHA,free_geometry=FREE_GEOMETRY_SHA)
        out["geom_recovery_self_test_pass"]=geom_recovery_self_test()
        out["geom_recovery_policy"]="Frozen P5.3 native support, 9 sites x 4 truths, reference and shifted geometry (+3,+4 arcsec, q+.08, PA-20 deg), flux preserved by I0 normalization. Same fixed mask and source strata; recompute median sky on injected image. Fixed vs free shared gr geometry with separable frozen precision/transition and positive profile on catalogue strata. Same sparse native adjoint as GEOM-08a, exact response checks. Generic start and three free starts. No truth-assisted fit, no compact additions, no joint sky reoptimization or independent validation."
    elif sky_recovery:
        out["parent_sha256"].update(scene_nuisance=SCENE_NUISANCE_SHA,joint_sky=JOINT_SKY_SHA)
        out["sky_recovery_self_test_pass"]=sky_recovery_self_test()
        out["sky_recovery_policy"]="Frozen nine-site four-truth P5.3 injections and 95-120 arcsec local sky masks; exact >=50%-covered native sky tiles from archived median estimator. Disjoint sky/target supports, exact convolved diffuse response in both, target separable frozen precision/transition (as 06a), scalar external soft-L1 coherent-floor scale (as 07a). Constant/plane, symmetric/profile, modeled/omitted galaxy tail. Same data and masks across recipes; no truth used in fit start or sky inference. Full target support inside external tile-center hull required; retain blocked cases. Retrospective, no independent calibration or selection."
    elif knots:
        out["parent_sha256"]["scene_nuisance"]=SCENE_NUISANCE_SHA
        out["knot_self_test_pass"]=knot_self_test()
        out["knot_policy"]="Known integer position finite core PSF compact injection at 5% of diffuse truth flux per band. Geometry-only paired locations in fixed radial bin, >=90% flux in designated catalogue/complement stratum, full observed support. Same photons interpreted as foreground or member; no membership inference. Exact native block integration, known-position template idealized same-family test, no detection or upstream transfer. Compare diffuse-only, complement, profiled and explicit compact. No nuisance-as-member flux, no selection."
    if local_knots:
        out["parent_sha256"]["member_knot"]=MEMBER_KNOT_SHA
        out["local_knot_self_test_pass"]=local_knot_self_test()
        out["local_knot_policy"]="Frozen SCENE-06b positions and injected fluxes; 24px native circular support with full finite PSF, >=50% geometric coverage and >=32 pixels per quadrant. Signed local soft-L1 fit with constant or affine background, formal IVAR scale only; apply positive part as conditional compact correction in block space, then profile-positive diffuse fit. Smooth counterpart contains real field and is not source-free null. No membership inference, no use of truth in fit, no selection, no FITS modification, no calibration."
    if extended:
        out["parent_sha256"]["native_knot"]=NATIVE_KNOT_SHA
        out["morphology_self_test_pass"]=morphology_self_test()
        out["morphology_policy"]="Finite circular sampled exponential Re=1.05 arcsec truncated at 6Re, convolved with frozen core, 5% diffuse truth flux per band. Same geometry-only positions as 06b/c. Fit point, Gaussian Re=1.05 and matching exponential using same native 64px disk and affine nuisance. Require >=90% observed mass for all three shapes in both bands; no restoration or renormalization on retained support. All source totals conditional on finite template. Smooth and injected fitted separately. No physical membership, real Tractor profile, blind position, covariance calibration or method selection."
    for brick in BRICKS:
        print(brick,flush=True)
        # Keep full frames for one brick only, then copy no full-frame stacks.
        frames={b:frame_for(brick,b) for b in BANDS}
        g=frames["g"];w=g.wcs
        if any(f.native_grid_fingerprint!=g.native_grid_fingerprint for f in frames.values()):
            raise ValueError("Common grz grid mismatch")
        area=float(g.local_pixel_area_arcsec2);scale=np.sqrt(area);ny,nx=g.shape
        pad=int(np.ceil(CROP/scale))
        if 2*pad+1>=min(np.diff(CENTERS)): raise ValueError("Overlapping within-brick crops")
        px,py=w.all_world2pix(cra,cdec,0);pos=np.column_stack((px,py))
        if not np.isfinite(pos).all(): raise ValueError("Nonfinite catalogue geometry")
        tx,ty=map(float,w.all_world2pix(*TARGET,0))
        for cy in CENTERS:
            for cx in CENTERS:
                t=dict(brick=brick,center_xy_pix=[cx,cy],status="NOT_EVALUATED",cases={})
                out["positions"].append(t)
                x0,x1=cx-pad,cx+pad+1;y0,y1=cy-pad,cy+pad+1
                if min(x0,y0)<0 or x1>nx or y1>ny:
                    t["status"]="BLOCKED_EDGE";continue
                if np.hypot(max(x0-tx,tx-(x1-1),0.),max(y0-ty,ty-(y1-1),0.))*scale<TARGET_GUARD:
                    t["status"]="BLOCKED_TARGET_PROXIMITY";continue
                sl=np.s_[y0:y1,x0:x1]; yy,xx=np.mgrid[y0:y1,x0:x1]
                ra0,dec0=map(float,w.all_pix2world(cx,cy,0))
                ra,dec=w.all_pix2world(xx,yy,0)
                e=(ra-ra0)*np.cos(np.deg2rad(dec0))*3600.;n=(dec-dec0)*3600.
                sep=np.hypot(e,n)
                t.update(center_icrs_deg=[ra0,dec0],window_xyxy=[x0,y0,x1,y1])
                hard=np.logical_and.reduce([f.valid[sl] for f in frames.values()])
                own=~g.mask_reasons["NPRIMARY"][sl]
                if any(not np.array_equal(own,~f.mask_reasons["NPRIMARY"][sl]) for f in frames.values()):
                    raise ValueError("Common ownership mismatch")
                hard &= own
                lp=pos-[x0,y0]
                base=hard&~circle_union(hard.shape,lp[sig],np.full(int(sig.sum()),3*width/scale))
                partition=circle_union(hard.shape,lp[ordinary],np.minimum(30.,np.maximum(3*width,3*sizes[ordinary]))/scale)
                sky=hard.copy()
                for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                    sky &= ~named_bit(g.maskbits[sl],flag)
                sky &= ~circle_union(hard.shape,lp,np.maximum(3*width,3*sizes)/scale)
                sky &= (sep>=SKY_INNER)&(sep<=SKY_OUTER)
                rad,sector=ellipse(e,n,node)
                nr=len(EDGES)-1; rings=np.searchsorted(EDGES,rad,side="right")-1
                rings[(rings<0)|(rings>=nr)]=-1
                domain=rings>=0; use=domain&base
                coverage=annular_support(rings,sector,base,n_rings=nr,n_sectors=NS,**THRESHOLDS)
                count=int(use.sum())
                t.update(coverage=coverage,support_sha256=native_boolean_mask_sha256(use),
                    partition_sha256=native_boolean_mask_sha256(partition),sky_sha256=native_boolean_mask_sha256(sky),
                    observed_pixels=count,partition_pixels=int((use&partition).sum()),
                    partition_fraction=float((use&partition).sum()/count) if count else None,
                    sky_pixels=int(sky.sum()),native_grid=g.native_grid_fingerprint)
                if not np.all(coverage["eligible"]):
                    t["status"]="BLOCKED_COVERAGE";continue
                hy=max(k.shape[0]//2 for k in kernels.values());hx=max(k.shape[1]//2 for k in kernels.values())
                iy,ix=np.nonzero(domain)
                if min(iy)<hy or max(iy)>=rad.shape[0]-hy or min(ix)<hx or max(ix)>=rad.shape[1]-hx:
                    raise ValueError("Finite PSF domain incomplete")
                backgrounds=[frames[b].image_nMgy[sl] for b in FIT_BANDS]
                ivars=[frames[b].invvar_nMgy2[sl] for b in FIT_BANDS]
                nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
                oldsite=oldsites[(brick,cx,cy)]
                if oldsite["status"]!="EVALUATED_NOT_ADOPTED":raise ValueError("T02a site differs")
                for key in ("support_sha256","partition_sha256","sky_sha256","observed_pixels","partition_pixels","native_grid"):
                    if t[key]!=oldsite[key]:raise ValueError("T02a site replay differs: "+key)
                print(cx,cy,"occupancy",t["partition_fraction"],flush=True)
                if recovery13:
                    prior13=sites13[(brick,cx,cy)] if recovery13b else None
                    if prior13 is not None:
                        for key in ("support_sha256","partition_sha256","sky_sha256","native_grid"):
                            if t[key]!=prior13[key]:raise ValueError("RECOVERY-13a site replay differs: "+key)
                    t["recovery13"]=recovery13_trials(base,use,partition,sky,xx,yy,e,n,backgrounds,ivars,kernels,node,area,noise,
                        replay=prior13["recovery13"] if prior13 is not None else None,field_test=recovery13c,mask_test=recovery13d,
                        empirical=moments13[(brick,cx,cy)] if recovery13e else None,fit_cov=recovery13f,coherent_test=recovery13g,geometry_gls=recovery13h,restoration_cov=recovery13i,active_stress=recovery13j,
                        fractional_wcs=(w,ra0,dec0) if fractional_test else None)
                    t["status"]="EVALUATED_NOT_ADOPTED"
                    continue
                if knots and not sky_recovery:
                    if knot_sites[(brick,cx,cy)]["status"]!="EVALUATED_NOT_ADOPTED":
                        raise ValueError("Frozen SCENE-06a site differs")
                    t["knot_locations"]=knot_locations(rad,use,partition,kernels)
                    if local_knots and t["knot_locations"]!=member_sites[(brick,cx,cy)]["knot_locations"]:
                        raise ValueError("Frozen SCENE-06b geometry differs")
                    if extended:
                        if t["knot_locations"]!=native_sites[(brick,cx,cy)]["knot_locations"]:
                            raise ValueError("Frozen SCENE-06c geometry differs")
                        morph=morphology_kernels(kernels,scale)
                operators=None
                for label,re,idx,mag_g in TRUTHS:
                    mags=np.array([mag_g,mag_g-COLOR]);truthflux=10**((22.5-mags)/2.5)
                    pars=np.array([[v/total(1.,re,idx,node[2],area),re,idx] for v in truthflux])
                    injected=[fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*p)),kernels[b],mode="same")
                              for b,p in zip(FIT_BANDS,pars)]
                    local=[tile_sky(v+im,sky,xx,yy,e,n) for v,im in zip(backgrounds,injected)]
                    c=t["cases"][label]=dict(truth_parameters=pars,truth_total_nMgy=truthflux,
                        truth_mags=mags,local_sky=local,estimators={})
                    oldcase=oldsite["cases"][label]
                    assert_same(pars,oldcase["truth_parameters"])
                    for val,old in zip(local,oldcase["local_sky"]):
                        if (val is None)!=(old is None):raise ValueError("Sky availability differs")
                        if val is not None:
                            assert_same(val["offset"],old["offset"])
                            assert_same(val["tile_ids"],old["tile_ids"],exact=True)
                    if influence:
                        ac=archived_sites[(brick,cx,cy)]["cases"][label]
                        if np.any(use&sky):raise ValueError("Observed and sky pixel overlap")
                        assert_same(pars,ac["truth_parameters"])
                    if influence and not scene:
                        sky_formal=[]
                        for j,b in enumerate(FIT_BANDS):
                            if local[j] is None:raise ValueError("Frozen local sky unavailable")
                            sky_formal.append(median_sky_formal(sky,xx,yy,backgrounds[j]+injected[j],ivars[j],ac["local_sky"][j]))
                        c["median_sky_formal"]=sky_formal
                    comparator=None
                    for estimator,part in (("P5.2",None),("P5.3",partition)):
                        blocks=block_system(rad,nodes,use,backgrounds,injected,ivars,kernels,(x0,y0),partition=part)
                        response=blocks["response"];counts=blocks["counts"]
                        check=np.column_stack([response[j]@sersic_intensity(nodes,*p) for j,p in enumerate(pars)])
                        if not np.allclose(check,blocks["signal"],rtol=1e-10,atol=1e-12):
                            raise RuntimeError("Finite PSF response closure")
                        if counts.sum()!=count or not np.allclose((blocks["blank"]*counts[:,None]).sum(axis=0),
                                [v[use].sum() for v in backgrounds],rtol=1e-10,atol=1e-9):
                            raise RuntimeError("Observed flux closure")
                        er=c["estimators"][estimator]=dict(tile_id=blocks["keys"],counts=counts,
                            block_blank_mean_nMgy_pix=blocks["blank"],block_injected_mean_nMgy_pix=blocks["signal"],
                            formal_mean_variance=blocks["formal"],max_forward_error=float(np.max(abs(check-blocks["signal"]))),fits={})
                        if part is None: comparator=er
                        else: verify_partition(blocks,comparator)
                        older=oldcase["estimators"][estimator]
                        for field in ("tile_id","counts"):assert_same(er[field],older[field],exact=True)
                        for field in ("block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):assert_same(er[field],older[field])
                        scales={k:conditional_sigma(counts,blocks["formal"],noise,TILE,k) for k in POLICIES}
                        if influence:
                            ae=ac["estimators"][estimator]
                            for field in ("tile_id","counts"):assert_same(er[field],ae[field],exact=True)
                            for field in ("block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):assert_same(er[field],ae[field])
                            if estimator=="P5.3" and geometry_recovery:
                                from benchmark_bk5n_joint_scene import native_geometry_adjoint
                                pe=knot_sites[(brick,cx,cy)]["cases"][label]["estimators"][estimator]
                                se=recovery_sites[(brick,cx,cy)]["cases"][label]["estimators"][estimator]
                                for field in ("tile_id","counts","block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):
                                    for old in (pe,se):
                                        assert_same(er[field],old[field],exact=field in ("tile_id","counts"))
                                if operators is None:
                                    groups=geom_recovery_groups(use,partition,xx,yy,blocks["keys"],counts)
                                    operators=[native_geometry_adjoint(groups,counts,kernels[b],e,n) for b in FIT_BANDS]
                                er["geometry_recovery"]=geometry_recovery_trials(blocks,nodes,noise,pars,truthflux,node,area,
                                    use,partition,sky,xx,yy,e,n,backgrounds,injected,ivars,kernels,local,pe["fits"],operators)
                                print(label,"geometry recovery",[(k,v["fits"]["free"]["status"]) for k,v in er["geometry_recovery"].items()],flush=True)
                            elif estimator=="P5.3" and sky_recovery:
                                pe=knot_sites[(brick,cx,cy)]["cases"][label]["estimators"][estimator]
                                for field in ("tile_id","counts","block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):
                                    assert_same(er[field],pe[field],exact=field in ("tile_id","counts"))
                                er["sky_recovery"]=sky_recovery_trials(blocks,nodes,noise,pars,truthflux,node,area,
                                    rad,use,partition,sky,xx,yy,e,n,backgrounds,injected,ivars,kernels,(x0,y0),local,pe["fits"])
                                print(label,"sky recovery",[(k,v["recovery_status"]) for k,v in er["sky_recovery"]["fits"].items()],flush=True)
                            elif estimator=="P5.3" and knots:
                                pe=knot_sites[(brick,cx,cy)]["cases"][label]["estimators"][estimator]
                                for field in ("tile_id","counts","block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):
                                    assert_same(er[field],pe[field],exact=field in ("tile_id","counts"))
                                if any(v is None for v in local):
                                    raise ValueError("Frozen local sky unavailable")
                                off=np.array([v["offset"] for v in local])
                                if local_knots:
                                    me=member_sites[(brick,cx,cy)]["cases"][label]["estimators"][estimator]
                                    for field in ("tile_id","counts","block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):
                                        assert_same(er[field],me[field],exact=field in ("tile_id","counts"))
                                    if extended:
                                        ne=native_sites[(brick,cx,cy)]["cases"][label]["estimators"][estimator]
                                        for field in ("tile_id","counts","block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):
                                            assert_same(er[field],ne[field],exact=field in ("tile_id","counts"))
                                        er["extended_trials"]=extended_trials(blocks,nodes,noise,off,pars,truthflux,node,area,
                                            use,partition,(x0,y0),t["knot_locations"],backgrounds,injected,ivars,morph,ne["native_knot_trials"],me["knot_trials"])
                                        print(label,"extended",er["extended_trials"]["status"],flush=True)
                                    else:
                                        er["native_knot_trials"]=native_knot_trials(blocks,nodes,noise,off,pars,truthflux,node,area,
                                            use,partition,kernels,(x0,y0),t["knot_locations"],backgrounds,injected,ivars,me["knot_trials"],pe["fits"])
                                        print(label,"native knot",er["native_knot_trials"]["status"],flush=True)
                                else:
                                    er["knot_trials"]=knot_trials(blocks,nodes,noise,off,pars,truthflux,node,area,
                                        use,partition,kernels,(x0,y0),t["knot_locations"],pe["fits"])
                                    print(label,"knot",er["knot_trials"]["status"],flush=True)
                            elif estimator=="P5.3" and scene:
                                from benchmark_bk5n_weight_audit import random_partition
                                if any(v is None for v in local):
                                    raise ValueError("Frozen local sky unavailable")
                                off=np.array([v["offset"] for v in local])
                                er["fits"]=scene_trials(blocks,nodes,noise,off,pars,truthflux,node,area,
                                                        ae["fits"][SCENE_BASE_KEY],"P5.3")
                                for seed in (1701,1702):
                                    name="random_"+str(seed)
                                    rp=random_partition(use,partition,(x0,y0),TILE,[seed,list(BRICKS).index(brick),cx,cy])
                                    rb=block_system(rad,nodes,use,backgrounds,injected,ivars,kernels,(x0,y0),partition=rp)
                                    prev=oldcase["estimators"][name]
                                    for field,field2 in (("keys","tile_id"),("counts","counts")):
                                        assert_same(rb[field],prev[field2],exact=True)
                                        assert_same(rb[field],blocks[field],exact=True)
                                    for field,field2 in (("blank","block_blank_mean_nMgy_pix"),("signal","block_injected_mean_nMgy_pix"),("formal","formal_mean_variance")):
                                        assert_same(rb[field],prev[field2])
                                    verify_partition(rb,comparator)
                                    rr=c["estimators"][name]=dict(tile_id=rb["keys"],counts=rb["counts"],
                                        block_blank_mean_nMgy_pix=rb["blank"],block_injected_mean_nMgy_pix=rb["signal"],
                                        formal_mean_variance=rb["formal"],fits=scene_trials(rb,nodes,noise,off,pars,truthflux,node,area,None,name))
                                    del rb,rp
                                print(label,"scene",[(k,v["recovery_status"]) for k,v in er["fits"].items()],flush=True)
                            elif estimator=="P5.3":
                                for fitkey in SENSITIVITY_KEYS:
                                    _,precision,transition_policy,mode=fitkey.split(":")
                                    sigma=scales[precision];tau=2*scales[transition_policy]
                                    off=np.array([v["offset"] for v in local]) if mode=="local_constant" else np.zeros(2)
                                    data=blocks["signal"]+blocks["blank"]-off
                                    er["fits"][fitkey]=parameter_sensitivity(ae["fits"][fitkey],blocks,nodes,data,sigma,tau,pars,node,area,sky_formal,mode)
                                    print(label,fitkey,er["fits"][fitkey]["status"],flush=True)
                            del blocks,response
                            continue
                        config=[("separable","frozen","frozen","signal_only")]
                        config += [("separable",p,t,m) for p in POLICIES for t in POLICIES for m in ("zero","local_constant")]
                        config += [("joint",p,p,m) for p in POLICIES for m in ("zero","local_constant")]
                        for loss,precision,transition_policy,mode in config:
                            fitkey=":".join((loss,precision,transition_policy,mode))
                            sigma=scales[precision]
                            tau=2*scales[transition_policy]
                            if mode=="local_constant" and any(v is None for v in local):
                                er["fits"][fitkey]=dict(recovery_status="BLOCKED_LOCAL_SKY");continue
                            off=np.array([v["offset"] for v in local]) if mode=="local_constant" else np.zeros(2)
                            data=blocks["signal"]+(0. if mode=="signal_only" else blocks["blank"])-off
                            try:
                                fit=fit_blocks(data,sigma,response,nodes,"joint_soft_l1") if loss=="joint" else fit_separable(data,sigma,tau,response,nodes)
                            except (ValueError,np.linalg.LinAlgError) as exc:
                                er["fits"][fitkey]=dict(recovery_status="BLOCKED_NUMERICAL",reason=str(exc))
                                if loss=="joint" or mode=="signal_only":raise
                                continue
                            if fit["recovery_status"]=="INTERIOR_FULL_RANK":
                                p=fit["recovered_parameters"]
                                recovered=np.array([total(*v,node[2],area) for v in p])
                                dm=-2.5*np.log10(recovered/truthflux);dc=float(dm[0]-dm[1])
                                dre=p[:,1]/re-1;dn=p[:,2]-idx
                                fit.update(delta_magnitude=dm,delta_color_gr=dc,relative_re_error=dre,delta_n=dn,
                                    joint_engineering_pass=bool(np.all(abs(dm)<=.10) and abs(dc)<=.05
                                        and np.all(abs(dre)<=.10) and np.all(abs(dn)<=.15)))
                            if loss=="joint":
                                replay_fit(fit,older["fits"][precision+":joint_soft_l1:"+mode])
                                out["baseline_replay_fits"]+=1
                            if mode=="signal_only" and (fit["recovery_status"]!="INTERIOR_FULL_RANK" or not fit["joint_engineering_pass"] or np.max(abs(fit["delta_magnitude"]))>1e-6):
                                raise RuntimeError("Signal-only closure failed")
                            er["fits"][fitkey]=fit
                        del blocks,response,sigma
                t["status"]="EVALUATED_NOT_ADOPTED"
        del frames,g
    out["position_counts"]={k:sum(t["status"]==k for t in out["positions"]) for k in sorted({t["status"] for t in out["positions"]})}
    if out["position_counts"]!=previous["position_counts"] or out["baseline_replay_fits"]!=(0 if influence or recovery13 else 432):
        raise RuntimeError("T02a replay census differs")
    for t in out["positions"]:
        if t["status"]!=oldsites[(t["brick"],*t["center_xy_pix"])]["status"]:raise RuntimeError("T02a site status differs")
    nfits=sum(len(e["fits"]) for t in out["positions"] for c in t["cases"].values() for e in c["estimators"].values())
    if nfits!=(0 if knots or recovery13 else 288 if scene else 144 if influence else 1800):raise RuntimeError("Fit census differs")
    if recovery13:
        rows=[v for t in out["positions"] if t["status"]=="EVALUATED_NOT_ADOPTED" for v in t["recovery13"].values()]
        if len(rows)!=27:raise ValueError("Recovery13 planned census differs")
        out.update(n_recovery13_attempts=len(rows),recovery13_status_counts={k:sum(v["status"]==k for v in rows) for k in sorted({v["status"] for v in rows})},
                   baseline_replay_pass=False,nonlinear_refits_performed=not recovery13b and any("fit" in v for v in rows),
                   masked_flux_reconstructed=any("restoration_scores" in v for v in rows))
        if recovery13b:
            if out["recovery13_status_counts"]!=old13["recovery13_status_counts"]:raise ValueError("RECOVERY-13a fit census differs")
            parts=[s["error_decomposition"] for v in rows for s in v.get("restoration_scores",{}).values()]
            if len(parts)!=78:raise ValueError("RECOVERY-13b decomposition census differs")
            out.update(recovery13b_decomposition_count=len(parts),
                       recovery13b_max_closure_nMgy=max(v["closure_max_nMgy"] for v in parts),
                       recovery13b_archived_fit_replay_pass=True)
        if recovery13c:
            tests=[v["external_sky_test"] for v in rows if "external_sky_test" in v]
            if len(tests)!=26:raise ValueError("RECOVERY-13c sky test census differs")
            out.update(recovery13c_sky_test_count=len(tests),
                       recovery13c_status_counts={name:{k:sum(v["models"][name]["status"]==k for v in tests)
                       for k in sorted({v["models"][name]["status"] for v in tests})}
                       for name in ("constant","plane")})
        if recovery13d:
            if out["recovery13c_status_counts"]!=oldc["recovery13c_status_counts"]:raise ValueError("RECOVERY-13c census differs")
            stress=[v["catalogue_mask_stress"] for v in rows if "catalogue_mask_stress" in v]
            if len(stress)!=26:raise ValueError("RECOVERY-13d stress census differs")
            candidates=[v for x in stress for v in x["candidates"].values()]
            if len(candidates)!=52:raise ValueError("RECOVERY-13d candidate census differs")
            out.update(recovery13d_stress_count=len(stress),recovery13d_candidate_count=len(candidates),
                       recovery13d_status_counts={k:sum(v["status"]==k for v in candidates)
                       for k in sorted({v["status"] for v in candidates})})
        if recovery13e:
            if out["recovery13d_status_counts"]!=oldd["recovery13d_status_counts"]:raise ValueError("RECOVERY-13d census differs")
            trials=[v["empirical_moment_gls"] for v in rows if "empirical_moment_gls" in v]
            fits=[f for t in trials for v in t.values() for f in v["growth_fits"].values()]
            if len(trials)!=26 or len(fits)!=104:raise ValueError("RECOVERY-13e fit census differs")
            out.update(recovery13e_attempts=len(fits),recovery13e_status_counts={k:sum(v["status"]==k for v in fits)
                       for k in sorted({v["status"] for v in fits})})
        if recovery13f:
            if out["recovery13e_status_counts"]!=olde["recovery13e_status_counts"]:raise ValueError("RECOVERY-13e census differs")
            trials=[v["full_fit_response"] for v in rows if "full_fit_response" in v]
            if len(trials)!=26:raise ValueError("RECOVERY-13f response census differs")
            out.update(recovery13f_attempts=len(trials),recovery13f_status_counts={k:sum(v["status"]==k for v in trials)
                       for k in sorted({v["status"] for v in trials})})
        if recovery13g:
            if out["recovery13f_status_counts"]!=oldf["recovery13f_status_counts"]:raise ValueError("RECOVERY-13f census differs")
            trials=[v["coherent_stress"] for v in rows if "coherent_stress" in v]
            fits=[gf for v in trials for t in v["growth_fits"].values() for gf in t["growth_fits"].values()]
            if len(trials)!=26 or len(fits)!=200:raise ValueError("RECOVERY-13g census differs")
            out.update(recovery13g_attempts=len(trials),recovery13g_status_counts={k:sum(v["status"]==k for v in trials)
                       for k in sorted({v["status"] for v in trials})},recovery13g_gls_attempts=len(fits),
                       recovery13g_gls_status_counts={k:sum(v["status"]==k for v in fits) for k in sorted({v["status"] for v in fits})})
        if recovery13h:
            if out["recovery13g_gls_status_counts"]!=oldg["recovery13g_gls_status_counts"]:raise ValueError("RECOVERY-13g census differs")
            trials=[v["geometry_gls_response"] for v in rows if "geometry_gls_response" in v]
            fits=[gf for v in trials for t in v["fits"].values() for gf in t.values()]
            if len(trials)!=26 or len(fits)!=200:raise ValueError("RECOVERY-13h census differs")
            out.update(recovery13h_attempts=len(trials),recovery13h_gls_attempts=len(fits),
                       recovery13h_gls_status_counts={k:sum(v["status"]==k for v in fits)
                       for k in sorted({v["status"] for v in fits})})
        if recovery13i:
            if out["recovery13h_gls_status_counts"]!=oldh["recovery13h_gls_status_counts"]:raise ValueError("RECOVERY-13h census differs")
            trials=[v["restoration_covariance_stress"] for v in rows if "restoration_covariance_stress" in v]
            methods=[m for v in trials for m in v["methods"].values()]
            switches=[m for v in trials for m in v["switches"]]
            if len(trials)!=26 or len(methods)!=75 or len(switches)!=200:raise ValueError("RECOVERY-13i census differs")
            out.update(recovery13i_attempts=len(trials),recovery13i_method_attempts=len(methods),
                       recovery13i_method_status_counts={k:sum(v["status"]==k for v in methods) for k in sorted({v["status"] for v in methods})},
                       recovery13i_switch_attempts=len(switches),
                       recovery13i_switch_status_counts={k:sum(v["status"]==k for v in switches) for k in sorted({v["status"] for v in switches})})
        if recovery13j:
            for key in ("recovery13i_method_status_counts","recovery13i_switch_status_counts"):
                if out[key]!=oldi[key]:raise ValueError("RECOVERY-13i census differs")
            trials=[v["active_set_stress"] for v in rows if "active_set_stress" in v]
            refits=[m for v in trials for m in v["trials"]]
            if len(trials)!=26:raise ValueError("RECOVERY-13j census differs")
            out.update(recovery13j_attempts=len(trials),recovery13j_refit_attempts=len(refits),
                       recovery13j_local_refits_performed=bool(refits),
                       recovery13j_status_counts={k:sum(v["status"]==k for v in trials) for k in sorted({v["status"] for v in trials})},
                       recovery13j_refit_status_counts={k:sum(v["status"]==k for v in refits) for k in sorted({v["status"] for v in refits})},
                       nonlinear_refits_performed=bool(refits))
        if fractional_test:
            if out["recovery13j_refit_status_counts"]!=oldj["recovery13j_refit_status_counts"]:raise ValueError("RECOVERY-13j census differs")
            trials=[v["native_fractional_apertures"] for v in rows if "native_fractional_apertures" in v]
            if len(trials)!=26 or any(set(t["cases"])!={"center","4","8","16"} for t in trials):
                raise ValueError("APERTURE-F6a census differs")
            out.update(native_fractional_attempts=len(trials),native_fractional_measurements=4*len(trials),
                       recovery13j_refits_replayed=True,nonlinear_refits_performed=False)
    elif geometry_recovery:
        measured=[t for t in out["positions"] if t["status"]=="EVALUATED_NOT_ADOPTED"]
        trials=[c["estimators"]["P5.3"]["geometry_recovery"] for t in measured for c in t["cases"].values()]
        rows=[f for q in trials for v in q.values() for f in v["fits"].values()]
        if len(trials)!=36 or len(rows)!=144:
            raise RuntimeError("Frozen geometry recovery census differs")
        out.update(n_geom_recovery_attempts=len(rows),geom_recovery_status_counts={k:sum(f["recovery_status"]==k for f in rows) for k in sorted({f["recovery_status"] for f in rows})},
                   baseline_replay_pass=False,nonlinear_refits_performed=True)
    elif sky_recovery:
        measured=[t for t in out["positions"] if t["status"]=="EVALUATED_NOT_ADOPTED"]
        trials=[c["estimators"]["P5.3"]["sky_recovery"] for t in measured for c in t["cases"].values()]
        rows=[f for q in trials for f in q["fits"].values()]
        if len(trials)!=36 or len(rows)!=288:
            raise RuntimeError("Frozen sky recovery census differs")
        out.update(n_sky_recovery_attempts=len(rows),sky_recovery_status_counts={k:sum(f["recovery_status"]==k for f in rows) for k in sorted({f["recovery_status"] for f in rows})},
                   baseline_replay_pass=False,nonlinear_refits_performed=any("parameters" in q for q in rows))
    elif extended:
        measured=[t for t in out["positions"] if t["status"]=="EVALUATED_NOT_ADOPTED"]
        trials=[c["estimators"]["P5.3"]["extended_trials"] for t in measured for c in t["cases"].values()]
        pairs=[q for trial in trials for p in trial["placements"].values() for q in p["recipes"].values()]
        rows=[q[k] for q in pairs for k in ("smooth","injected")]
        if len(trials)!=36 or len(pairs)!=216 or len(rows)!=432:
            raise RuntimeError("Frozen morphology census differs")
        out.update(n_morphology_pairs=len(pairs),n_morphology_records=len(rows),
                   morphology_status_counts={k:sum(q["status"]==k for q in rows) for k in sorted({q["status"] for q in rows})},
                   baseline_replay_pass=False,nonlinear_refits_performed=any("diffuse_fit" in q for q in rows))
    elif local_knots:
        measured=[t for t in out["positions"] if t["status"]=="EVALUATED_NOT_ADOPTED"]
        trials=[c["estimators"]["P5.3"]["native_knot_trials"] for t in measured for c in t["cases"].values()]
        pairs=[q for trial in trials for p in trial["placements"].values() for q in p["recipes"].values()]
        rows=[q[k] for q in pairs for k in ("smooth","injected")]
        if len(trials)!=36 or len(pairs)!=144 or len(rows)!=288:
            raise RuntimeError("Frozen local-knot census differs")
        out.update(n_local_knot_pairs=len(pairs),n_local_knot_records=len(rows),
                   local_knot_status_counts={k:sum(q["status"]==k for q in rows) for k in sorted({q["status"] for q in rows})},
                   baseline_replay_pass=False,nonlinear_refits_performed=any("diffuse_fit" in q for q in rows))
    elif knots:
        measured=[t for t in out["positions"] if t["status"]=="EVALUATED_NOT_ADOPTED"]
        trials=[c["estimators"]["P5.3"]["knot_trials"] for t in measured for c in t["cases"].values()]
        diagnostic=[q for trial in trials for p in trial["placements"].values() for q in p["fits"].values()]
        expected=8*sum(t["status"]=="DIAGNOSTIC_NOT_ADOPTED" for t in trials)
        if len(trials)!=36 or len(diagnostic)!=expected:
            raise RuntimeError("Knot fit census differs")
        out.update(n_knot_planned_fits=288,n_knot_fits=len(diagnostic),
                   n_knot_blocked_geometry_fits=288-len(diagnostic),
                   n_paired_knot_sites=sum(t["knot_locations"]["status"]=="PAIRED_GEOMETRIC_SUPPORT" for t in measured),
                   knot_status_counts={k:sum(q["recovery_status"]==k for q in diagnostic) for k in sorted({q["recovery_status"] for q in diagnostic})},
                   baseline_replay_pass=False,nonlinear_refits_performed=bool(diagnostic))
    elif scene:
        diagnostic=[q for t in out["positions"] for c in t["cases"].values()
                    for e in c["estimators"].values() for q in e["fits"].values()]
        out.update(n_scene_fits=nfits,scene_baseline_replay_pass=True,n_scene_baseline_replays=36,
                   scene_status_counts={k:sum(q["recovery_status"]==k for q in diagnostic) for k in sorted({q["recovery_status"] for q in diagnostic})},
                   baseline_replay_pass=False,nonlinear_refits_performed=True)
    elif influence:
        diagnostic=[q for t in out["positions"] for c in t["cases"].values()
                    for e in c["estimators"].values() for q in e["fits"].values()]
        out.update(n_sensitivity_records=nfits,archived_residual_replay_pass=all(q["archived_fit_replay_pass"] for q in diagnostic),
                   sensitivity_status_counts={k:sum(q["status"]==k for q in diagnostic) for k in sorted({q["status"] for q in diagnostic})},
                   baseline_replay_pass=False,nonlinear_refits_performed=False)
    else:
        out.update(baseline_replay_pass=True,n_fits=nfits)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix="aperture-f6a-native-fractional" if fractional_test else "recovery-13j-active-set" if recovery13j else "recovery-13i-restoration-covariance" if recovery13i else "recovery-13h-geometry-gls" if recovery13h else "recovery-13g-coherent-gls" if recovery13g else "recovery-13f-fit-response" if recovery13f else "recovery-13e-empirical-gls" if recovery13e else "recovery-13d-mask-stress" if recovery13d else "recovery-13c-external-sky" if recovery13c else "recovery-13b-error-decomposition" if recovery13b else "recovery-13a-end-to-end" if recovery13 else "geom-08b-injection-recovery" if geometry_recovery else "sky-07b-injection-recovery" if sky_recovery else "scene-06d-morphology" if extended else "scene-06c-native-knot" if local_knots else "scene-06b-member-knot" if knots else "scene-06a-source-nuisance" if scene else "core-05d2a-parameter-influence" if influence else "benchmark-bk5n-robust-scale"
    dest=root/f"{prefix}-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("robust-scale.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0 if out["position_counts"].get("EVALUATED_NOT_ADOPTED",0)>0 else 2

if __name__=="__main__":
    raise SystemExit(main())
