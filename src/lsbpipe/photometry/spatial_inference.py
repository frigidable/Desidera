"""Conditional spatial-block Sérsic fitting, extracted from DB01 P5.2/P5.3.

The caller supplies aligned native block means, fixed finite-PSF responses
and conditional scales. No pixel selection, sky fitting, covariance
estimation, extrapolated flux adoption or calibrated likelihood is implied.
"""
from __future__ import annotations

from collections.abc import Mapping
from hashlib import sha256

import numpy as np
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

from .radial_models import sersic_intensity
from .uncertainty_budget import STATUS


def fit_spatial_sersic_blocks(data, sigma, response, nodes, *,
                              band_order, initial, bounds, method, f_scale,
                              max_nfev=250, tolerance=1e-8,
                              boundary_margin=1e-5):
    """Fit independent Sérsic profiles with a shared block influence.

    data and sigma: (n_blocks, n_bands), signed nMgy/pixel means and
    positive conditional scales in the same units. response: one
    (n_blocks, n_nodes) mean-intensity operator per explicitly ordered band,
    nonnegative with unit row sums. nodes: radii in arcsec. Each parameter
    row is (central intensity in nMgy/pixel, semi-major Re in arcsec, index).
    initial and bounds are in physical units; optimization is in log space.
    Fixed common geometry and identical block ordering are prerequisites,
    not inferred by this routine. P5.3 additionally requires caller-side
    source-stratified support conservation; this fit alone is not P5.3.
    The joint transition is dimensionless, in standardized block-norm units.
    No calibrated covariance is returned, even for a successful fit.
    """
    d, s, r, x = (np.asarray(v, dtype=float)
                  for v in (data, sigma, response, nodes))
    bands = tuple(band_order)
    if (not bands or any(not isinstance(b, str) or not b for b in bands)
            or len(set(bands)) != len(bands)):
        raise ValueError("Unique explicit band order required")
    nb = len(bands)
    if (d.ndim != 2 or d.shape[1] != nb or d.shape[0] < 4
            or s.shape != d.shape or x.ndim != 1 or x.size < 2
            or r.shape != (nb, d.shape[0], x.size)
            or not all(np.isfinite(v).all() for v in (d, s, r, x))
            or np.any(s <= 0) or x[0] < 0 or np.any(np.diff(x) <= 0)
            or np.any(r < 0)
            or not np.allclose(r.sum(axis=2), 1., rtol=1e-10, atol=1e-10)):
        raise ValueError("Invalid aligned native block inputs")
    if method not in ("linear", "joint_soft_l1"):
        raise ValueError("Unknown estimator")
    if (not np.isfinite(f_scale) or f_scale <= 0
            or not isinstance(max_nfev, int) or isinstance(max_nfev, bool)
            or max_nfev < 1 or not np.isfinite(tolerance)
            or tolerance <= np.finfo(float).eps
            or not np.isfinite(boundary_margin) or boundary_margin < 0):
        raise ValueError("Invalid explicit fit settings")
    p = np.asarray(initial, dtype=float)
    lo, hi = (np.asarray(v, dtype=float) for v in bounds)
    if (any(v.shape != (nb, 3) or not np.isfinite(v).all()
            for v in (p, lo, hi)) or np.any(lo <= 0)
            or np.any(lo >= p) or np.any(p >= hi)):
        raise ValueError("Positive ordered interior parameter bounds required")
    lower, upper = np.log(lo.ravel()), np.log(hi.ravel())

    def raw(z):
        pars = np.exp(z.reshape(nb, 3))
        pred = np.column_stack([r[j] @ sersic_intensity(x, *pars[j])
                                for j in range(nb)])
        return (pred - d) / s

    def objective(z):
        v = raw(z)
        if method == "joint_soft_l1":
            norm2 = np.sum(v*v, axis=1) / f_scale**2
            v = v * np.sqrt(2 / (np.sqrt(1 + norm2) + 1))[:, None]
        return v.ravel()

    f = least_squares(objective, np.log(p).ravel(),
                      bounds=(lower, upper), max_nfev=max_nfev,
                      ftol=tolerance, xtol=tolerance, gtol=tolerance)
    rank = int(np.linalg.matrix_rank(f.jac))
    boundary = bool(np.any(f.active_mask) or
                    np.any(np.minimum(f.x-lower, upper-f.x) < boundary_margin))
    v = raw(f.x)
    w = (1 / np.sqrt(1 + np.sum(v*v, axis=1) / f_scale**2)
         if method == "joint_soft_l1" else np.ones(len(v)))
    return dict(status=STATUS, band_order=bands, method=method,
                f_scale=float(f_scale), covariance_calibrated=False,
                science_adopted=False,
                recovery_status="INTERIOR_FULL_RANK"
                if f.success and rank == 3*nb and not boundary else "BLOCKED_FIT",
                success=bool(f.success), boundary=boundary,
                jacobian_rank=rank, nfev=f.nfev, message=str(f.message),
                recovered_parameters=np.exp(f.x.reshape(nb, 3)),
                conditional_objective=float(2*f.cost),
                raw_standardized_residuals=v, shared_block_influence=w,
                effective_block_count=float(w.sum()**2/np.sum(w*w)),
                conditional_covariance=None)


def build_spatial_blocks(radius, nodes, support, backgrounds, ivars, kernels, *,
                         band_order, grid_id, origin, tile_size, minimum_blocks,
                         partition=None, injected=None):
    """Native common-support block means and finite-PSF radial responses.

    Arrays must already share the caller-verified native WCS/grid; grid_id
    labels that grid, not a WCS validation. Backgrounds are signed measured
    or control pixels in nMgy/pixel, not fitted sky parameters. Optional
    injected arrays are a separate signal term (zero if absent).
    IVAR is in inverse squared nMgy/pixel units. Only supported samples
    must be finite and have positive IVAR. Radius is finite on the full
    grid; nodes are uniform, start at zero and extend beyond its maximum.

    The optional Boolean partition splits each native tile into complement
    and selected source strata without changing the observed support.
    Formal mean variances assume independent pixels; no cross-stratum
    covariance, PSF certification or science adoption is implied.
    Origin is the parent-grid integer (x,y) coordinate of crop pixel (0,0).
    """
    rad, x = np.asarray(radius, float), np.asarray(nodes, float)
    keep = np.asarray(support)
    bands = tuple(band_order)
    if (not bands or any(not isinstance(b, str) or not b for b in bands)
            or len(set(bands)) != len(bands)
            or not isinstance(grid_id, str) or not grid_id.strip()):
        raise ValueError("Unique band order and explicit grid identity required")
    if (rad.ndim != 2 or not rad.size or not np.isfinite(rad).all()
            or np.any(rad < 0) or keep.shape != rad.shape
            or keep.dtype.kind != "b" or not keep.any()
            or x.ndim != 1 or x.size < 2 or not np.isfinite(x).all()
            or x[0] != 0 or x[-1] <= rad.max()
            or np.any(np.diff(x) <= 0)):
        raise ValueError("Invalid radius, nodes or Boolean support")
    step = float(x[1] - x[0])
    if not np.allclose(np.diff(x), step, rtol=1e-10, atol=1e-12*step):
        raise ValueError("Uniform radial interpolation nodes required")
    integer = lambda z: isinstance(z, (int, np.integer)) and not isinstance(z, (bool, np.bool_))
    if (len(origin) != 2 or not all(integer(v) for v in origin)
            or not integer(tile_size) or tile_size < 1
            or not integer(minimum_blocks) or minimum_blocks < 1):
        raise ValueError("Invalid integer block settings")
    x0, y0 = map(int, origin)
    tile_size, minimum_blocks = int(tile_size), int(minimum_blocks)
    part = None if partition is None else np.asarray(partition)
    if part is not None and (part.shape != keep.shape or part.dtype.kind != "b"):
        raise ValueError("Partition must be a same-grid Boolean mask")

    def ordered(mapping, label):
        if not isinstance(mapping, Mapping) or set(mapping) != set(bands):
            raise ValueError("Exact band mapping required: " + label)
        return [np.asarray(mapping[b], float) for b in bands]

    bg, iv, psf = (ordered(v, name) for v, name in
                   ((backgrounds, "backgrounds"), (ivars, "ivars"), (kernels, "kernels")))
    inj = None if injected is None else ordered(injected, "injected")
    for j in range(len(bands)):
        for a in (bg[j], iv[j]) + (() if inj is None else (inj[j],)):
            if a.shape != rad.shape or not np.isfinite(a[keep]).all():
                raise ValueError("Invalid supported pixels")
        if np.any(iv[j][keep] <= 0):
            raise ValueError("Positive IVAR required on support")
        k = psf[j]
        if (k.ndim != 2 or not k.size or any(v % 2 != 1 for v in k.shape)
                or not np.isfinite(k).all() or np.any(k < 0)
                or not np.isclose(k.sum(), 1., rtol=1e-10, atol=1e-10)):
            raise ValueError("Expected normalized nonnegative odd PSF")

    counts, keys, blank, signal, formal = [], [], [], [], []
    responses = [[] for _ in bands]
    ny, nx = rad.shape
    for y in range((-y0)%tile_size-tile_size, ny, tile_size):
        for u in range((-x0)%tile_size-tile_size, nx, tile_size):
            xa, xb = max(u, 0), min(u+tile_size, nx)
            ya, yb = max(y, 0), min(y+tile_size, ny)
            if xa >= xb or ya >= yb:
                continue
            sl = np.s_[ya:yb, xa:xb]
            strata = ((0, keep[sl]),) if part is None else (
                (0, keep[sl] & ~part[sl]), (1, keep[sl] & part[sl]))
            for group, mask in strata:
                n = int(mask.sum())
                if not n:
                    continue
                key = ((u+x0)//tile_size, (y+y0)//tile_size)
                keys.append(key if part is None else key+(group,))
                counts.append(n)
                blank.append([float(a[sl][mask].mean()) for a in bg])
                signal.append([0.]*len(bands) if inj is None else
                              [float(a[sl][mask].mean()) for a in inj])
                formal.append([float(np.sum(1/a[sl][mask])/n**2) for a in iv])
                for j, k in enumerate(psf):
                    hy, hx = np.array(k.shape)//2
                    lx, rx = max(0, xa-hx), min(nx, xb+hx)
                    ly, ry = max(0, ya-hy), min(ny, yb+hy)
                    v = np.zeros((ry-ly, rx-lx))
                    v[ya-ly:yb-ly, xa-lx:xb-lx] = mask
                    adj = fftconvolve(v, k[::-1, ::-1], mode="same")
                    if adj.min() < -1e-10:
                        raise ValueError("Negative adjoint mass")
                    adj = np.maximum(adj, 0)/n
                    rr = rad[ly:ry, lx:rx]/step
                    lo = np.floor(rr).astype(int)
                    if lo.max()+1 >= x.size:
                        raise ValueError("Radial interpolation outside nodes")
                    alpha = rr-lo
                    h = np.bincount(lo.ravel(), weights=(adj*(1-alpha)).ravel(), minlength=x.size)
                    h += np.bincount((lo+1).ravel(), weights=(adj*alpha).ravel(), minlength=x.size)
                    if not np.isclose(h.sum(), 1., rtol=1e-10, atol=1e-10):
                        raise ValueError("Truncated PSF response in block")
                    responses[j].append(h)
    if len(counts) < minimum_blocks:
        raise ValueError("Insufficient spatial blocks")
    if sum(counts) != int(keep.sum()):
        raise ValueError("Block support census mismatch")

    # Identical support and geometry fingerprints are required for comparing
    # partitions. Hash canonical shape and values, not Python object IDs.
    def fingerprint(a, dtype):
        a = np.ascontiguousarray(a, dtype=dtype)
        h = sha256(str(a.shape).encode("ascii") + b":")
        h.update(memoryview(a).cast("B"))
        return h.hexdigest()

    result = dict(status=STATUS, science_adopted=False, covariance_calibrated=False,
                  band_order=bands, grid_id=grid_id, origin=(x0, y0),
                  tile_size=tile_size, stratified=part is not None,
                  support_sha256=fingerprint(keep, np.uint8),
                  radius_sha256=fingerprint(rad, "<f8"),
                  nodes_sha256=fingerprint(x, "<f8"),
                  psf_sha256=tuple(fingerprint(k, "<f8") for k in psf),
                  counts=np.array(counts), keys=np.array(keys),
                  blank=np.array(blank), signal=np.array(signal),
                  formal=np.array(formal), response=np.array(responses))
    if (not all(np.isfinite(result[k]).all() for k in ("blank", "signal", "formal"))
            or np.any(result["formal"] <= 0)):
        raise ValueError("Nonfinite or nonpositive block statistics")
    return result


def verify_spatial_partition(stratified, unpartitioned):
    """Require matching support, per-tile signed flux, variance and PSF response.

    This verifies numerical recombination, not catalogue membership or
    statistical independence of the strata. The two products must be
    generated from the same grid, radial model and finite kernels.
    """
    for key in ("band_order", "grid_id", "origin", "tile_size", "support_sha256",
                "radius_sha256", "nodes_sha256", "psf_sha256"):
        if stratified[key] != unpartitioned[key]:
            raise ValueError("Partition changed provenance: " + key)
    if not stratified["stratified"] or unpartitioned["stratified"]:
        raise ValueError("Expected stratified and unpartitioned products")
    keys, prior = (np.asarray(v["keys"]) for v in (stratified, unpartitioned))
    counts, old_counts = (np.asarray(v["counts"]) for v in (stratified, unpartitioned))
    for k, n, columns in ((keys, counts, 3), (prior, old_counts, 2)):
        if (k.ndim != 2 or k.shape[1] != columns or k.dtype.kind not in "iu"
                or n.shape != (len(k),) or n.dtype.kind not in "iu"
                or np.any(n <= 0) or len(np.unique(k, axis=0)) != len(k)):
            raise ValueError("Invalid partition census")
    if np.any((keys[:, 2] < 0) | (keys[:, 2] > 1)):
        raise ValueError("Invalid source stratum")
    unique, idx = np.unique(keys[:, :2], axis=0, return_inverse=True)
    order = {tuple(k): i for i, k in enumerate(unique)}
    if len(unique) != len(prior) or any(tuple(k) not in order for k in prior):
        raise ValueError("Partition changed tile census")
    take = np.array([order[tuple(k)] for k in prior])
    n = np.bincount(idx, weights=counts)
    if not np.array_equal(n[take], old_counts):
        raise ValueError("Partition changed tile counts")
    nb = len(stratified["band_order"])
    for field, power in (("blank", 1), ("signal", 1), ("formal", 2)):
        v, p = (np.asarray(a[field], float) for a in (stratified, unpartitioned))
        if v.shape != (len(keys), nb) or p.shape != (len(prior), nb):
            raise ValueError("Invalid partition statistics: " + field)
        if (not np.isfinite(v).all() or not np.isfinite(p).all()
                or (field == "formal" and (np.any(v <= 0) or np.any(p <= 0)))):
            raise ValueError("Invalid partition statistics: " + field)
        recombined = np.column_stack([
            np.bincount(idx, weights=v[:, j]*counts**power)/n**power for j in range(nb)])
        if not np.allclose(recombined[take], p, rtol=1e-10, atol=1e-12):
            raise ValueError("Partition closure failed: " + field)
    r, p = (np.asarray(a["response"], float) for a in (stratified, unpartitioned))
    if (r.ndim != 3 or r.shape[:2] != (nb, len(keys))
            or p.shape != (nb, len(prior), r.shape[2])
            or not np.isfinite(r).all() or not np.isfinite(p).all()
            or np.any(r < 0) or np.any(p < 0)
            or not np.allclose(r.sum(axis=2), 1., rtol=1e-10, atol=1e-10)
            or not np.allclose(p.sum(axis=2), 1., rtol=1e-10, atol=1e-10)):
        raise ValueError("Invalid partition responses")
    for j in range(nb):
        v = np.zeros((len(unique), r.shape[2]))
        np.add.at(v, idx, r[j]*counts[:, None])
        v /= n[:, None]
        if not np.allclose(v[take], p[j], rtol=1e-10, atol=1e-12):
            raise ValueError("Partition closure failed: response")
    return dict(status=STATUS, science_adopted=False, covariance_calibrated=False,
                partition_closure=True, n_tiles=len(prior), n_strata=len(keys),
                n_pixels=int(old_counts.sum()))


def fit_retained_sersic_blocks(data, design, sigma, *, band_order, starts, bounds,
                               f_scale, max_nfev, tolerance, boundary_margin):
    """Conditional independent-band, multistart Sérsic fit (TOTAL-10d).

    Unlike the joint-block P5.3 loss, each band has an independent
    soft-L1 objective and optimizer. Data and sigma contain ONLY retained
    native group means and their positive conditional scales (nMgy/pixel).
    Each ordered design entry is (radial nodes in arcsec, PSF-convolved
    mean-intensity response matrix). Parameters are I0, Re, n in physical
    units. All starts and common bounds are explicit, with log-space
    optimization and the frozen minimum-cost selection among starts.

    The caller must enforce disjoint training/hidden support, recompute
    group means, IVAR and responses after masking, and establish common
    native grid and fixed geometry/PSF. This numerical fit cannot certify
    those prerequisites. Blocked solutions are retained diagnostically.
    No calibrated uncertainty, validation or adoption is implied.
    """
    d,s = np.asarray(data,float),np.asarray(sigma,float)
    bands = tuple(band_order)
    p = np.asarray(starts,float)
    lower,upper = (np.asarray(v,float) for v in bounds)
    if (not bands or any(not isinstance(b,str) or not b for b in bands)
            or len(set(bands))!=len(bands)):
        raise ValueError("Unique explicit band order required")
    nb = len(bands)
    if (d.ndim!=2 or d.shape[1]!=nb or d.shape[0]<4
            or s.shape!=d.shape or not np.isfinite(d).all()
            or not np.isfinite(s).all() or np.any(s<=0) or len(design)!=nb):
        raise ValueError("Invalid retained block inputs")
    if (p.ndim!=2 or p.shape[1]!=3 or not len(p)
            or lower.shape!=(3,) or upper.shape!=(3,)
            or not all(np.isfinite(v).all() for v in (p,lower,upper))
            or np.any(lower<=0) or np.any(p<=lower) or np.any(p>=upper)):
        raise ValueError("Positive interior starts and ordered bounds required")
    if (not np.isfinite(f_scale) or f_scale<=0
            or type(max_nfev) is not int or max_nfev<1
            or not np.isfinite(tolerance) or tolerance<=np.finfo(float).eps
            or not np.isfinite(boundary_margin) or boundary_margin<0):
        raise ValueError("Invalid fit settings")
    checked = []
    for nodes,response in design:
        x,R = np.asarray(nodes,float),np.asarray(response,float)
        if (x.ndim!=1 or len(x)<2 or not np.isfinite(x).all()
                or x[0]<0 or np.any(np.diff(x)<=0)
                or R.shape!=(len(d),len(x)) or not np.isfinite(R).all()
                or np.any(R<0)
                or not np.allclose(R.sum(axis=1),1.,rtol=1e-10,atol=1e-10)):
            raise ValueError("Invalid retained radial response")
        checked.append((x,R))
    lo,hi = np.log(lower),np.log(upper)
    parameters,details = [],[]
    for j,(nodes,R) in enumerate(checked):
        y,w = d[:,j],s[:,j]

        def fun(z):
            return (R@sersic_intensity(nodes,*np.exp(z))-y)/w

        trials = [least_squares(fun,np.log(start),bounds=(lo,hi),loss="soft_l1",
                        f_scale=f_scale,x_scale="jac",max_nfev=max_nfev,
                        ftol=tolerance,xtol=tolerance,gtol=tolerance) for start in p]
        f = min(trials,key=lambda v:v.cost)
        J = f.jac/np.maximum(np.linalg.norm(f.jac,axis=0),1e-30)
        rank = int(np.linalg.matrix_rank(J))
        boundary = bool(np.any(f.active_mask) or
                        np.any(np.minimum(f.x-lo,hi-f.x)<boundary_margin))
        good = bool(f.success and rank==3 and not boundary)
        parameters.append(np.exp(f.x))
        details.append(dict(success=bool(f.success),rank=rank,boundary=boundary,usable=good,
                    objective=float(2*f.cost),all_start_objectives=[float(2*v.cost) for v in trials]))
    return dict(status=STATUS if all(v["usable"] for v in details) else "BLOCKED_TRAINING_FIT",
                parameters=np.asarray(parameters),bands=details,band_order=bands,
                method="separable_soft_l1",science_adopted=False,
                covariance_calibrated=False,conditional_covariance=None)

def conditional_profiled_score_response(predict,z,y,sig,profile,linear,steps,*,
                                        band_order,interior_solution,linear_indices=None,natural_scales=None):
    """RECOVERY-13f implicit derivative of the profiled joint soft-L1 score.

    Parameter order is fixed: six log Sérsic parameters, two compact fluxes,
    two scaled skies, east/north offsets, axis ratio, PA offset. Target data
    are interleaved by band, then scalar external observations. Profile is
    a Boolean target-row indicator: positive observed excess is profiled
    away; only positive model-minus-data residuals remain active there.
    Linear design has nonzero columns only for compact fluxes and skies.
    The frozen soft-L1 scale is 2. Steps use the parameter's own units.
    Explicit linear_indices and natural_scales allow other reviewed scene
    dimensions; the default preserves the frozen 14-parameter recipe.
    The caller must certify interior fit, fixed support, consistent band/
    parameter order, correct prediction, and exact affine linear columns.
    No refit, no derivative through changing support or calibrated errors.
    """
    z,y,sig,linear,steps=map(lambda a:np.asarray(a,float),(z,y,sig,linear,steps))
    profile=np.asarray(profile)
    bands=tuple(band_order)
    if linear_indices is None and natural_scales is None:
        affine=np.array([6,7,8,9],int)
        natural=np.array([1.]*6+[10.,10.,1.,1.,5.,5.,.1,15.])
    elif linear_indices is not None and natural_scales is not None:
        affine=np.asarray(linear_indices)
        natural=np.asarray(natural_scales,float)
        if (affine.ndim!=1 or affine.dtype.kind not in "iu"
                or np.any(affine<0) or np.any(affine>=z.size)
                or len(np.unique(affine))!=len(affine)):
            raise ValueError("Invalid affine parameter indices")
    else:
        raise ValueError("Explicit affine indices and natural scales required together")
    nonlinear=tuple(k for k in range(z.size) if k not in affine)
    if (isinstance(band_order,str) or len(bands)!=2
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or len(set(bands))!=2 or type(interior_solution) is not bool
            or z.ndim!=1 or not z.size or natural.shape!=z.shape
            or not np.isfinite(natural).all() or np.any(natural<=0)
            or y.ndim!=1 or len(y)<z.size or sig.shape!=y.shape
            or profile.ndim!=1 or profile.dtype.kind!="b" or not len(profile)
            or 2*len(profile)>len(y) or linear.shape!=(len(y),z.size)
            or steps.shape!=z.shape or not all(np.isfinite(v).all() for v in (z,y,sig,linear,steps))
            or np.any(sig<=0) or np.any(steps<=0) or np.any(linear[:,nonlinear]!=0)
            or np.any(z+steps*.5==z) or np.any(z-steps*.5==z)):
        raise ValueError("Invalid profiled score design")
    metadata=dict(science_adopted=False,covariance_calibrated=False,
                  independent_validation=False,band_order=bands)
    if not interior_solution:
        return dict(status="BLOCKED_PARAMETER_BOUND",**metadata)
    nt=len(profile);n=len(z)
    original_predict=predict
    def predict(t):
        v=np.asarray(original_predict(t),float)
        if v.shape!=y.shape or not np.isfinite(v).all():
            raise ValueError("Invalid profiled prediction")
        return v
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
        for i in affine:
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
    if not all(np.isfinite(v).all() for v in (a[0],H,Q,score,J)):
        raise ValueError("Nonfinite score derivatives")
    scale=np.sqrt(np.maximum(abs(np.diag(H)),1e-30))
    norm=H/scale[:,None]/scale[None,:];sym=(norm+norm.T)/2
    eigen=np.linalg.eigvalsh(sym)
    rel=float(np.linalg.norm((a[0]-H)/scale[:,None]/scale[None,:])/max(np.linalg.norm(sym),1e-30))
    asym=float(np.linalg.norm(norm-norm.T)/max(np.linalg.norm(sym),1e-30))
    info=dict(**metadata,hessian_scaled_eigenvalues=eigen,relative_hessian_step_change=rel,
              relative_hessian_asymmetry=asym,active_switch_count=a[4]+switches,
              active_target_rows=act[:2*nt].reshape(nt,2).sum(axis=0),
              step=np.asarray(steps)*.5)
    if eigen[0]<=0 or eigen[-1]/eigen[0]>1e10 or asym>1e-8 or rel>.02 or a[4]+switches:
        return dict(status="BLOCKED_SCORE_HESSIAN",**info)
    H=(H+H.T)/2
    newton=np.linalg.solve(H,score)
    # Dimensionless stationarity on natural parameter scales.
    info["max_scaled_newton_step"]=float(np.max(abs(newton/natural)))
    if info["max_scaled_newton_step"]>1e-3:
        return dict(status="BLOCKED_SCORE_STATIONARITY",**info)
    A=np.linalg.solve(H,Q)
    return dict(status="CONDITIONAL_SCORE_RESPONSE",influence=A,hessian=H,score_data_response=Q,
                parameters_scaled=z,**info)


def conditional_profiled_residuals(mu,y,sig,profile,*,band_order):
    """RECOVERY-13j exact profiled joint soft-L1 residual vector.

    Ordered target pairs followed by scalar external measurements. Positive
    observed excess in marked target groups is profiled out of the loss,
    not subtracted as physical flux. Transition scale 2 in standardized
    units is the frozen diagnostic policy, not a calibrated likelihood.
    """
    mu,y,sig=map(lambda a:np.asarray(a,float),(mu,y,sig))
    profile=np.asarray(profile)
    bands=tuple(band_order)
    if (isinstance(band_order,str) or len(bands)!=2
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or len(set(bands))!=2 or y.ndim!=1 or mu.shape!=y.shape
            or sig.shape!=y.shape or profile.ndim!=1 or not len(profile)
            or profile.dtype.kind!="b" or 2*len(profile)>len(y)
            or not all(np.isfinite(v).all() for v in (mu,y,sig)) or np.any(sig<=0)):
        raise ValueError("Invalid profiled residual operands")
    nt=2*len(profile)
    r=(mu-y)/sig
    rt=r[:nt].reshape(-1,2).copy()
    rt[profile]=np.maximum(rt[profile],0.)
    s=np.sum(rt*rt,axis=1)/2.**2
    joint=rt*np.sqrt(2/(np.sqrt(1+s)+1))[:,None]
    ext=r[nt:]
    scalar=(ext/np.ones_like(ext))*np.sqrt(2./(np.hypot(1.,ext/2.)+1.))
    out=np.concatenate([joint.ravel(),scalar])
    if not np.isfinite(out).all():
        raise ValueError("Nonfinite profiled residual")
    return out


def conditional_profiled_local_refit(predict,z,y,sig,profile,lo,hi,*,band_order):
    """Local warm-start stress refit with frozen RECOVERY-13j solver policy.

    Explicit bounds may include unbounded coordinates. No multistart,
    model selection, independent validation or calibrated intervals.
    Returns the SciPy result for diagnostic rank, boundary and objective
    checks by the caller; success alone is not a scientific acceptance.
    """
    z,lo,hi=map(lambda a:np.asarray(a,float),(z,lo,hi))
    if (z.ndim!=1 or not z.size or lo.shape!=z.shape or hi.shape!=z.shape
            or not np.isfinite(z).all() or np.isnan(lo).any() or np.isnan(hi).any()
            or np.any(lo>=hi) or np.any(z<lo) or np.any(z>hi)):
        raise ValueError("Invalid local refit start or bounds")
    def residual(t):
        return conditional_profiled_residuals(predict(t),y,sig,profile,band_order=band_order)
    result=least_squares(residual,z,bounds=(lo,hi),x_scale="jac",max_nfev=300,
                        ftol=1e-8,xtol=1e-8,gtol=1e-8)
    result["science_adopted"]=False
    result["covariance_calibrated"]=False
    result["independent_validation"]=False
    return result


def native_hybrid_scene_groups(support, fine, catalogue, *, origin,
                               fine_tile_size, coarse_tile_size, grid_id):
    """Disjoint P7a native groups, with fine core and outer catalogue strata.

    Each supported pixel appears exactly once. Fine groups ignore catalogue
    membership for grouping only; the original catalogue mask is not changed.
    Keys are (coarse flag, parent tile y, parent tile x, catalogue stratum).
    All three Boolean masks must refer to the caller-reviewed native WCS.
    Origin is the integer parent (x,y) of crop pixel (0,0). Neither a
    catalogue flag nor a fine group establishes physical source membership.
    No data-based support selection or mask adoption.
    """
    use,fine,union=map(np.asarray,(support,fine,catalogue))
    integer=lambda v:isinstance(v,(int,np.integer)) and not isinstance(v,(bool,np.bool_))
    if (use.ndim!=2 or not use.any() or any(v.shape!=use.shape or v.dtype.kind!="b"
                                         for v in (use,fine,union))
            or len(origin)!=2 or not all(integer(v) for v in origin)
            or not integer(fine_tile_size) or not integer(coarse_tile_size)
            or not 1<=fine_tile_size<=coarse_tile_size
            or not isinstance(grid_id,str) or not grid_id.strip()):
        raise ValueError("Invalid hybrid scene grouping metadata or masks")
    x0,y0=map(int,origin)
    yy,xx=np.indices(use.shape)
    keys=np.column_stack(((~fine[use]).astype(int),
        np.where(fine[use],(yy[use]+y0)//fine_tile_size,(yy[use]+y0)//coarse_tile_size),
        np.where(fine[use],(xx[use]+x0)//fine_tile_size,(xx[use]+x0)//coarse_tile_size),
        np.where(fine[use],0,union[use].astype(int))))
    uniq,idx=np.unique(keys,axis=0,return_inverse=True)
    groups=np.full(use.shape,-1,int)
    groups[use]=idx
    counts=np.bincount(idx,minlength=len(uniq))
    if counts.sum()!=use.sum() or np.any(counts<=0):
        raise ValueError("Hybrid group support census mismatch")
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                grid_id=grid_id,origin=(x0,y0),fine_tile_size=int(fine_tile_size),
                coarse_tile_size=int(coarse_tile_size),group_keys=uniq,groups=groups,
                counts=counts,core=uniq[:,0]==0,
                outer_profile_candidates=(uniq[:,0]==1)&(uniq[:,3]==1))


def _hybrid_group_census(grouping, grid_id):
    if (not isinstance(grouping,Mapping) or not isinstance(grid_id,str) or not grid_id.strip()
            or grouping.get("grid_id")!=grid_id or grouping.get("status")!=STATUS
            or grouping.get("science_adopted") is not False
            or grouping.get("covariance_calibrated") is not False):
        raise ValueError("Expected compatible diagnostic native grouping")
    groups,counts=np.asarray(grouping["groups"]),np.asarray(grouping["counts"])
    if (groups.ndim!=2 or not groups.size or groups.dtype.kind!="i"
            or counts.ndim!=1 or not counts.size or counts.dtype.kind not in "iu"
            or np.any(counts<=0) or np.any(groups< -1) or np.any(groups>=len(counts))):
        raise ValueError("Invalid hybrid group census")
    keep=groups>=0
    if not np.array_equal(np.bincount(groups[keep],minlength=len(counts)),counts):
        raise ValueError("Hybrid group count mismatch")
    return groups,counts,keep


def native_hybrid_group_means(grouping, images, *, band_order, grid_id, ivars=None):
    """Aggregate signed native images and optional independent-pixel IVAR.

    Means use the exact same group order as native_hybrid_scene_groups.
    No access to unsupported pixels for flux sums or reciprocal IVAR.
    Formal variance preserves frozen P7a reciprocal arithmetic, including
    native input precision. It does not include fitted corrections, sky
    correlations, or an extra variance for missing pixels.
    """
    groups,counts,keep=_hybrid_group_census(grouping,grid_id)
    bands=tuple(band_order)
    if (isinstance(band_order,str) or not bands
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or len(set(bands))!=len(bands) or not isinstance(images,Mapping)
            or set(images)!=set(bands) or (ivars is not None and
            (not isinstance(ivars,Mapping) or set(ivars)!=set(bands)))):
        raise ValueError("Explicit hybrid group band mappings required")
    ids=groups[keep]
    means=[]
    formal=[]
    for b in bands:
        a=np.asarray(images[b])
        if (a.shape!=groups.shape or a.dtype.kind not in "fiu"
                or not np.isfinite(a[keep]).all()):
            raise ValueError("Invalid supported native image")
        means.append(np.bincount(ids,weights=a[keep],minlength=len(counts))/counts)
        if ivars is not None:
            iv=np.asarray(ivars[b])
            if (iv.shape!=groups.shape or iv.dtype.kind not in "fiu"
                    or not np.isfinite(iv[keep]).all() or np.any(iv[keep]<=0)):
                raise ValueError("Invalid supported native IVAR")
            var=np.divide(1.,iv[keep],out=np.zeros(int(keep.sum()),dtype=float))
            formal.append(np.bincount(ids,weights=var,minlength=len(counts))/counts/counts)
    data=np.column_stack(means)
    variance=None if ivars is None else np.column_stack(formal)
    if not np.isfinite(data).all() or (variance is not None and
            (not np.isfinite(variance).all() or np.any(variance<=0))):
        raise ValueError("Invalid hybrid group statistics")
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                band_order=bands,grid_id=grid_id,counts=counts.copy(),
                mean=data,formal_mean_variance=variance)


def native_hybrid_radial_response(grouping, radius, nodes, kernels, *,
                                  band_order, grid_id):
    """P7a radial mean-response matrices on a reviewed native grid.

    Local exact finite-PSF adjoint and linear radial interpolation.
    The same full model radius map is used in each band; no interpolation
    of data, renormalization on retained support or inferred PSF wings.
    """
    from scipy.ndimage import find_objects
    groups,counts,keep=_hybrid_group_census(grouping,grid_id)
    rad,x=np.asarray(radius,float),np.asarray(nodes,float)
    bands=tuple(band_order)
    if (isinstance(band_order,str) or not bands
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or len(set(bands))!=len(bands) or not isinstance(kernels,Mapping)
            or set(kernels)!=set(bands) or rad.shape!=groups.shape
            or not np.isfinite(rad).all() or np.any(rad<0)
            or x.ndim!=1 or len(x)<2 or not np.isfinite(x).all()
            or x[0]!=0 or np.any(np.diff(x)<=0) or x[-1]<=rad.max()):
        raise ValueError("Invalid hybrid radial response inputs")
    step=x[1]-x[0]
    if not np.allclose(np.diff(x),step,rtol=1e-10,atol=1e-12*step):
        raise ValueError("Uniform radial interpolation nodes required")
    ny,nx=rad.shape
    yy,xx=np.nonzero(keep)
    slices=find_objects(groups+1,max_label=len(counts))
    responses=[]
    for b in bands:
        kernel=np.asarray(kernels[b])
        if (kernel.ndim!=2 or not kernel.size or kernel.dtype.kind not in "fiu"
                or any(v%2!=1 for v in kernel.shape) or not np.isfinite(kernel).all()
                or np.any(kernel<0) or not np.isclose(kernel.sum(),1.,rtol=1e-10,atol=1e-10)):
            raise ValueError("Invalid normalized native PSF")
        hy,hx=np.array(kernel.shape)//2
        if yy.min()<hy or xx.min()<hx or yy.max()+hy>=ny or xx.max()+hx>=nx:
            raise ValueError("Hybrid support lacks finite PSF crop padding")
        rows=[]
        for j,sl in enumerate(slices):
            if sl is None:
                raise ValueError("Empty group")
            sy,sx=sl;ya,yb=sy.start,sy.stop;xa,xb=sx.start,sx.stop
            ly,ry=max(0,ya-hy),min(ny,yb+hy);lx,rx=max(0,xa-hx),min(nx,xb+hx)
            mask=np.zeros((ry-ly,rx-lx))
            mask[ya-ly:yb-ly,xa-lx:xb-lx]=(groups[sl]==j)
            adj=fftconvolve(mask,kernel[::-1,::-1],mode="same")
            if adj.min()<-1e-10:
                raise ValueError("Negative adjoint mass")
            adj=np.maximum(adj,0)/counts[j]
            rr=rad[ly:ry,lx:rx]/step;lo=np.floor(rr).astype(int);alpha=rr-lo
            if lo.max()+1>=len(x):
                raise ValueError("Radial interpolation outside nodes")
            h=np.bincount(lo.ravel(),weights=(adj*(1-alpha)).ravel(),minlength=len(x))
            h+=np.bincount((lo+1).ravel(),weights=(adj*alpha).ravel(),minlength=len(x))
            np.testing.assert_allclose(h.sum(),1.,rtol=1e-10,atol=1e-10)
            rows.append(h)
        responses.append(np.asarray(rows))
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                grid_id=grid_id,band_order=bands,counts=counts.copy(),
                radial_nodes_arcsec=x.copy(),response=np.asarray(responses))

def fit_conditional_fixed_scene(data,sigma,response,nodes,template,start,counts,core,*,
                                band_order,grid_id,axis_ratio,pixel_area_arcsec2,
                                profile_rows=None):
    """Fixed-geometry P7a / SCENE-06e joint diffuse and compact scene.

    Signed target group means (after an explicitly supplied sky correction)
    and conditional scales are in nMgy/pixel. Response has ordered shape
    (2, n_groups, n_nodes), mapping radial intensity to native group means.
    The optional template is an ordered (n_groups,2) mean response to a
    finite unit-flux compact component. Its weighted observed mass can
    be below one; never renormalize it on the measured support. Permit
    tiny signed FFT roundoff without clipping. Counts and core labels must
    correspond to the same reviewed grouping and grid.

    The historical recipe fixes diffuse physical bounds (I0, Re, n),
    nonnegative compact flux with upper bound 100 nMgy, three compact
    starts (.1,5,20), joint soft-L1 scale 2 and solver tolerances.
    Positive observed excess may be profiled ONLY on explicitly supplied
    outer rows. This nuisance is not an inferred foreground or member
    flux. No fitting of sky, geometry, PSF, model selection or calibrated
    covariance. Galaxy total is an untruncated model extrapolation.
    A zero compact amplitude is a recorded boundary, not a Gaussian
    uncertainty estimate. A grid label is not a WCS proof.
    """
    from scipy.special import gammaincinv,gammaln
    data,sigma,response,nodes,start=map(lambda a:np.asarray(a,float),
                                      (data,sigma,response,nodes,start))
    counts,core=np.asarray(counts),np.asarray(core)
    bands=tuple(band_order)
    q,area=float(axis_ratio),float(pixel_area_arcsec2)
    if (isinstance(band_order,str) or len(bands)!=2
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or len(set(bands))!=2 or not isinstance(grid_id,str) or not grid_id.strip()
            or data.ndim!=2 or data.shape[1]!=2 or len(data)<4
            or sigma.shape!=data.shape or nodes.ndim!=1 or len(nodes)<2
            or response.shape!=(2,len(data),len(nodes))
            or counts.shape!=(len(data),) or counts.dtype.kind not in "iu"
            or np.any(counts<=0) or core.shape!=(len(data),) or core.dtype.kind!="b"
            or start.shape!=(2,3) or not all(np.isfinite(v).all() for v in
                                            (data,sigma,response,nodes,start))
            or np.any(sigma<=0) or nodes[0]<0 or np.any(np.diff(nodes)<=0)
            or np.any(response<0) or not np.allclose(response.sum(axis=2),1.,rtol=1e-10,atol=1e-10)
            or np.any(start<=[.0001,5.,.35]) or np.any(start>=[2.,120.,4.])
            or not np.isfinite(q) or not 0<q<=1 or not np.isfinite(area) or area<=0):
        raise ValueError("Invalid aligned fixed scene operands")
    has=template is not None
    if has:
        template=np.asarray(template,float)
        if (template.shape!=data.shape or not np.isfinite(template).all()
                or np.any(template< -1e-12)
                or np.any(counts@template>1.+1e-10)):
            raise ValueError("Invalid finite compact mean response")
    def total(i0,re,n,q,area):
        bn=gammaincinv(2*n,.5)
        return 2*np.pi*q*i0/area*n*re**2*np.exp(gammaln(2*n)-2*n*np.log(bn))
    if profile_rows is not None:
        profile_rows=np.asarray(profile_rows)
        if profile_rows.shape!=(len(data),) or profile_rows.dtype.kind!="b" or np.any(profile_rows&core):
            raise ValueError("Invalid outer profile rows")
    # Compact flux in nMgy, nonnegative; zero is meaningful boundary.
    lower=np.r_[np.log([.0001,5.,.35]*2),[0.,0.] if has else []]
    upper=np.r_[np.log([2.,120.,4.]*2),[100.,100.] if has else []]
    def prediction(z):
        p=np.exp(z[:6].reshape(2,3))
        gal=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        comp=template*z[6:] if has else np.zeros_like(gal)
        return gal,comp
    def raw(z):
        gal,comp=prediction(z);r=(gal+comp-data)/sigma
        if profile_rows is not None:
            r=np.where(profile_rows[:,None],np.maximum(r,0.),r)
        return r
    def objective(z):
        v=raw(z)
        s=np.sum(v*v,axis=1)/2.**2
        return (v*np.sqrt(2/(np.sqrt(1+s)+1))[:,None]).ravel()
    fits=[]
    for flux0 in ((.1,5.,20.) if has else (0.,)):
        initial=np.r_[np.log(start).ravel(),[flux0,flux0] if has else []]
        fits.append(least_squares(objective,initial,bounds=(lower,upper),max_nfev=250,
            ftol=1e-8,xtol=1e-8,gtol=1e-8))
    f=min(fits,key=lambda a:a.cost)
    p=np.exp(f.x[:6].reshape(2,3));gal,comp=prediction(f.x);res=data-gal-comp
    nuisance=np.zeros_like(res)
    if profile_rows is not None:
        nuisance[profile_rows]=np.maximum(res[profile_rows],0.)
        res=res-nuisance
    # Unpenalized standardized forward Jacobian; independent from robust transform.
    j=np.empty((data.size,len(f.x)))
    for i in range(len(f.x)):
        h=1e-5*max(1.,abs(f.x[i]))
        a=f.x.copy();b=f.x.copy()
        a[i]=max(lower[i],a[i]-h);b[i]=min(upper[i],b[i]+h)
        j[:,i]=((raw(b)-raw(a))/(b[i]-a[i])).ravel()
    norm=np.linalg.norm(j,axis=0)
    singular=np.linalg.svd(j/np.where(norm>0,norm,1.),compute_uv=False)
    rank=int(np.linalg.matrix_rank(j));rank_scaled=int(np.linalg.matrix_rank(j/np.where(norm>0,norm,1.)))
    close=np.minimum(f.x-lower,upper-f.x)<1e-5
    boundary=close|(f.active_mask!=0)
    flux=np.array([total(*v,q,area) for v in p])
    result=dict(status="DIAGNOSTIC_NOT_ADOPTED" if f.success and rank_scaled==len(f.x) and not boundary[:6].any() and not (has and np.any(100-f.x[6:]<1e-5)) else "BLOCKED_FIT",
        success=bool(f.success),nfev=f.nfev,parameters=p,compact_flux_nMgy=f.x[6:] if has else [0.,0.],
        galaxy_total_nMgy=flux,galaxy_AB=22.5-2.5*np.log10(flux),
        objective=float(2*f.cost),all_start_objectives=[float(2*a.cost) for a in fits],
        active_or_near_bounds=boundary,compact_zero_boundary=bool(has and np.any(f.x[6:]<1e-5)),
        compact_upper_boundary=bool(has and np.any(100-f.x[6:]<1e-5)),
        raw_jacobian_rank=rank,scaled_raw_jacobian_rank=rank_scaled,
        column_scaled_singular_values=singular,scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
        residual_signed_nMgy=(res*counts[:,None]).sum(axis=0),
        core_residual_signed_nMgy=(res[core]*counts[core,None]).sum(axis=0),
        outer_residual_signed_nMgy=(res[~core]*counts[~core,None]).sum(axis=0),
        core_abs_group_flux_residual_nMgy=(abs(res[core])*counts[core,None]).sum(axis=0),
        outer_abs_group_flux_residual_nMgy=(abs(res[~core])*counts[~core,None]).sum(axis=0),
        galaxy_support_nMgy=(gal*counts[:,None]).sum(axis=0),
        compact_support_nMgy=(comp*counts[:,None]).sum(axis=0),
        observed_support_nMgy=(data*counts[:,None]).sum(axis=0),
        standardized_residuals=-res/sigma)
    if profile_rows is not None:
        result.update(nuisance_support_nMgy=counts@nuisance,unprofiled_standardized_residuals=(gal+comp-data)/sigma,
                      n_profiled_positive_rows=np.sum(nuisance>0,axis=0))
    closure=result["galaxy_support_nMgy"]+result["compact_support_nMgy"]+result["residual_signed_nMgy"]
    if profile_rows is not None:
        closure+=result["nuisance_support_nMgy"]
    np.testing.assert_allclose(closure,result["observed_support_nMgy"],rtol=1e-10,atol=1e-9)
    result.update(band_order=bands,grid_id=grid_id,science_adopted=False,
                  covariance_calibrated=False,independent_validation=False,
                  conditional_covariance=None,galaxy_total_kind="UNTRUNCATED_MODEL_EXTRAPOLATION",
                  compact_flux_kind="FINITE_COMPONENT_FLUX" if has else "NO_COMPACT_COMPONENT")
    return result


def fit_conditional_joint_sky(data,sigma,response,nodes,template,start,counts,core,X,sky,noise,degree,profile,*,
                              band_order,grid_id,axis_ratio,pixel_area_arcsec2,omit=None,
                              geometry_operators=None,reference_node=None,geometry_start=None):
    """SKY-07a fixed or GEOM-08c shared-free geometry joint sky fit.

    Target arrays follow fit_conditional_fixed_scene. X and each external
    design are ordered [1,east/100 arcsec,north/100 arcsec] in one reviewed
    tangent plane. External data are signed group means in nMgy/pixel;
    variance is formal mean variance, and noise is the fixed per-band
    coherent floor. External responses include the diffuse galaxy tail.
    Caller verifies native grid, ownership, disjoint supports, PSF padding,
    quadrant labels and full target hull. The historical support gate uses
    the FULL hull even when a quadrant is omitted; no fold-specific hull
    or independent-data claim is made. Excluded rows are prediction-only.
    Optional geometry_operators maps ordered bands to target sparse native
    adjoints; each external band supplies geometry_operators in the exact
    order of its concatenated rows (separate reviewed native grids allowed).
    All coordinates must be in the same tangent plane. In free mode the
    fixed radial response/nodes are unused; reference_node is (east,north,q,PA).
    Preserve original two geometry starts, bounds and solver scale. An
    optional geometry_start is admitted only for full fits; holdout starts
    must not import a full-data free geometry. Caller verifies provenance
    of the diffuse starts, masks, support order and compact-tail exclusion.
    No alternative loss, sky design, calibration or adoption.
    """
    from scipy.special import gammaincinv,gammaln
    data,sigma,start,X,noise=map(lambda a:np.asarray(a,float),(data,sigma,start,X,noise))
    free=geometry_operators is not None
    if not free:
        response,nodes=map(lambda a:np.asarray(a,float),(response,nodes))
        if reference_node is not None or geometry_start is not None:
            raise ValueError("Geometry starts require free geometry operators")
    counts,core,profile=map(np.asarray,(counts,core,profile))
    bands=tuple(band_order)
    q,area=float(axis_ratio),float(pixel_area_arcsec2)
    if (isinstance(band_order,str) or len(bands)!=2 or len(set(bands))!=2
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or not isinstance(grid_id,str) or not grid_id.strip()
            or data.ndim!=2 or data.shape[1]!=2 or len(data)<4
            or sigma.shape!=data.shape
            or counts.shape!=(len(data),) or counts.dtype.kind not in "iu" or np.any(counts<=0)
            or core.shape!=(len(data),) or core.dtype.kind!="b"
            or profile.shape!=(len(data),) or profile.dtype.kind!="b" or np.any(profile&core)
            or start.shape!=(2,3) or X.shape!=(len(data),3) or noise.shape!=(2,)
            or not all(np.isfinite(v).all() for v in (data,sigma,start,X,noise))
            or np.any(sigma<=0) or np.any(noise<0)
            or np.any(start<=[.0001,5.,.35]) or np.any(start>=[2.,120.,4.])
            or not np.isfinite(q) or not 0<q<=1 or not np.isfinite(area) or area<=0
            or not np.array_equal(X[:,0],np.ones(len(data)))
            or not isinstance(sky,Mapping) or set(sky)!=set(bands)
            or (omit is not None and (isinstance(omit,(bool,np.bool_)) or
                 not isinstance(omit,(int,np.integer)) or omit not in (0,1,2,3)))):
        raise ValueError("Invalid aligned joint sky operands")
    if free:
        node=np.asarray(reference_node,float)
        if (node.shape!=(4,) or not np.isfinite(node).all() or not .25<node[2]<.95
                or node[2]!=q or not isinstance(geometry_operators,Mapping)
                or set(geometry_operators)!=set(bands)):
            raise ValueError("Invalid joint geometry operators or reference node")
        ops=[_geometry_adjoint_operands(geometry_operators[b],grid_id,counts) for b in bands]
        if geometry_start is not None:
            gn=np.asarray(geometry_start,float)
            if (omit is not None or gn.shape!=(4,) or not np.isfinite(gn).all()
                    or not .25<=gn[2]<=.95):
                raise ValueError("Invalid joint geometry start; holdout uses fixed perturbation")
    elif (nodes.ndim!=1 or len(nodes)<2 or response.shape!=(2,len(data),len(nodes))
            or not np.isfinite(nodes).all() or not np.isfinite(response).all()
            or nodes[0]<0 or np.any(np.diff(nodes)<=0) or np.any(response<0)
            or not np.allclose(response.sum(axis=2),1.,rtol=1e-10,atol=1e-10)):
        raise ValueError("Invalid aligned joint sky operands")
    if template is not None:
        template=np.asarray(template,float)
        if (template.shape!=data.shape or not np.isfinite(template).all()
                or np.any(template< -1e-12) or np.any(counts@template>1.+1e-10)):
            raise ValueError("Invalid finite compact mean response")
    external={}
    for b in bands:
        raw=sky[b]
        required={"data","variance","design","quadrant","full_target_hull"}
        required.update(("geometry_operators",) if free else ("nodes","response"))
        if not isinstance(raw,Mapping) or not required<=set(raw):
            raise ValueError("Missing external sky operands")
        t={key:np.asarray(raw[key],float) for key in ("data","variance","design")}
        t["quadrant"]=np.asarray(raw["quadrant"])
        t["full_target_hull"]=raw["full_target_hull"]
        y,v,E,quad=(t[key] for key in ("data","variance","design","quadrant"))
        if (y.ndim!=1 or v.shape!=y.shape or E.shape!=(len(y),3)
                or quad.shape!=y.shape or quad.dtype.kind not in "iu"
                or np.any((quad<0)|(quad>3)) or not isinstance(t["full_target_hull"],(bool,np.bool_))
                or not all(np.isfinite(a).all() for a in (y,v,E))
                or np.any(v<=0) or not np.array_equal(E[:,0],np.ones(len(y)))):
            raise ValueError("Invalid external sky operands")
        if free:
            extops=raw["geometry_operators"]
            if not isinstance(extops,(list,tuple)) or not extops or any(not isinstance(op,Mapping) for op in extops):
                raise ValueError("Invalid external geometry operators")
            extops=[_geometry_adjoint_operands(op,op.get("grid_id")) for op in extops]
            if sum(op[0].shape[0] for op in extops)!=len(y):
                raise ValueError("External geometry row census mismatch")
            t["geometry_operators"]=extops
        else:
            x,R=map(lambda a:np.asarray(a,float),(raw["nodes"],raw["response"]))
            if (x.ndim!=1 or len(x)<2 or R.shape!=(len(y),len(x))
                    or not np.isfinite(x).all() or not np.isfinite(R).all()
                    or x[0]<0 or np.any(np.diff(x)<=0) or np.any(R<0)
                    or not np.allclose(R.sum(axis=1),1.,rtol=1e-10,atol=1e-10)):
                raise ValueError("Invalid external sky operands")
            t.update(nodes=x,response=R)
        external[b]=t
    sky=external
    def total(i0,re,n,q,area):
        bn=gammaincinv(2*n,.5)
        return 2*np.pi*q*i0/area*n*re**2*np.exp(gammaln(2*n)-2*n*np.log(bn))
    def transformed(r,precision_sigma,transition):
        return (r/precision_sigma)*np.sqrt(2./(np.hypot(1.,r/transition)+1.))
    def joint_transform(z,f_scale=2.):
        s=np.sum(z*z,axis=1)/f_scale**2
        return z*np.sqrt(2/(np.sqrt(1+s)+1))[:,None]
    metadata=dict(band_order=bands,grid_id=grid_id,science_adopted=False,
                  covariance_calibrated=False,independent_validation=False,
                  conditional_covariance=None,galaxy_total_kind="UNTRUNCATED_MODEL_EXTRAPOLATION",
                  compact_flux_kind="FINITE_COMPONENT_FLUX" if template is not None else "NO_COMPACT_COMPONENT")
    if free:
        metadata["geometry_adopted"]=False
    k=1 if degree=="constant" else 3
    if degree not in ("constant","plane"):
        raise ValueError("Invalid sky model")
    X=X[:,:k]
    training=[]
    for j,b in enumerate(bands):
        t=sky[b];train=np.ones(len(t["data"]),bool) if omit is None else t["quadrant"]!=omit
        design=t["design"][train,:k]
        if (train.sum()<max(12,3*k) or np.linalg.matrix_rank(design)!=k or
                np.linalg.cond(design)>1e5 or not t["full_target_hull"]):
            return dict(status="BLOCKED_EXTERNAL_SKY_SUPPORT",**metadata)
        sig=np.sqrt(t["variance"]+noise[j]**2)
        training.append((t,train,sig))
    if profile.shape!=(len(data),) or np.any(profile&core):
        raise ValueError("Invalid sky profile support")
    # Scale sky coefficients by the fixed target coherent scale.
    units=np.maximum(noise,1e-8)
    has=template is not None
    ncomp=2 if has else 0
    base=6+ncomp
    end=base+2*k
    lo=np.r_[np.log([.0001,5.,.35]*2),[0.]*ncomp,[-np.inf]*(2*k),
             [-15.,-15.,.25,-90.] if free else []]
    hi=np.r_[np.log([2.,120.,4.]*2),[100.]*ncomp,[np.inf]*(2*k),
             [15.,15.,.95,90.] if free else []]
    def geometry(z):
        return np.array([node[0]+z[end],node[1]+z[end+1],z[end+2],node[3]+z[end+3]])
    coeff=np.zeros((2,k))
    for j,(t,m,sig) in enumerate(training):
        coeff[j]=np.linalg.lstsq(t["design"][m,:k],t["data"][m],rcond=None)[0]/units[j]
    def parts(z):
        p=np.exp(z[:6].reshape(2,3))
        c=z[base:end].reshape(2,k)*units[:,None]
        if free:
            gn=geometry(z)
            gal=np.column_stack([_variable_geometry_prediction(ops[j],p[j],gn) for j in range(2)])
        else:
            gal=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        comp=template*z[6:base] if has else np.zeros_like(gal)
        bg=X@c.T
        res=data-gal-comp-bg
        nuisance=np.zeros_like(res);nuisance[profile]=np.maximum(res[profile],0.)
        ext=[]
        for j,(t,m,sig) in enumerate(training):
            if free:
                g=np.concatenate([_variable_geometry_prediction(op,p[j],gn) for op in t["geometry_operators"]])
            else:
                g=t["response"]@sersic_intensity(t["nodes"],*p[j])
            b=t["design"][:,:k]@c[j]
            ext.append((g,b,t["data"]-g-b))
        return p,c,gal,comp,bg,nuisance,res-nuisance,ext
    def objective(z):
        *_,res,ext=parts(z)
        v=[joint_transform(-res/sigma).ravel()]
        for (t,m,sig),(_,_,r) in zip(training,ext):
            v.append(transformed(-r[m],sig[m],2*sig[m]))
        return np.concatenate(v)
    trials=[]
    if free:
        g0=np.array([0.,0.,node[2],0.])
        if geometry_start is None:
            g1=np.array([3.,-3.,max(.3,node[2]-.07),12.])
        else:
            gn=np.asarray(geometry_start,float)
            g1=np.array([gn[0]-node[0],gn[1]-node[1],gn[2],(gn[3]-node[3]+90)%180-90])
        for a0,shift in ((5.,g0),(5.,g1)):
            z0=np.r_[np.log(start).ravel(),[a0]*ncomp,coeff.ravel(),shift]
            z0=np.minimum(np.maximum(z0,lo+1e-8),hi-1e-8)
            trials.append(least_squares(objective,z0,bounds=(lo,hi),x_scale="jac",max_nfev=300,
                                        ftol=1e-8,xtol=1e-8,gtol=1e-8))
    else:
        for a0 in ((.1,5.,20.) if has else (0.,)):
            z0=np.r_[np.log(start).ravel(),[a0]*ncomp,coeff.ravel()]
            trials.append(least_squares(objective,z0,bounds=(lo,hi),max_nfev=300,
                                        ftol=1e-8,xtol=1e-8,gtol=1e-8))
    f=min(trials,key=lambda v:v.cost)
    p,c,gal,comp,bg,nuisance,res,ext=parts(f.x)
    norm=np.linalg.norm(f.jac,axis=0)
    J=f.jac/np.where(norm>0,norm,1.)
    singular=np.linalg.svd(J,compute_uv=False)
    rank=int(np.linalg.matrix_rank(J))
    boundary=bool(np.any(f.active_mask[:6]) or np.any(np.minimum(f.x[:6]-lo[:6],hi[:6]-f.x[:6])<1e-5) or
                  (has and np.any(100-f.x[6:base]<1e-5)) or
                  (free and np.any((np.minimum(f.x[end:]-lo[end:],hi[end:]-f.x[end:])<1e-5)|(f.active_mask[end:]!=0))))
    gn=geometry(f.x) if free else None
    flux=np.array([total(*v,gn[2] if free else q,area) for v in p])
    obs=counts@data
    sums=[counts@v for v in (gal,comp,bg,nuisance,res)]
    np.testing.assert_allclose(sum(sums),obs,rtol=1e-10,atol=1e-9)
    ext_rows={}
    for j,b in enumerate(bands):
        t,m,sig=training[j];g,bg_ext,r=ext[j]
        test=~m
        ext_rows[b]=dict(n_train=int(m.sum()),n_test=int(test.sum()),
                         galaxy_mean_nMgy_pix=g,sky_mean_nMgy_pix=bg_ext,residual_nMgy_pix=r,
                         training_indices=np.flatnonzero(m),test_indices=np.flatnonzero(test),
                         train_mae=float(np.mean(abs(r[m]))),
                         test_mae=float(np.mean(abs(r[test]))) if test.any() else None,
                         test_signed_mean=float(np.mean(r[test])) if test.any() else None,
                         test_standardized_rms=float(np.sqrt(np.mean((r[test]/sig[test])**2))) if test.any() else None)
    result=dict(status="DIAGNOSTIC_NOT_ADOPTED" if f.success and rank==len(f.x) and not boundary else "BLOCKED_FIT",
                success=bool(f.success),boundary=boundary,jacobian_rank=rank,n_parameters=len(f.x),
                scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                scaled_singular_values=singular,parameters=p,sky_coefficients_nMgy_pix=c,
                compact_flux_nMgy=f.x[6:base] if has else [0.,0.],
                galaxy_total_nMgy=flux,galaxy_AB=22.5-2.5*np.log10(flux),
                objective=float(2*f.cost),all_start_objectives=[float(2*v.cost) for v in trials],
                observed_support_nMgy=obs,galaxy_support_nMgy=sums[0],compact_support_nMgy=sums[1],
                sky_support_nMgy=sums[2],nuisance_support_nMgy=sums[3],residual_signed_nMgy=sums[4],
                target_sky_mean_nMgy_pix=bg,target_galaxy_mean_nMgy_pix=gal,target_compact_mean_nMgy_pix=comp,
                target_nuisance_mean_nMgy_pix=nuisance,target_residual_nMgy_pix=res,external=ext_rows)
    if free:
        result.update(geometry_node=gn,
                      geometry_delta=[gn[0]-node[0],gn[1]-node[1],gn[2]-node[2],(gn[3]-node[3]+90)%180-90],
                      all_start_success=[bool(v.success) for v in trials],nfev=f.nfev,
                      active_or_near_bounds=(np.minimum(f.x-lo,hi-f.x)<1e-5)|(f.active_mask!=0))
    result.update(metadata)
    return result

def native_external_sky_groups(image,safe,east,north,*,brick,tile_size,grid_id):
    """P2.0/SKY-07a complete crop-local tiles, at least half safe area.

    Preserve ordered observed block records, including signed native means,
    medians and six averaged tangent-plane features, with coordinates in
    arcsec. Reject tiles crossing either quadrant axis. Caller supplies
    the immutable reviewed owned safe mask; no mask construction, WCS
    interpolation, source classification or background adoption here.
    The returned labels can be padded with -1 for analytic PSF response;
    measurements must remain on the original crop. Empty crops are
    represented by empty records and zero counts, not fabricated blocks.
    """
    from .residual_sky_diagnostic import features
    data,use,e,n=map(np.asarray,(image,safe,east,north))
    if (data.ndim!=2 or use.shape!=data.shape or use.dtype.kind!="b"
            or e.shape!=data.shape or n.shape!=data.shape
            or any(v.dtype.kind not in "fiu" or not np.isfinite(v[use]).all()
                   for v in (data,e,n))
            or not isinstance(brick,str) or not brick.strip()
            or not isinstance(grid_id,str) or not grid_id.strip()
            or isinstance(tile_size,(bool,np.bool_))
            or not isinstance(tile_size,(int,np.integer)) or tile_size<1):
        raise ValueError("Invalid native external sky operands")
    records=[]
    groups=np.full(data.shape,-1,int)
    ny,nx=data.shape
    for y in range(0,ny-tile_size+1,tile_size):
        for x in range(0,nx-tile_size+1,tile_size):
            sl=np.s_[y:y+tile_size,x:x+tile_size]
            m=use[sl]
            if m.sum()<tile_size*tile_size/2: continue
            ee,nn=e[sl][m],n[sl][m]
            if (ee.min()<0<=ee.max()) or (nn.min()<0<=nn.max()): continue
            v=data[sl][m]
            groups[sl][m]=len(records)
            records.append(dict(brick=brick,tile_x_pix=x,tile_y_pix=y,
                x_pix=float(ee.mean()),y_pix=float(nn.mean()),
                quadrant=int(ee.mean()>=0)+2*int(nn.mean()>=0),
                n=int(m.sum()),mean_nMgy_pix=float(v.mean()),
                median_nMgy_pix=float(np.median(v)),design=features(ee,nn).mean(axis=0).tolist()))
    counts=np.asarray([r["n"] for r in records],int)
    if not np.array_equal(np.bincount(groups[groups>=0],minlength=len(counts)),counts):
        raise RuntimeError("External sky group census mismatch")
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                grid_id=grid_id,brick=brick,tile_size=int(tile_size),records=records,
                groups=groups,counts=counts)


def build_native_geometry_adjoint(grouping,kernel,east,north,*,grid_id):
    """Geometry-independent exact sparse finite-PSF mean operator.

    The caller reviews WCS, pixel ownership and the fixed disjoint grouping.
    Analytic coordinate padding is allowed; observed pixels are never added.
    The kernel is a finite normalized native PSF, not a wing calibration.
    """
    from scipy.ndimage import find_objects
    from scipy.sparse import csr_matrix
    groups,counts,keep=_hybrid_group_census(grouping,grid_id)
    east,north=map(np.asarray,(east,north))
    kernel=np.asarray(kernel)
    if (east.shape!=groups.shape or north.shape!=groups.shape
            or any(v.dtype.kind not in "fiu" or not np.isfinite(v).all() for v in (east,north))
            or kernel.ndim!=2 or not kernel.size or kernel.dtype.kind not in "fiu"
            or any(v%2!=1 for v in kernel.shape) or not np.isfinite(kernel).all()
            or np.any(kernel<0) or not np.isclose(kernel.sum(),1.,rtol=1e-10,atol=1e-10)):
        raise ValueError("Invalid native geometry coordinates or PSF")
    hy,hx=np.array(kernel.shape)//2
    yy,xx=np.nonzero(keep)
    if yy.min()<hy or xx.min()<hx or yy.max()+hy>=groups.shape[0] or xx.max()+hx>=groups.shape[1]:
        raise ValueError("Native geometry support lacks finite PSF crop padding")
    ny,nx=groups.shape;hy,hx=np.array(kernel.shape)//2
    indices=[];values=[];ptr=[0]
    for j,sl in enumerate(find_objects(groups+1,max_label=len(counts))):
        if sl is None:
            raise ValueError("Empty group")
        sy,sx=sl;ya,yb=sy.start,sy.stop;xa,xb=sx.start,sx.stop
        ly,ry=max(0,ya-hy),min(ny,yb+hy);lx,rx=max(0,xa-hx),min(nx,xb+hx)
        a=np.zeros((ry-ly,rx-lx))
        a[ya-ly:yb-ly,xa-lx:xb-lx]=groups[sl]==j
        adj=fftconvolve(a,kernel[::-1,::-1],mode="same")
        if adj.min()<-1e-10:
            raise ValueError("Negative native adjoint")
        adj=np.maximum(adj,0.)/counts[j]
        np.testing.assert_allclose(adj.sum(),1.,rtol=1e-10,atol=1e-10)
        y,x=np.nonzero(adj>0)
        indices.append((y+ly)*nx+x+lx)
        values.append(adj[y,x]);ptr.append(ptr[-1]+len(x))
    pix,inv=np.unique(np.concatenate(indices),return_inverse=True)
    A=csr_matrix((np.concatenate(values),inv,np.asarray(ptr)),shape=(len(counts),len(pix)))
    np.testing.assert_allclose(np.asarray(A.sum(axis=1)).ravel(),1.,rtol=1e-10,atol=1e-10)
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                grid_id=grid_id,counts=counts.copy(),matrix=A,
                east_arcsec=east.ravel()[pix],north_arcsec=north.ravel()[pix],
                model_pixel_indices=pix,shape=groups.shape)


def _geometry_adjoint_operands(operator,grid_id,counts=None):
    from scipy.sparse import isspmatrix_csr
    if (not isinstance(operator,Mapping) or not isinstance(grid_id,str) or not grid_id.strip()
            or operator.get("grid_id")!=grid_id or operator.get("status")!=STATUS
            or operator.get("science_adopted") is not False
            or operator.get("covariance_calibrated") is not False):
        raise ValueError("Expected compatible diagnostic geometry operator")
    A=operator["matrix"]
    e,n,ng,pix=map(np.asarray,(operator["east_arcsec"],operator["north_arcsec"],
                                operator["counts"],operator["model_pixel_indices"]))
    shape=operator["shape"]
    if (not isspmatrix_csr(A) or ng.ndim!=1 or ng.dtype.kind not in "iu" or np.any(ng<=0)
            or not len(ng) or e.ndim!=1 or not e.size or n.shape!=e.shape
            or pix.shape!=e.shape or pix.dtype.kind not in "iu" or np.any(pix<0)
            or np.any(np.diff(pix)<=0) or len(shape)!=2 or np.any(pix>=np.prod(shape))
            or A.shape!=(len(ng),len(e)) or not A.has_canonical_format
            or not all(np.isfinite(v).all() for v in (A.data,e,n))
            or np.any(A.data<0) or not np.allclose(np.asarray(A.sum(axis=1)).ravel(),1.,rtol=1e-10,atol=1e-10)
            or (counts is not None and not np.array_equal(ng,counts))):
        raise ValueError("Invalid native geometry operator or group census")
    return A,e,n


def _variable_geometry_prediction(operator,pars,node):
    A,east,north=operator
    x=east-node[0];y=north-node[1];pa=np.deg2rad(node[3])
    rad=np.hypot(x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/node[2])
    # Exactly the frozen 0.25 arcsec sampled radial interpolation, but
    # recomputed at every geometry. The model grid, not the data, changes.
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    return A@np.interp(rad,nodes,sersic_intensity(nodes,*pars))


def native_variable_geometry_prediction(operator,pars,node,*,grid_id):
    """Native group prediction at (east,north,q,PA), sampled every .25 arcsec."""
    p,g=map(lambda v:np.asarray(v,float),(pars,node))
    if (p.shape!=(3,) or g.shape!=(4,) or not np.isfinite(p).all()
            or not np.isfinite(g).all() or np.any(p<=0) or not 0<g[2]<=1):
        raise ValueError("Invalid native geometry model")
    return _variable_geometry_prediction(_geometry_adjoint_operands(operator,grid_id),p,g)


def fit_conditional_variable_geometry(data,sigma,operators,template,start,node,counts,core,profile,*,
                                      band_order,grid_id,pixel_area_arcsec2,free):
    """GEOM-08a target-only fixed or shared-free two-band scene fit.

    Caller subtracts an explicit fixed sky model before fitting. The same
    fixed observed groups and finite compact templates are used throughout.
    Initial vector is six physical diffuse parameters, then two compact
    fluxes if present. Centroid offsets +/-15 arcsec, q .25-.95 and relative
    PA +/-90 degrees; original three starts and joint soft-L1 retained.
    Flux extrapolation uses fitted q. No joint sky fit, remasking, PSF
    changes, calibrated covariance, or adopted geometry/photometry.
    """
    from scipy.special import gammaincinv,gammaln
    data,sigma,node,start=map(lambda v:np.asarray(v,float),(data,sigma,node,start))
    counts,core,profile=map(np.asarray,(counts,core,profile))
    bands=tuple(band_order)
    area=float(pixel_area_arcsec2)
    has=template is not None
    base=8 if has else 6
    if (isinstance(band_order,str) or len(bands)!=2 or len(set(bands))!=2
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or not isinstance(operators,Mapping) or set(operators)!=set(bands)
            or data.ndim!=2 or data.shape[1]!=2 or len(data)<4
            or sigma.shape!=data.shape or counts.shape!=(len(data),)
            or counts.dtype.kind not in "iu" or np.any(counts<=0)
            or core.shape!=(len(data),) or core.dtype.kind!="b"
            or profile.shape!=(len(data),) or profile.dtype.kind!="b" or np.any(profile&core)
            or node.shape!=(4,) or start.shape!=(base,)
            or not all(np.isfinite(v).all() for v in (data,sigma,node,start))
            or np.any(sigma<=0) or not .25<node[2]<.95
            or np.any(start[:6]<np.array([.0001,5.,.35]*2))
            or np.any(start[:6]>np.array([2.,120.,4.]*2))
            or (has and (np.any(start[6:]<0) or np.any(start[6:]>100)))
            or not np.isfinite(area) or area<=0
            or not isinstance(free,(bool,np.bool_))):
        raise ValueError("Invalid conditional geometry fit operands")
    if has:
        template=np.asarray(template,float)
        if (template.shape!=data.shape or not np.isfinite(template).all()
                or np.any(template< -1e-12) or np.any(counts@template>1.+1e-10)):
            raise ValueError("Invalid finite compact mean response")
    ops=[_geometry_adjoint_operands(operators[b],grid_id,counts) for b in bands]
    def total(i0,re,n,q,area):
        bn=gammaincinv(2*n,.5)
        return 2*np.pi*q*i0/area*n*re**2*np.exp(gammaln(2*n)-2*n*np.log(bn))
    def joint_transform(z,f_scale=2.):
        s=np.sum(z*z,axis=1)/f_scale**2
        return z*np.sqrt(2/(np.sqrt(1+s)+1))[:,None]
    # Optimize centroid offsets relative to the frozen node, in arcsec.
    # PA is a relative angle with one complete 180-degree interval.
    # q and centroid bounds are diagnostic, not population priors.
    lo=np.r_[np.log([.0001,5.,.35]*2),[0.,0.] if has else [],[-15.,-15.,.25,-90.] if free else []]
    hi=np.r_[np.log([2.,120.,4.]*2),[100.,100.] if has else [],[15.,15.,.95,90.] if free else []]
    def parts(z):
        p=np.exp(z[:6].reshape(2,3))
        g=np.array([node[0]+z[base],node[1]+z[base+1],z[base+2],node[3]+z[base+3]]) if free else node
        gal=np.column_stack([_variable_geometry_prediction(ops[j],p[j],g) for j in range(2)])
        comp=template*z[6:8] if has else np.zeros_like(gal)
        residual=data-gal-comp
        nuisance=np.zeros_like(residual);nuisance[profile]=np.maximum(residual[profile],0.)
        return p,g,gal,comp,nuisance,residual-nuisance
    def objective(z):
        *_,r=parts(z)
        return joint_transform(-r/sigma).ravel()
    initial=np.r_[np.log(start[:6]),start[6:8] if has else []]
    starts=([0.,0.,node[2],0.],[4.,-4.,max(.3,node[2]-.1),15.],
            [-4.,4.,min(.9,node[2]+.1),-15.]) if free else ([],)
    candidates=[]
    for shift in starts:
        z=np.r_[initial,shift]
        z=np.minimum(np.maximum(z,lo+1e-8),hi-1e-8)
        f=least_squares(objective,z,bounds=(lo,hi),x_scale="jac",max_nfev=250,
                        ftol=1e-8,xtol=1e-8,gtol=1e-8)
        candidates.append(f)
    f=min(candidates,key=lambda v:v.cost)
    p,g,gal,comp,nuisance,r=parts(f.x)
    norm=np.linalg.norm(f.jac,axis=0)
    J=f.jac/np.where(norm>0,norm,1.)
    singular=np.linalg.svd(J,compute_uv=False)
    rank=int(np.linalg.matrix_rank(J))
    close=(np.minimum(f.x-lo,hi-f.x)<1e-5)|(f.active_mask!=0)
    # Zero compact amplitude is permitted; upper bound is not.
    # PA at either seam is flagged rather than interpreted as physical bound.
    boundary=bool(close[:6].any() or (has and np.any(100-f.x[6:8]<1e-5)) or (free and close[base:].any()))
    flux=np.array([total(*v,g[2],area) for v in p])
    obs=counts@data
    sums=[counts@v for v in (gal,comp,nuisance,r)]
    np.testing.assert_allclose(sum(sums),obs,rtol=1e-10,atol=1e-9)
    result=dict(status="DIAGNOSTIC_NOT_ADOPTED" if f.success and rank==len(f.x) and not boundary else "BLOCKED_FIT",
                success=bool(f.success),boundary=boundary,active_or_near_bounds=close,
                jacobian_rank=rank,n_parameters=len(f.x),nfev=f.nfev,
                scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                scaled_singular_values=singular,geometry_node=g,
                geometry_delta=[g[0]-node[0],g[1]-node[1],g[2]-node[2],(g[3]-node[3]+90)%180-90],
                parameters=p,compact_flux_nMgy=f.x[6:8] if has else [0.,0.],galaxy_total_nMgy=flux,
                galaxy_AB=22.5-2.5*np.log10(flux),objective=float(2*f.cost),
                all_start_objectives=[float(2*v.cost) for v in candidates],
                all_start_success=[bool(v.success) for v in candidates],
                observed_support_nMgy=obs,galaxy_support_nMgy=sums[0],compact_support_nMgy=sums[1],
                nuisance_support_nMgy=sums[2],residual_signed_nMgy=sums[3],
                galaxy_mean_nMgy_pix=gal,compact_mean_nMgy_pix=comp,
                nuisance_mean_nMgy_pix=nuisance,residual_nMgy_pix=r)
    result.update(band_order=bands,grid_id=grid_id,science_adopted=False,
                  geometry_adopted=False,covariance_calibrated=False,independent_validation=False,
                  conditional_covariance=None,galaxy_total_kind="UNTRUNCATED_MODEL_EXTRAPOLATION",
                  compact_flux_kind="FINITE_COMPONENT_FLUX" if has else "NO_COMPACT_COMPONENT")
    return result

def _radial_family_prediction(operator,pars,node,spec):
    """Same .25 arcsec native sampled response as the frozen Sersic fit."""
    from .radial_models import radial_holdout_family_intensity
    A,east,north=operator
    x=east-node[0];y=north-node[1];pa=np.deg2rad(node[3])
    rad=np.hypot(x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/node[2])
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    return A@np.interp(rad,nodes,radial_holdout_family_intensity(nodes,pars,spec))


def native_radial_family_prediction(operator,pars,node,spec,*,grid_id):
    g=np.asarray(node,float)
    if g.shape!=(4,) or not np.isfinite(g).all() or not 0<g[2]<=1:
        raise ValueError("Invalid candidate geometry")
    return _radial_family_prediction(_geometry_adjoint_operands(operator,grid_id),pars,g,spec)


def fit_conditional_radial_family(data,sigma,operators,template,counts,X,external,
                                  start,floor,node,area,bands,degree,*,grid_id,family,target_loss_weights=None):
    """Experimental alternative profile fit on supplied training rows only.

    Same standardized joint target soft-L1 and scalar external soft-L1,
    compact/sky nuisance model, geometry bounds and numerical solver
    settings as the frozen joint Sersic fit. The spline alone has a
    predeclared additional log-slope roughness penalty. Data objective
    is returned separately. No calibrated likelihood or covariance.
    """
    from .radial_models import radial_holdout_family_spec,radial_holdout_family_total
    # Separate experimental Sersic path for weighted discretization
    # audits. The historical solver remains unchanged.
    sersic=family=="SERSIC"
    if sersic:
        p0=np.asarray(start,float)
        if (p0.shape!=(2,3) or not np.isfinite(p0).all() or np.any(p0<=[.0001,5.,.35])
                or np.any(p0>=[2.,120.,4.])):
            raise ValueError("Interior original Sersic starts required")
        spec=dict(parameter_names=["I0","Re","n"],lower=[.0001,5.,.35],upper=[2.,120.,4.],
                  starts=[p0.tolist(),p0.tolist()])
    else:
        spec=radial_holdout_family_spec(family,start)
    def prediction(op,p,gn):
        return _variable_geometry_prediction(op,p,gn) if sersic else _radial_family_prediction(op,p,gn,spec)
    data,sigma,X,floor,node=map(lambda v:np.asarray(v,float),(data,sigma,X,floor,node))
    counts=np.asarray(counts);bands=tuple(bands)
    if (len(bands)!=2 or len(set(bands))!=2 or data.ndim!=2 or data.shape[1]!=2
            or len(data)<4 or sigma.shape!=data.shape or X.shape!=(len(data),3)
            or counts.shape!=(len(data),) or counts.dtype.kind not in "iu" or np.any(counts<=0)
            or node.shape!=(4,) or not .25<node[2]<.95 or floor.shape!=(2,)
            or any(not np.isfinite(v).all() for v in (data,sigma,X,floor,node))
            or np.any(sigma<=0) or np.any(floor<0) or not np.array_equal(X[:,0],np.ones(len(data)))
            or not np.isfinite(area) or area<=0 or degree not in ("constant","plane")
            or set(operators)!=set(bands) or set(external)!=set(bands)):
        raise ValueError("Invalid aligned alternative radial training operands")
    weights=np.ones(len(data)) if target_loss_weights is None else np.asarray(target_loss_weights,float)
    if weights.shape!=(len(data),) or not np.isfinite(weights).all() or np.any(weights<=0):
        raise ValueError("Positive aligned target loss weights required")
    root_weights=np.repeat(np.sqrt(weights),2)
    ops=[_geometry_adjoint_operands(operators[b],grid_id,counts) for b in bands]
    has=template is not None
    if has:
        template=np.asarray(template,float)
        if (template.shape!=data.shape or not np.isfinite(template).all()
                or np.any(template< -1e-12) or np.any(counts@template>1.+1e-10)):
            raise ValueError("Invalid compact training template")
    k=1 if degree=="constant" else 3
    ext=[]
    for j,b in enumerate(bands):
        v=external[b]
        y,var,E=map(lambda a:np.asarray(a,float),(v["data"],v["variance"],v["design"]))
        if (y.ndim!=1 or var.shape!=y.shape or E.shape!=(len(y),3)
                or any(not np.isfinite(a).all() for a in (y,var,E)) or np.any(var<=0)
                or not np.array_equal(E[:,0],np.ones(len(y)))):
            raise ValueError("Invalid external alternative training operands")
        if (not v["full_target_hull"] or len(y)<max(12,3*k)
                or np.linalg.matrix_rank(E[:,:k])!=k or np.linalg.cond(E[:,:k])>1e5):
            return dict(status="BLOCKED_EXTERNAL_SKY_SUPPORT")
        eo=[_geometry_adjoint_operands(op,op["grid_id"]) for op in v["geometry_operators"]]
        if sum(op[0].shape[0] for op in eo)!=len(y):
            raise ValueError("External alternative response row order differs")
        ext.append((y,np.sqrt(var+floor[j]**2),E[:,:k],eo))
    np_=len(spec["parameter_names"]);base=2*np_;end=base+(2 if has else 0);gstart=end+2*k
    units=np.maximum(floor,1e-8)
    lo=np.r_[np.log(spec["lower"]*2),[0.]*(2 if has else 0),[-np.inf]*(2*k),-15.,-15.,.25,-90.]
    hi=np.r_[np.log(spec["upper"]*2),[100.]*(2 if has else 0),[np.inf]*(2*k),15.,15.,.95,90.]
    coeff=np.stack([np.linalg.lstsq(E,y,rcond=None)[0]/units[j]
                   for j,(y,_,E,_) in enumerate(ext)])
    yall=np.concatenate([data.ravel(),*[v[0] for v in ext]])
    sigall=np.concatenate([sigma.ravel(),*[v[1] for v in ext]])
    no_profile=np.zeros(len(data),bool)
    def parts(z):
        p=np.exp(z[:base].reshape(2,np_))
        c=z[end:gstart].reshape(2,k)*units[:,None]
        gn=np.array([node[0]+z[gstart],node[1]+z[gstart+1],z[gstart+2],node[3]+z[gstart+3]])
        gal=np.column_stack([prediction(ops[j],p[j],gn) for j in range(2)])
        comp=template*z[base:end] if has else np.zeros_like(gal)
        bg=X[:,:k]@c.T
        pred=np.concatenate([(gal+comp+bg).ravel(),*[
            np.concatenate([prediction(op,p[j],gn) for op in eo])+E@c[j]
            for j,(_,_,E,eo) in enumerate(ext)]])
        return p,c,gn,gal,comp,bg,pred
    def penalty(z):
        if family!="MONOTONE_LOG_SPLINE":
            return np.empty(0)
        return np.sqrt(spec["spline_log_slope_penalty_weight"])*np.diff(z[:base].reshape(2,np_)[:,1:],axis=1).ravel()
    def data_residual(pred):
        rr=conditional_profiled_residuals(pred,yall,sigall,no_profile,band_order=bands)
        # Multiply the already transformed loss: do not change the
        # standardized residual or the soft-L1 transition scale.
        rr[:2*len(data)]*=root_weights
        return rr
    def objective(z):
        return np.r_[data_residual(parts(z)[-1]),penalty(z)]
    shifts=([0.,0.,node[2],0.],[3.,-3.,max(.3,node[2]-.07),12.])
    trials=[]
    for init,shift in zip(spec["starts"],shifts):
        z0=np.r_[np.log(np.asarray(init)).ravel(),[5.]*(2 if has else 0),coeff.ravel(),shift]
        z0=np.minimum(np.maximum(z0,lo+1e-8),hi-1e-8)
        trials.append(least_squares(objective,z0,bounds=(lo,hi),x_scale="jac",max_nfev=300,
                                    ftol=1e-8,xtol=1e-8,gtol=1e-8))
    f=min(trials,key=lambda v:v.cost)
    p,c,gn,gal,comp,bg,pred=parts(f.x)
    norm=np.linalg.norm(f.jac,axis=0)
    J=f.jac/np.where(norm>0,norm,1.)
    singular=np.linalg.svd(J,compute_uv=False)
    rank=int(np.linalg.matrix_rank(J));data_rank=int(np.linalg.matrix_rank(J[:len(yall)]))
    near=(np.minimum(f.x-lo,hi-f.x)<1e-5)|(f.active_mask!=0)
    boundary=bool(np.any(near[:base]) or (has and np.any(100-f.x[base:end]<1e-5))
                  or np.any(near[gstart:]))
    rr=data_residual(pred);pen=penalty(f.x)
    data_loss=float(rr@rr);reg_loss=float(pen@pen)
    np.testing.assert_allclose(data_loss+reg_loss,2*f.cost,rtol=1e-10,atol=1e-9)
    result=dict(status=STATUS if f.success and rank==len(f.x) and not boundary else "BLOCKED_FIT",
                success=bool(f.success),boundary=boundary,jacobian_rank=rank,data_jacobian_rank=data_rank,
                n_parameters=len(f.x),active_or_near_bounds=near.tolist(),
                scaled_condition=float(singular[0]/singular[-1]) if singular[-1]>0 else None,
                objective=data_loss,regularization_objective=reg_loss,penalized_objective=float(2*f.cost),
                all_start_objectives=[float(2*v.cost) for v in trials],
                all_start_success=[bool(v.success) for v in trials],nfev=int(f.nfev),
                science_adopted=False,covariance_calibrated=False,independent_validation=False)
    if result["status"]!=STATUS:return result
    try:
        if sersic:
            from scipy.special import gammaincinv,gammaln
            flux=np.array([2*np.pi*gn[2]*i0/area*n*re**2*
                        np.exp(gammaln(2*n)-2*n*np.log(gammaincinv(2*n,.5))) for i0,re,n in p])
        else:
            flux=np.array([radial_holdout_family_total(row,spec,axis_ratio=gn[2],pixel_area_arcsec2=area) for row in p])
    except ValueError:
        return dict(result,status="BLOCKED_MODEL_INTEGRAL")
    result.update(parameters=p,geometry_node=gn,sky_coefficients_nMgy_pix=c,
                  compact_flux_nMgy=f.x[base:end] if has else np.zeros(2),
                  galaxy_total_nMgy=flux,galaxy_AB=22.5-2.5*np.log10(flux),
                  target_galaxy_mean_nMgy_pix=gal,target_compact_mean_nMgy_pix=comp,
                  target_sky_mean_nMgy_pix=bg,target_residual_nMgy_pix=data-gal-comp-bg)
    return result
