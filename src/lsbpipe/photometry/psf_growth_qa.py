"""Signed aperture-growth and local-sky tail diagnostics for stellar QA.

No PSF fit, aperture correction, noise calibration or sample modification.
Explicit screen bounds are hypotheses, not calibrated quality thresholds.
"""
from __future__ import annotations

from math import isfinite


def inspect_stellar_growth(*, radii, signed_fluxes, ratio_bounds,
                           sky_median, sky_mad_sigma, sky_quantiles,
                           max_sky_tail_sigma):
    """Inspect nested aperture sums normalized to the outer sampled aperture.

    Inputs must describe the same star, center, native image and sky recipe.
    This function cannot certify that support or independence itself. Bounds
    concern finite-aperture ratios, not encircled energy relative to infinity.
    Negative shell fluxes remain signed. The sky MAD is a descriptive scale,
    not an independent noise variance or a significance calibration.
    """
    r = tuple(float(x) for x in radii)
    f = tuple(float(x) for x in signed_fluxes)
    bounds = tuple(tuple(float(x) for x in b) for b in ratio_bounds)
    if (len(r) < 2 or len(f) != len(r) or len(bounds) != len(r)-1
            or not all(isfinite(x) and x > 0 for x in r)
            or any(a >= b for a, b in zip(r, r[1:]))):
        raise ValueError("Ordered positive radii and matching flux/bound arrays required")
    if any(len(b) != 2 or not all(isfinite(x) for x in b)
           or b[0] < 0 or b[0] > b[1] for b in bounds):
        raise ValueError("Invalid explicit ratio bounds")
    limit = float(max_sky_tail_sigma)
    if not isfinite(limit) or limit <= 0:
        raise ValueError("Positive finite sky-tail threshold required")
    q = tuple(float(x) for x in sky_quantiles)
    if len(q) != 2:
        raise ValueError("Expected two sky quantiles (p01, p99)")
    med, mad = float(sky_median), float(sky_mad_sigma)
    reasons = []
    ratios = None
    shells = None
    if not all(isfinite(x) for x in f):
        reasons.append("NONFINITE_APERTURE_FLUX")
    else:
        shells = [b-a for a,b in zip(f,f[1:])]
        if any(x <= 0 for x in f):
            reasons.append("NONPOSITIVE_APERTURE_FLUX")
        if f[-1] > 0:
            candidate = [x/f[-1] for x in f[:-1]]
            if all(isfinite(x) for x in candidate):
                ratios = candidate
                for i, (v, (lo, hi)) in enumerate(zip(ratios, bounds)):
                    if not lo <= v <= hi:
                        reasons.append(f"FINITE_APERTURE_RATIO_OUTSIDE_BOUNDS:{i}")
            else:
                reasons.append("NONFINITE_APERTURE_RATIO")
    tails = None
    if (not all(isfinite(x) for x in (*q, med, mad))
            or mad <= 0 or not q[0] <= med <= q[1]):
        reasons.append("SKY_TAIL_SCALE_UNAVAILABLE")
    else:
        candidate = [(med-q[0])/mad, (q[1]-med)/mad]
        if all(isfinite(x) for x in candidate):
            tails = candidate
            if max(tails) > limit:
                reasons.append("LOCAL_SKY_HEAVY_TAIL")
        else:
            reasons.append("SKY_TAIL_SCALE_UNAVAILABLE")
    unavailable = {"NONFINITE_APERTURE_FLUX", "NONPOSITIVE_APERTURE_FLUX",
                   "NONFINITE_APERTURE_RATIO", "SKY_TAIL_SCALE_UNAVAILABLE"}
    status = ("UNDERCONSTRAINED" if unavailable.intersection(reasons) else
              "FLAGGED_DIAGNOSTIC" if reasons else "WITHIN_DIAGNOSTIC_BOUNDS")
    return dict(schema="desidera.stellar-growth-qa/1", status=status,
                reasons=reasons, radii=list(r),
                signed_fluxes=[x if isfinite(x) else None for x in f],
                signed_shell_fluxes=shells if shells is None or all(isfinite(x) for x in shells) else None,
                finite_aperture_ratios=ratios, ratio_bounds=[list(b) for b in bounds],
                sky_tail_mad_units=tails, max_sky_tail_sigma=limit,
                scientifically_calibrated=False, science_adopted=False,
                sample_modified=False, psf_validated=False)


# Fixed exploratory recipe; not tuned on BK5N training or holdout results.
ROBUST_SKY_POLICY = dict(huber_c=1.345, max_iter=100, relative_tol=1e-8,
                         max_condition=1e6, n_sectors=8)


def _robust_plane(design, values, base_weights):
    """MAD-rescaled Huber IRLS, with explicit rank/convergence diagnostics."""
    import numpy as np
    a, v, base = map(lambda z: np.asarray(z, dtype=float),
                     (design, values, base_weights))
    policy = ROBUST_SKY_POLICY
    coeff = np.array([np.median(v), 0., 0.])
    floor = max(np.finfo(float).tiny, 64*np.finfo(float).eps *
                max(float(np.max(np.abs(v))), np.finfo(float).tiny))
    def weights(c):
        res = v-a@c
        scale = max(float(1.4826*np.median(np.abs(res-np.median(res)))), floor)
        robust = np.minimum(1., policy["huber_c"]*scale/np.maximum(np.abs(res), floor))
        return res, scale, base*robust
    def solve(w):
        sw = np.sqrt(w)
        c, _, rank, sing = np.linalg.lstsq(a*sw[:,None], v*sw, rcond=None)
        cond = float(sing[0]/sing[-1]) if sing[-1]>0 else float("inf")
        return c, int(rank), cond
    for iteration in range(1, policy["max_iter"]+1):
        _, scale, w = weights(coeff)
        new, rank, cond = solve(w)
        if rank!=3 or cond>policy["max_condition"] or not np.isfinite(new).all():
            return dict(status="BLOCKED_ROBUST_RANK", rank=rank,
                        condition=cond if np.isfinite(cond) else None, iterations=iteration)
        change = float(np.max(np.abs(new-coeff)))
        coeff = new
        if change <= max(floor, policy["relative_tol"]*scale):
            break
    else:
        return dict(status="BLOCKED_ROBUST_CONVERGENCE", iterations=iteration)
    res, scale, w = weights(coeff)
    _, rank, cond = solve(w)
    if rank!=3 or cond>policy["max_condition"]:
        return dict(status="BLOCKED_ROBUST_RANK", rank=rank,
                    condition=cond if np.isfinite(cond) else None, iterations=iteration)
    return dict(status="MEASURED_DIAGNOSTIC", coefficients_scaled=coeff.tolist(),
                rank=rank, condition=cond, iterations=iteration, residual_mad_scale=scale,
                residual_p01_p99=np.percentile(res,[1,99]).tolist(),
                effective_weights=w.tolist(), base_weights=base.tolist(),
                residuals=res.tolist(), effective_n=float(w.sum()**2/np.sum(w*w)))


def _robust_sky_diagnostics(im, sky, design, theta, hi):
    import numpy as np
    vals = im[sky]
    sec = np.minimum((theta[sky]/(np.pi/4)).astype(int),7)
    counts = np.bincount(sec,minlength=8)
    balanced = 1./counts[sec]
    balanced /= balanced.mean()
    result = dict(policy=dict(ROBUST_SKY_POLICY), sky_yx=np.argwhere(sky).tolist(),
                  sky_values=vals.tolist(), sector_index=sec.tolist(),
                  sectors=[dict(index=i,n=int(counts[i]),
                                median=float(np.median(vals[sec==i])) if counts[i] else None)
                           for i in range(8)], models={})
    for name,base in (("huber_plane",np.ones(len(vals))), ("sector_huber_plane",balanced)):
        fit = _robust_plane(design[sky],vals,base)
        if fit["status"]=="MEASURED_DIAGNOSTIC":
            c=fit["coefficients_scaled"]
            fit["plane"]=[c[0],c[1]/hi,c[2]/hi]
        result["models"][name]=fit
    return result


def measure_native_stellar_growth(image, valid, *, center_xy, fwhm_pix,
                                  radii_fwhm, sky_inner_pix, sky_outer_pix,
                                  quadrature=16, robust_sky=False):
    """Native signed aperture sums, finite support, constant vs plane sky.

    Fractional native pixel areas use uniform midpoint quadrature. No image
    resampling, missing-pixel restoration, aperture correction or clipping.
    Pixel-plane circular geometry, not exact celestial solid angle. Sky is
    sampled at pixel centers, disjoint from every fractional aperture pixel.
    Both sky fits use identical valid sky samples; no model selection.
    """
    import numpy as np

    im = np.asarray(image, dtype=float)
    mask = np.asarray(valid)
    if im.ndim != 2 or mask.shape != im.shape or mask.dtype != np.bool_:
        raise ValueError("Matching native image and boolean support required")
    if not np.isfinite(im[mask]).all():
        raise ValueError("Nonfinite value in declared support")
    cx, cy = map(float, center_xy)
    scale = float(fwhm_pix)
    r = np.asarray(tuple(radii_fwhm), dtype=float)*scale
    lo, hi = float(sky_inner_pix), float(sky_outer_pix)
    if (not all(isfinite(x) for x in (cx,cy,scale,lo,hi)) or scale <= 0
            or len(r)<2 or not np.isfinite(r).all() or np.any(r<=0)
            or np.any(np.diff(r)<=0) or not r[-1]+np.sqrt(.5)<lo<hi
            or type(quadrature) is not int or not 2<=quadrature<=64):
        raise ValueError("Invalid or overlapping aperture and sky geometry")
    ny,nx = im.shape
    if min(cx+.5,cy+.5,nx-.5-cx,ny-.5-cy)<hi:
        return dict(status="BLOCKED_STAMP_SUPPORT", science_adopted=False)
    yy,xx=np.indices(im.shape,dtype=float)
    x,y=xx-cx,yy-cy
    rr=np.hypot(x,y)
    theta=np.mod(np.arctan2(y,x),2*np.pi)
    geom=(rr>=lo)&(rr<hi)
    sky=geom&mask
    sectors=[int((sky&(theta>=i*np.pi/4)&(theta<(i+1)*np.pi/4)).sum()) for i in range(8)]
    ns=int(sky.sum())
    out=dict(schema="desidera.native-stellar-growth/1",status="BLOCKED_SKY_SUPPORT",
             center_xy=[cx,cy],fwhm_pix=scale,radii_pix=r.tolist(),
             quadrature=quadrature,sky_radii_pix=[lo,hi],sky_pixels=ns,
             sky_geometric_pixels=int(geom.sum()),sky_octants=sectors,
             science_adopted=False,psf_validated=False,uncertainty_calibrated=False)
    if ns<35 or ns<.5*geom.sum() or sum(v>0 for v in sectors)<4:
        return out
    design=np.stack((np.ones_like(x),x/hi,y/hi),axis=-1)
    vals=im[sky]
    coeff,_,rank,sing=np.linalg.lstsq(design[sky],vals,rcond=None)
    if rank!=3 or sing[-1]<=0 or sing[0]/sing[-1]>1e6:
        out["status"]="BLOCKED_SKY_RANK"
        return out
    med=float(np.median(vals))
    out["sky"] = dict(median=med, mad_sigma=float(1.4826*np.median(abs(vals-med))),
                      p01_p99=np.percentile(vals,[1,99]).tolist(),
                      plane=[float(coeff[0]),float(coeff[1]/hi),float(coeff[2]/hi)],
                      plane_condition=float(sing[0]/sing[-1]))
    residuals={"constant":np.where(mask,im-med,0.),
               "plane":np.where(mask,im-design@coeff,0.)}
    if robust_sky:
        extra = _robust_sky_diagnostics(im,sky,design,theta,hi)
        extra["aperture_fluxes"] = {name: [] for name in extra["models"]}
        robust_residuals = {name: np.where(mask, im-design@np.asarray(fit["coefficients_scaled"]),0.)
                            for name,fit in extra["models"].items()
                            if fit["status"]=="MEASURED_DIAGNOSTIC"}
        out["robust_sky"] = extra
    offsets=(np.arange(quadrature)+.5)/quadrature-.5
    rows=[]
    for radius in r:
        # Only boundary pixels require integration.
        weights=(rr<=radius-np.sqrt(.5)).astype(float)
        boundary=(rr>radius-np.sqrt(.5))&(rr<radius+np.sqrt(.5))
        bx,by=x[boundary],y[boundary]
        fraction=np.zeros(len(bx))
        for dx in offsets:
            for dy in offsets:
                fraction+=((bx+dx)**2+(by+dy)**2<radius**2)
        weights[boundary]=fraction/quadrature**2
        if np.any((weights>0)&sky):
            raise RuntimeError("Sky and aperture support overlap")
        area=float(weights.sum())
        support=float(weights[mask].sum())
        if robust_sky:
            for name in extra["models"]:
                extra["aperture_fluxes"][name].append(
                    float(np.sum(weights*robust_residuals[name])) if name in robust_residuals else None)
        rows.append(dict(radius_pix=float(radius),sampled_area_pix2=area,
                         valid_area_pix2=support,
                         full_support=bool(not np.any((weights>0)&~mask)),
                         signed_flux={k:float(np.sum(weights*v)) for k,v in residuals.items()}))
    out.update(status="MEASURED_DIAGNOSTIC",apertures=rows,
               finite_aperture_ratios={})
    for name in residuals:
        flux=[v["signed_flux"][name] for v in rows]
        # Never normalize partial support as an ordinary growth curve.
        out["finite_aperture_ratios"][name]=(
            [v/flux[-1] for v in flux[:-1]]
            if all(t["full_support"] for t in rows) and all(v>0 for v in flux)
            else None)
    if robust_sky:
        extra["finite_aperture_ratios"] = {}
        for name,flux in extra["aperture_fluxes"].items():
            extra["finite_aperture_ratios"][name] = (
                [v/flux[-1] for v in flux[:-1]]
                if all(t["full_support"] for t in rows) and all(v is not None and v>0 for v in flux)
                else None)
    return out
