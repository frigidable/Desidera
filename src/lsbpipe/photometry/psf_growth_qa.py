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
