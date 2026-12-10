"""Distance-free two-band SBF closure diagnostics, not a likelihood.

Mixtures require common passbands, selection, normalization and number/mass
weights. Mix first and second moments before dividing by galaxy light.
No science adoption, gain correction, distance or p-value is returned.
"""
from __future__ import annotations

import numpy as np


def _pair_bounds(a, b, c, d):
    """Conservative bounds on (w@a)(w@b)/((w@c)(w@d)), w >= 0."""
    lower, upper = np.inf, -np.inf
    for i in range(len(a)):
        numerator = a[i] * b + b[i] * a
        denominator = c[i] * d + d[i] * c
        if np.any(denominator <= 0):
            raise ValueError("Degenerate mixture denominator")
        ratios = numerator / denominator
        lower = min(lower, float(ratios.min()))
        upper = max(upper, float(ratios.max()))
    return lower, upper


def _coherence_bounds(q):
    """Exact extrema: convex hull in Qgg/Qrr, Qgr/Qrr coordinates."""
    x = q[:, 0, 0] / q[:, 1, 1]
    y = q[:, 0, 1] / q[:, 1, 1]
    values = y / np.sqrt(x)
    lower, upper = float(values.min()), float(values.max())
    # For fixed x the minimum lies on a hull edge. Considering all segments
    # includes those edges. The upper bound is attained by a pure component
    # by Cauchy-Schwarz. This handles non-uniform per-SSP normalizations.
    for i in range(len(x) - 1):
        dx, dy = x[i+1:] - x[i], y[i+1:] - y[i]
        good = (dx != 0) & (dy != 0)
        t = np.full_like(dx, np.nan)
        t[good] = y[i] / dy[good] - 2 * x[i] / dx[good]
        interior = (t > 0) & (t < 1)
        if np.any(interior):
            r = (y[i] + t[interior] * dy[interior]) / np.sqrt(x[i] + t[interior] * dx[interior])
            lower = min(lower, float(r.min()))
    return lower, upper


def mixture_bounds(first, second, *, extinction=(0., 0.)):
    """Bounds for all nonnegative mixtures, in ordered bands (g, r).

    first: (n,2) positive galaxy normalizers; second: (n,2,2) nonnegative
    symmetric PSD source moments, positive diagonal. Each SSP's first and
    second must use the same normalization. Extinction is in magnitudes.
    Coherence bounds are exact; auto/cross-ratio bounds are conservative,
    not a joint feasible region and not statistical confidence intervals.
    """
    s = np.asarray(first, dtype=float)
    q = np.asarray(second, dtype=float)
    ext = np.asarray(extinction, dtype=float)
    if s.ndim != 2 or s.shape[1] != 2 or not len(s) or q.shape != (len(s), 2, 2):
        raise ValueError("Expected first (n,2) and second (n,2,2)")
    if ext.shape != (2,) or not all(np.isfinite(a).all() for a in (s, q, ext)):
        raise ValueError("Finite moments and two extinctions required")
    if np.any(s <= 0) or np.any(q < 0) or np.any(np.diagonal(q, axis1=1, axis2=2) <= 0):
        raise ValueError("Positive first/diagonal and nonnegative cross moments required")
    # Rescale each component jointly, and each order globally. Neither
    # operation changes the set of possible dimensionless mixture ratios.
    per = s.max(axis=1)
    with np.errstate(over='raise', divide='raise', invalid='raise', under='ignore'):
        s = s / per[:, None]
        q = q / per[:, None, None]
        q = q / q.max()
        norm = q.max(axis=(1, 2))
        if np.any(norm <= 0):
            raise ValueError("Underflowed second moment")
        qs = q / norm[:, None, None]
        if np.any(abs(qs[:, 0, 1] - qs[:, 1, 0]) > 1e-12):
            raise ValueError("Second moments must be symmetric")
        q = .5 * (q + q.transpose(0, 2, 1))
        if np.any(np.linalg.eigvalsh(q / norm[:, None, None])[:, 0] < -1e-12):
            raise ValueError("Second moments must be PSD")
        lo, hi = _coherence_bounds(q)
        gg, rr, gr = q[:, 0, 0], q[:, 1, 1], q[:, 0, 1]
        factor = 10. ** (-.4 * (ext[0] - ext[1]))
        if factor <= 0 or not np.isfinite(factor):
            raise ValueError("Invalid extinction factor")
        auto = np.array(_pair_bounds(gg, s[:, 1], rr, s[:, 0])) * factor
        c, light = gr / rr, s[:, 1] / s[:, 0]
        cross = (max(lo * np.sqrt(auto[0]), c.min() * np.sqrt(light.min() * factor)),
                 min(hi * np.sqrt(auto[1]), c.max() * np.sqrt(light.max() * factor)))
    if not np.isfinite([lo, hi, *auto, *cross]).all():
        raise ValueError("Nonfinite mixture bounds")
    return dict(coherence=(lo, hi), auto_ratio=tuple(auto), cross_ratio=cross,
                status="DIAGNOSTIC_NOT_ADOPTED")


def matrix_diagnostics(values, *, tolerance=1e-8):
    """Describe a signed (gg, rr, gr) estimate, without projecting it.

    PSD and nonnegative cross are distinct tests. A boundary solution is
    not evidence for physical coherence=1. Missing/zero autos make rho
    undefined. Ratios of signed unconstrained estimates are diagnostic only.
    """
    v = np.asarray(values, dtype=float)
    if v.shape != (3,) or not np.isfinite(v).all():
        raise ValueError("Expected three finite amplitudes (gg, rr, gr)")
    if not np.isfinite(tolerance) or not 0 < tolerance < 1:
        raise ValueError("Relative PSD tolerance must lie in (0,1)")
    scale = float(np.max(abs(v)))
    g, r, c = v / scale if scale else v
    smallest = float(np.linalg.eigvalsh([[g, c], [c, r]])[0])
    rho = float(c / np.sqrt(g) / np.sqrt(r)) if g > 0 and r > 0 else None
    return dict(psd=smallest >= -tolerance, boundary=abs(smallest) <= tolerance,
                nonnegative_cross=bool(c >= 0), min_eigenvalue_scaled=smallest,
                coherence=rho, auto_ratio=float(g / r) if r > 0 else None,
                cross_ratio=float(c / r) if r > 0 else None,
                status="DIAGNOSTIC_NOT_ADOPTED")


def compare_joint_fit(unconstrained, constrained, *, tolerance=1e-8):
    """Keep unconstrained and constrained results separate; no likelihood."""
    u = matrix_diagnostics(unconstrained, tolerance=tolerance)
    p = matrix_diagnostics(constrained, tolerance=tolerance)
    if not p['psd'] or not p['nonnegative_cross'] or np.any(np.asarray(constrained) < 0):
        raise ValueError("Constrained stellar estimate must be nonnegative and PSD")
    return dict(unconstrained=u, constrained=p,
                constraint_active=bool(not u['psd'] or not u['nonnegative_cross'] or
                                       np.any(np.asarray(unconstrained) < 0)),
                intrinsic_coherence_established=False, science_adopted=False,
                status="DIAGNOSTIC_NOT_ADOPTED")
