"""Conditional spatial-block Sérsic fitting, extracted from DB01 P5.2/P5.3.

The caller supplies aligned native block means, fixed finite-PSF responses
and conditional scales. No pixel selection, sky fitting, covariance
estimation, extrapolated flux adoption or calibrated likelihood is implied.
"""
from __future__ import annotations

import numpy as np
from scipy.optimize import least_squares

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
