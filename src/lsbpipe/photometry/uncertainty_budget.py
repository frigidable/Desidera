"""Conditional calibration and tested-scenario summaries; never science adoption."""
from __future__ import annotations

from collections.abc import Mapping
import numpy as np

STATUS = "DIAGNOSTIC_NOT_ADOPTED"


def _covariance(value, size):
    c = np.asarray(value, dtype=float)
    if c.shape != (size, size) or not np.isfinite(c).all():
        raise ValueError("Expected finite square covariance in parameter order")
    scale = max(float(np.max(np.abs(c))), np.finfo(float).tiny)
    if not np.allclose(c, c.T, rtol=0, atol=1e-12 * scale):
        raise ValueError("Covariance must be symmetric")
    c = (c + c.T) / 2
    if np.linalg.eigvalsh(c).min() < -1e-12 * scale:
        raise ValueError("Covariance must be positive semidefinite")
    return c


def conditional_magnitude_budget(stat_cov, extinction_coefficients, sigma_ebv,
                                 zeropoint_cov):
    """AB magnitude covariance, assuming independent statistics, EBV and ZP.

    ZP covariance is caller-supplied; EBV is common to all bands. This does
    not calibrate either input or include model-family/systematic shifts.
    """
    k = np.asarray(extinction_coefficients, dtype=float)
    s = float(sigma_ebv)
    if k.ndim != 1 or not k.size or not np.isfinite(k).all() or not np.isfinite(s) or s < 0:
        raise ValueError("Invalid extinction inputs")
    stat = _covariance(stat_cov, k.size)
    zp = _covariance(zeropoint_cov, k.size)
    cal = zp + s**2 * np.outer(k, k)
    combined = _covariance(stat + cal, k.size)
    return {"status": STATUS, "stat_cov": stat, "assumed_cal_cov": cal,
            "conditional_plus_assumed_cal_cov": combined}


def linear_sigma(covariance, weights):
    """Standard deviation of a linear combination in the given band order."""
    w = np.asarray(weights, dtype=float)
    if w.ndim != 1 or not w.size or not np.isfinite(w).all():
        raise ValueError("Expected finite weights")
    c = _covariance(covariance, w.size)
    return float(np.sqrt(max(0., w @ c @ w)))


def scenario_envelope(values, reference, eligible):
    """Finite tested extrema, NOT a confidence interval or a probability law."""
    x = np.asarray(values, dtype=float)
    ok = np.asarray(eligible)
    ref = float(reference)
    if x.ndim != 1 or ok.shape != x.shape or ok.dtype.kind != 'b' or not np.isfinite(ref):
        raise ValueError("Expected a reference and explicit Boolean eligibility")
    x = x[ok]
    if not x.size or not np.isfinite(x).all():
        raise ValueError("No finite eligible scenario set")
    low, high = float(x.min()), float(x.max())
    return {"status": STATUS, "kind": "TESTED_EXTREMA_NOT_CONFIDENCE_INTERVAL",
            "n": int(x.size), "reference": ref, "minimum": low, "maximum": high,
            "delta_min": low - ref, "delta_max": high - ref}


def conditional_aperture_correction_covariance(
        raw_white, raw_group_cross_white, group_variance, parameter_response,
        aperture_response, raw_group_response, *, coherent_hypotheses=None):
    """Propagate fixed fitted corrections, including shared white noise.

    With raw aperture vector f, group vector d and correction P d,
    P = aperture_response @ parameter_response. The white joint covariance
    of (f,d) must be PSD and group noise must be diagonal. Coherent
    hypotheses specify separate additive group covariance matrices K; the
    response of corrected flux to each is raw_group_response - P.

    This is the TOTAL-10b linearized diagnostic operator, not an estimator
    of group covariance, an uncertainty calibration or an adopted result.
    It assumes fixed support and operators; geometry/donor switching,
    model discrepancy, and cross terms between white and coherent noise
    are outside this contract. Hypotheses are alternatives, not summed.
    """
    v = np.asarray(group_variance, dtype=float)
    w = np.asarray(raw_group_cross_white, dtype=float)
    a = np.asarray(parameter_response, dtype=float)
    b = np.asarray(aperture_response, dtype=float)
    m = np.asarray(raw_group_response, dtype=float)
    if (v.ndim != 1 or not v.size or np.any(v < 0) or
            w.ndim != 2 or not w.shape[0] or w.shape[1] != v.size or
            a.ndim != 2 or not a.shape[0] or a.shape[1] != v.size or
            b.shape != (w.shape[0], a.shape[0]) or m.shape != w.shape or
            not all(np.isfinite(x).all() for x in (v, w, a, b, m))):
        raise ValueError("Invalid ordered aperture/group covariance operands")
    n, g = w.shape
    V = _covariance(raw_white, n)
    # Diagonal group block: use its Schur complement instead of allocating
    # a dense (n+g)^2 joint covariance. Zero-variance groups cannot covary.
    positive = v > 0
    if np.any(w[:, ~positive] != 0):
        raise ValueError("Nonzero cross covariance for zero-variance group")
    scaled = w[:, positive] / np.sqrt(v[positive])
    gram = scaled @ scaled.T
    schur = V - gram
    joint_scale = max(np.max(np.abs(V)), np.max(np.abs(gram)), np.finfo(float).tiny)
    if (not np.isfinite(schur).all() or
            np.linalg.eigvalsh((schur + schur.T) / 2).min() < -1e-12 * joint_scale):
        raise ValueError("Joint white covariance must be positive semidefinite")
    p = b @ a
    correction = _covariance((p * v[None, :]) @ p.T, n)
    cross = w @ p.T
    # Retain the original TOTAL-10b algebra for replay.
    white = V + correction - cross - cross.T
    white = (white + white.T) / 2
    scale = max(np.max(np.abs(V)), np.max(np.abs(correction)),
                np.max(np.abs(cross)), np.finfo(float).tiny)
    if not np.isfinite(white).all() or np.linalg.eigvalsh(white).min() < -1e-12 * scale:
        raise ValueError("Invalid propagated white covariance")
    stresses = {}
    if coherent_hypotheses is not None and not isinstance(coherent_hypotheses, Mapping):
        raise ValueError("Coherent hypotheses must be a mapping")
    for name, value in ({} if coherent_hypotheses is None else coherent_hypotheses).items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Coherent hypothesis must have a nonempty name")
        k = _covariance(value, g)
        c = (m - p) @ k @ (m - p).T
        combined = white + (c + c.T) / 2
        combined_scale = max(scale, np.max(np.abs(c)))
        if (not np.isfinite(combined).all() or
                np.linalg.eigvalsh(combined).min() < -1e-12 * combined_scale):
            raise ValueError("Invalid propagated coherent covariance")
        stresses[name] = combined
    return {"status": STATUS, "covariance_calibrated": False,
            "raw_white": V, "fitted_correction_white": correction,
            "raw_correction_cross_white": cross, "corrected_white": white,
            "coherent_hypotheses": stresses}
