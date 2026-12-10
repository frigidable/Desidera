"""First/second stellar and contaminant flux moments; no distance adoption.

Inputs are discrete expected number weights, not IMF values sampled at points.
Use one joint retention probability for a common mask. A source removed from
both bands contributes neither first nor second retained moments. Instrument
response, calibration and completeness must be established externally.
"""
from __future__ import annotations

import numpy as np


def flux_moments(flux, number, *, retention=None):
    """Return full/retained first moments and retained Poisson second matrix.

    flux: (n_source_types, n_bands), nonnegative linear flux or luminosity.
    number: expected counts per chosen normalization (e.g. per formed Msun
    for an SSP, or per native pixel for background counts). A luminosity
    function tabulated as a density needs bin integration before this call.
    retention: probability of a source surviving the *common* selection.
    The second moment uses retention once (Bernoulli thinning), not squared.
    Assumes independent Poisson source counts; clustering and incomplete
    removal of PSF wings are not included.
    """
    f = np.asarray(flux, dtype=float)
    n = np.asarray(number, dtype=float)
    if f.ndim != 2 or min(f.shape) < 1 or n.shape != (f.shape[0],):
        raise ValueError("Expected source-by-band flux and source counts")
    if not np.isfinite(f).all() or not np.isfinite(n).all() or np.any(f < 0) or np.any(n < 0):
        raise ValueError("Flux and expected counts must be finite and nonnegative")
    if retention is None:
        p = np.ones_like(n)
    else:
        p = np.asarray(retention, dtype=float)
    if p.shape != n.shape or not np.isfinite(p).all() or np.any((p < 0) | (p > 1)):
        raise ValueError("Expected one joint retention probability in [0,1] per type")
    w = n * p
    with np.errstate(over="raise", invalid="raise"):
        full = n @ f
        retained = w @ f
        second = f.T @ (w[:, None] * f)
    if not all(np.isfinite(a).all() for a in (full, retained, second)):
        raise ValueError("Nonfinite flux moments")
    return {"first_full": full, "first_retained": retained, "second_retained": second}


def normalized_second_moment(second, first):
    """Q_bc / sqrt(G_b G_c), with an explicitly supplied normalizer.

    For an SSP use the first moment matching the calibration/masking policy;
    for contamination use the actual galaxy model flux per native pixel.
    Do not substitute the contaminant's first moment for the galaxy model.
    """
    q = np.asarray(second, dtype=float)
    g = np.asarray(first, dtype=float)
    if g.ndim != 1 or not g.size or q.shape != (g.size, g.size):
        raise ValueError("Incompatible first and second moments")
    if not np.isfinite(g).all() or np.any(g <= 0) or not np.isfinite(q).all():
        raise ValueError("Positive finite normalizer and finite second moment required")
    scale = max(float(np.max(np.abs(q))), np.finfo(float).tiny)
    if not np.allclose(q, q.T, rtol=0, atol=1e-12 * scale):
        raise ValueError("Second moment must be symmetric")
    q = (q + q.T) / 2
    if np.any(q < 0) or np.linalg.eigvalsh(q / scale).min() < -1e-12:
        raise ValueError("Expected nonnegative positive-semidefinite source moments")
    root = np.sqrt(g)
    out = q / root[:, None] / root[None, :]
    if not np.isfinite(out).all():
        raise ValueError("Nonfinite normalized second moment")
    return out


def coherence(second):
    """Distance/mass independent source coherence; zero variance is undefined."""
    q = np.asarray(second, dtype=float)
    if q.ndim != 2 or q.shape[0] != q.shape[1]:
        raise ValueError("Square second moment required")
    return normalized_second_moment(q, np.diag(q))
