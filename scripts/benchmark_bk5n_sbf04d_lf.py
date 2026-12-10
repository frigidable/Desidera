"""Frozen BK5N catalogue-count extrapolation stress test, not a correction.

Assume Poisson unclustered point sources and a sharp illustrative cut.
The empirical sky PSD already contains some of this power. Never subtract
these gross moments directly from the fitted excess.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.optimize import minimize_scalar
from scipy.special import xlogy

CENSUS_SHA = "5aa1386b608f6675085d90c13f5b41b232b6a4f174b6e627520158599353d29a"
CROSS_SHA = "2c2efb1a356aa786ca4f3e3147586b2c3ebd39fe5d0b085f4e52589eff40c2b5"


def integral(slope, lo, hi, pivot=23.):
    """Integral of 10**(slope*(m-pivot)); stable at zero slope."""
    if not np.isfinite([slope, lo, hi, pivot]).all() or hi <= lo:
        raise ValueError("Finite ordered limits required")
    t = slope*np.log(10.)
    return hi-lo if t == 0 else np.exp(t*(lo-pivot))*np.expm1(t*(hi-lo))/t


def moment(n0, slope, lo, hi):
    """Gross per-pixel r flux-squared moment (nMgy^2), pivot r=23."""
    if not np.isfinite(n0) or n0 < 0:
        raise ValueError("Nonnegative finite number density required")
    return n0*10**(-.4)*integral(slope-.8, lo, hi)


def fit_counts(edges, counts, lo, hi):
    """Conditional Poisson shape fit; not corrected for selection."""
    edges, counts = np.asarray(edges, float), np.asarray(counts, float)
    if (edges.ndim != 1 or counts.shape != (len(edges)-1,) or
            not np.isfinite(edges).all() or not np.isfinite(counts).all() or
            np.any(np.diff(edges) <= 0) or np.any(counts < 0)):
        raise ValueError("Invalid binned counts")
    if lo not in edges or hi not in edges:
        raise ValueError("Fit limits must be bin edges")
    use = (edges[:-1] >= lo) & (edges[1:] <= hi)
    n = counts[use]
    if len(n) < 2 or n.sum() <= 0:
        raise ValueError("Insufficient counts")
    def objective(slope):
        w = np.array([integral(slope, a, b) for a,b in zip(edges[:-1][use],edges[1:][use])])
        return -float(xlogy(n, w/w.sum()).sum())
    fit = minimize_scalar(objective, bounds=(-1., 1.5), method="bounded")
    if not fit.success:
        raise ValueError("Slope fit failed")
    return dict(lo=lo, hi=hi, count=int(n.sum()), slope=float(fit.x))


def read_frozen(path, expected, member):
    if hashlib.sha256(path.read_bytes()).hexdigest() != expected:
        raise ValueError("Frozen input differs: " + str(path))
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:
            raise ValueError("Corrupt archive")
        return json.loads(z.read(member))


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--census", type=Path, required=True)
    p.add_argument("--cross", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    a = p.parse_args()
    c = read_frozen(a.census, CENSUS_SHA, "census04d.json")
    x = read_frozen(a.cross, CROSS_SHA, "cross_results.json")
    e = np.asarray(c["mag_edges"])
    gr = float(x["reference_model_nMgy"][1])
    rows = c["census"]
    counts = np.sum([r["hist"] for r in rows], axis=0)
    sn5 = np.sum([r["hist5"] for r in rows], axis=0)
    pixels = sum(r["pixels"] for r in rows)
    fits = [dict(sample=label, **fit_counts(e, n, lo, hi))
            for label,n in [("combined", counts), ("formal_sn5", sn5)] +
                           [(r["brick"], r["hist"]) for r in rows]
            for lo,hi in [(21.5,23.), (21.5,23.5), (22.,23.5), (22.,24.)]]
    anchor = (e[:-1] >= 22.) & (e[1:] <= 23.5)
    n_anchor = int(counts[anchor].sum())
    scenarios = []
    for slope in (.25,.4,.6,.75,.8):
        n0 = n_anchor/pixels/integral(slope,22.,23.5)
        for cut in (23.5,24.,24.5,25.):
            for faint in (27.,30.,35.):
                q = moment(n0,slope,cut,faint)
                scenarios.append(dict(slope=slope, cut=cut, faint=faint,
                    n0_per_pixel_mag=n0, gross_nMgy2=q, gross_at_reference_nMgy=q/gr))
    out = dict(status="GROSS_CONTAMINATION_STRESS_NOT_ADOPTED", census_sha256=CENSUS_SHA,
        cross_sha256=CROSS_SHA, pixels=pixels, reference_r_model_nMgy=gr,
        anchor_magnitude_range=[22.,23.5], anchor_count=n_anchor, slope_fits=fits,
        scenarios=scenarios, completeness_calibrated=False, background_subtraction_performed=False,
        distance_measured=False, science_adopted=False,
        limitations=["Observed counts are not corrected for completeness or Eddington bias.",
            "Illustrative perfect removal above a sharp cut; not actual mask retention.",
            "Unclustered point-source gross second moment before PSF and spatial window.",
            "Empirical sky PSD includes unresolved source power; direct subtraction is invalid.",
            "No independent background LF or faint-end constraint."])
    with a.output.open("x", encoding="utf-8") as f:
        json.dump(out,f,indent=2,allow_nan=False)
    print(json.dumps(dict(status=out["status"], pixels=pixels, anchor_count=n_anchor,
                          scenarios=len(scenarios), output=str(a.output)),indent=2))


if __name__ == "__main__":
    main()
