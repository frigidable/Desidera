"""Replay the extracted TOTAL-10b white covariance operator on frozen receipt arrays.

No FITS, refit, downloads, coherent-noise reconstruction or scientific adoption.
The historical raw aperture covariance is an input, not independently validated.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import zipfile

import numpy as np

from lsbpipe.photometry.uncertainty_budget import conditional_aperture_correction_covariance

ARCHIVE_SHA = "80b511b4fcf0c5603402aa3edfeb76acd580cdd2015d0c67419c13d81aec0313"
FIT_KEYS = ("elliptical_exp:outer_profile:constant", "elliptical_dev:outer_profile:constant")
SUPPORTS = ("all", "outer_complement", "catalogue_complement")
TERMS = ("raw_white", "fitted_correction_white", "raw_correction_cross_white", "corrected_white")
RTOL, ATOL = 1e-10, 1e-12


def compare_support(row, influence, variance):
    if row["status"] != "CONDITIONAL_NOT_CALIBRATED":
        raise ValueError("Unexpected support status")
    archived = row["covariance_nMgy2"]
    result = conditional_aperture_correction_covariance(
        archived["raw_white"], row["raw_fitdata_cross_white"], variance,
        influence, row["correction_parameter_jacobian"], row["aperture_group_counts"])
    if result["covariance_calibrated"] or result["status"] != "DIAGNOSTIC_NOT_ADOPTED":
        raise RuntimeError("Unexpected covariance adoption")
    errors = {}
    for term in TERMS:
        old = np.asarray(archived[term], dtype=float)
        new = np.asarray(result[term], dtype=float)
        if old.shape != (16,16) or new.shape != old.shape or not np.isfinite(old).all():
            raise ValueError("Unexpected archived gr covariance shape or values: "+term)
        np.testing.assert_allclose(new,old,rtol=RTOL,atol=ATOL,err_msg=term)
        errors[term] = float(np.max(np.abs(new-old)))
    sd = np.sqrt(np.maximum(np.diag(result["corrected_white"]),0.)).reshape(8,2)
    old_sd = np.asarray(row["summary"]["corrected_white"]["flux_sd_nMgy"],float)
    if old_sd.shape != sd.shape:
        raise ValueError("Unexpected archived flux SD shape")
    np.testing.assert_allclose(sd,old_sd,rtol=RTOL,atol=ATOL)
    return dict(max_abs_covariance_delta_nMgy2=errors,
                max_abs_flux_sd_delta_nMgy=float(np.max(np.abs(sd-old_sd))),
                min_corrected_eigenvalue_nMgy2=float(np.linalg.eigvalsh(
                    result["corrected_white"]).min()))


def replay(receipt):
    if (receipt["status"] != "DIAGNOSTIC_NOT_ADOPTED"
            or receipt["total10b_status"] != "DIAGNOSTIC_NOT_ADOPTED"
            or receipt["science_adopted"] or receipt["covariance_calibrated"]
            or receipt["git_dirty"] or not receipt["originals_unchanged"]
            or not receipt["total10b_self_test_pass"]):
        raise ValueError("Inadmissible TOTAL-10b receipt")
    variance = np.asarray(receipt["total10b_data_variance_white"],float)
    fits = receipt["total10b_fits"]
    if variance.ndim != 1 or set(fits) != set(FIT_KEYS):
        raise ValueError("Unexpected TOTAL-10b fit census")
    results = {}
    for name in FIT_KEYS:
        record = fits[name]
        score = record["score_response"]
        if (score["status"] != "CONDITIONAL_SCORE_RESPONSE"
                or score["active_switch_count"] != 0 or set(record["supports"]) != set(SUPPORTS)):
            raise ValueError("Inadmissible score response or support census")
        influence = np.asarray(score["influence"],float)
        if influence.shape != (10,len(variance)):
            raise ValueError("Unexpected archived influence dimensions")
        results[name] = {support:compare_support(record["supports"][support],
                                                influence,variance)
                         for support in SUPPORTS}
    return dict(status="WHITE_RECEIPT_PARITY_PASS_NOT_ADOPTED",
                historical_sha256=ARCHIVE_SHA, rtol=RTOL, atol=ATOL,
                fits=2, supports=6, covariance_matrices=24,
                propagated_matrices=18, raw_input_matrices=6,
                coherent_hypotheses_replayed=False, fits_recomputed=False,
                raw_fits_replayed=False, covariance_calibrated=False,
                science_adopted=False, results=results)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--receipt", type=Path, required=True)
    a = p.parse_args()
    if sha256(a.receipt.read_bytes()).hexdigest() != ARCHIVE_SHA:
        raise ValueError("Unexpected immutable TOTAL-10b receipt SHA-256")
    with zipfile.ZipFile(a.receipt) as z:
        if z.testzip() is not None:
            raise ValueError("Receipt CRC failure")
        result = replay(json.loads(z.read("joint-scene.json")))
    print("TOTAL10B_CORE_WHITE_PARITY_PASS",json.dumps(result,allow_nan=False),flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
