"""Opt-in native FITS parity replay for DB01/DB02 target-only P5.2/P5.3.

Run the unchanged object driver with in-process adapters. Compare every
new operator invocation with its frozen equivalent, then compare the
resulting profiles with the immutable historical target archive.
The driver writes a fresh timestamped ZIP only after the comparison passes.
No downloads, new geometry, new estimator settings or scientific adoption.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import importlib
import json
import math
from pathlib import Path
import subprocess
import sys
import zipfile
from unittest.mock import patch

import numpy as np

from lsbpipe.photometry.spatial_inference import (
    build_spatial_blocks, verify_spatial_partition, fit_spatial_sersic_blocks,
)

CASES = {
    "kdg61": ("benchmark_kdg61_spatial_target",
              "effc2e7991d6ae0dc4e663c493ec82806cfd508c00c1a3167389c9de80f0c12a",
              "1b399c2790e7922428e7054e24f84346c32b0d44", 18, 3),
    "bk5n": ("benchmark_bk5n_spatial_target",
             "9f3751f4863490fd01714d30c721404c8bc7a4213517c386436c16cbdc0ba479",
             "fdde81721900676fa5c27a2ca6ab712766c0e6ee", 48, 8),
}
FROZEN = "47ea0675aa2533349d66456f1205f369bab2a88f"
# Historical optimizer iteration counts and termination text can differ
# across SciPy builds. Only these two fields are excluded from archive
# comparison; current-run comparison below still checks nfev and message.
ARCHIVE_EXCLUSIONS = frozenset(("nfev", "message"))


def compare_archive(current, historical, path="profiles", *, audit=None):
    """Strict schema/status/census equality and unchanged numeric tolerance.

    With audit supplied, collect finite floating-point discrepancies by
    field instead of stopping at the first one. Structural and discrete
    mismatches still abort immediately. The caller must veto any recorded
    tolerance violations before writing a successful replay receipt.
    """
    if isinstance(historical, dict):
        if not isinstance(current, dict) or current.keys() != historical.keys():
            raise RuntimeError("Archive schema mismatch: " + path)
        for key in historical:
            if key not in ARCHIVE_EXCLUSIONS:
                compare_archive(current[key], historical[key], path+"/"+key, audit=audit)
    elif isinstance(historical, list):
        if not isinstance(current, list) or len(current) != len(historical):
            raise RuntimeError("Archive list mismatch: " + path)
        for j, (a, b) in enumerate(zip(current, historical)):
            compare_archive(a, b, path+"/"+str(j), audit=audit)
    elif isinstance(historical, bool) or historical is None or isinstance(historical, str):
        if type(current) is not type(historical) or current != historical:
            raise RuntimeError("Archive value mismatch: " + path)
    elif isinstance(historical, int):
        if type(current) is not int or current != historical:
            raise RuntimeError("Archive integer mismatch: " + path)
    elif isinstance(historical, float):
        if (isinstance(current, bool) or not isinstance(current, (int, float))
                or not math.isfinite(current) or not math.isfinite(historical)):
            raise RuntimeError("Archive nonfinite or invalid numerical value: " + path)
        ok = bool(np.isclose(current, historical, rtol=1e-6, atol=1e-8))
        if audit is not None:
            record_numeric_audit(audit, path, current, historical, ok)
        elif not ok:
            raise RuntimeError("Archive numerical mismatch: " + path
                               + f" ({current!r} vs {historical!r})")
    else:
        raise RuntimeError("Unexpected archive field: " + path)


def record_numeric_audit(audit, path, current, historical, ok):
    # Group all configurations by physical/statistical field. Retain
    # the path of the worst absolute and tolerance-normalized discrepancy.
    tokens = path.split("/")
    field = next(v for v in reversed(tokens) if not v.isdecimal())
    if field == "recovered_parameters" and tokens[-1].isdecimal():
        field += ":" + ("I0", "Re", "n")[int(tokens[-1])]
    delta = abs(current-historical)
    ratio = delta/(1e-8+1e-6*abs(historical))
    if not math.isfinite(delta) or not math.isfinite(ratio):
        raise RuntimeError("Unrepresentable numerical difference: " + path)
    entry = audit.setdefault(field, dict(n=0, violations=0, max_abs=0.,
                                         max_tolerance_ratio=0.))
    entry["n"] += 1
    entry["violations"] += int(not ok)
    if delta > entry["max_abs"]:
        entry.update(max_abs=delta, max_abs_path=path)
    if ratio > entry["max_tolerance_ratio"]:
        entry.update(max_tolerance_ratio=ratio, worst_path=path,
                     current=current, historical=historical)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--case", choices=CASES, required=True)
    p.add_argument("--historical", type=Path, required=True)
    p.add_argument("driver_args", nargs=argparse.REMAINDER,
                   help="After --, original target driver arguments")
    a = p.parse_args()
    name, digest, driver_blob, expected_fits, expected_pairs = CASES[a.case]
    raw = a.historical.read_bytes()
    if sha256(raw).hexdigest() != digest:
        raise ValueError("Unexpected immutable historical archive")
    with zipfile.ZipFile(a.historical) as z:
        if z.testzip() is not None:
            raise ValueError("Historical archive CRC failure")
        historical = json.loads(z.read("spatial-target.json"))
    if (historical["science_adopted"] or historical["git_dirty"]
            or not historical["originals_unchanged"]):
        raise ValueError("Inadmissible historical receipt")
    args = a.driver_args
    if not args or args[0] != "--":
        p.error("Separate driver arguments with --")
    args = args[1:]
    if "--partition-audit-parent" in args or any(
            s.startswith("--partition-audit-parent=") for s in args):
        p.error("Target fitting replay only, not partition audit")
    repo = Path(__file__).resolve().parent.parent
    def git(*v):
        return subprocess.check_output(["git", "-C", str(repo), *v], text=True).strip()
    for path, blob in (("scripts/"+name+".py", driver_blob),
                       ("scripts/benchmark_kdg61_spatial_injection.py", FROZEN)):
        if git("rev-parse", "HEAD:"+path) != blob:
            raise ValueError("Frozen source changed: " + path)
    if git("status", "--porcelain"):
        raise ValueError("Clean checkout required")
    driver = importlib.import_module(name)
    bands = tuple(historical["band_order"])
    old_block, old_fit, old_partition, old_clean = (
        driver.block_system, driver.fit_blocks, driver.verify_partition, driver.clean)
    counter = dict(blocks=0, partitions=0, fits=0, archive_comparisons=0)
    last_coarse = None

    def block(rad, nodes, support, backgrounds, injected, ivars, kernels,
              origin, partition=None):
        nonlocal last_coarse
        ref = old_block(rad,nodes,support,backgrounds,injected,ivars,kernels,
                        origin,partition=partition)
        got = build_spatial_blocks(rad,nodes,support,dict(zip(bands,backgrounds)),
            dict(zip(bands,ivars)),kernels,band_order=bands,
            grid_id="driver-verified:"+digest,origin=origin,tile_size=64,
            minimum_blocks=12,partition=partition,injected=dict(zip(bands,injected)))
        for key in ("counts","keys"):
            np.testing.assert_array_equal(got[key],ref[key])
        for key in ("blank","signal","formal","response"):
            np.testing.assert_allclose(got[key],ref[key],rtol=1e-12,atol=1e-12)
        if partition is None:
            if last_coarse is not None:
                raise RuntimeError("Unpaired unpartitioned blocks")
            last_coarse = got
        else:
            if last_coarse is None:
                raise RuntimeError("Missing unpartitioned comparator")
            verify_spatial_partition(got,last_coarse)
            last_coarse = None
            counter["partitions"] += 1
        counter["blocks"] += 1
        return got

    def fit(data,sigma,response,nodes,method):
        # The drivers catch ValueError as numerical fit failures. Any new
        # core veto must abort the parity experiment, not silently block a fit.
        try:
            ref = old_fit(data,sigma,response,nodes,method)
            got = fit_spatial_sersic_blocks(data,sigma,response,nodes,
                band_order=bands,initial=[[.015,45.,1.],[.028,45.,1.]],
                bounds=([[.0001,5.,.35]]*2,[[2.,120.,4.]]*2),
                method=method,f_scale=2.)
        except (ValueError,np.linalg.LinAlgError) as exc:
            raise RuntimeError("Core/frozen numerical failure during parity") from exc
        for key in ("success","boundary","recovery_status","jacobian_rank","nfev","message"):
            if got[key] != ref[key]:
                raise RuntimeError("Current frozen fit mismatch: "+key)
        for key in ("recovered_parameters","conditional_objective","raw_standardized_residuals",
                    "shared_block_influence","effective_block_count"):
            np.testing.assert_allclose(got[key],ref[key],rtol=1e-10,atol=1e-12)
        if got["recovery_status"] != "INTERIOR_FULL_RANK":
            raise RuntimeError("Historical interior fit no longer interior")
        if got["science_adopted"] or got["covariance_calibrated"] or got["conditional_covariance"] is not None:
            raise RuntimeError("Unexpected science adoption")
        counter["fits"] += 1
        # Preserve the historical schema, use the new numerical values.
        return {k:got[k] for k in ref}

    def clean(out):
        result = old_clean(out)
        if not isinstance(result,dict) or "profiles" not in result:
            return result
        if (counter["fits"] != expected_fits or counter["partitions"] != expected_pairs
                or counter["blocks"] != 2*expected_pairs or last_coarse is not None):
            raise RuntimeError("Historical fit/partition census mismatch: "+str(counter))
        for key in ("target","brick","release","region","band_order","parent_sha256",
                    "window_xyxy","partition_sha256","science_adopted",
                    "originals_unchanged","covariance_calibrated","masked_flux_reconstructed"):
            compare_archive(result[key],historical[key],key)
        audit = {}
        compare_archive(result["profiles"],historical["profiles"],audit=audit)
        violations = sum(v["violations"] for v in audit.values())
        checked = sum(v["n"] for v in audit.values())
        print("SPATIAL_CORE_CURRENT_PARITY_PASS",json.dumps(counter),flush=True)
        print("SPATIAL_CORE_ARCHIVE_AUDIT",json.dumps(dict(
            case=a.case, git_commit=result["git_commit"], historical_sha256=digest,
            archive_rtol=1e-6, archive_atol=1e-8, checked=checked,
            violations=violations, fields=audit),sort_keys=True,allow_nan=False),flush=True)
        if violations:
            raise RuntimeError(f"Historical archive HOLD: {violations}/{checked} numerical "
                               "values outside unchanged tolerance; see audit above")
        counter["archive_comparisons"] += 1
        result["core_replay"] = dict(status="PARITY_PASS_NOT_ADOPTED",
            historical_sha256=digest,frozen_estimator_blob=FROZEN,
            frozen_driver_blob=driver_blob,counts=dict(counter),
            archive_rtol=1e-6,archive_atol=1e-8,
            archive_exclusions=sorted(ARCHIVE_EXCLUSIONS),
            science_adopted=False,covariance_calibrated=False)
        return result

    # The frozen self_test uses globals in its own module and remains intact.
    # Only target driver globals are replaced; never change the frozen file.
    with patch.object(driver,"block_system",block), patch.object(driver,"fit_blocks",fit), \
            patch.object(driver,"verify_partition",old_partition), patch.object(driver,"clean",clean), \
            patch.object(sys,"argv",[name+".py",*args]):
        code = driver.main()
    if code != 0 or counter["archive_comparisons"] != 1:
        raise RuntimeError("Replay did not finish with a compared receipt")
    print("SPATIAL_CORE_PARITY_PASS",json.dumps(counter),flush=True)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
