"""Read-only DB01 wing feasibility on frozen cores, with disjoint bright Gaia IDs.

Run once on the same local native brick. No fitting, downloads or adoption.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import subprocess
from types import SimpleNamespace
import zipfile

import numpy as np
from benchmark_kdg61_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, sha, clean
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.psf_empirical import _target_exclusion
from lsbpipe.photometry.psf_wing_profile import (
    audit_disjoint_bright_gaia_wing_probes,
    audit_fixed_bright_gaia_neighbor_sky_stress,
)


def read_run(path, recipe):
    with zipfile.ZipFile(path) as z:
        r = json.loads(z.read("psf0-report.json"))
        if (r.get("experiment_recipe", "baseline") != recipe or
                tuple(r["target"]) != TARGET or r["brick"] != BRICK or
                r["release"] != RELEASE or r["region"] != REGION or
                not r["originals_unchanged"] or r["git_dirty"] or
                r["science_adopted"]):
            raise ValueError(f"Unexpected run lineage: {path}")
        for b, row in r["bands"].items():
            if row["status"] == "EXPERIMENTAL_CORE_ONLY":
                data = z.read(b + "-kernel.npy")
                if hashlib.sha256(data).hexdigest() != row["kernel_sha256"]:
                    raise ValueError("Kernel receipt mismatch")
                k = np.load(io.BytesIO(data), allow_pickle=False)
                if (not np.isfinite(k).all() or np.min(k) < 0 or
                        not np.isclose(k.sum(), 1., atol=1e-10, rtol=0)):
                    raise ValueError("Invalid frozen core")
    return r


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--baseline", type=Path, required=True)
    p.add_argument("--scaled", type=Path, required=True)
    p.add_argument("--moffat", type=Path, required=True)
    a = p.parse_args()
    root = a.directory.resolve(strict=True)
    paths = (a.baseline, a.scaled, a.moffat)
    runs = [read_run(path, recipe) for path, recipe in zip(
        paths, ("baseline", "seeing-scaled", "moffat-baseline"))]
    frozen = runs[-1]
    expected = frozen["original_hashes_verified"]
    if any(r["original_hashes_verified"] != expected for r in runs):
        raise ValueError("Prior runs used different original files")
    repo = Path(__file__).resolve().parent.parent
    output = {"status": "DIAGNOSTIC_NOT_ADOPTED", "science_adopted": False,
              "target": TARGET, "brick": BRICK, "release": RELEASE, "region": REGION,
              "git_commit": subprocess.check_output(["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip(),
              "git_dirty": bool(subprocess.check_output(["git", "-C", str(repo), "status", "--porcelain"], text=True).strip()),
              "prior_archives_sha256": {p.name: sha(p) for p in paths},
              "original_hashes_verified": expected,
              "selection": "16 brightest eligible catalog probes per band; no replacement on profile failure",
              "exclude_all_previous_training_and_holdout_identities": True,
              "core_geometry_reference": "moffat-baseline only; not adopted",
              "wings_validated": False, "spatial_transfer_validated": False,
              "bands": {}}
    for b in BANDS:
        row = output["bands"][b] = {}
        print(f"{b}: fixed bright Gaia cohort", flush=True)
        try:
            frame = load_native_legacy_quartet(root, release=RELEASE,
                region=REGION, brick=BRICK, band=b, hash_inputs=True,
                require_explicit_bunit=True)
            hashes = {k: expected[f"{k}:{None if k == 'maskbits' else b}"]
                      for k in ("image", "invvar", "nexp", "maskbits")}
            if dict(frame.source_evidence["local_hashes"]) != hashes:
                raise ValueError("Original quartet hash mismatch")
            matcher = read_native_tractor_gaia(root, release=RELEASE,
                region=REGION, brick=BRICK, frame=frame)
            if matcher.source_sha256 != expected["tractor:None"]:
                raise ValueError("Original Tractor hash mismatch")
            excluded = []
            for run in runs:
                br = run["bands"][b]
                info = br.get("report", br.get("diagnostics", {}))
                for role in ("training", "holdout"):
                    excluded.extend(SimpleNamespace(**s) for s in info.get(role, []))
            geom = frozen["bands"][b]["report"]["diagnostic_metrics"]["core_wings_validation_qa"]["core_geometry"]
            mask = _target_exclusion(frame, TARGET, 140.)
            row["excluded_gaia_ids"] = sorted({int(s.gaia_source_id) for s in excluded if s.gaia_source_id is not None})
            row["core_geometry"] = geom
            probes = audit_disjoint_bright_gaia_wing_probes(
                frame, excluded, matcher, geom, protected_mask=mask,
                max_catalog_probes=16)
            row["p16c"] = probes
            row["p16d"] = audit_fixed_bright_gaia_neighbor_sky_stress(
                frame, matcher, probes, geom, protected_mask=mask)
            row["status"] = "FEASIBILITY_EVALUATED_NOT_ADOPTED"
        except (ValueError, RuntimeError, OSError) as exc:
            row.update(status="BLOCKED", reason=str(exc))
        finally:
            frame = matcher = mask = None
        print(f"{b}: {row['status']}", flush=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out = root / f"benchmark-wings-{stamp}.zip"
    with zipfile.ZipFile(out, "x", compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("wings-report.json", json.dumps(clean(output), indent=2, allow_nan=False))
    print(f"Report: {out}", flush=True)
    return 0 if all(r["status"] == "FEASIBILITY_EVALUATED_NOT_ADOPTED" for r in output["bands"].values()) else 2


if __name__ == "__main__":
    raise SystemExit(main())
