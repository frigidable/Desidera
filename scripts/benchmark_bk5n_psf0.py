"""DB02 headless PSF-0: native full-brick Gaia/Tractor core and holdout QA.

No network, GUI, changes to originals, or science adoption. One ZIP report.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
import math
from pathlib import Path
import platform
import subprocess
import zipfile

import numpy as np

from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.psf_survey_defaults import suggest_detection_fwhm_from_psfsize
from lsbpipe.photometry.psf_empirical import (
    PSF0Config, PSF0QualityError, build_empirical_coadd_psf,
)
from lsbpipe.surveys.legacy import BrickHit, product_for

TARGET = (151.167917, 68.255556)
BRICK = "1508p682"
TARGET_GUARD = 120.  # P0 target circle plus 20 arcsec buffer, not fitted size
P0_SHA = "a900a79754fcb1f24bd5bd17f6ddc28d487273754c157b5303017e6054952b21"
DOWNLOAD_SHA = "ce551fbcfde3a3ad8008e9ec6c1f8b9f769151dd26c18cbf69c17a2e6898ebcc"
RELEASE, REGION = "dr11", "north"
BANDS = ("g", "r", "z")


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def clean(v):
    if isinstance(v, np.ndarray):
        return clean(v.tolist())
    if isinstance(v, np.generic):
        return clean(v.item())
    if isinstance(v, dict):
        return {str(k): clean(x) for k, x in v.items()}
    if isinstance(v, (tuple, list)):
        return [clean(x) for x in v]
    if isinstance(v, float) and not math.isfinite(v):
        return None
    return v


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--download-report", type=Path, required=True)
    p.add_argument("--preflight", type=Path, required=True)
    p.add_argument("--recipe", choices=("baseline", "seeing-scaled", "moffat-baseline"),
                   default="baseline", help="Explicit PSF sensitivity experiment; never auto-select")
    a = p.parse_args()
    root = a.directory.resolve(strict=True)
    if sha(a.preflight) != P0_SHA or sha(a.download_report) != DOWNLOAD_SHA:
        raise ValueError("Unexpected frozen P0 receipt hash")
    pf = json.loads(a.preflight.read_text(encoding="utf-8-sig"))
    source = json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    if pf["download"] != source or pf["git_dirty"] or pf["science_adopted"] or pf["git_commit"] != "110ac29ef2de95b5fcccd96a82ed1f72c037d04f":
        raise ValueError("Unexpected P0 lineage")
    if (pf["release"], pf["region"], tuple(pf["bands"])) != (RELEASE, REGION, BANDS):
        raise ValueError("Unexpected P0 dataset")
    if source.get("schema") != "lsbpipe.legacy-download-report/0.1" or not source.get("complete"):
        raise ValueError("Complete original download report required")
    field = source["field"]
    if (field["ra_deg"], field["dec_deg"]) != TARGET:
        raise ValueError("Download report target mismatch")
    entries = {x["relative_path"]: x for x in source["results"]}
    if len(entries) != len(source["results"]):
        raise ValueError("Duplicate download report paths")
    hit = BrickHit(RELEASE, REGION, BRICK, 0., 0., 0., 0., {b: 1 for b in BANDS})
    if len(entries) != 22 or any(x["state"] != "DOWNLOADED" for x in entries.values()):
        raise ValueError("Unexpected frozen P0 download census")
    expected = {}
    for kind in ("image", "invvar", "nexp", "maskbits", "tractor"):
        for band in ((None,) if kind in ("maskbits", "tractor") else BANDS):
            path = product_for(hit, kind, band).relative_path
            entry = entries[path]
            if entry["state"] not in ("DOWNLOADED", "REUSED_LOCAL_UNVERIFIED"):
                raise ValueError(f"Unusable download receipt: {path}")
            actual = sha(root / path)
            if actual != entry["sha256"]:
                raise ValueError(f"Original bytes differ from receipt: {path}")
            expected[(kind, band)] = actual
    repo = Path(__file__).resolve().parent.parent
    report = {
        "status": "DIAGNOSTIC_NOT_ADOPTED", "science_adopted": False,
        "target": TARGET, "brick": BRICK, "release": RELEASE, "region": REGION,
        "python": platform.python_version(),
        "git_commit": subprocess.check_output(["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip(),
        "git_dirty": bool(subprocess.check_output(["git", "-C", str(repo), "status", "--porcelain"], text=True).strip()),
        "download_report_sha256": sha(a.download_report),
        "preflight_sha256": sha(a.preflight),
        "source_psf_driver_blob": "d3779f5b5dfea3a4a60200fd8c39562b9fda8416",
        "original_hashes_verified": {f"{k}:{b}": v for (k, b), v in expected.items()},
        "target_guard_arcsec": TARGET_GUARD, "guard_scope": "provisional PSF star exclusion only",
        "core_only": True, "wings_validated": False,
        "experiment_recipe": a.recipe,
        "recipe_comparison_note": "Seeing-scaled changes cutout/sky/isolation and may change stellar cohorts; not paired validation. Moffat baseline retains original screening settings.",
        "spatial_transfer_validated": False, "bands": {},
        "nonfinite_json_policy": "null denotes nonfinite numeric diagnostic, never zero",
    }
    if report["git_dirty"]:
        raise ValueError("Require clean checkout")
    kernels = {}
    for band in BANDS:
        row = report["bands"][band] = {}
        print(f"{band}: loading full native quartet", flush=True)
        try:
            frame = load_native_legacy_quartet(
                root, release=RELEASE, region=REGION, brick=BRICK, band=band,
                hash_inputs=True, require_explicit_bunit=True)
            hashes = {k: expected[(k, None if k == "maskbits" else band)]
                      for k in ("image", "invvar", "nexp", "maskbits")}
            if dict(frame.source_evidence["local_hashes"]) != hashes:
                raise ValueError("Native loader hash mismatch")
            matcher = read_native_tractor_gaia(
                root, release=RELEASE, region=REGION, brick=BRICK, frame=frame)
            if matcher.source_sha256 != expected[("tractor", None)]:
                raise ValueError("Tractor hash mismatch")
            seeing = suggest_detection_fwhm_from_psfsize(frame, target_icrs_deg=TARGET)
            row["seeing_prior"] = seeing
            if not seeing["available"]:
                raise ValueError("No verified local seeing prior; no arbitrary fallback")
            fwhm = seeing["suggested_detection_fwhm_pix"]
            settings = dict(guessed_fwhm_pix=fwhm, star_catalog_policy="gaia_strict")
            if a.recipe == "seeing-scaled":
                half = math.ceil(5.0 * fwhm)
                settings.update(cutout_size_pix=2*half+1,
                                sky_annulus_inner_pix=4.0*fwhm,
                                sky_annulus_outer_pix=5.0*fwhm,
                                min_neighbor_separation_pix=max(32., 2*half+1))
            elif a.recipe == "moffat-baseline":
                settings.update(reconstruction="moffat_m1")
            cfg = PSF0Config(**settings)
            from dataclasses import asdict
            row["recipe"] = asdict(cfg)
            row["recipe_sha256"] = cfg.digest
            print(f"{band}: FWHM detection prior {cfg.guessed_fwhm_pix:.3f} px; building PSF", flush=True)
            result = build_empirical_coadd_psf(
                frame, target_icrs_deg=TARGET, target_protection_arcsec=TARGET_GUARD,
                config=cfg, catalog_matcher=matcher, extended_research_qa=False)
            row.update(status="EXPERIMENTAL_CORE_ONLY", report=result.report())
            for label, stars in (("train", result.training), ("holdout", result.holdout)):
                samples = []
                for star in stars:
                    x, y = int(round(star.x_pix)), int(round(star.y_pix))
                    if 0 <= x < frame.shape[1] and 0 <= y < frame.shape[0]:
                        samples.append({"star_id": star.star_id, "ra": star.ra_deg,
                                        "dec": star.dec_deg, "nexp_center": int(frame.nexp[y, x]),
                                        "offset_arcsec_approx": float(np.hypot((star.ra_deg-TARGET[0])*np.cos(np.deg2rad(TARGET[1])), star.dec_deg-TARGET[1])*3600)})
                row[label + "_positions"] = samples
            buf = io.BytesIO()
            np.save(buf, result.kernel, allow_pickle=False)
            kernels[band] = buf.getvalue()
        except PSF0QualityError as exc:
            row.update(status="QUALITY_BLOCKED", reason=str(exc), diagnostics=exc.diagnostics)
        except (ValueError, RuntimeError, OSError) as exc:
            row.update(status="BLOCKED", reason=str(exc))
        finally:
            # Full-brick arrays are large; do not keep frames across filters.
            frame = matcher = result = None
        print(f"{band}: {row['status']}", flush=True)
    for (kind, band), digest in expected.items():
        if sha(root / product_for(hit, kind, band).relative_path) != digest:
            raise RuntimeError("Original input changed during PSF run")
    report["originals_unchanged"] = True
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    out = root / f"benchmark-bk5n-psf0-{a.recipe}-{stamp}.zip"
    temp = out.with_suffix(".partial")
    try:
        with zipfile.ZipFile(temp, "x", compression=zipfile.ZIP_DEFLATED) as z:
            for band, data in kernels.items():
                z.writestr(f"{band}-kernel.npy", data)
                report["bands"][band]["kernel_sha256"] = hashlib.sha256(data).hexdigest()
            z.writestr("psf0-report.json", json.dumps(clean(report), indent=2, allow_nan=False))
        temp.rename(out)
    finally:
        temp.unlink(missing_ok=True)
    print(f"Report: {out}", flush=True)
    return 0 if len(kernels) == len(BANDS) else 2


if __name__ == "__main__":
    raise SystemExit(main())
