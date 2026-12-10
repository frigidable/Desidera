"""Headless observational benchmark P0: discovery, explicit download, coverage.

Diagnostic only; never selects a science brick or fits a galaxy.
Run from an installed DESIDERA checkout. Original FITS are not edited.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import platform
import subprocess
from datetime import datetime, timezone


def main(argv=None):
    from lsbpipe.surveys.legacy import SkyField, discover_bricks, build_manifest
    from lsbpipe.surveys.transfer import download_manifest
    from lsbpipe.surveys.coverage import inspect_local_brick

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--ra", type=float, required=True)
    p.add_argument("--dec", type=float, required=True)
    p.add_argument("--width-arcmin", type=float, required=True)
    p.add_argument("--release", choices=("dr9", "dr10", "dr11"), required=True)
    p.add_argument("--region", choices=("north", "south"), required=True)
    p.add_argument("--bands", nargs="+", choices=("g", "r", "i", "z"), required=True)
    p.add_argument("--directory", type=Path, required=True,
                   help="Existing or new local archive root; keep outside Git")
    p.add_argument("--target-radius", type=float, required=True)
    p.add_argument("--sky-inner", type=float, required=True)
    p.add_argument("--sky-outer", type=float, required=True)
    p.add_argument("--download", action="store_true",
                   help="Explicitly authorize original FITS downloads")
    args = p.parse_args(argv)
    if not 0 < args.target_radius < args.sky_inner < args.sky_outer:
        p.error("Require 0 < target-radius < sky-inner < sky-outer")
    if args.region == "north" and "i" in args.bands:
        p.error("No native i band for Legacy North")
    if args.release == "dr10" and args.region == "north":
        p.error("DR10 North is not supported")
    field = SkyField(args.ra, args.dec, args.width_arcmin)
    bands = list(dict.fromkeys(args.bands))
    # This explicit command authorizes catalogue retrieval if not cached.
    hits = [h for h in discover_bricks(field, (args.release,))
            if h.region == args.region]
    manifest = build_manifest(field, hits, bands=bands)
    root = args.directory.resolve()
    root.mkdir(parents=True, exist_ok=True)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    manifest_path = root / ("benchmark-candidates-" + stamp + ".json")
    with manifest_path.open("x", encoding="utf-8") as f:
        json.dump(manifest, f, indent=2, allow_nan=False)
    print(f"{len(hits)} candidate bricks; {len(manifest['products'])} products", flush=True)
    download = None
    if args.download and manifest["products"]:
        last = None
        def progress(done, total, path):
            nonlocal last
            state = (done, path)
            if state != last:
                print(f"[{done}/{total}] {path}", flush=True)
                last = state
        download = download_manifest(manifest, root, progress=progress)
    report = {"status": "DIAGNOSTIC_NOT_ADOPTED", "science_adopted": False,
              "scope": "CIRCULAR_COVERAGE_TRIAGE_ONLY", "candidate_manifest": str(manifest_path),
              "release": args.release, "region": args.region, "bands": bands,
              "field": manifest["field"], "python": platform.python_version(),
              "download": download, "coverage": [], "selected_brick": None}
    try:
        repo = Path(__file__).resolve().parent.parent
        report["git_commit"] = subprocess.check_output(
            ["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip()
        report["git_dirty"] = bool(subprocess.check_output(
            ["git", "-C", str(repo), "status", "--porcelain"], text=True).strip())
    except (OSError, subprocess.CalledProcessError):
        report["git_commit"] = None
        report["git_dirty"] = None
    for hit in hits:
        for band in bands:
            key = {"brick": hit.name, "band": band}
            if band not in hit.median_exposures:
                report["coverage"].append(dict(key, status="NO_BAND_IN_CATALOGUE"))
                continue
            try:
                result = inspect_local_brick(
                    root, release=args.release, region=args.region, brick=hit.name,
                    band=band, ra_deg=args.ra, dec_deg=args.dec,
                    target_radius_arcsec=args.target_radius,
                    sky_inner_arcsec=args.sky_inner, sky_outer_arcsec=args.sky_outer)
                row = {**key, **result.to_dict()}
            except (OSError, ValueError, RuntimeError) as exc:
                row = dict(key, status="NOT_EVALUATED", error=str(exc))
            report["coverage"].append(row)
            print(f"{hit.name} {band}: {row['status']}", flush=True)
    output = root / ("benchmark-preflight-" + stamp + ".json")
    with output.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, allow_nan=False)
    print(f"Report: {output}", flush=True)
    incomplete = (not hits or not report["coverage"] or
                  any("regions" not in row for row in report["coverage"]) or
                  (download is not None and not download["complete"]))
    return 2 if incomplete else 0


if __name__ == "__main__":
    raise SystemExit(main())
