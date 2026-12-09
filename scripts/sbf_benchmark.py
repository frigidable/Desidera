"""SBF17A: batch native-data acquisition and coverage receipts, not SBF distances.

Plan is offline unless --discover authorizes official catalogue retrieval.
Run is offline unless --download authorizes native FITS retrieval.
"""
from __future__ import annotations
import argparse
from concurrent.futures import ThreadPoolExecutor
from contextlib import contextmanager, ExitStack
from datetime import datetime, timezone
import hashlib
import http.client
import urllib.error
import json
import math
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import time
import zipfile

ROOT = Path(__file__).resolve().parents[1]
REGISTRY = ROOT / "docs/qa/BENCHMARK_PROGRAM.md"
SCHEMA = "desidera.sbf17.input-plan/1"
BANDS = ("g", "r")
KINDS = ("image", "invvar", "nexp", "maskbits", "tractor")
GIB = 1024**3
MIB = 1024**2


def utc():
    return datetime.now(timezone.utc).isoformat()


def encode(value):
    return (json.dumps(value, sort_keys=True, indent=2, ensure_ascii=False,
                       allow_nan=False) + "\n").encode("utf-8")


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda: f.read(MIB), b""):
            h.update(b)
    return h.hexdigest()


def provenance():
    def git(*args):
        return subprocess.check_output(["git", "-C", str(ROOT), *args],
                                       text=True, stderr=subprocess.DEVNULL).strip()
    try:
        commit, dirty = git("rev-parse", "HEAD"), bool(git("status", "--porcelain"))
    except (OSError, subprocess.CalledProcessError):
        commit, dirty = None, None
    return dict(git_commit=commit, git_dirty=dirty, python=platform.python_version(),
                utc=utc(), runner_sha256=sha(Path(__file__)))


def registry(path=REGISTRY, *, include_supplemental=False):
    raw = Path(path).read_bytes()
    rows = {}
    for line in raw.decode("utf-8").splitlines():
        if not re.match(r"^\|\s*DB\d\d\s*\|", line):
            continue
        a = [v.strip() for v in line.strip().strip("|").split("|")]
        if len(a) < 8 or a[0] in rows:
            raise ValueError("Unexpected benchmark registry row")
        rows[a[0]] = dict(id=a[0], name=a[1], ra_deg=float(a[2]), dec_deg=float(a[3]),
                          split=a[4], field_group=a[5], test_class=a[6])
    if (set(rows) != {f"DB{i:02d}" for i in range(1, 25)}
            or any(v["split"] != ("development" if int(k[2:]) <= 13 else "holdout")
                   for k,v in rows.items())):
        raise ValueError("Benchmark registry census or split changed; review before running")
    if include_supplemental:
        # Supplemental development cases do not change the fixed 24-case split.
        for line in raw.decode("utf-8").splitlines():
            if not re.match(r"^\|\s*DEV-[A-Z0-9]+\s*\|", line):
                continue
            a = [v.strip() for v in line.strip().strip("|").split("|")]
            if len(a) < 8 or a[0] in rows or a[4] != "development":
                raise ValueError("Invalid supplemental development row")
            rows[a[0]] = dict(id=a[0], name=a[1], ra_deg=float(a[2]), dec_deg=float(a[3]),
                              split=a[4], field_group=a[5], test_class=a[6])
    return rows, digest(raw)


def select(ids, rows):
    if not ids or len(ids) != len(set(ids)):
        raise ValueError("Specify distinct benchmark IDs")
    result = []
    for i in ids:
        if i not in rows:
            raise ValueError("Unknown benchmark ID: " + i)
        if rows[i]["split"] != "development":
            raise ValueError("Holdout locked pending validation protocol: " + i)
        # DB03 was explicitly deferred by the PI in the registry.
        if i == "DB03":
            raise ValueError("DB03 deferred in programme; review before enabling")
        result.append(rows[i])
    return result


def settings(release, region, width, target, inner, outer, max_bricks):
    from lsbpipe.surveys.legacy import regions_for_release
    if region not in regions_for_release(release):
        raise ValueError("Unsupported release-region")
    if not all(math.isfinite(x) for x in (width, target, inner, outer)):
        raise ValueError("Finite screening radii required")
    if not (0 < target < inner < outer <= 1200 and 0 < width <= 120
            and outer <= 30*width and 1 <= max_bricks <= 48):
        raise ValueError("Require 0 < target < inner < outer <= 1200 arcsec, "
                         "sky inside field, max-bricks 1..48")
    return dict(release=release, region=region, width_arcmin=width,
                target_radius_arcsec=target, sky_inner_arcsec=inner,
                sky_outer_arcsec=outer, max_bricks=max_bricks, bands=list(BANDS))


def make_plan(objects, cfg, hits_for, catalogue, registry_sha):
    from lsbpipe.surveys.legacy import SkyField, build_manifest
    cases = []
    for obj in objects:
        field = SkyField(obj["ra_deg"], obj["dec_deg"], cfg["width_arcmin"])
        hits = hits_for(field)
        if any(h.release != cfg["release"] or h.region != cfg["region"] for h in hits):
            raise ValueError("Discovery outside requested release-region")
        m = build_manifest(field, hits, bands=BANDS, kinds=KINDS,
                           max_bricks=cfg["max_bricks"])
        cases.append(dict(object=obj, manifest=m))
    body = dict(schema=SCHEMA, settings=cfg, registry_sha256=registry_sha,
                catalogue=catalogue, cases=cases, provenance=provenance(),
                science_adopted=False, distance_measured=False)
    body["plan_sha256"] = digest(encode(body))
    return body


def discover_plan(args):
    from astropy.io import fits
    from lsbpipe.surveys.legacy import (cache_catalog, catalog_cache_dir,
                                        geometry_url, summary_url, find_bricks)
    rows, regsha = registry(include_supplemental=True)
    objects = select(args.ids, rows)
    cfg = settings(args.release, args.region, args.width_arcmin, args.target_radius,
                   args.sky_inner, args.sky_outer, args.max_bricks)
    cache = catalog_cache_dir()
    urls = [geometry_url(args.release), summary_url(args.release, args.region)]
    paths = [cache / args.release / "survey-bricks.fits.gz",
             cache / args.release / args.region /
             f"survey-bricks-{args.release}-{args.region}.fits.gz"]
    for url, path in zip(urls, paths):
        if args.discover:
            cache_catalog(url, path)
        elif not path.is_file() or not path.stat().st_size:
            raise ValueError("Catalogue not cached; explicit --discover required: " + path.name)
    catalogue = [dict(url=u, size_bytes=p.stat().st_size, sha256=sha(p))
                 for u,p in zip(urls,paths)]
    with ExitStack() as stack:
        geo, summ = [stack.enter_context(fits.open(p))[1].data for p in paths]
        plan = make_plan(objects, cfg, lambda f: find_bricks(
            f, geo, summ, args.release, args.region), catalogue, regsha)
    with args.output.open("xb") as f:
        f.write(encode(plan))
    entries = unique_products(plan)
    for case in plan["cases"]:
        m = case["manifest"]
        print(case["object"]["id"], m["brick_count"], "candidate bricks;",
              len(m["products"]), "product URLs", flush=True)
    print(len(entries), "unique unverified product URLs; plan", args.output, flush=True)
    return 0


def unique_products(plan):
    entries = {}
    for case in plan["cases"]:
        for p in case["manifest"]["products"]:
            key = p["relative_path"]
            if key in entries and entries[key] != p:
                raise ValueError("Conflicting product entries: " + key)
            entries[key] = p
    return [entries[k] for k in sorted(entries)]


def verify_plan(plan):
    from lsbpipe.surveys.legacy import BrickHit, SkyField, build_manifest
    body = dict(plan)
    check = body.pop("plan_sha256", None)
    if check != digest(encode(body)) or body.get("schema") != SCHEMA:
        raise ValueError("Plan hash or schema differs")
    if body.get("science_adopted") is not False or body.get("distance_measured") is not False:
        raise ValueError("Unexpected science status")
    c = body["settings"]
    cfg = settings(c["release"], c["region"], c["width_arcmin"],
                   c["target_radius_arcsec"], c["sky_inner_arcsec"],
                   c["sky_outer_arcsec"], c["max_bricks"])
    if c != cfg:
        raise ValueError("Plan settings differ")
    rows,_ = registry(include_supplemental=True)
    objects = select([x["object"]["id"] for x in body["cases"]], rows)
    for obj, case in zip(objects, body["cases"]):
        if obj != case["object"]:
            raise ValueError("Registry identity differs")
        m = case["manifest"]
        hits = [BrickHit(**h) for h in m["bricks"]]
        if any(h.release != c["release"] or h.region != c["region"] for h in hits):
            raise ValueError("Unexpected release-region in plan")
        field = SkyField(obj["ra_deg"], obj["dec_deg"], c["width_arcmin"])
        regenerated = build_manifest(field, hits, bands=BANDS, kinds=KINDS,
                                     max_bricks=c["max_bricks"])
        if m != regenerated:
            raise ValueError("Plan product manifest differs")
    return unique_products(plan)


def local_path(cache, entry):
    from lsbpipe.surveys.transfer import _validated_product
    _, path = _validated_product(entry)
    p = cache / path
    if not p.resolve().is_relative_to(cache.resolve()):
        raise ValueError("Product escapes shared cache")
    # Do not follow a symlink/junction to another product or replace it.
    if p.resolve() != p.absolute():
        raise ValueError("Noncanonical cache path: " + str(path))
    return p


@contextmanager
def locked(cache):
    path = cache / ".sbf17-cache.lock"
    # Exclusive per-runner lock; other software must not write this cache concurrently.
    fd = os.open(path, os.O_WRONLY | os.O_CREAT | os.O_EXCL, 0o600)
    try:
        with os.fdopen(fd, "w") as f:
            f.write(f"pid={os.getpid()} utc={utc()}\n")
        yield
    finally:
        path.unlink()


def transient_transfer_error(exc):
    """Retry transport failures, never permanent HTTP or local integrity errors."""
    if isinstance(exc, urllib.error.HTTPError):
        return exc.code in (408, 429, 500, 502, 503, 504)
    if isinstance(exc, urllib.error.URLError):
        return isinstance(exc.reason, BaseException) and transient_transfer_error(exc.reason)
    return (isinstance(exc, (TimeoutError, ConnectionError, http.client.IncompleteRead))
            or (isinstance(exc, OSError)
                and str(exc) == "Incomplete download: HTTP Content-Length mismatch"))


def transfer_error(key, exc):
    retry = transient_transfer_error(exc)
    row = dict(relative_path=key, state="ERROR", error=str(exc),
               error_type=type(exc).__name__, retryable=retry)
    if isinstance(exc, urllib.error.HTTPError):
        row["http_status"] = exc.code
        # Honor integer Retry-After seconds; do not guess a delay for an
        # HTTP-date or wait indefinitely on a throttled archive.
        header = exc.headers.get("Retry-After") if exc.headers else None
        if header is not None:
            if header.strip().isdigit() and len(header.strip()) <= 5:
                row["retry_after_seconds"] = int(header.strip())
                if row["retry_after_seconds"] > 60:
                    row["retryable"] = False
            else:
                row["retryable"] = False
    return row


def acquire(entry, cache, download, max_bytes):
    from lsbpipe.surveys.transfer import download_product
    key = entry["relative_path"]
    transferring = False
    try:
        p = local_path(cache, entry)
        if p.exists():
            if not p.is_file():
                raise ValueError("Existing cache item is not a file")
            with p.open("rb") as f:
                if not f.read(80).startswith(b"SIMPLE  ="):
                    raise ValueError("Existing file lacks FITS signature; not overwritten")
            return dict(relative_path=key, state="REUSED_LOCAL_UNVERIFIED",
                        size_bytes=p.stat().st_size, sha256=sha(p))
        if not download:
            return dict(relative_path=key, state="MISSING_LOCAL")
        transferring = True
        return download_product(entry, cache, max_bytes=max_bytes)
    except (OSError, ValueError, RuntimeError, http.client.HTTPException) as exc:
        row = transfer_error(key, exc)
        if not transferring:
            row["retryable"] = False
        return row


def retry_failed(entries, results, cache, max_bytes, retries):
    """After parallel pass, retry only transient failures, serially.

    A successful file is never fetched again. Each attempt uses the existing
    atomic full-file transfer. The resource cap is stored bytes, not traffic.
    """
    if not 0 <= retries <= 3:
        raise ValueError("Retry count must be in 0..3")
    if len(entries) != len(results):
        raise ValueError("Transfer inventory mismatch")
    out = []
    for entry, initial in zip(entries, results):
        if entry["relative_path"] != initial["relative_path"]:
            raise ValueError("Transfer inventory order differs")
        row = dict(initial)
        history = []
        for attempt in range(retries):
            if row["state"] != "ERROR" or not row.get("retryable", False):
                break
            history.append(dict(row))
            delay = max(2 ** (attempt + 1), row.get("retry_after_seconds", 0))
            print("Serial retry", attempt+1, "/", retries,
                  entry["relative_path"], flush=True)
            time.sleep(delay)
            row = acquire(entry, cache, True, max_bytes)
        if history:
            row = dict(row, retry_history=history, retry_attempts=len(history))
        out.append(row)
    return out


def acquisition_limits(entries, cache, args):
    paths = [local_path(cache,p) for p in entries]
    missing = sum(not p.exists() for p in paths)
    if args.download:
        bound = missing * args.max_file_mib * MIB
        if (missing > args.max_new_files or bound > args.max_new_gib*GIB
                or bound + GIB > shutil.disk_usage(cache).free):
            raise ValueError(f"Download guard: {missing} missing, "
                             f"conservative upper bound {bound/GIB:.2f} GiB. "
                             "Review plan, free disk, limits; no FITS downloaded.")
    return missing


def coverage_case(case, cfg, cache, inventory):
    from lsbpipe.surveys.coverage import inspect_local_brick
    obj, m = case["object"], case["manifest"]
    index = {(p["brick"],p["kind"],p["band"]):p["relative_path"]
             for p in m["products"]}
    usable = {"DOWNLOADED","REUSED_LOCAL_UNVERIFIED"}
    coverage = []
    for b in m["bricks"]:
        for band in BANDS:
            key = dict(brick=b["name"],band=band)
            needed = [index.get((b["name"],kind,None if kind=="maskbits" else band))
                      for kind in ("image","invvar","nexp","maskbits")]
            if not all(n is not None and inventory[n]["state"] in usable for n in needed):
                coverage.append(dict(key,status="NOT_EVALUATED_MISSING_OR_INVALID_INPUT"))
                continue
            try:
                result = inspect_local_brick(
                    cache, release=b["release"], region=b["region"], brick=b["name"],
                    band=band, ra_deg=obj["ra_deg"], dec_deg=obj["dec_deg"],
                    target_radius_arcsec=cfg["target_radius_arcsec"],
                    sky_inner_arcsec=cfg["sky_inner_arcsec"],
                    sky_outer_arcsec=cfg["sky_outer_arcsec"]).to_dict()
                result["files"] = {k:Path(v).resolve().relative_to(cache.resolve()).as_posix()
                                   for k,v in result["files"].items()}
                coverage.append(dict(key, **{k:v for k,v in result.items() if k!="band"}))
            except (OSError, ValueError, RuntimeError, ImportError) as exc:
                coverage.append(dict(key,status="NOT_EVALUATED",error=str(exc)))
    # Per-band usable pixels, not common pixel support and not science selection.
    positive = {(r["brick"],r["band"]) for r in coverage if "regions" in r
                and all(q["usable_pixels"]>0 for q in r["regions"])}
    candidates = [b["name"] for b in m["bricks"]
                  if all((b["name"],band) in positive for band in BANDS)]
    product_keys = [p["relative_path"] for p in m["products"]]
    complete = bool(product_keys) and all(inventory[k]["state"] in usable for k in product_keys)
    evaluated = bool(coverage) and all("regions" in r for r in coverage)
    status = ("INPUT_COVERAGE_EVALUATED" if complete and evaluated else "INPUT_PREFLIGHT_INCOMPLETE")
    return dict(object=obj, status=status, candidate_bricks=len(m["bricks"]),
                products=product_keys, coverage=coverage,
                positive_per_band_target_sky_bricks=candidates, selected_brick=None,
                sbf_status="NOT_EVALUATED", distance_Mpc=None, distance_measured=False,
                science_adopted=False,
                next_action=("REVIEW_COVERAGE_PSF_AND_SCENE" if complete and evaluated
                             else "RESOLVE_INPUT_BLOCKERS"))


def write_bundle(output, plan, report):
    lines = ["# DESIDERA SBF17 input handoff", "",
             "Diagnostic input acquisition and circular coverage only. No SBF distance.",
             "Attach this single ZIP to the DESIDERA ChatGPT project.",
             "", "## Cases", ""]
    for c in report["cases"]:
        lines.append(f"- {c['object']['id']} {c['object']['name']}: {c['status']}; "
                     f"{c['next_action']}; SBF NOT_EVALUATED.")
    lines += ["", "## Reproduction", "",
              "plan.json contains fixed object IDs, coordinates, radii, archive URLs and catalogue fingerprints.",
              "report.json records local FITS SHA256, WCS/coverage diagnostics, exact Git commit, timing and blockers.",
              "manifest.json fingerprints ZIP members. No original FITS, external distances or source models included.",
              "Keep the shared cache locally. Run the same plan again after resolving missing inputs.",
              "A cached file is not independently verified against remote bytes; no full joint coverage or PSF established."]
    files = {"START_HERE.md":("\n".join(lines)+"\n").encode("utf8"),
             "plan.json":encode(plan), "report.json":encode(report)}
    files["manifest.json"] = encode(dict(schema="desidera.sbf17.handoff/1",
        files=[dict(path=k,sha256=digest(v),size_bytes=len(v)) for k,v in files.items()]))
    with output.open("xb") as f:
        try:
            with zipfile.ZipFile(f,"w",compression=zipfile.ZIP_DEFLATED) as z:
                for k,v in files.items():
                    z.writestr(k,v)
        except Exception:
            f.close()
            output.unlink()
            raise


def run_plan(args):
    plan = json.loads(args.plan.read_text(encoding="utf8"))
    entries = verify_plan(plan)
    cache = args.cache.resolve(strict=True)
    if not cache.is_dir() or not args.output.parent.is_dir() or args.output.exists():
        raise ValueError("Use an existing shared cache and unused output ZIP")
    if not (1 <= args.workers <= 4 and 1 <= args.max_file_mib <= 1900
            and 0 <= args.max_new_files <= 300 and 0 < args.max_new_gib <= 100
            and 0 <= args.retries <= 3):
        raise ValueError("Invalid resource limits")
    start = time.perf_counter()
    with locked(cache):
        missing = acquisition_limits(entries,cache,args)
        print(len(entries),"unique products;",missing,"missing; download",args.download,flush=True)
        if args.download:
            with ThreadPoolExecutor(max_workers=args.workers) as pool:
                results = list(pool.map(lambda e:acquire(e,cache,True,args.max_file_mib*MIB),entries))
            results = retry_failed(entries,results,cache,args.max_file_mib*MIB,args.retries)
        else:
            results = [acquire(e,cache,False,args.max_file_mib*MIB) for e in entries]
        transfer_seconds = time.perf_counter()-start
        inv = {x["relative_path"]:x for x in results}
        cases = []
        for case in plan["cases"]:
            row = coverage_case(case,plan["settings"],cache,inv)
            cases.append(row)
            print(row["object"]["id"],row["status"],flush=True)
    complete = all(c["status"]=="INPUT_COVERAGE_EVALUATED" for c in cases)
    report = dict(status="INPUT_PREFLIGHT_DIAGNOSTIC_NOT_ADOPTED" if complete else "INPUT_PREFLIGHT_INCOMPLETE",
        science_adopted=False, distance_measured=False, distance_Mpc=None,
        plan_sha256=plan["plan_sha256"], provenance=provenance(), download_authorized=args.download,
        workers=args.workers, retries=args.retries, retry_policy="SERIAL_TRANSIENT_ONLY",
        retry_attempts=sum(r.get("retry_attempts",0) for r in results),
        max_file_mib=args.max_file_mib,
        max_new_files=args.max_new_files, max_new_gib=args.max_new_gib,
        transfer_seconds=transfer_seconds, elapsed_seconds=time.perf_counter()-start,
        requested_products=sum(len(c["products"]) for c in cases), unique_products=len(entries),
        inventory=results, cases=cases,
        limitations=["Coverage is per-band circular triage, not selected science support.",
                     "No native PSF model, sky fit, photometry, SBF profile or uncertainty.",
                     "Local SHA256 is a fingerprint, not an authoritative archive checksum.",
                     "No byte-range resume; retry missing files and reuse completed files.",
                     "No holdout cases or external distance references."])
    write_bundle(args.output,plan,report)
    print(args.output,sha(args.output),flush=True)
    return 0 if complete else 2


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__)
    sub = p.add_subparsers(dest="command", required=True)
    a = sub.add_parser("plan",help="Freeze development-case catalogue/product plan")
    a.add_argument("--ids",nargs="+",required=True)
    a.add_argument("--release",choices=("dr9","dr10","dr11"),required=True)
    a.add_argument("--region",choices=("north","south"),required=True)
    for k in ("width-arcmin","target-radius","sky-inner","sky-outer"):
        a.add_argument("--"+k,type=float,required=True)
    a.add_argument("--max-bricks",type=int,default=8)
    a.add_argument("--discover",action="store_true",help="Authorize official geometry/summary catalogue downloads")
    a.add_argument("--output",type=Path,required=True)
    a = sub.add_parser("run",help="Local inventory and coverage; download only if authorized")
    for k in ("plan","cache","output"):
        a.add_argument("--"+k,type=Path,required=True)
    a.add_argument("--download",action="store_true")
    a.add_argument("--workers",type=int,default=2)
    a.add_argument("--retries",type=int,default=2,
                   help="Serial retries per transient failed product after initial pass (0..3)")
    a.add_argument("--max-file-mib",type=int,default=512)
    a.add_argument("--max-new-files",type=int,default=32)
    a.add_argument("--max-new-gib",type=float,default=16)
    args=p.parse_args(argv)
    if args.command=="plan" and (args.output.exists() or not args.output.parent.is_dir()):
        p.error("Plan output must be unused, with existing parent")
    try:
        return discover_plan(args) if args.command=="plan" else run_plan(args)
    except (ValueError,OSError,RuntimeError,ImportError) as exc:
        p.exit(2, f"SBF17 blocked: {exc}\n")


if __name__=="__main__":
    raise SystemExit(main())
