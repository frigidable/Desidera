"""Explicit opt-in acquisition of the original r CCD products, no reduction.

Archive matches must have an exact filename in the returned metadata and
one unique MD5. A successful download does not establish DR11 calibration
closure. Existing bytes are never overwritten.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import re
import zipfile

STEM = "ksb_170203_024901"
NAMES = {k: f"{STEM}_{k}_r_ls9.fits.fz" for k in ("ooi", "oow", "ood")}
CCD_SHA = "461f78b3f1251689e0131ed508379dc14243d1816b6986955634eee35dd10345"
ANCHOR = (96.06744214860878, 77.96874953551217)
ARCHIVE = "https://astroarchive.noirlab.edu"


def digest(path, algorithm="sha256"):
    h = hashlib.new(algorithm)
    with path.open("rb") as f:
        for chunk in iter(lambda: f.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def exact_candidates(rows, name):
    matches = {}
    for r in rows:
        if not any(str(r.get(k, "")).rsplit("/", 1)[-1] == name
                   for k in ("archive_filename", "original_filename")):
            continue
        md5 = str(r.get("md5sum", "")).lower()
        if re.fullmatch(r"[0-9a-f]{32}", md5):
            matches[md5] = r
    return matches


def parse_archive_response(payload, fields):
    """Accept documented header-plus-rows format, with qualified or legacy keys."""
    if (not isinstance(payload, list) or not payload or
            not isinstance(payload[0], dict) or
            not isinstance(payload[0].get("HEADER"), dict)):
        raise ValueError("Unexpected NOIRLab response (missing HEADER)")
    header = payload[0]["HEADER"]
    names = {}
    for field in fields:
        keys = [k for k in (field, "file:" + field) if k in header]
        if not keys:
            raise ValueError("Missing NOIRLab header field: " + field)
        if len(keys) == 2 and header[keys[0]] != header[keys[1]]:
            raise ValueError("Conflicting NOIRLab header aliases: " + field)
        names[field] = keys
    rows = []
    for row in payload[1:]:
        if not isinstance(row, dict):
            raise ValueError("Malformed NOIRLab data row")
        normalized = {}
        for field, keys in names.items():
            if any(k not in row for k in keys):
                raise ValueError("Missing NOIRLab row field: " + field)
            if len(keys) == 2 and row[keys[0]] != row[keys[1]]:
                raise ValueError("Conflicting NOIRLab row aliases: " + field)
            normalized[field] = row[keys[0]]
        rows.append(normalized)
    return rows


def query_archive(spec, entry, *, limit=100):
    """Use the documented REST interface, not astroquery's optional wrapper."""
    import requests
    endpoints = (
        ("/api/adv_search/find/", {"rectype": "file", "limit": limit}),
        ("/api/adv_search/fasearch/", {"limit": limit}),
    )
    entry["http_attempts"] = []
    for suffix, params in endpoints:
        attempt = {"endpoint": ARCHIVE + suffix, "params": params}
        entry["http_attempts"].append(attempt)
        r = requests.post(ARCHIVE + suffix, params=params, json=spec,
                          timeout=(20, 120))
        attempt.update(http_status=r.status_code, response_url=r.url)
        # Retry only if the endpoint itself is unsupported, not arbitrary
        # query errors or server failures.
        if r.status_code in (404, 405, 410) and suffix == endpoints[0][0]:
            attempt["response_excerpt"] = r.text[:2000]
            continue
        if not r.ok:
            attempt["response_excerpt"] = r.text[:2000]
        r.raise_for_status()
        payload = r.json()
        attempt["response"] = payload
        return parse_archive_response(payload, spec["outfields"])
    raise ValueError("No supported NOIRLab search endpoint")


def inspect(path):
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    with fits.open(path, memmap=False) as hdus:
        hdus.verify("exception")
        if len(hdus) <= 3:
            raise ValueError("Missing original HDU 3")
        h = hdus[3]
        a = h.data
        if a is None or a.shape != (4096, 4032):
            raise ValueError("Unexpected CCD3 raster shape")
        if h.header.get("EXTNAME", "").strip().upper() != "CCD3":
            raise ValueError("HDU 3 not identified as CCD3")
        w = WCS(h.header).celestial
        x, y = w.world_to_pixel(SkyCoord(*ANCHOR, unit="deg"))
        if not (0 <= x < a.shape[1] and 0 <= y < a.shape[0]):
            raise ValueError("Target not contained in CCD3 WCS")
        keys = ("EXTNAME", "BUNIT", "EXPTIME", "EXPNUM", "FILTER", "PLVER",
                "PLPROCID", "PROCDATE", "GAIN", "RDNOISE", "DATE-OBS")
        headers = {k: {"primary": hdus[0].header.get(k),
                       "ccd": h.header.get(k)} for k in keys}
        return dict(shape=list(a.shape), dtype=str(a.dtype),
                    finite_fraction=float(np.isfinite(a).mean()),
                    positive_fraction=float((a > 0).mean()),
                    target_xy=[float(x), float(y)], headers=headers,
                    wcs_header=w.to_header(relax=True).tostring(sep="\n"),
                    sha256=digest(path), bytes=path.stat().st_size)


def download(url, path, md5):
    import requests
    # Only our newly created incomplete file is removed on failure.
    created = False
    try:
        with requests.get(url, stream=True, timeout=(20, 180)) as r:
            r.raise_for_status()
            h = hashlib.md5()
            count = 0
            with path.open("xb") as out:
                created = True
                for chunk in r.iter_content(1024*1024):
                    count += len(chunk)
                    if count > 1024**3:
                        raise ValueError("Download exceeds 1 GiB safety bound")
                    h.update(chunk)
                    out.write(chunk)
            if h.hexdigest() != md5:
                raise ValueError("NOIRLab MD5 mismatch")
    except Exception:
        if created:
            path.unlink()
        raise


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--evidence", required=True, type=Path)
    p.add_argument("--data-root", required=True, type=Path)
    p.add_argument("--output", required=True, type=Path)
    p.add_argument("--download", action="store_true",
                   help="Fetch only unique exact-name archive matches")
    args = p.parse_args()
    if args.output.exists() or not args.output.parent.is_dir() or not args.data_root.is_dir():
        p.error("Use an existing data root and a new output in an existing directory")
    import numpy as np
    from astropy.io import fits
    with zipfile.ZipFile(args.evidence) as z:
        raw = z.read("dr11_north_ccds.fits")
    if hashlib.sha256(raw).hexdigest() != CCD_SHA:
        raise ValueError("Original CCD table digest mismatch")
    with fits.open(io.BytesIO(raw)) as hdus:
        t = hdus[1].data
        selected = t[(t["expnum"] == 77870035) &
                     (np.char.strip(t["ccdname"]) == "CCD3") &
                     (np.char.strip(t["filter"]) == "r")]
        if len(selected) != 1:
            raise ValueError("Expected unique frozen CCD row")
        row = selected[0]
        if str(row["image_filename"]).strip().rsplit("/", 1)[-1] != NAMES["ooi"] or int(row["image_hdu"]) != 3:
            raise ValueError("Unexpected CCD filename or HDU")
        fields = ("image_filename", "image_hdu", "camera", "expnum", "ccdname",
                  "filter", "exptime", "fwhm", "ccdzpt", "sig1", "plver",
                  "plprocid", "procdate", "skyver", "psfver", "co_sky",
                  "ccdraoff", "ccddecoff")
        evidence = {k: row[k].item() if isinstance(row[k], np.generic)
                    else row[k] for k in fields}
    report = dict(schema="desidera.ngc2146sat-ccd-acquisition/2",
                  metadata_client="NOIRLAB_DIRECT_REST",
                  status="NOT_REVIEWED", science_adopted=False,
                  distance_measured=False, covariance_calibrated=False,
                  frozen_ccd_sha256=CCD_SHA, ccd=evidence, queries=[],
                  products={}, calibration_root=
                  "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr11/calib/",
                  calibration_products_verified=False)
    rows = []
    for field in ("archive_filename", "original_filename"):
        spec = {"outfields": ["md5sum", "archive_filename", "original_filename",
                              "instrument", "proc_type"],
                "search": [[field, STEM, "contains"]]}
        entry = dict(spec=spec)
        report["queries"].append(entry)
        try:
            rr = query_archive(spec, entry, limit=100)
            entry.update(status="RETURNED", rows=rr, limit_reached=len(rr)>=100)
            rows.extend(rr)
        except Exception as e:
            entry.update(status="ERROR", error=str(e)[:2000])
    for kind, name in NAMES.items():
        candidates = exact_candidates(rows, name)
        out = report["products"][kind] = dict(
            filename=name, candidates=candidates, status="UNRESOLVED")
        try:
            if any(q["status"] != "RETURNED" or q.get("limit_reached")
                   for q in report["queries"]):
                out["status"] = "SEARCH_INCOMPLETE"
                continue
            if len(candidates) != 1:
                out["status"] = "NO_UNIQUE_EXACT_MATCH"
                continue
            md5 = next(iter(candidates))
            url = f"{ARCHIVE}/api/retrieve/{md5}/"
            path = args.data_root/name
            out.update(url=url, md5=md5, path=str(path))
            if not path.exists() and args.download:
                print("Downloading", name, flush=True)
                download(url, path, md5)
            if not path.exists():
                out["status"] = "EXACT_METADATA_MATCH_NOT_DOWNLOADED"
                continue
            if digest(path, "md5") != md5:
                raise ValueError("Existing file does not match archive MD5; left intact")
            out.update(status="FITS_RECEIVED_NOT_SCIENCE_VALIDATED",
                       inspection=inspect(path))
        except Exception as e:
            out.update(status="ERROR", error=str(e)[:2000])
    report["status"] = "REVIEW_REQUIRED"
    with args.output.open("x", encoding="utf-8") as f:
        json.dump(report, f, indent=2, ensure_ascii=False, allow_nan=False)
    print(args.output)
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
