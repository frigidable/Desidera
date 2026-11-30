"""DB02 T05b: metadata-only per-brick CCD lineage audit for BK5N.

No exposure pixels, coadd downloads, calibration adoption or independence claim.
Explicit --download-metadata is required to fetch absent original CCD tables.
"""
from __future__ import annotations

import argparse
from collections import Counter
from datetime import datetime, timezone
import itertools
import json
from pathlib import Path
import subprocess
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from accept_legacy_ccd_archives import archive_url, audit_file, download, sha256_file

TARGET = (151.167917, 68.255556)
BRICKS = ("1508p682", "1515p682")
RELEASES = ("dr11", "dr9")
REGION = "north"
DOWNLOAD_SHA = "ce551fbcfde3a3ad8008e9ec6c1f8b9f769151dd26c18cbf69c17a2e6898ebcc"
# Preserve exact raw metadata, not inferred file URLs or calibrations.
RELEVANT = ("image_filename", "image_hdu", "expnum", "camera", "ccdname", "filter",
            "mjd_obs", "exptime", "fwhm", "ccd_fwhm", "seeing", "ccdskycounts",
            "ccdzpt", "zpt", "ccdphrms", "ccdnphotom", "ccd_cuts", "ccdrarms",
            "ccddecrms", "ccdraoff", "ccddecoff", "skyver", "skyplver", "skyplprocid",
            "psfver", "psfplver", "psfplprocid", "plver", "plprocid", "procdate",
            "co_sky", "sig1", "galdepth", "psfdepth", "airmass",
            "brick_x0", "brick_x1", "brick_y0", "brick_y1",
            "ra", "dec", "crval1", "crval2", "crpix1", "crpix2",
            "cd1_1", "cd1_2", "cd2_1", "cd2_2", "width", "height")


def scalar(v):
    if np.ma.is_masked(v):
        return None
    if isinstance(v, np.ndarray):
        return [scalar(a) for a in v] if v.ndim else scalar(v.item())
    if isinstance(v, (bytes, np.bytes_)):
        return v.decode("ascii", errors="backslashreplace").strip()
    if isinstance(v, np.generic):
        return scalar(v.item())
    if isinstance(v, float):
        return v if np.isfinite(v) else None
    if v is None or isinstance(v, (str, bool, int)):
        return v.strip() if isinstance(v, str) else v
    return str(v)


def key(row):
    return (str(row["camera"]).lower(), str(int(row["expnum"])),
            str(row["ccdname"]).upper(), str(row["filter"]).lower())


def comparison(a, b):
    left = {key(v): v for v in a}
    right = {key(v): v for v in b}
    if len(left) != len(a) or len(right) != len(b):
        raise ValueError("Duplicate physical CCD identities")
    common = sorted(left.keys() & right.keys())
    ea, eb = {k[:2] for k in left}, {k[:2] for k in right}
    changes = {}
    for field in RELEVANT:
        paired = [(k, left[k][field], right[k][field]) for k in common
                  if field in left[k] and field in right[k]
                  and left[k][field] is not None and right[k][field] is not None]
        if paired:
            changes[field] = dict(comparable=len(paired),
                                  changed=sum(x != y for _, x, y in paired),
                                  differences=[dict(identity=k, left=x, right=y)
                                               for k, x, y in paired if x != y])
    return dict(shared_ccds=common, left_only=sorted(left.keys()-right.keys()),
                right_only=sorted(right.keys()-left.keys()),
                shared_exposures=sorted(ea & eb),
                left_only_exposures=sorted(ea-eb), right_only_exposures=sorted(eb-ea),
                metadata_comparison=changes, independence_certified=False)


def extract(path, release, brick, root):
    initial = sha256_file(path)
    meta, identities = audit_file(path, release=release, region=REGION, brick=brick,
                                  source_url=archive_url(release, REGION, brick))
    with fits.open(path, mode="readonly", memmap=False) as hdul:
        table = hdul[meta["fits_hdu"]]
        columns = {n.lower(): n for n in table.columns.names}
        rows = [{n: scalar(row[actual]) for n, actual in columns.items()
                 if n in RELEVANT} for row in table.data]
        units = {n.lower(): str(table.columns[n].unit) if table.columns[n].unit else None
                 for n in table.columns.names}
    if sorted(key(v) for v in rows) != sorted(identities):
        raise ValueError("Independent metadata rows disagree with accepted identities")
    if sha256_file(path) != initial or meta["sha256"] != initial:
        raise RuntimeError("CCD table changed during audit")
    meta.update(relative_path=path.relative_to(root).as_posix(), column_units=units,
                missing_optional_fields=[n for n in RELEVANT if n not in columns],
                rows=rows, band_counts=dict(Counter(v["filter"] for v in rows)))
    return meta


def dr11_geometry(meta, root, brick):
    # Only DR11, using the existing DR11 native coadd WCS. Rectangles are
    # catalogue bounding boxes, NOT an exact CCD footprint or NEXP prediction.
    file = root / "dr11" / REGION / "coadd" / brick[:3] / brick / (
        f"legacysurvey-{brick}-image-g.fits.fz")
    with fits.open(file, mode="readonly", memmap=False) as hdul:
        w = WCS(hdul[1].header).celestial
        x, y = map(float, w.all_world2pix(*TARGET, 0))
        scale = np.sqrt(abs(np.linalg.det(w.pixel_scale_matrix))) * 3600.
    if not np.isfinite([x, y, scale]).all() or scale <= 0:
        raise ValueError("Invalid native WCS")
    res = []
    for row in meta["rows"]:
        a, b, c, d = (row[k] for k in ("brick_x0", "brick_x1", "brick_y0", "brick_y1"))
        # Euclidean point-to-rectangle distance in native projected pixels.
        dist = float(np.hypot(max(a-x, x-b, 0.), max(c-y, y-d, 0.))*scale)
        res.append(dict(identity=key(row), bounds_xyxy=[a,c,b,d],
                        rectangle_contains_anchor=bool(a <= x < b and c <= y < d),
                        rectangle_distance_arcsec=dist,
                        candidate_intersects_75arcsec_circle=bool(dist <= 75.)))
    return dict(target_xy_pix=[x,y], local_projected_pixel_scale_arcsec=float(scale),
                anchor_in_brick=bool(0 <= x < 3600 and 0 <= y < 3600),
                interpretation="Rectangle-only triage; not detector-pixel coverage or calibrated contribution.",
                rows=res)


def self_test():
    a=dict(camera="mosaic",expnum=123,ccdname="CCD1",filter="z",skyver="old")
    b=dict(a, skyver="new")
    c=dict(a,expnum=124)
    v=comparison([a],[b,c])
    assert len(v["shared_ccds"])==1 and len(v["right_only"])==1
    assert v["metadata_comparison"]["skyver"]["changed"]==1
    assert scalar(np.float64(np.nan)) is None
    assert scalar(np.array([1,2]))==[1,2]


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--download-report", type=Path, required=True)
    p.add_argument("--download-metadata", action="store_true")
    args=p.parse_args()
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    if git("status","--porcelain"):
        raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    if sha256_file(args.download_report)!=DOWNLOAD_SHA:
        raise ValueError("Frozen BK5N original receipt differs")
    prior=json.loads(args.download_report.read_text(encoding="utf-8-sig"))
    entries={v["relative_path"]:v for v in prior["results"]}
    if len(entries)!=22 or len(prior["results"])!=22 or not prior["complete"]:
        raise ValueError("Unexpected original receipt")
    def verify_originals():
        for rel,v in entries.items():
            f=root/rel
            if (v["state"]!="DOWNLOADED" or f.stat().st_size!=v["size_bytes"]
                or sha256_file(f)!=v["sha256"]):
                raise ValueError("Frozen original differs: "+rel)
    verify_originals()
    self_test()
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
             target=TARGET,git_commit=commit,git_dirty=False,
             parent_sha256={"download":DOWNLOAD_SHA},metadata_only=True,
             independence_certified=False,transfer_calibrated=False,
             metadata_download_authorized=args.download_metadata,
             samples={},failures={},comparisons={},dr11_rectangle_triage={})
    for release,brick in itertools.product(RELEASES,BRICKS):
        ident=release+"/"+brick
        url=archive_url(release,REGION,brick)
        dest=root/release/REGION/"coadd"/brick[:3]/brick/f"legacysurvey-{brick}-ccds.fits"
        try:
            if not dest.is_file():
                if not args.download_metadata:
                    raise FileNotFoundError("Metadata not local; explicit --download-metadata required")
                if dest.exists() or dest.is_symlink():
                    raise ValueError("Refuse to replace an existing path")
                download(url,dest)
            if dest.is_symlink():
                raise ValueError("Refuse symlink metadata")
            meta=extract(dest,release,brick,root)
            if release=="dr11":
                out["dr11_rectangle_triage"][ident]=dr11_geometry(meta,root,brick)
            out["samples"][ident]=meta
            print(ident,meta["row_count"],meta["band_counts"],flush=True)
        except Exception as exc:
            out["failures"][ident]=dict(error=type(exc).__name__,message=str(exc),url=url)
            print("BLOCKED",ident,exc,flush=True)
    for (a,ma),(b,mb) in itertools.combinations(out["samples"].items(),2):
        out["comparisons"][a+"__"+b]=comparison(ma["rows"],mb["rows"])
    verify_originals()
    for v in out["samples"].values():
        if sha256_file(root/v["relative_path"])!=v["sha256"]:
            raise RuntimeError("Metadata changed after audit")
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:
        raise RuntimeError("Checkout changed")
    out.update(originals_unchanged=True,synthetic_self_test_pass=True,
               metadata_audit_complete=len(out["samples"])==4 and not out["failures"])
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-ccd-lineage-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:
        json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0 if out["metadata_audit_complete"] else 2


if __name__=="__main__":
    raise SystemExit(main())
