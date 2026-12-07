"""SBF-04D: export source-complete native BK5N cutouts, read-only.

Reuses the exact SBF01 sky/target footprints, but does NOT apply their
source masks to the science pixels. Original Tractor tables are copied
without selecting flux or morphology. This is an input receipt, not a
completeness measurement, contamination correction or SBF distance.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile

import numpy as np

from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import tractor_catalog_location

PARENT_SHA = "aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8"
DOWNLOAD_SHA = "ce551fbcfde3a3ad8008e9ec6c1f8b9f769151dd26c18cbf69c17a2e6898ebcc"
BRICKS = ("1508p682", "1515p682")
BANDS = ("g", "r")
MAX_CROP_PIXELS = 8_000_000

# SBF01 archive names are a separate contract from NativeBandFrame attributes.
PARENT_PIXEL_KEYS = {
    "image_nMgy": "image_nMgy",
    "invvar_nMgy2": "ivar_nMgy2",
    "nexp": "nexp",
}


def verify_parent_pixel_values(arrays, old, prefix, safe):
    """Compare the exact archived samples, including the IVAR name translation."""
    for native_key, archived_key in PARENT_PIXEL_KEYS.items():
        parent_key = prefix + archived_key
        original = np.asarray(arrays[native_key])
        archived = old[parent_key]
        if original.shape != safe.shape or archived.shape != safe.shape:
            raise ValueError("Pixel shape differs: " + parent_key)
        np.testing.assert_array_equal(original[safe], archived[safe],
                                      err_msg="SBF01 pixel mismatch: " + parent_key)


def validate_parent_inventory(old, pieces):
    """Fail before exporting if any required SBF01 array name is absent."""
    required = {"target_group_labels", "target_common_support",
                "target_catalogue_stratum"}
    for v in pieces:
        prefix = v["prefix"]
        required.update(prefix + k for k in PARENT_PIXEL_KEYS.values())
        suffixes = ("valid", "maskbits") if v["role"] == "target" else (
            "safe", "fit_group_labels")
        required.update(prefix + k for k in suffixes)
    missing = required - set(old.files)
    if missing:
        raise ValueError("Missing SBF01 arrays: " + ", ".join(sorted(missing)))


def sha(path):
    h = hashlib.sha256()
    with Path(path).open("rb") as f:
        for block in iter(lambda: f.read(4 * 1024 * 1024), b""):
            h.update(block)
    return h.hexdigest()


def crop_bounds(full_wcs, full_shape, crop_wcs, shape):
    """Require a native integer translation, never a resampling."""
    ny, nx = map(int, shape)
    if min(ny, nx) < 1:
        raise ValueError("Empty footprint")
    x, y = np.meshgrid([0., (nx-1)/2, nx-1.], [0., (ny-1)/2, ny-1.])
    a, b = full_wcs.all_world2pix(*crop_wcs.all_pix2world(x, y, 0), 0)
    x0, y0 = int(round(float(a[0, 0]))), int(round(float(b[0, 0])))
    np.testing.assert_allclose(a, x+x0, rtol=0, atol=1e-5)
    np.testing.assert_allclose(b, y+y0, rtol=0, atol=1e-5)
    if x0 < 0 or y0 < 0 or x0+nx > full_shape[1] or y0+ny > full_shape[0]:
        raise ValueError("Footprint outside original frame")
    return x0, y0, x0+nx, y0+ny


def verify_originals(root, entries):
    if len(entries) != 22:
        raise ValueError("Unexpected original-file census")
    for rel, row in entries.items():
        path = (root / rel).resolve(strict=True)
        path.relative_to(root)
        if row["state"] != "DOWNLOADED" or sha(path) != row["sha256"]:
            raise ValueError("Original differs: " + rel)


def main():
    from astropy.io import fits
    from astropy.wcs import WCS

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--sbf-inputs", type=Path, required=True)
    p.add_argument("--download-report", type=Path, required=True)
    args = p.parse_args()
    root = args.directory.resolve(strict=True)
    repo = Path(__file__).resolve().parents[1]

    def git(*argv):
        return subprocess.check_output(["git", "-C", str(repo), *argv], text=True).strip()

    if git("status", "--porcelain"):
        raise ValueError("Clean checkout required")
    head = git("rev-parse", "HEAD")
    if sha(args.sbf_inputs) != PARENT_SHA or sha(args.download_report) != DOWNLOAD_SHA:
        raise ValueError("Frozen SBF01/download receipt identity differs")
    receipt = json.loads(args.download_report.read_text(encoding="utf-8-sig"))
    entries = {e["relative_path"]: e for e in receipt["results"]}
    if len(receipt["results"]) != len(entries):
        raise ValueError("Duplicate original paths")
    verify_originals(root, entries)
    with zipfile.ZipFile(args.sbf_inputs) as parent:
        manifest = json.loads(parent.read("manifest.json"))
        raw = parent.read("result.json")
        data = parent.read("arrays.npz")
    for name, value in (("result.json", raw), ("arrays.npz", data)):
        if hashlib.sha256(value).hexdigest() != manifest["files_sha256"][name]:
            raise ValueError("SBF01 member differs: " + name)
    previous = json.loads(raw)
    if previous["status"] != "INPUT_DIAGNOSTIC_NOT_ADOPTED" or previous["science_adopted"]:
        raise ValueError("Unexpected SBF01 status")

    pieces = []
    for band in BANDS:
        pieces.append(dict(previous["target"][band], prefix="target_"+band+"_",
                           band=band, brick=BRICKS[0], role="target"))
    for item in previous["sky_pieces"]:
        pieces.append(dict(item, role="control"))
    expected = {(b, k, "control") for b in BANDS for k in BRICKS}
    expected |= {(b, BRICKS[0], "target") for b in BANDS}
    if len(pieces) != 6 or {(v["band"], v["brick"], v["role"]) for v in pieces} != expected:
        raise ValueError("Unexpected footprint inventory")
    if sum(int(np.prod(v["shape"])) for v in pieces) > MAX_CROP_PIXELS:
        raise ValueError("Crop budget exceeded")

    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    output = root / ("bk5n-sbf04d-source-inputs-" + stamp + ".zip")
    temporary = output.with_suffix(".zip.part")
    file_hashes = {}
    rows, cats = [], []
    try:
        with np.load(io.BytesIO(data), allow_pickle=False) as old, zipfile.ZipFile(
                temporary, "x", compression=zipfile.ZIP_STORED, allowZip64=True) as out:
            validate_parent_inventory(old, pieces)

            def put(name, payload):
                out.writestr(name, payload)
                file_hashes[name] = hashlib.sha256(payload).hexdigest()

            for brick in BRICKS:
                path, _ = tractor_catalog_location(root, release="dr11", region="north", brick=brick)
                rel = path.relative_to(root).as_posix()
                digest = entries[rel]["sha256"]
                if sha(path) != digest:
                    raise ValueError("Tractor identity differs")
                with fits.open(path, memmap=True) as h:
                    table = next(v for v in h if isinstance(v, fits.BinTableHDU))
                    cols = {v.upper() for v in table.columns.names}
                    required = {"BRICK_PRIMARY", "RA", "DEC", "TYPE", "OBJID",
                                "REF_CAT", "REF_ID", "FLUX_G", "FLUX_R",
                                "FLUX_IVAR_G", "FLUX_IVAR_R"}
                    if not required <= cols:
                        raise ValueError("Tractor columns missing: " + str(required-cols))
                    count = int(table.header["NAXIS2"])
                name = "tractor-" + brick + ".fits"
                out.write(path, name)
                file_hashes[name] = digest
                cats.append(dict(brick=brick, member=name, rows=count, sha256=digest,
                                 all_rows_preserved=True, columns=sorted(cols)))
                for band in BANDS:
                    f = load_native_legacy_quartet(root, release="dr11", region="north",
                                                   brick=brick, band=band)
                    for k, digest in f.source_evidence["local_hashes"].items():
                        rel = Path(f.source_evidence["files"][k]).relative_to(root).as_posix()
                        if digest != entries[rel]["sha256"]:
                            raise ValueError("Quartet identity differs: " + rel)
                    for v in pieces:
                        if (v["band"], v["brick"]) != (band, brick):
                            continue
                        prefix = v["prefix"]
                        cw = WCS(fits.Header.fromstring(v["wcs_header"], sep="\n")).celestial
                        x0, y0, x1, y1 = crop_bounds(f.wcs, f.shape, cw, v["shape"])
                        sl = np.s_[y0:y1, x0:x1]
                        is_target = v["role"] == "target"
                        safe = old[prefix + ("valid" if is_target else "safe")]
                        if safe.shape != tuple(v["shape"]) or safe.dtype.kind != "b":
                            raise ValueError("Invalid archived support")
                        if np.any(safe & ~f.valid[sl]):
                            raise ValueError("Archived safe support is no longer valid")
                        if is_target:
                            np.testing.assert_array_equal(safe, f.valid[sl])
                            np.testing.assert_array_equal(old[prefix+"maskbits"], f.maskbits[sl])
                        arrays = {k: np.asarray(getattr(f, k)[sl]) for k in
                                  ("image_nMgy", "invvar_nMgy2", "nexp", "maskbits", "valid")}
                        verify_parent_pixel_values(arrays, old, prefix, safe)
                        arrays["prior_safe"] = safe
                        arrays["owned"] = ~f.mask_reasons["NPRIMARY"][sl]
                        if is_target:
                            arrays["prior_fit_groups"] = old["target_group_labels"]
                            arrays["prior_common_support"] = old["target_common_support"]
                            arrays["prior_catalogue_stratum"] = old["target_catalogue_stratum"]
                        else:
                            arrays["prior_fit_groups"] = old[prefix+"fit_group_labels"]
                        for key, reason in f.mask_reasons.items():
                            arrays["reason_"+key] = reason[sl]
                        # The original arrays are NOT zeroed outside science masks.
                        # Nonfinite/invalid values remain explicitly flagged.
                        buf = io.BytesIO()
                        np.savez_compressed(buf, **arrays)
                        member = prefix.rstrip("_") + ".npz"
                        put(member, buf.getvalue())
                        rows.append(dict(member=member, band=band, brick=brick, role=v["role"],
                            shape=list(v["shape"]), window_xyxy=[x0,y0,x1,y1],
                            wcs_header=v["wcs_header"], pixel_area_arcsec2=f.local_pixel_area_arcsec2,
                            parent_grid=f.native_grid_fingerprint, prior_safe_pixels=int(safe.sum()),
                            valid_owned_pixels=int((arrays["valid"] & arrays["owned"]).sum()),
                            source_hashes=dict(f.source_evidence["local_hashes"])))
                        del arrays, buf
                    del f
            verify_originals(root, entries)
            summary = dict(schema="desidera.sbf04d-source-inputs/1",
                status="SOURCE_INPUTS_NOT_ADOPTED", git_commit=head, parent_sha256=PARENT_SHA,
                download_sha256=DOWNLOAD_SHA, originals_unchanged=True, pieces=rows, catalogues=cats,
                science_adopted=False, distance_measured=False, completeness_measured=False,
                contamination_measured=False, independent_exposures=False,
                image_policy="ORIGINAL_NATIVE_VALUES_NO_SOURCE_MASK_NO_ZERO_FILL",
                catalogue_policy="FULL_TABLES_RETAIN_BRICK_PRIMARY_AND_NONPRIMARY",
                limitations=["Overlapping footprints/coadds are not independent.",
                             "Use ownership and disjoint control support before number counts.",
                             "Validity is not membership classification; source masks are not applied.",
                             "No selection completeness, false-positive correction or LF fit."])
            put("result.json", json.dumps(summary, indent=2, allow_nan=False).encode("utf-8"))
            out.writestr("manifest.json", json.dumps(dict(files_sha256=file_hashes,
                schema="desidera.sbf04d-source-manifest/1"), indent=2))
        with zipfile.ZipFile(temporary) as check:
            if check.testzip() is not None:
                raise ValueError("Output CRC check failed")
        temporary.rename(output)
    except BaseException:
        temporary.unlink(missing_ok=True)
        raise
    print("BK5N_SBF04D_RESULT " + json.dumps(dict(archive=str(output), sha256=sha(output),
          pieces=len(rows), catalogues=len(cats), status=summary["status"],
          originals_unchanged=True, distance_measured=False)), flush=True)


if __name__ == "__main__":
    main()
