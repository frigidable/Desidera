"""CORE-01a: read-only observation evidence, not a photometry executor.

Reuse NativeBandFrame and CCDIdentity; do not extend the persisted dataset
index yet. The initial CCD adapter is deliberately limited to Mosaic-3 z
InstCal ls9 products. Archive identity, FITS integrity, WCS sampling, pixel
screening, method eligibility and science adoption are distinct.
"""
from __future__ import annotations

from dataclasses import dataclass
from hashlib import sha256, md5
import json
import math
from pathlib import Path
import re

import numpy as np

from .contracts import NativeBandFrame
from lsbpipe.surveys.observation_lineage import CCDIdentity

SCHEMA = "desidera.observation-evidence/1"
_ROLES = {"ooi": "image", "oow": "wtmap", "ood": "dqmask"}
_HEX = {32: re.compile(r"[0-9a-f]{32}"), 64: re.compile(r"[0-9a-f]{64}")}


def _hex(value, n):
    if not isinstance(value, str) or not _HEX[n].fullmatch(value):
        raise ValueError(f"Expected lowercase {n}-character digest")
    return value


def evidence_key(record):
    """Deterministic key of evidence/configuration, not a signature."""
    return sha256(json.dumps(record, sort_keys=True, separators=(",", ":"),
                             allow_nan=False).encode("utf-8")).hexdigest()


@dataclass(frozen=True)
class CCDProductSpec:
    role: str
    path: Path
    local_sha256: str
    archive_md5: str
    hdu: int
    forensic_only: bool = False

    def __post_init__(self):
        if self.role not in _ROLES or type(self.hdu) is not int or self.hdu <= 0:
            raise ValueError("Invalid CCD product role or HDU")
        if type(self.forensic_only) is not bool:
            raise ValueError("Explicit forensic flag required")
        _hex(self.local_sha256, 64)
        _hex(self.archive_md5, 32)
        object.__setattr__(self, "path", Path(self.path))


@dataclass(frozen=True)
class MosaicLS9Spec:
    identity: CCDIdentity
    plver: str
    plprocid: str
    shape: tuple[int, int]
    exptime: float
    ccdzpt: float

    def __post_init__(self):
        if (not isinstance(self.identity, CCDIdentity) or self.identity.instrument != "mosaic"
                or self.identity.archive != "legacy_surveys"):
            raise ValueError("Only explicit Legacy Mosaic identities supported")
        if not self.plver or not self.plprocid:
            raise ValueError("Processing identifiers required")
        shape = tuple(self.shape)
        if len(shape) != 2 or any(type(x) is not int or x <= 0 for x in shape):
            raise ValueError("Invalid expected CCD shape")
        object.__setattr__(self, "shape", shape)
        if not math.isfinite(self.exptime) or self.exptime <= 0 or not math.isfinite(self.ccdzpt):
            raise ValueError("Invalid exposure time or conditional zeropoint")


def _hashes(path):
    if path.is_symlink() or not path.is_file():
        raise ValueError("Missing or symlinked input")
    a, b = sha256(), md5(usedforsecurity=False)
    before = path.stat()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            a.update(chunk)
            b.update(chunk)
    after = path.stat()
    if (before.st_size, before.st_mtime_ns) != (after.st_size, after.st_mtime_ns):
        raise RuntimeError("Input changed during hashing")
    return dict(sha256=a.hexdigest(), md5=b.hexdigest(), size_bytes=after.st_size)


def _sample_wcs(header, shape):
    from astropy.wcs import WCS
    w = WCS(header).celestial
    if not w.has_celestial or w.wcs.lng != 0 or w.wcs.lat != 1:
        raise ValueError("Expected RA/Dec celestial WCS")
    ny, nx = shape
    x, y = np.meshgrid(np.linspace(0, nx-1, 5), np.linspace(0, ny-1, 5))
    ra, dec = w.all_pix2world(x.ravel(), y.ravel(), 0)
    rx, ry = w.all_world2pix(ra, dec, 0)
    err = np.hypot(rx-x.ravel(), ry-y.ravel())
    if not np.isfinite([ra, dec, err]).all() or err.max() > .001:
        raise ValueError("Invalid WCS roundtrip")
    return np.column_stack((ra, dec)), float(err.max())


def _read_product(spec, expected):
    """Return audit record and temporary arrays only after verified identity."""
    rec = dict(role=spec.role, hdu=spec.hdu, expected_local_sha256=spec.local_sha256,
               expected_archive_md5=spec.archive_md5, status="BLOCKED",
               fits_status="NOT_READ", archive_status="UNKNOWN", reasons=[])
    from astropy.io.fits.verify import VerifyError
    from astropy.wcs import NoConvergence, WcsError
    try:
        actual = _hashes(spec.path)
        rec["actual"] = actual
        if actual["sha256"] != spec.local_sha256:
            rec["reasons"].append("LOCAL_SHA256_MISMATCH")
        rec["archive_status"] = ("MATCH" if actual["md5"] == spec.archive_md5
                                 else "MISMATCH")
        if rec["archive_status"] == "MISMATCH":
            rec["reasons"].append("ARCHIVE_MD5_MISMATCH")
        if spec.forensic_only or spec.path.name.endswith(".quarantine"):
            rec["reasons"].append("FORENSIC_ONLY")
        if rec["reasons"]:
            return rec, None, None
        from astropy.io import fits
        with fits.open(spec.path, mode="readonly", memmap=True,
                       disable_image_compression=True, lazy_load_hdus=False) as hdus:
            hdus.verify("exception")
            checks = [[int(h.verify_checksum()), int(h.verify_datasum())] for h in hdus]
        rec["on_disk_checksum_datasum"] = checks
        if any(c != [1, 1] for c in checks):
            raise ValueError("Embedded CHECKSUM/DATASUM absent or invalid")
        rec["fits_status"] = "EMBEDDED_CHECKSUMS_VERIFIED"
        with fits.open(spec.path, mode="readonly", memmap=False) as hdus:
            if spec.hdu >= len(hdus):
                raise ValueError("Requested image HDU absent")
            ph = hdus[0].header
            h = hdus[spec.hdu]
            eh = h.header
            for key, value in (("EXPNUM", expected.identity.exposure_id),
                               ("PLVER", expected.plver), ("PLPROCID", expected.plprocid),
                               ("PRODTYPE", _ROLES[spec.role])):
                if str(ph.get(key, "")).strip() != value:
                    raise ValueError("Header mismatch: " + key)
                if key in eh and str(eh[key]).strip() != value:
                    raise ValueError("Selected HDU header mismatch: " + key)
            for key in ("CCDNAME", "EXTNAME"):
                if str(eh.get(key, "")).strip().upper() != expected.identity.detector_id:
                    raise ValueError("Detector mismatch: " + key)
            if str(ph.get("PROCTYPE", "")).strip().lower() != "instcal":
                raise ValueError("Not InstCal")
            if str(ph.get("FILTER", "")).strip() != "zd DECam k1038":
                raise ValueError("Unsupported native passband")
            t = float(ph["EXPTIME"])
            if not math.isfinite(t) or abs(t-expected.exptime) > .001:
                raise ValueError("Exposure time mismatch")
            if spec.role == "ooi" and str(ph.get("BUNIT", "")).strip() != "counts/s":
                raise ValueError("Unsupported OOI units; no implicit exposure-time scaling")
            if spec.role == "ooi" and "BUNIT" in eh and str(eh["BUNIT"]).strip() != "counts/s":
                raise ValueError("Selected image BUNIT disagrees")
            data = np.asarray(h.data)
            if data.shape != expected.shape or data.dtype.kind not in "iuf":
                raise ValueError("Unexpected raster shape or dtype")
            if spec.role == "ood" and (data.dtype.kind not in "iu" or np.any(data < 0)):
                raise ValueError("OOD must contain nonnegative integer codes")
            world, error = _sample_wcs(eh, data.shape)
            rec.update(shape=list(data.shape), dtype=str(data.dtype),
                       observed_filter=str(ph["FILTER"]).strip(),
                       observed_primary_bunit=str(ph.get("BUNIT", "")),
                       observed_selected_bunit=str(eh.get("BUNIT", "")),
                       wcs_roundtrip_max_pixel=error)
        if _hashes(spec.path) != actual:
            raise RuntimeError("Input changed during FITS inspection")
        rec["status"] = "PRODUCT_DIAGNOSTIC_VERIFIED"
        return rec, data, world
    except (OSError, ValueError, RuntimeError, KeyError, TypeError, IndexError,
            VerifyError, NoConvergence, WcsError) as exc:
        rec["reasons"].append("PRODUCT_INSPECTION_FAILED")
        rec["error"] = f"{type(exc).__name__}: {exc}"
        return rec, None, None


def inspect_mosaic_ls9_triplet(expected, products, *, edge_guard=0):
    """Strict DQ=0 candidate support; no calibrated IVAR or flux adoption.

    Quarantined/mismatched bytes are hashed but never opened as FITS here.
    Missing/blocked DQ cannot produce a valid-pixel mask. Native coordinate
    agreement is sampled, not an exact distortion/area certificate.
    """
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    if not isinstance(expected, MosaicLS9Spec):
        raise TypeError("Explicit MosaicLS9Spec required")
    if type(edge_guard) is not int or edge_guard < 0:
        raise ValueError("Nonnegative integer diagnostic edge guard required")
    products = tuple(products)
    if any(not isinstance(p, CCDProductSpec) for p in products):
        raise TypeError("Explicit CCDProductSpec required")
    by_role = {p.role: p for p in products}
    if len(by_role) != len(products):
        raise ValueError("Duplicate CCD product role")
    if len({p.path.resolve() for p in products}) != len(products):
        raise ValueError("Duplicate CCD product path")
    rec = dict(schema=SCHEMA, image_kind="ccd", identity=expected.identity.as_dict(),
               ccd_id=expected.identity.ccd_id, exposure_id=expected.identity.exposure_id_stable,
               processing=dict(plver=expected.plver, plprocid=expected.plprocid),
               band="z", native_passband="Mosaic-3 zd DECam k1038", shape=list(expected.shape),
               exptime=expected.exptime, conditional_ccdzpt=expected.ccdzpt,
               image_units="counts/s", weight_units="RAW_OOW_NOT_CALIBRATED",
               edge_guard=edge_guard, products={}, reasons=[], support=None,
               science_adopted=False, photometry_ready=False,
               calibration_adopted=False, uncertainty_calibrated=False)
    arrays, grids = {}, {}
    for role in _ROLES:
        if role not in by_role:
            rec["products"][role] = dict(status="BLOCKED", reasons=["MISSING_PRODUCT"])
            continue
        ev, a, g = _read_product(by_role[role], expected)
        rec["products"][role] = ev
        if a is not None:
            arrays[role], grids[role] = a, g
    if set(arrays) != set(_ROLES):
        rec["reasons"].append("VERIFIED_TRIPLET_REQUIRED")
    else:
        def sky(g):
            return SkyCoord(ra=g[:, 0]*u.deg, dec=g[:, 1]*u.deg)
        reference = sky(grids["ooi"])
        sep = {role: float(reference.separation(sky(grids[role])).arcsec.max())
               for role in ("oow", "ood")}
        rec["wcs_sample_max_separation_arcsec"] = sep
        if not all(math.isfinite(v) and v <= .05 for v in sep.values()):
            rec["reasons"].append("AUXILIARY_WCS_MISMATCH")
        else:
            image, weight, dq = (arrays[k] for k in _ROLES)
            pos = np.isfinite(image) & np.isfinite(weight) & (weight > 0)
            valid = pos & (dq == 0)
            strict = int(valid.sum())
            if edge_guard:
                valid[:edge_guard, :] = False
                valid[-edge_guard:, :] = False
                valid[:, :edge_guard] = False
                valid[:, -edge_guard:] = False
            rec["support"] = dict(all_pixels=int(image.size), finite_positive_weight=int(pos.sum()),
                                  positive_weight_nonzero_dq=int((pos & (dq != 0)).sum()),
                                  strict_dq_zero_pixels=strict, edge_screened_pixels=int(valid.sum()),
                                  signed_negative_valid_pixels=int((valid & (image < 0)).sum()),
                                  valid_mask_sha256=sha256(np.packbits(valid, bitorder="little").tobytes()).hexdigest())
            if not valid.any():
                rec["reasons"].append("NO_CANDIDATE_PIXELS")
    rec["status"] = "BLOCKED" if rec["reasons"] else "NATIVE_DIAGNOSTIC_INPUT_ONLY"
    rec["evidence_sha256"] = evidence_key(rec)
    return rec


def describe_native_coadd(frame):
    """Bridge the existing immutable frame; not independent file authentication."""
    if not isinstance(frame, NativeBandFrame):
        raise TypeError("Existing NativeBandFrame required")
    hashes = dict(frame.source_evidence.get("local_hashes", {}))
    if set(hashes) != {"image", "invvar", "nexp", "maskbits"}:
        raise ValueError("Complete local quartet hashes required")
    for value in hashes.values():
        _hex(value, 64)
    rec = dict(schema=SCHEMA, image_kind="coadd", dataset_id=frame.dataset_id,
               source_hashes=hashes, grid_sha256=frame.native_grid_fingerprint,
               native_input_sha256=frame.native_input_sha256, summary=frame.summary(),
               image_unit_evidence=frame.source_evidence.get("image_unit_evidence"),
               ivar_unit_evidence=frame.source_evidence.get("invvar_unit_evidence"),
               archive_status="NOT_AUTHENTICATED_BY_LOCAL_SHA256",
               status="NATIVE_DIAGNOSTIC_INPUT_ONLY" if frame.valid.any() else "BLOCKED",
               science_adopted=False, photometry_ready=False, independence_certified=False)
    rec["evidence_sha256"] = evidence_key(rec)
    return rec
