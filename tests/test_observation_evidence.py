"""CORE-01a negative controls; synthetic data, not observational acceptance."""
from dataclasses import replace
from hashlib import md5, sha256
import numpy as np
import pytest

pytest.importorskip("astropy")
from astropy.io import fits
from astropy.wcs import WCS
from lsbpipe.photometry.observation_evidence import (
    CCDProductSpec, MosaicLS9Spec, inspect_mosaic_ls9_triplet,
    describe_native_coadd, evidence_key,
)
from lsbpipe.photometry.contracts import NativeBandFrame
from lsbpipe.surveys.observation_lineage import CCDIdentity


def make_wcs(ra=359.9999):
    w = WCS(naxis=2)
    w.wcs.crpix = [4., 4.]
    w.wcs.crval = [ra, 68.]
    w.wcs.cdelt = [-.262/3600., .262/3600.]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    return w


@pytest.fixture
def spec():
    return MosaicLS9Spec(CCDIdentity("legacy_surveys", "mosaic", "77275", "CCD3"),
                         "V4.3", "abc123", (8, 8), 80., 26.28)


def write_product(root, spec, role, *, bunit="counts/s", ra=359.9999,
                  checksum=True, shape=None, detector="CCD3", expnum=None):
    ph = fits.Header()
    ph["EXPNUM"] = spec.identity.exposure_id if expnum is None else expnum
    ph["PLVER"] = spec.plver
    ph["PLPROCID"] = spec.plprocid
    ph["PROCTYPE"] = "InstCal"
    ph["PRODTYPE"] = {"ooi":"image", "oow":"wtmap", "ood":"dqmask"}[role]
    ph["FILTER"] = "zd DECam k1038"
    ph["EXPTIME"] = spec.exptime
    ph["BUNIT"] = bunit
    eh = make_wcs(ra).to_header()
    eh["CCDNAME"] = detector
    eh["EXTNAME"] = detector
    arr = np.ones(shape or spec.shape, dtype=np.float32)
    if role == "ooi":
        arr[2, 2] = -3.
    elif role == "ood":
        arr = np.zeros_like(arr, dtype=np.int16)
        arr[3, 3] = 4
    path = root / (role + ".fits")
    fits.HDUList([fits.PrimaryHDU(header=ph), fits.ImageHDU(arr, header=eh)]).writeto(
        path, checksum=checksum, overwrite=True)
    b = path.read_bytes()
    return CCDProductSpec(role, path, sha256(b).hexdigest(),
                          md5(b, usedforsecurity=False).hexdigest(), 1)


def triplet(root, spec, **kw):
    return [write_product(root, spec, r, **kw.get(r, {})) for r in ("ooi", "oow", "ood")]


def test_verified_triplet_signed_support_and_stable_key(tmp_path, spec):
    ps = triplet(tmp_path, spec)
    before = [p.path.read_bytes() for p in ps]
    a = inspect_mosaic_ls9_triplet(spec, ps)
    assert a["status"] == "NATIVE_DIAGNOSTIC_INPUT_ONLY"
    assert a["support"]["finite_positive_weight"] == 64
    assert a["support"]["positive_weight_nonzero_dq"] == 1
    assert a["support"]["strict_dq_zero_pixels"] == 63
    assert a["support"]["signed_negative_valid_pixels"] == 1
    assert not a["science_adopted"] and not a["photometry_ready"]
    assert a == inspect_mosaic_ls9_triplet(spec, ps[::-1])
    b = inspect_mosaic_ls9_triplet(spec, ps, edge_guard=1)
    assert b["support"]["edge_screened_pixels"] == 35
    assert b["evidence_sha256"] != a["evidence_sha256"]
    assert before == [p.path.read_bytes() for p in ps]


@pytest.mark.parametrize("kind", ["archive_mismatch", "local_mismatch", "forensic", "missing"])
def test_dq_never_replaced_by_positive_weight(tmp_path, spec, kind):
    ps = triplet(tmp_path, spec)
    if kind == "archive_mismatch":
        ps[2] = replace(ps[2], archive_md5="0"*32)
    elif kind == "local_mismatch":
        ps[2] = replace(ps[2], local_sha256="0"*64)
    elif kind == "forensic":
        ps[2] = replace(ps[2], forensic_only=True)
    else:
        ps.pop()
    r = inspect_mosaic_ls9_triplet(spec, ps)
    assert r["status"] == "BLOCKED" and r["support"] is None
    assert "VERIFIED_TRIPLET_REQUIRED" in r["reasons"]
    assert r["products"]["ood"].get("fits_status", "NOT_READ") == "NOT_READ"
    assert not r["photometry_ready"]


@pytest.mark.parametrize("role,kw", [
    ("ooi", {"bunit":"counts"}),
    ("ooi", {"bunit":"nanomaggies"}),
    ("oow", {"checksum":False}),
    ("ood", {"shape":(7, 8)}),
    ("ood", {"detector":"CCD2"}),
    ("ooi", {"expnum":"77276"}),
])
def test_bad_products_block(tmp_path, spec, role, kw):
    ps = triplet(tmp_path, spec, **{role:kw})
    r = inspect_mosaic_ls9_triplet(spec, ps)
    assert r["status"] == "BLOCKED" and r["support"] is None
    assert "PRODUCT_INSPECTION_FAILED" in r["products"][role]["reasons"]


def test_wrong_hdu_and_shifted_grid(tmp_path, spec):
    ps = triplet(tmp_path, spec, ood={"ra":0.001})
    r = inspect_mosaic_ls9_triplet(spec, ps)
    assert r["reasons"] == ["AUXILIARY_WCS_MISMATCH"]
    assert r["support"] is None
    ps[2] = replace(ps[2], hdu=2)
    assert inspect_mosaic_ls9_triplet(spec, ps)["status"] == "BLOCKED"


def test_duplicate_roles_and_empty_support(tmp_path, spec):
    ps = triplet(tmp_path, spec)
    with pytest.raises(ValueError, match="Duplicate CCD product role"):
        inspect_mosaic_ls9_triplet(spec, ps+[ps[0]])
    r = inspect_mosaic_ls9_triplet(spec, ps, edge_guard=4)
    assert r["status"] == "BLOCKED"
    assert r["support"]["edge_screened_pixels"] == 0


def test_coadd_bridge_requires_local_hashes_and_does_not_adopt():
    a = np.ones((8, 8))
    def frame(evidence):
        return NativeBandFrame(a, a, a, np.zeros_like(a, dtype=np.int16),
                               make_wcs(), release="dr11", region="north",
                               brick="1508p682", band="z", source_evidence=evidence)
    with pytest.raises(ValueError, match="quartet hashes"):
        describe_native_coadd(frame({}))
    f = frame({"local_hashes": {k:"a"*64 for k in ("image","invvar","nexp","maskbits")}})
    r = describe_native_coadd(f)
    key = r.pop("evidence_sha256")
    assert key == evidence_key(r)
    assert r["archive_status"] == "NOT_AUTHENTICATED_BY_LOCAL_SHA256"
    assert not r["science_adopted"] and not r["independence_certified"]
