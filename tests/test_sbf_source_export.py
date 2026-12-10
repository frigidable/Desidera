"""Native WCS footprint contract for the SBF04D read-only exporter."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest

pytest.importorskip("astropy")
from astropy.wcs import WCS

spec = importlib.util.spec_from_file_location(
    "export_bk5n_sbf04d_sources",
    Path(__file__).resolve().parents[1] / "scripts" / "export_bk5n_sbf04d_sources.py")
module = importlib.util.module_from_spec(spec)
spec.loader.exec_module(module)


def wcs():
    w = WCS(naxis=2)
    w.wcs.crpix = [1800.5, 1800.5]
    w.wcs.cdelt = [-0.262 / 3600, 0.262 / 3600]
    w.wcs.crval = [150.9, 68.25]
    w.wcs.ctype = ["RA---TAN", "DEC--TAN"]
    return w


def test_native_integer_crop():
    w = wcs()
    c = w.slice(np.s_[101:301, 43:183])
    assert module.crop_bounds(w, (3600, 3600), c, (200, 140)) == (43, 101, 183, 301)


def test_fractional_shift_not_native():
    w = wcs()
    c = w.slice(np.s_[101:301, 43:183])
    c.wcs.crpix[0] += 0.25
    with pytest.raises(AssertionError):
        module.crop_bounds(w, (3600, 3600), c, (200, 140))


def test_outside_native_frame_rejected():
    w = wcs()
    c = w.slice(np.s_[101:301, 43:183])
    with pytest.raises(ValueError):
        module.crop_bounds(w, (100, 100), c, (200, 140))


@pytest.mark.parametrize("prefix,role", [("target_g_", "target"), ("sky_r_1_", "control")])
def test_sbf01_inverse_variance_schema(tmp_path, prefix, role):
    safe = np.array([[True, False], [True, True]])
    original = dict(image_nMgy=np.ones((2, 2)),
                    invvar_nMgy2=np.full((2, 2), 3.),
                    nexp=np.full((2, 2), 4.))
    # SBF01 stores IVAR (not INVVAR), and zero-fills outside support.
    stored = {prefix+"image_nMgy": np.where(safe, original["image_nMgy"], 0.),
              prefix+"ivar_nMgy2": np.where(safe, original["invvar_nMgy2"], 0.),
              prefix+"nexp": np.where(safe, original["nexp"], 0.),
              "target_group_labels": np.zeros((2, 2), int),
              "target_common_support": safe,
              "target_catalogue_stratum": safe}
    if role == "target":
        stored.update({prefix+"valid": safe, prefix+"maskbits": np.zeros((2, 2), int)})
    else:
        stored.update({prefix+"safe": safe, prefix+"fit_group_labels": np.zeros((2, 2), int)})
    p = tmp_path / "sbf01.npz"
    np.savez(p, **stored)
    with np.load(p, allow_pickle=False) as archive:
        module.validate_parent_inventory(archive, [dict(prefix=prefix, role=role)])
        module.verify_parent_pixel_values(original, archive, prefix, safe)
        original["invvar_nMgy2"][0, 0] += 1
        with pytest.raises(AssertionError, match="ivar_nMgy2"):
            module.verify_parent_pixel_values(original, archive, prefix, safe)


def test_sbf01_missing_ivar_is_rejected(tmp_path):
    p = tmp_path / "missing.npz"
    np.savez(p, target_g_invvar_nMgy2=np.ones((2, 2)))
    with np.load(p, allow_pickle=False) as archive:
        with pytest.raises(ValueError, match="target_g_ivar_nMgy2"):
            module.validate_parent_inventory(archive, [dict(prefix="target_g_", role="target")])
