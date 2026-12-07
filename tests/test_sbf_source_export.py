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
