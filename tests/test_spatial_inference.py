"""Synthetic equivalence with the frozen DB01 numerical fit (no FITS or network)."""
import ast
from pathlib import Path

import numpy as np
import pytest
from scipy.optimize import least_squares

from lsbpipe.photometry.radial_models import sersic_intensity
from lsbpipe.photometry.spatial_inference import fit_spatial_sersic_blocks


def frozen_fit():
    # Load only the two pure numerical functions, not the object-specific
    # driver or its optional dependencies. Preserve its original source.
    path = Path(__file__).resolve().parents[1] / "scripts" / "benchmark_kdg61_spatial_injection.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    names = {"fit_blocks", "joint_transform"}
    functions = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name in names]
    assert {n.name for n in functions} == names
    namespace = dict(np=np, least_squares=least_squares, sersic_intensity=sersic_intensity)
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(path), "exec"), namespace)
    return namespace["fit_blocks"]


def fixture_inputs():
    nodes = np.linspace(0., 120., 61)
    response = np.stack([np.eye(len(nodes))[::2], np.eye(len(nodes))[::2]])
    truth = np.array([[.015, 25., .85], [.028, 26., 1.05]])
    data = np.column_stack([response[j] @ sersic_intensity(nodes, *truth[j]) for j in range(2)])
    sigma = np.full_like(data, 2e-4)
    settings = dict(band_order=("g", "r"), initial=[[.015,45.,1.],[.028,45.,1.]],
                    bounds=([[.0001,5.,.35]]*2, [[2.,120.,4.]]*2), f_scale=2.)
    return data, sigma, response, nodes, truth, settings


@pytest.mark.parametrize("method", ["linear", "joint_soft_l1"])
@pytest.mark.parametrize("contaminated", [False, True])
def test_frozen_block_fit_equivalence(method, contaminated):
    d,s,r,x,truth,settings = fixture_inputs()
    if contaminated:
        d[3] += [.008, -.005]
        d[17] -= .003
        assert np.any(d < 0)  # signed observations are never clipped
    ref = frozen_fit()(d,s,r,x,method)
    got = fit_spatial_sersic_blocks(d,s,r,x,method=method,**settings)
    for key in ("success", "boundary", "recovery_status", "jacobian_rank", "nfev"):
        assert got[key] == ref[key]
    for key in ("recovered_parameters", "conditional_objective",
                "raw_standardized_residuals", "shared_block_influence",
                "effective_block_count"):
        np.testing.assert_allclose(got[key], ref[key], rtol=1e-10, atol=1e-12)
    if not contaminated:
        np.testing.assert_allclose(got["recovered_parameters"], truth, rtol=1e-5)
    assert got["status"] == "DIAGNOSTIC_NOT_ADOPTED"
    assert not got["science_adopted"] and not got["covariance_calibrated"]
    assert got["conditional_covariance"] is None


def test_explicit_band_order_and_shared_influence():
    d,s,r,x,truth,settings = fixture_inputs()
    d[3,0] += .01
    got = fit_spatial_sersic_blocks(d,s,r,x,method="joint_soft_l1",**settings)
    assert got["shared_block_influence"][3] < .1
    v = got["raw_standardized_residuals"]
    np.testing.assert_allclose(got["conditional_objective"],
        np.sum(8*(np.sqrt(1+np.sum(v*v,axis=1)/4)-1)), atol=1e-10)
    settings.update(band_order=("r","g"), initial=np.array(settings["initial"])[::-1])
    other = fit_spatial_sersic_blocks(d[:,::-1],s[:,::-1],r[::-1],x,
                                      method="joint_soft_l1",**settings)
    np.testing.assert_allclose(other["recovered_parameters"][::-1],
                               got["recovered_parameters"], rtol=1e-5)
    np.testing.assert_allclose(other["shared_block_influence"], got["shared_block_influence"], atol=1e-5)


def test_reject_bad_support_and_scales():
    d,s,r,x,_,settings = fixture_inputs()
    settings["method"] = "joint_soft_l1"
    with pytest.raises(ValueError, match="block inputs"):
        fit_spatial_sersic_blocks(d,s,r*.9,x,**settings)
    with pytest.raises(ValueError, match="block inputs"):
        fit_spatial_sersic_blocks(d,s*0,r,x,**settings)
    with pytest.raises(ValueError, match="band order"):
        fit_spatial_sersic_blocks(d,s,r,x,**dict(settings, band_order=("g","g")))
    with pytest.raises(ValueError, match="bounds"):
        fit_spatial_sersic_blocks(d,s,r,x,**dict(settings, initial=np.zeros((2,3))))
