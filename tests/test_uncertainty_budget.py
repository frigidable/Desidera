import numpy as np
import pytest

from lsbpipe.photometry.uncertainty_budget import (
    conditional_magnitude_budget, linear_sigma, scenario_envelope,
)


def test_shared_extinction_and_correlated_zeropoint():
    stat = np.array([[.04**2, .001], [.001, .05**2]])
    zp = np.full((2, 2), .02**2)
    b = conditional_magnitude_budget(stat, [3.214, 2.165], .01, zp)
    assert b['status'] == 'DIAGNOSTIC_NOT_ADOPTED'
    assert linear_sigma(b['assumed_cal_cov'], [1, -1]) == pytest.approx(.01049)
    assert linear_sigma(b['conditional_plus_assumed_cal_cov'], [1, -1])**2 == pytest.approx(.04**2+.05**2-.002+.01049**2)
    assert np.array_equal(stat, b['stat_cov'])


@pytest.mark.parametrize('bad', [[[1, 2], [0, 1]], [[1, 2], [2, 1]], [[1, 0], [0, float('nan')]]])
def test_invalid_covariance(bad):
    with pytest.raises(ValueError):
        conditional_magnitude_budget(bad, [3, 2], .01, np.eye(2))


def test_envelope_explicit_eligibility_and_signed_offsets():
    result = scenario_envelope([16.1, 16.4, 99], 16.2, [True, True, False])
    assert result['n'] == 2
    assert result['delta_min'] == pytest.approx(-.1)
    assert result['delta_max'] == pytest.approx(.2)
    assert result['kind'] == 'TESTED_EXTREMA_NOT_CONFIDENCE_INTERVAL'
    with pytest.raises(ValueError):
        scenario_envelope([1], 1, [False])
    with pytest.raises(ValueError):
        scenario_envelope([1], 1, [1])


def test_aperture_correction_covariance_total10b_oracle():
    from lsbpipe.photometry.uncertainty_budget import conditional_aperture_correction_covariance
    # Independent pixel-space oracle from the frozen TOTAL-10b self-test:
    # overlapping cumulative apertures and disjoint fitted group means.
    L = np.array([[1., 0., 0., 0.], [1., 1., 1., 0.]])
    D = np.array([[.5, .5, 0., 0.], [0., 0., 1., 0.], [0., 0., 0., 1.]])
    var = np.array([.5, .8, 1.2, .3])
    V = (L * var) @ L.T
    W = (L * var) @ D.T
    v = np.diag((D * var) @ D.T)
    A = np.array([[.4, .1, .5]])
    B = np.array([[1.], [3.]])
    M = np.array([[1., 0., 0.], [2., 1., 0.]])
    K = np.array([[1., .2, .1], [.2, 1., .3], [.1, .3, 1.]])
    got = conditional_aperture_correction_covariance(
        V, W, v, A, B, M, coherent_hypotheses={"stress": K, "zero": np.zeros_like(K)})
    exact = L - B @ A @ D
    np.testing.assert_allclose(got["corrected_white"], (exact * var) @ exact.T, atol=1e-12)
    np.testing.assert_allclose(got["coherent_hypotheses"]["stress"],
        got["corrected_white"] + (M - B @ A) @ K @ (M - B @ A).T, atol=1e-12)
    np.testing.assert_allclose(got["coherent_hypotheses"]["zero"], got["corrected_white"])
    assert got["status"] == "DIAGNOSTIC_NOT_ADOPTED"
    assert got["covariance_calibrated"] is False


def test_aperture_correction_covariance_blocks_inconsistent_noise():
    from lsbpipe.photometry.uncertainty_budget import conditional_aperture_correction_covariance
    I = np.eye(2)
    with pytest.raises(ValueError, match="positive semidefinite"):
        conditional_aperture_correction_covariance(I, 2 * I, np.ones(2), I, I, I)
    with pytest.raises(ValueError, match="operands"):
        conditional_aperture_correction_covariance(I, I, [-1., 1.], I, I, I)
    with pytest.raises(ValueError, match="positive semidefinite"):
        conditional_aperture_correction_covariance(I, I, np.ones(2), I, I, I,
            coherent_hypotheses={"invalid": [[1., 2.], [2., 1.]]})
    got = conditional_aperture_correction_covariance(I, I, np.ones(2), I, I, I)
    np.testing.assert_array_equal(got["corrected_white"], np.zeros((2, 2)))


def test_aperture_correction_covariance_zero_variance_and_many_groups():
    from lsbpipe.photometry.uncertainty_budget import conditional_aperture_correction_covariance
    g = 20000
    v = np.ones(g)
    v[0] = 0.
    w = np.zeros((2, g))
    a = np.zeros((1, g))
    b = np.ones((2, 1))
    got = conditional_aperture_correction_covariance(np.eye(2), w, v, a, b, w)
    np.testing.assert_array_equal(got["corrected_white"], np.eye(2))
    w[0, 0] = .1
    with pytest.raises(ValueError, match="zero-variance"):
        conditional_aperture_correction_covariance(np.eye(2), w, v, a, b, w)


def test_leave_site_out_moments_frozen_and_equal_site_oracle():
    import ast
    from pathlib import Path
    from lsbpipe.photometry.uncertainty_budget import leave_site_out_error_moments
    path=Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_robust_scale.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name=="recovery13e_moments"]
    assert len(funcs)==1
    ns=dict(np=np)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    a,b,c=("a",1,2),("a",3,4),("b",5,6)
    u=np.arange(1.,17.).reshape(8,2)
    errors={a:[100*u],b:[u,2*u],c:[3*u]}
    kw=dict(band_order=("g","r"),n_rings=8,shrinkages=(.5,1.))
    got=leave_site_out_error_moments(errors,a,**kw)
    ref=ns["recovery13e_moments"](errors,a)
    assert got["held_site"]==ref["held_site"]
    for x,y in zip(got["training"],ref["training"]):
        assert x["site"]==y["site"] and x["n_cases"]==y["n_cases"]
        np.testing.assert_array_equal(x["ring_second_moment"],y["ring_second_moment"])
    np.testing.assert_array_equal(got["raw_ring_second_moment"],ref["raw_ring_second_moment"])
    for s in ref["candidates"]:
        for key in ref["candidates"][s]:
            np.testing.assert_array_equal(got["candidates"][s][key],ref["candidates"][s][key])
    z=np.diff(u,axis=0,prepend=np.zeros((1,2))).ravel()
    np.testing.assert_allclose(got["raw_ring_second_moment"],5.75*np.outer(z,z),atol=1e-12)
    assert not got["covariance_calibrated"] and not got["additional_ivar_permitted"]


def test_leave_site_out_moments_held_site_unread_and_replication_invariant():
    from lsbpipe.photometry.uncertainty_budget import leave_site_out_error_moments
    class Withheld:
        def __array__(self,*args,**kwargs):
            raise AssertionError("Held truth must not be accessed")
    a,b,c=("a",1,2),("a",3,4),("b",5,6)
    u=np.arange(1.,7.).reshape(3,2)
    errors={a:Withheld(),b:[u,2*u],c:[3*u]}
    kw=dict(band_order=("r","g"),n_rings=3,shrinkages=(.5,1.))
    got=leave_site_out_error_moments(errors,a,**kw)
    errors[b]=[u,2*u]*5
    alt=leave_site_out_error_moments(errors,a,**kw)
    np.testing.assert_array_equal(got["raw_ring_second_moment"],alt["raw_ring_second_moment"])
    assert [v["n_cases"] for v in alt["training"]]==[10,1]
    assert all(v["site"]!=list(a) for v in alt["training"])


def test_leave_site_out_moments_invalid_training_and_shrinkage():
    from lsbpipe.photometry.uncertainty_budget import leave_site_out_error_moments
    a,b,c=("a",1,2),("a",3,4),("b",5,6)
    u=np.arange(1.,7.).reshape(3,2)
    errors={a:[u],b:[u],c:[u]}
    kw=dict(band_order=("g","r"),n_rings=3,shrinkages=(.5,1.))
    with pytest.raises(ValueError,match="cohort"):
        leave_site_out_error_moments({a:[u],b:[u]},a,**kw)
    with pytest.raises(ValueError,match="training"):
        leave_site_out_error_moments(dict(errors,**{})|{b:[u*float("nan")]},a,**kw)
    with pytest.raises(ValueError,match="Degenerate"):
        leave_site_out_error_moments({a:[u],b:[u*0],c:[u*0]},a,**kw)
    with pytest.raises(ValueError,match="shrinkages"):
        leave_site_out_error_moments(errors,a,**dict(kw,shrinkages=(0.,1.)))
