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


def test_joint_aperture_geometry_and_gls_pixel_oracle():
    from lsbpipe.photometry.uncertainty_budget import (
        conditional_joint_aperture_parameter_covariance,conditional_joint_gls_covariance)
    rng=np.random.default_rng(42)
    # Two aperture sums, three independent group means, unequal pixel variance.
    L=np.array([[1.,0.,1.,0.,0.],[1.,1.,1.,1.,0.]])
    Q=np.array([[.5,.5,0.,0.,0.],[0.,0.,.5,.5,0.],[0.,0.,0.,0.,1.]])
    M=L@np.array([[1.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,1.,0.],[0.,0.,1.]])
    Gpix=np.array([[1.,0.,0.],[1.,0.,0.],[0.,1.,0.],[0.,1.,0.],[0.,0.,1.]])
    v=np.array([.5,.8,1.2,.3,.9])
    A=rng.normal(size=(4,3))*.1
    B=rng.normal(size=(2,4))
    K=np.full((3,3),.03)+np.eye(3)*.1
    ix=[3,1]
    result=conditional_joint_aperture_parameter_covariance(
        (L*v)@L.T,(L*v)@Q.T,np.diag((Q*v)@Q.T),A,B,M,
        parameter_indices=ix,coherent_hypotheses={"stress":K})
    exact=np.vstack((L-B@A@Q,A[ix]@Q))
    for name,k in (("corrected_white",np.zeros_like(K)),("stress",K)):
        C=exact@(np.diag(v)+Gpix@k@Gpix.T)@exact.T
        row=result["cases"][name]
        np.testing.assert_allclose(row["joint_covariance"],C,rtol=1e-12,atol=1e-12)
        D,E=rng.normal(size=(2,2)),rng.normal(size=(2,2))
        got=conditional_joint_gls_covariance(D,E,row["aperture_covariance"],
                    row["flux_parameter_cross"],row["selected_parameter_covariance"],
                    log_total_indices=[0,1])
        J=np.hstack((D,E))
        np.testing.assert_allclose(got["parameter_covariance"],J@C@J.T,atol=1e-12)
        np.testing.assert_allclose(got["total_mag_sd"],
            np.sqrt(np.diag(J@C@J.T))*2.5/np.log(10.),atol=1e-12)
        assert not got["covariance_calibrated"]


def test_joint_gls_cross_term_and_invalid_joint_covariance():
    from lsbpipe.photometry.uncertainty_budget import conditional_joint_gls_covariance
    I=np.eye(2)
    got=conditional_joint_gls_covariance(I,I,I,-.75*I,I,log_total_indices=[0,1])
    np.testing.assert_allclose(got["parameter_covariance"],.5*I)
    with pytest.raises(ValueError,match="scaled joint"):
        conditional_joint_gls_covariance(I,I,I,1.1*I,I,log_total_indices=[0,1])
    with pytest.raises(ValueError,match="joint GLS"):
        conditional_joint_gls_covariance(I,I,I,I,I,log_total_indices=[0,0])


def test_group_offset_hypotheses_frozen_and_explicit_parameters():
    import ast
    from pathlib import Path
    from lsbpipe.photometry.uncertainty_budget import conditional_group_offset_hypotheses
    path=Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_robust_scale.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name=="recovery13g_group_hypotheses"]
    assert len(funcs)==1
    ns=dict(np=np)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    pos=np.array([[0.,0.],[0.,0.],[30.,0.],[30.,0.]])
    band=np.array([0,1,0,1])
    noise=np.array([.1,.2])
    ref=ns["recovery13g_group_hypotheses"](pos,band,noise)
    kw=dict(correlation_length_arcsec=33.536,cross_band_rho=.7)
    got=conditional_group_offset_hypotheses(pos,band,noise,**kw)
    for a,b in zip(got.values(),ref.values()):
        np.testing.assert_array_equal(a,b)
        assert np.linalg.eigvalsh(a).min()>=-1e-12
    with pytest.raises(ValueError,match="coherent group"):
        conditional_group_offset_hypotheses(pos,band+.1,noise,**kw)
    with pytest.raises(ValueError,match="coherent group"):
        conditional_group_offset_hypotheses(pos,band,noise,**dict(kw,cross_band_rho=1.1))


def test_restoration_geometry_covariance_reused_donor_pixel_oracle():
    from lsbpipe.photometry.uncertainty_budget import conditional_restoration_geometry_covariance
    # Pixel 0 is reused as a donor; aperture and fitted group share pixels.
    L=np.array([[2.,0.,0.,0.],[2.,1.,1.,0.],[0.,0.,1.,0.],[0.,0.,1.,1.]])
    Q=np.array([[.5,.5,0.,0.],[0.,0.,.5,.5]])
    G=np.array([[1.,0.],[1.,0.],[0.,1.],[0.,1.]])
    v=np.array([.5,.8,1.2,.3])
    A=np.array([[.05,.02],[.01,-.03]])
    B=np.array([[.3,.1],[.2,.1],[-.2,.05],[.4,-.1]])
    K=np.array([[.2,.03],[.03,.1]])
    err=np.array([[0.,2.],[-1.,0.]])
    args=((L*v)@L.T,(L*v)@Q.T,np.diag((Q*v)@Q.T),A,B,L@G)
    kw=dict(relative_step_change=.001,parameter_indices=[1,0],
            cumulative_error=err,band_order=("g","r"),coherent_hypotheses={"stress":K})
    got=conditional_restoration_geometry_covariance(*args,**kw)
    R=np.vstack((L-B@A@Q,A[[1,0]]@Q))
    for name,k in (("corrected_white",np.zeros_like(K)),("stress",K)):
        C=R@(np.diag(v)+G@k@G.T)@R.T
        row=got["cases"][name]
        np.testing.assert_allclose(row["flux_covariance"],C[:4,:4],atol=1e-12)
        np.testing.assert_allclose(row["flux_geometry_cross"],C[:4,4:],atol=1e-12)
        np.testing.assert_allclose(row["geometry_covariance"],C[4:,4:],atol=1e-12)
        sd=np.sqrt(np.diag(C)[:4]).reshape(2,2)
        np.testing.assert_allclose(row["aperture_sigma_nMgy"],sd,atol=1e-12)
        np.testing.assert_array_equal(row["aperture_inside_sigma"],abs(err)<=sd)
    alt=conditional_restoration_geometry_covariance(*args,**dict(kw,cumulative_error=err+100.))
    for name in got["cases"]:
        np.testing.assert_array_equal(got["cases"][name]["flux_covariance"],
                                      alt["cases"][name]["flux_covariance"])
    assert not got["covariance_calibrated"]
    blocked=conditional_restoration_geometry_covariance(*args,**dict(kw,relative_step_change=.021))
    assert blocked["status"]=="BLOCKED_FALLBACK_DERIVATIVE" and "cases" not in blocked
    with pytest.raises(ValueError,match="diagnostic operands"):
        conditional_restoration_geometry_covariance(*args,**dict(kw,cumulative_error=err[:1]))
