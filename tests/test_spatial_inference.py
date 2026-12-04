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


def frozen_block_system():
    from scipy.signal import fftconvolve
    path = Path(__file__).resolve().parents[1] / "scripts" / "benchmark_kdg61_spatial_injection.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    functions = [n for n in tree.body if isinstance(n, ast.FunctionDef) and n.name == "block_system"]
    assert len(functions) == 1
    ns = dict(np=np, fftconvolve=fftconvolve, TILE=64, BANDS=("g", "r"))
    exec(compile(ast.Module(body=functions, type_ignores=[]), str(path), "exec"), ns)
    return ns["block_system"]


def block_fixture():
    from scipy.signal import fftconvolve
    rng = np.random.default_rng(42)
    yy, xx = np.mgrid[:321,:323]
    rad = np.hypot((xx-160)*.262, (yy-160)*.262/.72)
    nodes = np.arange(0, np.ceil(rad.max()*4)/4+.251, .25)
    support = (rad<36) & (rng.random(rad.shape)>.08)
    bands = ("g", "r")
    kernel = np.array([[.02,.08,.04],[.13,.45,.12],[.03,.08,.05]])
    kernels = dict(g=kernel, r=kernel.T)
    pars = np.array([[.015,25.,.85],[.028,26.,1.05]])
    injected = {b:fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*p)),
                               kernels[b],mode="same") for b,p in zip(bands,pars)}
    bg = {b:rng.normal(0,.001,rad.shape) for b in bands}
    iv = {b:rng.uniform(1e5,1e6,rad.shape) for b in bands}
    for b in bands:
        bg[b][~support] = np.nan
        iv[b][~support] = 0.
    part = rng.random(rad.shape)>.65
    settings = dict(band_order=bands, grid_id="synthetic-native-grid", origin=(17,25),
                    tile_size=64, minimum_blocks=12, injected=injected)
    return (rad,nodes,support,bg,iv,kernels),settings,part,pars


@pytest.mark.parametrize("stratified", [False, True])
def test_frozen_spatial_block_response_equivalence(stratified):
    from lsbpipe.photometry.spatial_inference import build_spatial_blocks
    args,settings,part,pars = block_fixture()
    rad,nodes,support,bg,iv,kernels = args
    part = part if stratified else None
    got = build_spatial_blocks(*args,partition=part,**settings)
    bands = settings["band_order"]
    ref = frozen_block_system()(rad,nodes,support,[bg[b] for b in bands],
        [settings["injected"][b] for b in bands],[iv[b] for b in bands],
        kernels,settings["origin"],partition=part)
    for key in ("counts","keys"):
        np.testing.assert_array_equal(got[key],ref[key])
    for key in ("blank","signal","formal","response"):
        np.testing.assert_allclose(got[key],ref[key],rtol=1e-12,atol=1e-12)
    prediction = np.column_stack([got["response"][j] @ sersic_intensity(nodes,*p)
                                  for j,p in enumerate(pars)])
    np.testing.assert_allclose(prediction,got["signal"],rtol=1e-12,atol=1e-12)
    assert got["counts"].sum() == support.sum()
    assert not got["science_adopted"] and not got["covariance_calibrated"]
    # End-to-end known-signal check through the extracted block and fit APIs.
    fit = fit_spatial_sersic_blocks(got["signal"],np.full_like(prediction,2e-4),
        got["response"],nodes,band_order=bands,
        initial=[[.015,45.,1.],[.028,45.,1.]],
        bounds=([[.0001,5.,.35]]*2,[[2.,120.,4.]]*2),
        method="joint_soft_l1",f_scale=2.)
    assert fit["recovery_status"] == "INTERIOR_FULL_RANK"
    np.testing.assert_allclose(fit["recovered_parameters"],pars,rtol=1e-5,atol=1e-7)


def test_partition_closes_and_rejects_changed_inputs():
    from lsbpipe.photometry.spatial_inference import build_spatial_blocks, verify_spatial_partition
    args,settings,part,_ = block_fixture()
    coarse = build_spatial_blocks(*args,**settings)
    fine = build_spatial_blocks(*args,partition=part,**settings)
    result = verify_spatial_partition(fine,coarse)
    assert result["partition_closure"]
    assert result["n_pixels"] == args[2].sum()
    assert result["n_strata"] > result["n_tiles"]
    # Compare in a different tile order.
    order = np.arange(len(coarse["keys"]))[::-1]
    reordered = dict(coarse, **{k:coarse[k][order] for k in ("keys","counts","blank","signal","formal")},
                     response=coarse["response"][:,order])
    assert verify_spatial_partition(fine,reordered)["partition_closure"]
    with pytest.raises(ValueError,match="provenance"):
        verify_spatial_partition(dict(fine,support_sha256="changed"),coarse)
    changed = fine["response"].copy()
    changed[0,0] = np.roll(changed[0,0],1)
    with pytest.raises(ValueError,match="response"):
        verify_spatial_partition(dict(fine,response=changed),coarse)
    with pytest.raises(ValueError,match="blank"):
        verify_spatial_partition(dict(fine,blank=fine["blank"]+.001),coarse)


def test_block_input_vetoes_and_no_injection():
    from lsbpipe.photometry.spatial_inference import build_spatial_blocks
    args,settings,part,_ = block_fixture()
    rad,nodes,support,bg,iv,kernels = args
    with pytest.raises(ValueError,match="Boolean"):
        build_spatial_blocks(*args,partition=part.astype(int),**settings)
    bad = dict(iv,g=iv["g"].copy())
    bad["g"][support] = 0.
    with pytest.raises(ValueError,match="IVAR"):
        build_spatial_blocks(rad,nodes,support,bg,bad,kernels,**settings)
    bad_mask = support.copy()
    bad_mask[0,0] = True
    bg2 = {b:np.nan_to_num(a) for b,a in bg.items()}
    iv2 = {b:np.maximum(a,1.) for b,a in iv.items()}
    with pytest.raises(ValueError,match="Truncated"):
        build_spatial_blocks(rad,nodes,bad_mask,bg2,iv2,kernels,**settings)
    got = build_spatial_blocks(*args,**dict(settings,injected=None))
    np.testing.assert_array_equal(got["signal"],np.zeros_like(got["blank"]))


def frozen_retained_fit():
    path = Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_joint_scene.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    funcs = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="mask_recovery_fit"]
    assert len(funcs)==1
    ns = dict(np=np,least_squares=least_squares,sersic_intensity=sersic_intensity)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    return ns["mask_recovery_fit"]


def retained_settings():
    return dict(band_order=("g","r"),starts=[[.015,25.,.7],[.03,45.,1.2]],
                bounds=([.0001,5.,.35],[2.,120.,4.]),f_scale=2.,
                max_nfev=250,tolerance=1e-9,boundary_margin=1e-5)


@pytest.mark.parametrize("contaminated",[False,True])
def test_retained_sersic_fit_frozen_parity(contaminated):
    from lsbpipe.photometry.spatial_inference import fit_retained_sersic_blocks
    nodes = np.arange(0.,100.25,.25)
    R = np.eye(len(nodes))[::8]
    # Simulate exclusion by removing rows from BOTH design and data.
    R = R[(np.arange(len(R))%4)!=1]
    truth = np.array([[.018,24.,.8],[.032,28.,.9]])
    design = [(nodes,R),(nodes,R)]
    y = np.column_stack([R@sersic_intensity(nodes,*v) for v in truth])
    s = np.full_like(y,.0005)
    if contaminated:
        y[4,0] = -.003
        y[9,1] += .005
    ref = frozen_retained_fit()(y,design,s)
    got = fit_retained_sersic_blocks(y,design,s,**retained_settings())
    assert got["status"]==ref["status"]
    np.testing.assert_array_equal(got["parameters"],ref["parameters"])
    for a,b in zip(got["bands"],ref["bands"]):
        assert a==b
    if not contaminated:
        np.testing.assert_allclose(got["parameters"],truth,rtol=1e-5,atol=1e-8)
    assert got["conditional_covariance"] is None
    assert not got["science_adopted"] and not got["covariance_calibrated"]


def test_retained_sersic_fit_independent_bands_and_vetoes():
    from lsbpipe.photometry.spatial_inference import fit_retained_sersic_blocks
    d,s,r,x,truth,_ = fixture_inputs()
    design = [(x,r[0]),(x,r[1])]
    kw = retained_settings()
    got = fit_retained_sersic_blocks(d,design,s,**kw)
    altered = d.copy()
    altered[4,0] -= .02
    alt = fit_retained_sersic_blocks(altered,design,s,**kw)
    np.testing.assert_array_equal(alt["parameters"][1],got["parameters"][1])
    assert alt["bands"][1]==got["bands"][1]
    with pytest.raises(ValueError,match="block inputs"):
        fit_retained_sersic_blocks(d,design,s*0,**kw)
    with pytest.raises(ValueError,match="radial response"):
        fit_retained_sersic_blocks(d,[(x,r[0]*.9),design[1]],s,**kw)
    with pytest.raises(ValueError,match="starts"):
        fit_retained_sersic_blocks(d,design,s,**dict(kw,starts=[[0.,25.,1.]]))
    # A constant single-radius response has no identifiable 3-parameter fit.
    R = np.repeat(r[0][:1],len(d),axis=0)
    blocked = fit_retained_sersic_blocks(d,[(x,R),(x,R)],s,**kw)
    assert blocked["status"]=="BLOCKED_TRAINING_FIT"
