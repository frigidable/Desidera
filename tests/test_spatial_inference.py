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


def _frozen_score_operators():
    path=Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_robust_scale.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    names={"recovery13f_score_response","recovery13h_gls_response"}
    funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name in names]
    assert {v.name for v in funcs}==names
    ns=dict(np=np)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    return ns


@pytest.mark.parametrize("nonlinear",[False,True])
def test_profiled_score_frozen_and_perturbed_refit(nonlinear):
    from lsbpipe.photometry.spatial_inference import conditional_profiled_score_response
    rng=np.random.default_rng(1306)
    X=rng.normal(size=(48,14));z=rng.normal(size=14);sig=rng.uniform(.5,2.,48)
    lin=np.zeros_like(X);lin[:,6:10]=X[:,6:10]
    N=rng.normal(size=48)*.3
    profile=np.zeros(16,bool)
    if nonlinear:
        profile[::3]=True
        def predict(t):
            return X@t+N*t[0]**2
        y=predict(z)+rng.normal(size=48)*.25
    else:
        def predict(t):
            return X@t
        y=predict(z)
    def residual(t,obs):
        r=(predict(t)-obs)/sig
        rt=r[:32].reshape(16,2).copy()
        rt[profile]=np.maximum(rt[profile],0.)
        h=np.sqrt(1.+np.sum(rt**2,axis=1)/4.)
        return np.r_[(rt*np.sqrt(2/(h+1))[:,None]).ravel(),
                     r[32:]*np.sqrt(2/(np.hypot(1.,r[32:]/2)+1))]
    def solve(obs,start):
        f=least_squares(lambda t:residual(t,obs),start,ftol=1e-13,xtol=1e-13,gtol=1e-13)
        assert f.success
        return f.x
    zz=solve(y,z) if nonlinear else z
    steps=np.full(14,1e-5 if nonlinear else 1e-3)
    args=(predict,zz,y,sig,profile,lin,steps)
    ref=_frozen_score_operators()["recovery13f_score_response"](*args)
    got=conditional_profiled_score_response(*args,band_order=("g","r"),interior_solution=True)
    for k,v in ref.items():
        np.testing.assert_array_equal(got[k],v,err_msg=k)
    assert got["status"]=="CONDITIONAL_SCORE_RESPONSE"
    assert not got["covariance_calibrated"]
    if nonlinear:
        dy=rng.normal(size=len(y));h=1e-3
        fd=(solve(y+h*dy,zz)-solve(y-h*dy,zz))/(2*h)
        np.testing.assert_allclose(got["influence"]@dy,fd,rtol=3e-3,atol=2e-5)
    else:
        oracle=np.linalg.solve((X/sig[:,None]).T@(X/sig[:,None]),(X/sig[:,None]**2).T)
        np.testing.assert_allclose(got["influence"],oracle,rtol=1e-8,atol=1e-9)


def test_profiled_score_active_switch_and_bound_veto():
    from lsbpipe.photometry.spatial_inference import conditional_profiled_score_response
    rng=np.random.default_rng(21)
    X=rng.normal(size=(48,14));z=np.zeros(14);sig=np.ones(48)
    lin=np.zeros_like(X);lin[:,6:10]=X[:,6:10]
    profile=np.zeros(16,bool);profile[0]=True
    args=(lambda t:X@t,z,X@z,sig,profile,lin,np.full(14,1e-4))
    kw=dict(band_order=("g","r"),interior_solution=True)
    got=conditional_profiled_score_response(*args,**kw)
    assert got["status"]=="BLOCKED_SCORE_HESSIAN"
    assert got["active_switch_count"]>0 and "influence" not in got
    assert conditional_profiled_score_response(*args,**dict(kw,interior_solution=False))["status"]=="BLOCKED_PARAMETER_BOUND"
    with pytest.raises(ValueError,match="score design"):
        conditional_profiled_score_response(*args[:-1],np.zeros(14),**kw)


@pytest.mark.parametrize("nonlinear",[False,True])
def test_geometry_gls_score_frozen_and_perturbed_refit(nonlinear):
    from lsbpipe.photometry.annular_inference import conditional_gls_score_response
    rng=np.random.default_rng(1308)
    X=rng.normal(size=(16,6));Z=rng.normal(size=(16,4));p=rng.normal(size=6);g=rng.normal(size=4)
    V=rng.normal(size=(16,16));C=V@V.T+np.eye(16)
    N=rng.normal(size=16)*.2
    if nonlinear:
        def fun(p,g):
            return X@p+Z@g+N*p[0]*g[0]+.1*N*p[1]**2
        y=fun(p,g)+rng.normal(size=16)*.1
    else:
        def fun(p,g):
            return X@p+Z@g
        y=fun(p,g)
    L=np.linalg.cholesky(C)
    def solve(y,g,start):
        f=least_squares(lambda v:np.linalg.solve(L,fun(v,g)-y),start,ftol=1e-13,gtol=1e-13,xtol=1e-13)
        assert f.success
        return f.x
    p=solve(y,g,p) if nonlinear else p
    args=(fun,p,g,y,C,np.full(6,1e-4),np.full(4,1e-4))
    ref=_frozen_score_operators()["recovery13h_gls_response"](*args)
    got=conditional_gls_score_response(*args,band_order=("g","r"),interior_solution=True)
    for k,v in ref.items():
        np.testing.assert_array_equal(got[k],v,err_msg=k)
    assert got["status"]=="CONDITIONAL_GLS_RESPONSE"
    assert not got["covariance_calibrated"]
    if nonlinear:
        dy=rng.normal(size=16);dg=rng.normal(size=4);step=1e-3
        fd=(solve(y+step*dy,g+step*dg,p)-solve(y-step*dy,g-step*dg,p))/(2*step)
        np.testing.assert_allclose(got["flux_influence"]@dy+got["geometry_influence"]@dg,fd,rtol=.003,atol=2e-5)
    else:
        oracle=np.linalg.solve(X.T@np.linalg.solve(C,X),X.T@np.linalg.inv(C))
        np.testing.assert_allclose(got["flux_influence"],oracle,rtol=1e-8,atol=1e-9)
        np.testing.assert_allclose(got["geometry_influence"],-oracle@Z,rtol=1e-8,atol=1e-9)


def test_geometry_gls_score_covariance_and_bound_veto():
    from lsbpipe.photometry.annular_inference import conditional_gls_score_response
    args=(lambda p,g:np.zeros(16),np.zeros(6),np.zeros(4),np.zeros(16),
          np.zeros((16,16)),np.full(6,1e-4),np.full(4,1e-4))
    kw=dict(band_order=("g","r"),interior_solution=True)
    assert conditional_gls_score_response(*args,**kw)["status"]=="BLOCKED_COVARIANCE"
    assert conditional_gls_score_response(*args,**dict(kw,interior_solution=False))["status"]=="BLOCKED_PARAMETER_BOUND"
    with pytest.raises(ValueError,match="GLS score design"):
        conditional_gls_score_response(*args[:-1],np.zeros(4),**kw)


def test_recovery_score_replay_cache_and_site_signature():
    import importlib.util
    import sys
    path=Path(__file__).resolve().parents[1]/"scripts"/"replay_recovery13_score_core.py"
    spec=importlib.util.spec_from_file_location("recovery_score_replay_test",path)
    mod=importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
    calls=[]
    def f(x,y):
        calls.append(1)
        return x+y
    cached=mod.memoized_prediction(f)
    x=np.array([1.,2.])
    y=np.array([3.,4.])
    first=cached(x,y)
    first[:]=99.
    np.testing.assert_array_equal(cached(x.copy(),y.copy()),[4.,6.])
    assert len(calls)==1
    np.testing.assert_array_equal(cached(x,y+1.),[5.,7.])
    assert len(calls)==2
    cases={"a":dict(status="DIAGNOSTIC_NOT_ADOPTED",training_sha256="hash"),
           "b":dict(status="BLOCKED_FIT")}
    assert mod.site_signature(cases)==mod.site_signature(dict(reversed(list(cases.items()))))
    assert mod.CONFIG["f"]["calls"]==26 and mod.CONFIG["h"]["calls"]==195
    assert len(mod.COMMON)==16 and len(mod.EXTRA)==2


def _frozen_active_refit():
    import sys
    from types import ModuleType
    from unittest.mock import patch
    root=Path(__file__).resolve().parents[1]/"scripts"
    ns=dict(np=np,least_squares=least_squares)
    for file,names in (("benchmark_kdg61_spatial_injection.py",{"joint_transform"}),
                      ("benchmark_bk5n_robust_scale.py",{"transformed","recovery13j_objective","recovery13j_refit"})):
        tree=ast.parse((root/file).read_text(encoding="utf-8"))
        funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name in names]
        assert {v.name for v in funcs}==names
        exec(compile(ast.Module(body=funcs,type_ignores=[]),file,"exec"),ns)
    stub=ModuleType("benchmark_kdg61_spatial_injection")
    stub.joint_transform=ns["joint_transform"]
    return ns,patch.dict(sys.modules,{"benchmark_kdg61_spatial_injection":stub})


@pytest.mark.parametrize("sign",[-1.,1.])
def test_profiled_local_refit_frozen_and_active_set(sign):
    from lsbpipe.photometry.spatial_inference import (
        conditional_profiled_residuals,conditional_profiled_local_refit)
    pred=lambda z:np.repeat(z[0],4)
    z=np.zeros(1);sig=np.ones(4);profile=np.array([True])
    y=np.array([sign,0.,0.,0.])
    lo=np.array([-5.]);hi=np.array([5.])
    ns,patcher=_frozen_active_refit()
    kw=dict(band_order=("g","r"))
    with patcher:
        ref=ns["recovery13j_refit"](pred,z,y,sig,profile,lo,hi)
        np.testing.assert_array_equal(
            conditional_profiled_residuals(pred(z),y,sig,profile,**kw),
            ns["recovery13j_objective"](pred(z),y,sig,profile))
    got=conditional_profiled_local_refit(pred,z,y,sig,profile,lo,hi,**kw)
    for key in ref:
        np.testing.assert_array_equal(got[key],ref[key],err_msg=key)
    assert got.success and not got.science_adopted
    if sign>0:
        np.testing.assert_array_equal(got.x,z)
    else:
        assert -1.<got.x[0]<0.


def test_profiled_residuals_joint_scalar_loss_and_invalid_inputs():
    from lsbpipe.photometry.spatial_inference import (
        conditional_profiled_residuals,conditional_profiled_local_refit)
    y=np.array([4.,-3.,-2.,1.,-5.,2.])
    sig=np.array([1.,2.,1.,2.,3.,1.])
    profile=np.array([True,False])
    mu=np.zeros_like(y)
    kw=dict(band_order=("g","r"))
    r=(mu-y)/sig
    rt=r[:4].reshape(2,2).copy()
    rt[profile]=np.maximum(rt[profile],0.)
    expected=8.*(np.sqrt(1.+np.sum(rt**2,axis=1)/4.)-1.).sum()
    expected+=8.*(np.sqrt(1.+r[4:]**2/4.)-1.).sum()
    got=conditional_profiled_residuals(mu,y,sig,profile,**kw)
    np.testing.assert_allclose(got@got,expected,rtol=1e-14)
    with pytest.raises(ValueError,match="residual operands"):
        conditional_profiled_residuals(mu,y,sig*0,profile,**kw)
    with pytest.raises(ValueError,match="residual operands"):
        conditional_profiled_residuals(mu,y,sig,profile.astype(int),**kw)
    with pytest.raises(ValueError,match="start or bounds"):
        conditional_profiled_local_refit(lambda z:mu,[0.],y,sig,profile,[1.],[2.],**kw)


def _frozen_hybrid_scene():
    from scipy.signal import fftconvolve
    path=Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_joint_scene.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    names={"make_groups","group_mean","response_matrix"}
    funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name in names]
    assert {v.name for v in funcs}==names
    ns=dict(np=np,fftconvolve=fftconvolve,TILE=64)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    return ns


@pytest.mark.parametrize("dtype",[np.float32,np.float64])
def test_native_hybrid_scene_frozen_and_direct_psf_oracle(dtype):
    from scipy.signal import fftconvolve
    from lsbpipe.photometry.spatial_inference import (
        native_hybrid_scene_groups,native_hybrid_group_means,native_hybrid_radial_response)
    ns=_frozen_hybrid_scene()
    y,x=np.indices((45,47))
    rad=np.hypot(x-23.,y-22.)
    use=(rad<14)&((x+y)%7!=0)
    fine=rad<8
    union=x%3==0
    origin=(59,61)
    bands=("r","g")
    grid="synthetic-native"
    grp=native_hybrid_scene_groups(use,fine,union,origin=origin,
                fine_tile_size=4,coarse_tile_size=64,grid_id=grid)
    keys,g,n=ns["make_groups"](use,fine,union,origin)
    for k,ref in (("group_keys",keys),("groups",g),("counts",n)):
        np.testing.assert_array_equal(grp[k],ref)
    np.testing.assert_array_equal(grp["core"],keys[:,0]==0)
    np.testing.assert_array_equal(grp["outer_profile_candidates"],(~grp["core"])&(keys[:,3]==1))
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    kernels={"r":k,"g":k.T.copy()}
    # Ensure negative outer GROUP means, not merely negative individual pixels.
    profile=np.exp(-nodes/4)-.10
    images={b:fftconvolve(np.interp(rad,nodes,profile),kernels[b],mode="same").astype(dtype)
            for b in bands}
    ivars={b:(1.3+x*.7+y*.2).astype(dtype) for b in bands}
    for b in bands:
        images[b][~use]=np.nan
        ivars[b][~use]=0.
    kw=dict(band_order=bands,grid_id=grid)
    stats=native_hybrid_group_means(grp,images,ivars=ivars,**kw)
    R=native_hybrid_radial_response(grp,rad,nodes,kernels,**kw)["response"]
    for j,b in enumerate(bands):
        mu=ns["group_mean"](images[b],g,n)
        var=np.divide(1.,ivars[b],out=np.zeros_like(ivars[b],dtype=float),where=ivars[b]>0)
        np.testing.assert_array_equal(stats["mean"][:,j],mu)
        np.testing.assert_array_equal(stats["formal_mean_variance"][:,j],ns["group_mean"](var,g,n)/n)
        np.testing.assert_array_equal(R[j],ns["response_matrix"](rad,nodes,g,n,kernels[b]))
        direct=fftconvolve(np.interp(rad,nodes,profile),kernels[b],mode="same")
        np.testing.assert_allclose(R[j]@profile,ns["group_mean"](direct,g,n),rtol=1e-10,atol=1e-12)
        np.testing.assert_allclose(n@mu,images[b][use].astype(float).sum(),atol=1e-12)
    # Require both signs independently in each band after aggregation.
    assert np.all(np.any(stats["mean"]<0,axis=0))
    assert np.all(np.any(stats["mean"]>0,axis=0))
    assert not grp["science_adopted"] and not stats["covariance_calibrated"]


def test_native_hybrid_group_vetoes_and_no_ivar_template():
    from lsbpipe.photometry.spatial_inference import (
        native_hybrid_scene_groups,native_hybrid_group_means,native_hybrid_radial_response)
    y,x=np.indices((13,13))
    rad=np.hypot(x-6.,y-6.)
    use=rad<4
    kw=dict(origin=(0,0),fine_tile_size=4,coarse_tile_size=64,grid_id="synthetic")
    g=native_hybrid_scene_groups(use,rad<2,x%2==0,**kw)
    band=dict(band_order=("g",),grid_id="synthetic")
    out=native_hybrid_group_means(g,{"g":np.ones_like(rad)},**band)
    np.testing.assert_array_equal(out["mean"],np.ones((len(g["counts"]),1)))
    assert out["formal_mean_variance"] is None
    with pytest.raises(ValueError,match="grouping metadata"):
        native_hybrid_scene_groups(use.astype(int),rad<2,x%2==0,**kw)
    with pytest.raises(ValueError,match="count mismatch"):
        native_hybrid_group_means(dict(g,counts=g["counts"]+1),{"g":rad},**band)
    with pytest.raises(ValueError,match="IVAR"):
        native_hybrid_group_means(g,{"g":rad},ivars={"g":rad*0},**band)
    with pytest.raises(ValueError,match="compatible"):
        native_hybrid_group_means(g,{"g":rad},**dict(band,grid_id="wrong"))
    edge=native_hybrid_scene_groups(rad<7,rad<2,x%2==0,**kw)
    with pytest.raises(ValueError,match="crop padding"):
        native_hybrid_radial_response(edge,rad,np.arange(0.,11.,.25),
                                      {"g":np.ones((3,3))/9},**band)


def _frozen_fixed_scene():
    from scipy.special import gammaincinv,gammaln
    root=Path(__file__).resolve().parents[1]/"scripts"
    ns=dict(np=np,least_squares=least_squares,sersic_intensity=sersic_intensity,
            gammaincinv=gammaincinv,gammaln=gammaln)
    for file,names in (("benchmark_kdg61_spatial_injection.py",{"total","joint_transform"}),
                      ("benchmark_bk5n_joint_scene.py",{"fit_scene"})):
        tree=ast.parse((root/file).read_text(encoding="utf-8"))
        funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name in names]
        assert {v.name for v in funcs}==names
        exec(compile(ast.Module(body=funcs,type_ignores=[]),file,"exec"),ns)
    return ns["fit_scene"]


def _fixed_scene_fixture(has,profiled):
    nodes=np.arange(0.,101.)
    R=np.stack([np.eye(len(nodes))]*2)
    p=np.array([[.018,26.,.7],[.032,30.,.9]])
    counts=np.ones(len(nodes),int)
    core=nodes<15.
    signal=np.column_stack([R[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
    k=np.exp(-nodes**2/8.)
    k/=k.sum()
    template=np.column_stack([k,k]) if has else None
    flux=np.array([.3,.5]) if has else np.zeros(2)
    data=signal+(template*flux if has else 0.)
    profile=(~core)&(np.arange(len(nodes))%3==0) if profiled else None
    if profile is not None:
        data=data+profile[:,None]*np.array([.001,.002])
    return (data,np.full_like(data,.0005),R,nodes,template,p.copy(),counts,core),p,flux,profile


@pytest.mark.parametrize("has,profiled",[(False,False),(True,False),(True,True)])
def test_fixed_scene_frozen_parity_and_flux_closure(has,profiled):
    from lsbpipe.photometry.spatial_inference import fit_conditional_fixed_scene
    args,p,flux,profile=_fixed_scene_fixture(has,profiled)
    q,area=.7,.262**2
    ref=_frozen_fixed_scene()(*args,[0.,0.,q,0.],area,profile_rows=profile)
    got=fit_conditional_fixed_scene(*args,band_order=("g","r"),grid_id="synthetic",
                                  axis_ratio=q,pixel_area_arcsec2=area,profile_rows=profile)
    for key,val in ref.items():
        np.testing.assert_array_equal(got[key],val,err_msg=key)
    assert got["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(got["parameters"],p,rtol=1e-5,atol=1e-8)
    np.testing.assert_allclose(got["compact_flux_nMgy"],flux,rtol=1e-5,atol=1e-8)
    assert got["conditional_covariance"] is None and not got["science_adopted"]
    assert got["galaxy_total_kind"]=="UNTRUNCATED_MODEL_EXTRAPOLATION"
    if profiled:
        np.testing.assert_allclose(got["nuisance_support_nMgy"],
                                   profile.sum()*np.array([.001,.002]),atol=1e-8)
    np.testing.assert_allclose(got["galaxy_support_nMgy"]+got["compact_support_nMgy"]
                +got.get("nuisance_support_nMgy",0.)+got["residual_signed_nMgy"],
                got["observed_support_nMgy"],rtol=1e-12,atol=1e-10)


def test_fixed_scene_vetoes_and_unidentifiable_compact_component():
    from lsbpipe.photometry.spatial_inference import fit_conditional_fixed_scene
    args,_,_,_=_fixed_scene_fixture(False,False)
    kw=dict(band_order=("g","r"),grid_id="synthetic",axis_ratio=.7,pixel_area_arcsec2=.262**2)
    bad=list(args)
    bad[4]=np.zeros_like(args[0])
    got=fit_conditional_fixed_scene(*bad,**kw)
    assert got["status"]=="BLOCKED_FIT"
    assert got["scaled_raw_jacobian_rank"]<8
    with pytest.raises(ValueError,match="outer profile"):
        fit_conditional_fixed_scene(*args,profile_rows=args[-1].copy(),**kw)
    bad[4]=np.ones_like(args[0])
    with pytest.raises(ValueError,match="compact mean response"):
        fit_conditional_fixed_scene(*bad,**kw)
    with pytest.raises(ValueError,match="fixed scene operands"):
        fit_conditional_fixed_scene(*args,**dict(kw,axis_ratio=0.))


def test_scene06e_replay_history_audits_after_discrete_mismatch():
    import importlib.util
    import sys
    path=Path(__file__).resolve().parents[1]/"scripts"/"replay_scene06e_native_core.py"
    spec=importlib.util.spec_from_file_location("scene06e_replay_test",path)
    mod=importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
    stats=dict(float_values=0,discrete_values=0,violations=0)
    fields,issues={},[]
    mod.audit_complete(dict(nfev=3,flux=np.array([1.,2.001]),ok=True),
                       dict(nfev=4,flux=[1.,2.],ok=True),"fit",stats,fields,issues)
    assert stats==dict(float_values=2,discrete_values=1,violations=1)
    assert len(issues)==1 and issues[0]["path"]=="fit/nfev"
    assert fields["flux"]["violations"]==1
    assert len(mod.PARENT_NAMES)==10 and set(mod.PARENT_NAMES)<=set(mod.PARENTS)

def _frozen_joint_sky():
    from scipy.special import gammaincinv,gammaln
    root=Path(__file__).resolve().parents[1]/"scripts"
    ns=dict(np=np,least_squares=least_squares,sersic_intensity=sersic_intensity,
            gammaincinv=gammaincinv,gammaln=gammaln,FIT_BANDS=("g","r"))
    for file,names in (("benchmark_kdg61_spatial_injection.py",{"total","joint_transform"}),
                       ("benchmark_bk5n_robust_scale.py",{"transformed"}),
                       ("benchmark_bk5n_joint_scene.py",{"joint_sky_fit"})):
        tree=ast.parse((root/file).read_text(encoding="utf-8"))
        funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name in names]
        assert {v.name for v in funcs}==names
        # The frozen solver imports transformed locally; supply the identical
        # AST-extracted helper without importing the full benchmark driver.
        for f in funcs:
            if f.name=="joint_sky_fit":
                f.body=[v for v in f.body if not (isinstance(v,ast.ImportFrom)
                         and v.module=="benchmark_bk5n_robust_scale")]
        exec(compile(ast.Module(body=funcs,type_ignores=[]),file,"exec"),ns)
    ns["variable_geometry_prediction"]=_frozen_geometry_ops()["variable_geometry_prediction"]
    return ns["joint_sky_fit"]


def _joint_sky_fixture(degree,compact,profiled):
    nodes=np.arange(0.,201.)
    p=np.array([[.018,26.,.7],[.032,30.,.9]])
    R=np.eye(len(nodes))
    X=np.column_stack((np.ones(100),np.linspace(-.8,.8,100),np.sin(np.arange(100))))
    c=np.array([[.0002,.00003,-.00004],[-.0001,.00004,.00005]])
    if degree=="constant":
        c[:,1:]=0.
    k=np.exp(-nodes[:100]**2/8.)
    k/=k.sum()
    template=np.column_stack((k,k)) if compact else None
    flux=np.array([.3,.5]) if compact else np.zeros(2)
    core=nodes[:100]<15.
    profile=(~core)&(np.arange(100)%3==0) if profiled else np.zeros(100,bool)
    d=np.column_stack([R[:100]@sersic_intensity(nodes,*v) for v in p])+X@c.T
    if compact:
        d+=template*flux
    d+=profile[:,None]*np.array([.001,.002])
    phi=np.arange(64)*2*np.pi/64
    E=np.column_stack((np.ones(64),1.6*np.cos(phi),1.6*np.sin(phi)))
    q=(E[:,1]>=0).astype(int)+2*(E[:,2]>=0).astype(int)
    sky={}
    for j,b in enumerate(("g","r")):
        rr=R[120:184]
        sky[b]=dict(data=rr@sersic_intensity(nodes,*p[j])+E@c[j],
                    variance=np.full(64,1e-10),design=E,quadrant=q,nodes=nodes,response=rr,full_target_hull=True)
    args=(d,np.full_like(d,.0005),[R[:100]]*2,nodes,template,p.copy(),
          np.ones(100,int),core,X,sky,np.full(2,.0005),degree,profile)
    return args,p,c,flux


@pytest.mark.parametrize("degree,compact,profiled,omit",
                         [("constant",False,False,None),("plane",True,True,0)])
def test_joint_sky_frozen_parity_and_recovery(degree,compact,profiled,omit):
    from lsbpipe.photometry.spatial_inference import fit_conditional_joint_sky
    a,p,c,flux=_joint_sky_fixture(degree,compact,profiled)
    q,area=.7,.262**2
    ref=_frozen_joint_sky()(*a[:8],[0.,0.,q,0.],area,*a[8:],omit=omit)
    got=fit_conditional_joint_sky(*a,band_order=("g","r"),grid_id="synthetic",
                                  axis_ratio=q,pixel_area_arcsec2=area,omit=omit)
    for key,val in ref.items():
        np.testing.assert_equal(got[key],val,err_msg=key)
    assert got["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(got["parameters"],p,rtol=1e-5,atol=1e-8)
    np.testing.assert_allclose(got["sky_coefficients_nMgy_pix"],c[:,:1 if degree=="constant" else 3],
                               rtol=1e-5,atol=1e-9)
    np.testing.assert_allclose(got["compact_flux_nMgy"],flux,rtol=1e-5,atol=1e-8)
    assert not got["science_adopted"] and got["conditional_covariance"] is None


def test_joint_sky_holdout_is_prediction_only_and_vetoes():
    from lsbpipe.photometry.spatial_inference import fit_conditional_joint_sky
    a,_,_,_=_joint_sky_fixture("plane",False,False)
    kw=dict(band_order=("g","r"),grid_id="synthetic",axis_ratio=.7,pixel_area_arcsec2=.262**2,omit=0)
    base=fit_conditional_joint_sky(*a,**kw)
    b=list(a)
    b[9]={name:dict(t,data=t["data"]+(t["quadrant"]==0)*.05) for name,t in a[9].items()}
    changed=fit_conditional_joint_sky(*b,**kw)
    for key in ("parameters","sky_coefficients_nMgy_pix","objective"):
        np.testing.assert_array_equal(base[key],changed[key])
    for name in ("g","r"):
        assert changed["external"][name]["test_mae"]>base["external"][name]["test_mae"]+.049
    b[9]["g"]["full_target_hull"]=False
    assert fit_conditional_joint_sky(*b,**kw)["status"]=="BLOCKED_EXTERNAL_SKY_SUPPORT"
    b=list(a);b[12]=a[7].copy()
    with pytest.raises(ValueError,match="joint sky operands"):
        fit_conditional_joint_sky(*b,**kw)
    b=list(a);b[9]={"g":dict(a[9]["g"],variance=np.zeros(64)),"r":a[9]["r"]}
    with pytest.raises(ValueError,match="external sky operands"):
        fit_conditional_joint_sky(*b,**kw)

def test_native_external_sky_groups_frozen_and_padded_psf():
    from lsbpipe.photometry.spatial_inference import (
        native_external_sky_groups,native_hybrid_group_means,native_hybrid_radial_response)
    from lsbpipe.photometry.residual_sky_diagnostic import features
    from scipy.signal import fftconvolve
    path=Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_scene_sky.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    ns=dict(np=np,TILE=4,features=features)
    exec(compile(ast.Module(body=[v for v in tree.body if isinstance(v,ast.FunctionDef)
                                 and v.name=="blocks"],type_ignores=[]),str(path),"exec"),ns)
    y,x=np.indices((13,13))
    e=x-6.5;n=y-4.
    data=(x*.03-y*.04).astype(np.float32)
    safe=np.ones_like(x,bool)
    safe[0:4,0:4]=False
    safe[0:2,0:4]=True
    safe[8:12,8:12]=False
    data[~safe]=np.nan
    got=native_external_sky_groups(data,safe,e,n,brick="test",tile_size=4,grid_id="synthetic")
    assert got["records"]==ns["blocks"](data,safe,e,n,"test")
    assert len(got["records"])==5
    assert np.all(got["groups"][12,:]==-1) and np.all(got["groups"][:,12]==-1)
    assert np.all(got["groups"][:,4:8]==-1)
    assert np.all(got["groups"][8:12,8:12]==-1)
    ivar=(2.+x*.1+y*.2).astype(np.float32)
    ivar[~safe]=0
    stats=native_hybrid_group_means(got,{"g":data},ivars={"g":ivar},
                                  band_order=("g",),grid_id="synthetic")
    keep=got["groups"]>=0
    idx=got["groups"][keep];counts=got["counts"]
    var=np.divide(1.,ivar,out=np.zeros_like(ivar,dtype=float),where=ivar>0)
    np.testing.assert_array_equal(stats["formal_mean_variance"][:,0],
                   np.bincount(idx,weights=var[keep])/counts/counts)
    padded=dict(got,groups=np.pad(got["groups"],2,constant_values=-1))
    yy,xx=np.indices(padded["groups"].shape)
    rad=np.hypot(xx-8.,yy-8.)
    nodes=np.arange(0.,rad.max()+2.,.25)
    k=np.array([[0.,0.,0.],[.1,.6,.2],[0.,.1,0.]])
    R=native_hybrid_radial_response(padded,rad,nodes,{"g":k},
                          band_order=("g",),grid_id="synthetic")["response"][0]
    v=np.exp(-nodes/3.)
    direct=fftconvolve(np.interp(rad,nodes,v),k,mode="same")
    keep=padded["groups"]>=0
    expected=np.bincount(padded["groups"][keep],weights=direct[keep])/counts
    np.testing.assert_allclose(R@v,expected,rtol=1e-10,atol=1e-12)


def test_native_external_sky_empty_and_invalid_support():
    from lsbpipe.photometry.spatial_inference import native_external_sky_groups
    y,x=np.indices((8,8))
    safe=np.zeros_like(x,bool)
    kw=dict(brick="test",tile_size=4,grid_id="synthetic")
    got=native_external_sky_groups(x,safe,x,y,**kw)
    assert not got["records"] and not got["counts"].size
    assert np.all(got["groups"]==-1)
    with pytest.raises(ValueError,match="external sky operands"):
        native_external_sky_groups(x,safe.astype(int),x,y,**kw)
    safe[:4,:4]=True
    bad=x.astype(float);bad[0,0]=np.nan
    with pytest.raises(ValueError,match="external sky operands"):
        native_external_sky_groups(bad,safe,x,y,**kw)

def _frozen_geometry_ops():
    from scipy.special import gammaincinv,gammaln
    from scipy.signal import fftconvolve
    root=Path(__file__).resolve().parents[1]/"scripts"
    ns=dict(np=np,least_squares=least_squares,sersic_intensity=sersic_intensity,
            fftconvolve=fftconvolve,gammaincinv=gammaincinv,gammaln=gammaln)
    for file,names in (("benchmark_kdg61_spatial_injection.py",{"total","joint_transform"}),
                       ("benchmark_bk5n_joint_scene.py",{"native_geometry_adjoint",
                           "variable_geometry_prediction","fit_variable_geometry"})):
        tree=ast.parse((root/file).read_text(encoding="utf-8"))
        funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name in names]
        assert {v.name for v in funcs}==names
        exec(compile(ast.Module(body=funcs,type_ignores=[]),file,"exec"),ns)
    return ns


def _geometry_fixture():
    from lsbpipe.photometry.spatial_inference import (
        native_hybrid_scene_groups,build_native_geometry_adjoint)
    y,x=np.indices((61,63),dtype=float)
    e=(x-31)*.8;n=(y-30)*.8
    use=(np.hypot(e,n)<17)&((x+y)%7!=0)
    grp=native_hybrid_scene_groups(use,use,np.zeros_like(use),origin=(0,0),
                            fine_tile_size=4,coarse_tile_size=64,grid_id="synthetic")
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    op=build_native_geometry_adjoint(grp,k,e,n,grid_id="synthetic")
    return grp,k,e,n,op


def test_native_geometry_adjoint_exact_frozen_and_direct_oracle():
    from scipy.signal import fftconvolve
    from lsbpipe.photometry.spatial_inference import native_variable_geometry_prediction
    grp,k,e,n,op=_geometry_fixture()
    frozen=_frozen_geometry_ops()
    A,ee,nn=frozen["native_geometry_adjoint"](grp["groups"],grp["counts"],k,e,n)
    for a,b in ((op["matrix"].data,A.data),(op["matrix"].indices,A.indices),
                (op["matrix"].indptr,A.indptr),(op["east_arcsec"],ee),(op["north_arcsec"],nn)):
        np.testing.assert_array_equal(a,b)
    node=np.array([1.3,-.9,.61,33.])
    p=np.array([.018,12.,.7])
    actual=native_variable_geometry_prediction(op,p,node,grid_id="synthetic")
    np.testing.assert_array_equal(actual,frozen["variable_geometry_prediction"]((A,ee,nn),p,node))
    x=e-node[0];y=n-node[1];pa=np.deg2rad(node[3])
    rad=np.hypot(x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/node[2])
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    direct=fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*p)),k,mode="same")
    keep=grp["groups"]>=0
    expected=np.bincount(grp["groups"][keep],weights=direct[keep])/grp["counts"]
    np.testing.assert_allclose(actual,expected,rtol=1e-10,atol=1e-12)


@pytest.mark.parametrize("free",[False,True])
def test_conditional_geometry_exact_frozen_and_recovery(free):
    from scipy.signal import fftconvolve
    from lsbpipe.photometry.spatial_inference import (
        native_variable_geometry_prediction,fit_conditional_variable_geometry)
    grp,k,e,n,op=_geometry_fixture()
    counts=grp["counts"];keep=grp["groups"]>=0
    p=np.array([[.018,12.,.7],[.032,12.,.7]])
    node=np.array([1.3,-.9,.61,33.])
    refnode=np.array([0.,0.,.7,20.]) if free else node.copy()
    im=np.zeros_like(e);im[30,32]=1.
    t=np.bincount(grp["groups"][keep],weights=fftconvolve(im,k,mode="same")[keep])/counts
    template=np.column_stack((t,t));amp=np.array([.02,.04])
    data=np.column_stack([native_variable_geometry_prediction(op,v,node,grid_id="synthetic")
                          for v in p])+template*amp
    sigma=np.full_like(data,.0005);start=np.r_[p.ravel(),amp]
    profile=np.zeros(len(counts),bool)
    args=(data,sigma,template,start,refnode,counts)
    old=(op["matrix"],op["east_arcsec"],op["north_arcsec"])
    ref=_frozen_geometry_ops()["fit_variable_geometry"](*args[:2],[old,old],
                                    *args[2:],profile,.8**2,free)
    got=fit_conditional_variable_geometry(*args[:2],{"g":op,"r":op},*args[2:],
                         grp["core"],profile,band_order=("g","r"),grid_id="synthetic",
                         pixel_area_arcsec2=.8**2,free=free)
    for key,val in ref.items():
        np.testing.assert_equal(got[key],val,err_msg=key)
    assert got["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(got["geometry_node"],node,rtol=1e-4,atol=1e-4)
    np.testing.assert_allclose(got["parameters"],p,rtol=1e-4,atol=1e-7)
    np.testing.assert_allclose(got["compact_flux_nMgy"],amp,rtol=1e-4,atol=1e-7)
    assert not got["geometry_adopted"] and got["conditional_covariance"] is None


def test_native_geometry_vetoes():
    from lsbpipe.photometry.spatial_inference import (
        native_hybrid_scene_groups,build_native_geometry_adjoint,native_variable_geometry_prediction,
        fit_conditional_variable_geometry)
    grp,k,e,n,op=_geometry_fixture()
    with pytest.raises(ValueError,match="coordinates or PSF"):
        build_native_geometry_adjoint(grp,k*2,e,n,grid_id="synthetic")
    edge=native_hybrid_scene_groups(np.ones_like(e,bool),np.ones_like(e,bool),np.zeros_like(e,bool),
                           origin=(0,0),fine_tile_size=4,coarse_tile_size=64,grid_id="synthetic")
    with pytest.raises(ValueError,match="crop padding"):
        build_native_geometry_adjoint(edge,k,e,n,grid_id="synthetic")
    with pytest.raises(ValueError,match="compatible"):
        native_variable_geometry_prediction(op,[.02,12.,.7],[0.,0.,.7,20.],grid_id="other")
    with pytest.raises(ValueError,match="geometry model"):
        native_variable_geometry_prediction(op,[.02,12.,.7],[0.,0.,0.,20.],grid_id="synthetic")
    counts=grp["counts"];data=np.ones((len(counts),2))*.01
    with pytest.raises(ValueError,match="geometry fit operands"):
        fit_conditional_variable_geometry(data,data,{"g":op,"r":op},None,
             [.02,12.,.7]*2,[0.,0.,.7,20.],counts,grp["core"],grp["core"],
             band_order=("g","r"),grid_id="synthetic",pixel_area_arcsec2=.64,free=True)

def test_geom08a_sparse_replay_contract():
    import importlib.util
    import sys
    path=Path(__file__).resolve().parents[1]/"scripts"/"replay_scene06e_native_core.py"
    spec=importlib.util.spec_from_file_location("geom08a_replay_test",path)
    mod=importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
    assert len(mod.GEOM08A_PARENT_NAMES)==13
    assert set(mod.GEOM08A_PARENT_NAMES)<=set(mod.PARENTS)
    _,_,_,_,op=_geometry_fixture()
    A=op["matrix"]
    ref=(A.copy(),op["east_arcsec"].copy(),op["north_arcsec"].copy())
    assert mod.compare_geometry_adjoint(op,ref)==dict(n_active_model_pixels=A.shape[1],nnz=A.nnz)
    ref[0].data[0]+=1e-12
    with pytest.raises(AssertionError):
        mod.compare_geometry_adjoint(op,ref)

def _joint_geometry_sky_fixture(degree,compact):
    from lsbpipe.photometry.spatial_inference import (
        native_hybrid_scene_groups,build_native_geometry_adjoint,native_variable_geometry_prediction)
    from scipy.signal import fftconvolve
    yy,xx=np.indices((91,93),dtype=float)
    e=(xx-46)*1.5;n=(yy-45)*1.5
    rr=np.hypot(e,n)
    k=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    true=np.array([1.3,-.9,.61,33.]);node=np.array([0.,0.,.7,20.])
    p=np.array([[.018,12.,.7],[.032,12.,.7]])
    def groups(use,gid):
        return native_hybrid_scene_groups(use,use,np.zeros_like(use),origin=(0,0),
                            fine_tile_size=4,coarse_tile_size=64,grid_id=gid)
    def mean(a,grp):
        keep=grp["groups"]>=0
        return np.bincount(grp["groups"][keep],weights=a[keep])/grp["counts"]
    def design(grp):
        return np.column_stack((np.ones(len(grp["counts"])),mean(e,grp)/100.,mean(n,grp)/100.))
    def pred(op,v):
        return native_variable_geometry_prediction(op,v,true,grid_id=op["grid_id"])
    grp=groups(rr<22,"target")
    op=build_native_geometry_adjoint(grp,k,e,n,grid_id="target")
    X=design(grp)
    c=np.array([[.0002,.00003,-.00004],[-.0001,.00004,.00005]])
    if degree=="constant": c[:,1:]=0.
    d=np.column_stack([pred(op,v) for v in p])+X@c.T
    template=None;flux=np.zeros(2)
    if compact:
        im=np.zeros_like(e);im[45,46]=1.
        t=mean(fftconvolve(im,k,mode="same"),grp)
        template=np.column_stack((t,t));flux=np.array([.02,.04])
        d+=template*flux
    safe=(rr>38)&(rr<58)
    pieces=[]
    for side,mask in enumerate((safe&(e<0),safe&(e>=0))):
        gid="external-"+str(side)
        sg=groups(mask,gid)
        sop=build_native_geometry_adjoint(sg,k,e,n,grid_id=gid)
        pieces.append((sop,design(sg)))
    E=np.concatenate([a[1] for a in pieces])
    quad=(E[:,1]>=0).astype(int)+2*(E[:,2]>=0).astype(int)
    sky={}
    for j,b in enumerate(("g","r")):
        sky[b]=dict(data=np.concatenate([pred(sop,p[j]) for sop,_ in pieces])+E@c[j],
                    variance=np.full(len(E),1e-10),design=E,quadrant=quad,
                    full_target_hull=True,geometry_operators=[a[0] for a in pieces])
    core=np.zeros(len(d),bool);profile=core.copy()
    args=(d,np.full_like(d,.0005),None,None,template,p.copy(),grp["counts"],core,
          X,sky,np.full(2,.0005),degree,profile)
    return args,{"g":op,"r":op},node,true,p,c,flux


@pytest.mark.parametrize("degree,compact,omit",
                         [("plane",False,None),("constant",True,0)])
def test_joint_geometry_sky_frozen_recovery_and_holdout(degree,compact,omit):
    from lsbpipe.photometry.spatial_inference import fit_conditional_joint_sky
    a,ops,node,true,p,c,flux=_joint_geometry_sky_fixture(degree,compact)
    def as_tuple(op):
        return op["matrix"],op["east_arcsec"],op["north_arcsec"]
    old_sky={b:dict(t,geometry_operators=[as_tuple(op) for op in t["geometry_operators"]])
             for b,t in a[9].items()}
    old_args=(*a[:9],old_sky,*a[10:])
    gs=true+np.array([.3,-.2,.01,1.]) if omit is None else None
    ref=_frozen_joint_sky()(*old_args[:8],node,1.5**2,*old_args[8:],
                         omit=omit,geometry_operators=[as_tuple(ops[b]) for b in ("g","r")],
                         geometry_start=gs)
    kw=dict(band_order=("g","r"),grid_id="target",axis_ratio=node[2],pixel_area_arcsec2=1.5**2,
            omit=omit,geometry_operators=ops,reference_node=node,geometry_start=gs)
    got=fit_conditional_joint_sky(*a,**kw)
    for key,val in ref.items():
        np.testing.assert_equal(got[key],val,err_msg=key)
    assert got["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(got["geometry_node"],true,rtol=1e-4,atol=1e-4)
    np.testing.assert_allclose(got["parameters"],p,rtol=1e-4,atol=1e-7)
    np.testing.assert_allclose(got["sky_coefficients_nMgy_pix"],c[:,:1 if degree=="constant" else 3],
                               rtol=1e-4,atol=1e-9)
    np.testing.assert_allclose(got["compact_flux_nMgy"],flux,rtol=1e-4,atol=1e-7)
    assert got["conditional_covariance"] is None and not got["geometry_adopted"]
    if omit is not None:
        changed=list(a)
        changed[9]={b:dict(t,data=t["data"]+(t["quadrant"]==omit)*.05) for b,t in a[9].items()}
        other=fit_conditional_joint_sky(*changed,**kw)
        for key in ("geometry_node","parameters","sky_coefficients_nMgy_pix","objective"):
            np.testing.assert_array_equal(other[key],got[key])
        for b in ("g","r"):
            assert other["external"][b]["test_mae"]>got["external"][b]["test_mae"]+.049


def test_joint_geometry_sky_vetoes():
    from lsbpipe.photometry.spatial_inference import fit_conditional_joint_sky
    a,ops,node,true,_,_,_=_joint_geometry_sky_fixture("plane",False)
    kw=dict(band_order=("g","r"),grid_id="target",axis_ratio=node[2],pixel_area_arcsec2=1.5**2,
            omit=0,geometry_operators=ops,reference_node=node)
    with pytest.raises(ValueError,match="holdout uses fixed perturbation"):
        fit_conditional_joint_sky(*a,**dict(kw,geometry_start=true))
    with pytest.raises(ValueError,match="reference node"):
        fit_conditional_joint_sky(*a,**dict(kw,axis_ratio=.6))
    b=list(a)
    b[9]=dict(a[9],g=dict(a[9]["g"],geometry_operators=a[9]["g"]["geometry_operators"][:1]))
    with pytest.raises(ValueError,match="row census"):
        fit_conditional_joint_sky(*b,**kw)
    b[9]=dict(a[9],g=dict(a[9]["g"],full_target_hull=False))
    assert fit_conditional_joint_sky(*b,**kw)["status"]=="BLOCKED_EXTERNAL_SKY_SUPPORT"

def test_geom08c_replay_parent_contract():
    import importlib.util
    import sys
    path=Path(__file__).resolve().parents[1]/"scripts"/"replay_scene06e_native_core.py"
    spec=importlib.util.spec_from_file_location("geom08c_replay_test",path)
    mod=importlib.util.module_from_spec(spec)
    sys.path.insert(0,str(path.parent))
    try:
        spec.loader.exec_module(mod)
    finally:
        sys.path.pop(0)
    assert len(mod.GEOM08C_PARENT_NAMES)==len(set(mod.GEOM08C_PARENT_NAMES))==15
    assert mod.GEOM08C_PARENT_NAMES[:13]==mod.GEOM08A_PARENT_NAMES
    assert set(mod.GEOM08C_PARENT_NAMES)<=set(mod.PARENTS)
    assert {"geom08c_fits","sky07_external","geom08c_reference_node"}<=set(mod.GEOM08C_HISTORY_FIELDS)
