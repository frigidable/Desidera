import numpy as np
import pytest
from scipy.special import gammaincinv

from lsbpipe.photometry.radial_models import (
    EllipseNode, NestedEllipse, sersic_intensity, sersic_model_total,
    signed_curve_of_growth, conditional_plateau,
)


def test_constant_ellipse_and_sersic_normalization():
    node=EllipseNode(1.,2.,.6,0.)
    g=NestedEllipse(node,node,10.,70.)
    np.testing.assert_allclose(g.radius(np.array([1.,4.,1.]),
                                      np.array([2.,2.,7.])),[0.,5.,5.],atol=1e-12)
    m=sersic_model_total(g,.3,10.,1.)
    b=gammaincinv(2.,.5)
    assert m["model_total"]==pytest.approx(2*np.pi*.6*.3*100/b**2)
    assert m["model_half_light_arcsec"]==pytest.approx(10.)
    assert m["kind"]=="UNTRUNCATED_MODEL_EXTRAPOLATION"


def test_nested_ellipse_inverts_moving_contours():
    g=NestedEllipse(EllipseNode(0,0,.6,44),EllipseNode(.3,.5,.67,48),10,70)
    a=np.array([5.,20.,40.,69.,90.])
    x,y,q,pa=g.at(a)
    phi=.7
    e=x+a*np.cos(phi)*np.sin(pa)+a*q*np.sin(phi)*np.cos(pa)
    n=y+a*np.cos(phi)*np.cos(pa)-a*q*np.sin(phi)*np.sin(pa)
    np.testing.assert_allclose(g.radius(e,n),a,atol=1e-10)
    m=sersic_model_total(g,.3,28.,.6)
    assert m["model_half_light_arcsec"]>0
    assert m["model_half_light_arcsec"]!=pytest.approx(28.)
    with pytest.raises(ValueError):
        NestedEllipse(EllipseNode(0,0,.6,0),EllipseNode(100,0,.6,0),10,70)


def test_signed_growth_and_plateau_gate():
    f=[100.,-1.,2.,-3.]
    c=np.eye(4)*.01
    ok=[True,True,False,True]
    g=signed_curve_of_growth(f,c,ok)
    np.testing.assert_array_equal(g["flux"],[100.,99.,101.,98.])
    assert g["covariance"][1,3]==pytest.approx(.02)
    assert g["eligible"].tolist()==[True,True,False,False]
    p=conditional_plateau(f,c,ok,inner_count=1,outer_count=2,
                          fractional_tolerance=.02,normal_multiplier=1.96)
    assert p["conditional_equivalent"] and not p["adoptable"]
    p=conditional_plateau(f,c,ok,inner_count=1,outer_count=3,
                          fractional_tolerance=.02,normal_multiplier=1.96)
    assert not p["conditional_equivalent"]


def _frozen_observed_apertures(edges):
    import ast
    from pathlib import Path
    path = Path(__file__).resolve().parents[1] / "scripts" / "benchmark_bk5n_joint_scene.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    funcs = [n for n in tree.body if isinstance(n,ast.FunctionDef)
             and n.name == "observed_aperture_sums"]
    assert len(funcs) == 1
    ns = dict(np=np,TOTAL_EDGES=edges,FIT_BANDS=("g","r"))
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    return ns["observed_aperture_sums"]


@pytest.mark.parametrize("dtype", [np.float32, np.float64])
def test_observed_native_apertures_frozen_parity_and_pixel_oracle(dtype):
    from lsbpipe.photometry.radial_models import observed_native_apertures
    rng = np.random.default_rng(41)
    y,x = np.indices((51,53))
    radius = np.hypot(x-26.,(y-25.)/.8)
    edges = np.array([0.,3.,7.,12.,20.])
    support = (radius<edges[-1]) & (rng.random(radius.shape)>.23)
    support &= ~((radius>=7)&(radius<12))  # entirely masked observed ring
    images = {b:rng.normal(-.001,.002,radius.shape).astype(dtype) for b in ("g","r")}
    ivars = {b:rng.uniform(1e4,1e6,radius.shape).astype(dtype) for b in ("g","r")}
    for b in images:
        images[b][~support] = np.nan
        ivars[b][~support] = 0
    got = observed_native_apertures(radius,support,images,ivars,edges,
                pixel_area_arcsec2=.262**2,band_order=("g","r"),grid_id="synthetic")
    ref = _frozen_observed_apertures(edges)(radius,support,images,ivars,.262**2)
    for key in ref:
        if isinstance(ref[key],dict):
            for b in ref[key]:
                np.testing.assert_array_equal(got[key][b],ref[key][b])
        else:
            np.testing.assert_array_equal(got[key],ref[key])
    L = np.array([radius[support]<r for r in edges[1:]],float)
    for j,b in enumerate(("g","r")):
        np.testing.assert_allclose(got["raw_cumulative_flux_nMgy"][:,j],
                                   L@images[b][support],atol=1e-12)
        C = (L*(1./ivars[b][support]))@L.T
        np.testing.assert_allclose(got["formal_cumulative_covariance_nMgy2"][b],C,atol=1e-12)
    assert np.all(got["raw_ring_flux_nMgy"][2]==0)
    assert np.all(got["formal_ring_variance_nMgy2"][2]==0)
    assert got["ring_coverage"][2]==0
    assert np.any(got["raw_cumulative_flux_nMgy"]<0)
    assert not got["science_adopted"] and not got["covariance_calibrated"]


def test_observed_native_aperture_vetoes_and_explicit_band_order():
    from lsbpipe.photometry.radial_models import observed_native_apertures
    y,x = np.indices((21,21))
    radius = np.hypot(x-10,y-10)
    keep = radius<8
    images = dict(g=np.ones_like(radius),r=-2*np.ones_like(radius))
    ivars = dict(g=np.ones_like(radius),r=np.ones_like(radius)*2)
    kw = dict(pixel_area_arcsec2=1.,band_order=("r","g"),grid_id="native")
    got = observed_native_apertures(radius,keep,images,ivars,[0,4,8],**kw)
    np.testing.assert_array_equal(got["raw_ring_flux_nMgy"][:,0],-2*got["ring_counts"])
    with pytest.raises(ValueError,match="Boolean"):
        observed_native_apertures(radius,keep.astype(int),images,ivars,[0,4,8],**kw)
    with pytest.raises(ValueError,match="extends"):
        observed_native_apertures(radius,np.ones_like(keep),images,ivars,[0,4,8],**kw)
    with pytest.raises(ValueError,match="boundary"):
        observed_native_apertures(radius,keep,images,ivars,[0,4,12],**kw)
    with pytest.raises(ValueError,match="retained"):
        observed_native_apertures(radius,keep,images,dict(ivars,r=np.zeros_like(radius)),[0,4,8],**kw)


def _restoration_fixture():
    y,x = np.indices((41,41))
    x,y = x-20,y-20
    r = np.hypot(x,y)
    edges = np.array([0.,5.,10.,15.])
    geom = r<edges[-1]
    ref = np.arange(r.size).reshape(r.shape)[::-1,::-1].copy()
    ref[~geom] = -1
    geometry = dict(geom=geom,ring=np.searchsorted(edges,r,side="right")-1,
        bins=np.floor(r/2.5).astype(int),
        octant=np.minimum(7,np.floor(np.mod(np.arctan2(y,x),2*np.pi)/(np.pi/4)).astype(int)),
        reflection=ref)
    original = geom&~((x>3)&(y>0)&(y<4))
    keep = original&~((x<0)&(y<0)&(x>-6)&(y>-6))
    model = np.stack((.01+geometry["bins"]*.001,-.002+r*0),axis=-1)
    corrected = model.copy()
    corrected[~keep] = np.nan
    kw = dict(edges_arcsec=edges,band_order=("g","r"),grid_id="synthetic",
              bin_width_arcsec=2.5,minimum_donors=32,minimum_coverage=.30,minimum_octants=4)
    return geometry,keep,original,corrected,model,kw


def test_conditional_restoration_frozen_parity_signed_and_categories():
    import ast
    from pathlib import Path
    from lsbpipe.photometry.radial_models import conditional_mask_restoration
    geo,keep,orig,corrected,model,kw = _restoration_fixture()
    path = Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_joint_scene.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    funcs = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="restore_aperture"]
    assert len(funcs)==1
    ns = dict(np=np,TOTAL_EDGES=kw["edges_arcsec"],RESTORATION_BIN_ARCSEC=2.5)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    def sums(a):
        return np.column_stack([np.bincount(geo["ring"][keep],weights=a[...,j][keep],minlength=3)
                                for j in range(2)])
    old = ns["restore_aperture"](geo,keep,orig,corrected,model,
        dict(corrected_ring_flux_nMgy=sums(corrected),model_diffuse_ring_flux_nMgy=sums(model)))
    before = corrected.copy()
    got = conditional_mask_restoration(geo,keep,orig,corrected,model,**kw)
    def compare(a,b):
        if isinstance(b,dict):
            for key in b:
                compare(a[key],b[key])
        else:
            np.testing.assert_array_equal(a,b)
    compare(got,old)
    np.testing.assert_array_equal(corrected,before)
    for result in got["methods"].values():
        np.testing.assert_allclose(result["restored_cumulative_flux_nMgy"][-1],
                                    model[geo["geom"]].sum(axis=0),atol=1e-10)
        assert result["restored_cumulative_color_gr"][-1] is None
    assert not got["science_adopted"] and not got["covariance_calibrated"]


def test_conditional_restoration_no_donors_and_bad_indices():
    from lsbpipe.photometry.radial_models import conditional_mask_restoration
    geo,keep,orig,corrected,model,kw = _restoration_fixture()
    result = conditional_mask_restoration(geo,np.zeros_like(keep),orig,corrected,model,**kw)
    for method in result["methods"].values():
        assert not method["pure_donor_complete"]
        assert method["pure_donor_cumulative_flux_nMgy"]==[None]*3
        assert np.all(method["donor_ring_counts"]==0)
        np.testing.assert_array_equal(method["model_ring_counts"],result["geometric_ring_counts"])
    bad = dict(geo,reflection=geo["reflection"].copy())
    bad["reflection"][geo["geom"]] = geo["geom"].size
    with pytest.raises(ValueError,match="indices"):
        conditional_mask_restoration(bad,keep,orig,corrected,model,**kw)
    with pytest.raises(ValueError,match="support"):
        conditional_mask_restoration(geo,keep.astype(int),orig,corrected,model,**kw)


def test_native_restoration_geometry_frozen_parity_distinct_ellipses():
    import ast
    from pathlib import Path
    from lsbpipe.photometry.radial_models import native_restoration_geometry
    scripts = Path(__file__).resolve().parents[1]/"scripts"
    ns = dict(np=np,TOTAL_EDGES=np.array([0.,5.,10.,15.]),
              RESTORATION_BIN_ARCSEC=2.5,NS=8)
    for filename,name in (("benchmark_kdg61_annular.py","ellipse"),
                          ("benchmark_bk5n_joint_scene.py","restoration_geometry")):
        tree = ast.parse((scripts/filename).read_text(encoding="utf-8"))
        funcs = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name==name]
        assert len(funcs)==1
        exec(compile(ast.Module(body=funcs,type_ignores=[]),filename,"exec"),ns)
    y,x = np.indices((51,53),dtype=float)
    e,n = x-26.,y-25.
    # Mild non-affine chart and displaced elliptical donor center.
    e = e+.0003*n*n
    radius = np.hypot(e,n/.8)
    node = EllipseNode(.37,-.29,.63,27.)
    edges = ns["TOTAL_EDGES"]
    old = ns["restoration_geometry"](radius,e,n,np.array([
        node.east_arcsec,node.north_arcsec,node.q,node.pa_deg]),1.)
    got = native_restoration_geometry(radius,e,n,node,edges,
        pixel_area_arcsec2=1.,bin_width_arcsec=2.5,
        reflection_max_pixel_fraction=.8,grid_id="synthetic")
    for key in old:
        np.testing.assert_array_equal(got[key],old[key],err_msg=key)
    # Independent brute-force nearest-neighbor oracle on a small subset.
    ids = np.flatnonzero(got["geom"])
    xy = np.column_stack((e.ravel()[ids],n.ravel()[ids]))
    center = np.array([node.east_arcsec,node.north_arcsec])
    for i in ids[::23]:
        dist = np.linalg.norm(xy-(2*center-[e.ravel()[i],n.ravel()[i]]),axis=1)
        expected = ids[np.argmin(dist)] if dist.min()<=.8 else -1
        assert got["reflection"].ravel()[i]==expected


def test_native_restoration_geometry_vetoes_and_missing_reflections():
    from lsbpipe.photometry.radial_models import native_restoration_geometry
    y,x = np.indices((21,21),dtype=float)
    e,n = x-10.,y-10.
    r = np.hypot(e,n)
    node = EllipseNode(.25,.25,1.,0.)
    kw = dict(pixel_area_arcsec2=1.,bin_width_arcsec=2.5,
              reflection_max_pixel_fraction=.1,grid_id="synthetic")
    got = native_restoration_geometry(r,e,n,node,[0,4,8],**kw)
    assert np.all(got["reflection"]==-1)
    with pytest.raises(ValueError,match="boundary"):
        native_restoration_geometry(r,e,n,node,[0,4,12],**kw)
    with pytest.raises(ValueError,match="Duplicate"):
        native_restoration_geometry(r,np.zeros_like(e),np.zeros_like(n),node,[0,4,8],**kw)
    with pytest.raises(ValueError,match="EllipseNode"):
        native_restoration_geometry(r,e,n,[0,0,1,0],[0,4,8],**kw)


@pytest.mark.parametrize("method",["model","isophote_then_model","symmetry_then_model"])
def test_native_restoration_weights_frozen_and_integral_closure(method):
    import ast
    from pathlib import Path
    from lsbpipe.photometry.radial_models import native_restoration_weights, conditional_mask_restoration
    geo,keep,orig,corrected,model,kw = _restoration_fixture()
    # Make the observed donor values nonconstant, with signed residuals.
    y,x = np.indices(keep.shape)
    corrected[keep,0] += .001*np.sin(x[keep])
    corrected[keep,1] -= .002*np.cos(y[keep])
    path = Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_joint_scene.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    funcs = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="restoration_weights"]
    assert len(funcs)==1
    ns = dict(np=np,TOTAL_EDGES=kw["edges_arcsec"],
              RESTORATION_METHODS=("model","isophote_then_model","symmetry_then_model"))
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    oldL,oldF = ns["restoration_weights"](geo,keep,method)
    wk = {k:v for k,v in kw.items() if k not in ("band_order","bin_width_arcsec")}
    got = native_restoration_weights(geo,keep,method,**wk)
    L,F = got["observed_weights"],got["fallback_masks"]
    np.testing.assert_array_equal(L,oldL)
    np.testing.assert_array_equal(F,oldF)
    np.testing.assert_array_equal(got["retained_flat_indices"],np.flatnonzero(keep))
    restored = conditional_mask_restoration(geo,keep,orig,corrected,model,**kw)["methods"][method]
    np.testing.assert_allclose(L@corrected[keep]+np.array([model[m].sum(axis=0) for m in F]),
                               restored["restored_cumulative_flux_nMgy"],rtol=1e-10,atol=1e-9)
    np.testing.assert_array_equal([m.sum() for m in F],np.cumsum(restored["model_ring_counts"]))
    assert not got["science_adopted"] and not got["covariance_calibrated"]


def test_native_restoration_weights_reused_external_to_inner_aperture_donor():
    from lsbpipe.photometry.radial_models import native_restoration_weights
    # Deliberately nonbijective geometric matches: two missing inner
    # pixels use the same retained outer pixel. The donor itself is also
    # observed in the larger aperture. Its variance is not triplicated.
    geom = np.zeros((5,5),bool)
    geom[2,1:4] = True
    keep = np.zeros_like(geom)
    keep[2,3] = True
    ring = np.zeros_like(geom,dtype=int)
    ring[2,3] = 1
    ref = np.full(geom.shape,-1,int)
    ref[2,1:3] = 13
    geo = dict(geom=geom,ring=ring,bins=np.zeros_like(ring),
               octant=np.zeros_like(ring),reflection=ref)
    kw = dict(edges_arcsec=[0,1,2],grid_id="synthetic",minimum_donors=1,
              minimum_coverage=.30,minimum_octants=1)
    out = native_restoration_weights(geo,keep,"symmetry_then_model",**kw)
    L = out["observed_weights"]
    np.testing.assert_array_equal(L,[[2.],[3.]])
    np.testing.assert_array_equal(out["donor_weight_squared_sum"],[4.,9.])
    np.testing.assert_array_equal((L*2.)@L.T,[[8.,12.],[12.,18.]])
    assert not np.any(out["fallback_masks"])
    with pytest.raises(ValueError,match="Boolean"):
        native_restoration_weights(geo,keep.astype(int),"model",**kw)
    empty = native_restoration_weights(geo,np.zeros_like(keep),"symmetry_then_model",**kw)
    assert empty["observed_weights"].shape==(2,0)
    np.testing.assert_array_equal([m.sum() for m in empty["fallback_masks"]],[2,3])


def test_recovery_truth_metrics_signed_and_positive_reference():
    import ast
    from pathlib import Path
    from lsbpipe.photometry.radial_models import recovery_truth_metrics
    path = Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_joint_scene.py"
    tree = ast.parse(path.read_text(encoding="utf-8"))
    funcs = [n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name=="recovery_truth_metrics"]
    assert len(funcs)==1
    ns = dict(np=np)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    est = np.array([[1.,-2.],[-1.,3.]])
    truth = np.array([[0.,-1.],[2.,1.]])
    ref = np.array([10.,20.])
    got = recovery_truth_metrics(est,truth,ref,band_order=("g","r"))
    for key,value in ns["recovery_truth_metrics"](est,truth,ref).items():
        np.testing.assert_array_equal(got[key],value)
    np.testing.assert_array_equal(got["signed_total_error_nMgy"],[-2.,1.])
    np.testing.assert_array_equal(got["absolute_ring_error_sum_nMgy"],[4.,3.])
    np.testing.assert_allclose(got["relative_error_to_reference_aperture"],[-.2,.05])
    with pytest.raises(ValueError,match="positive reference"):
        recovery_truth_metrics(est,truth,[0.,20.],band_order=("g","r"))


def test_native_sersic_log_derivatives_frozen_and_amplitude_oracle():
    from scipy.signal import fftconvolve
    from lsbpipe.photometry.radial_models import native_sersic_log_derivatives
    y,x = np.indices((35,37),dtype=float)
    r = np.hypot(x-18.2,(y-17.3)/.67)
    nodes = np.arange(0,np.ceil(r.max()*4)/4+.251,.25)
    p = np.array([[.03,8.,1.2],[.015,6.,.8]])
    bands = ("r","g")
    kernels = dict(r=np.array([[0.,.1,0.],[.2,.3,.1],[0.,.3,0.]]),
                   g=np.array([[.1,.2,0.],[.1,.4,.1],[0.,.1,0.]]))
    got = native_sersic_log_derivatives(r,nodes,p,kernels,
                  band_order=bands,grid_id="synthetic",log_step=1e-5)
    for j,b in enumerate(bands):
        def render(logp):
            return fftconvolve(np.interp(r,nodes,sersic_intensity(nodes,*np.exp(logp))),
                               kernels[b],mode="same")
        z = np.log(p[j])
        np.testing.assert_array_equal(got["model_nMgy_pix"][b],render(z))
        for step,key in ((1e-5,"derivatives"),(5e-6,"half_step_derivatives")):
            for i in range(3):
                delta = np.zeros(3)
                delta[i] = step
                np.testing.assert_array_equal(got[key][b][i],
                                  (render(z+delta)-render(z-delta))/(2*step))
            # The derivative with respect to log amplitude equals model.
            np.testing.assert_allclose(got[key][b][0],got["model_nMgy_pix"][b],
                                       rtol=1e-8,atol=1e-11)
        np.testing.assert_allclose(got["derivatives"][b],got["half_step_derivatives"][b],
                                   rtol=1e-5,atol=1e-9)
    assert not got["science_adopted"] and not got["covariance_calibrated"]


def test_native_sersic_log_derivatives_reject_uncovered_grid_and_invalid_kernel():
    from lsbpipe.photometry.radial_models import native_sersic_log_derivatives
    y,x = np.indices((9,9),dtype=float)
    r = np.hypot(x-4,y-4)
    kw = dict(band_order=("g",),grid_id="synthetic",log_step=1e-5)
    p = [[.01,3.,1.]]
    with pytest.raises(ValueError,match="radius"):
        native_sersic_log_derivatives(r,[0,1],p,{"g":np.ones((1,1))},**kw)
    with pytest.raises(ValueError,match="PSF"):
        native_sersic_log_derivatives(r,[0,10],p,{"g":np.ones((3,3))},**kw)
    with pytest.raises(ValueError,match="step"):
        native_sersic_log_derivatives(r,[0,10],p,{"g":np.ones((1,1))},
                                       **dict(kw,log_step=1e-20))


def _frozen_growth_gls():
    import ast
    from pathlib import Path
    from scipy.optimize import least_squares
    from scipy.special import gammainc,gammaincinv,gammaln
    root=Path(__file__).resolve().parents[1]/"scripts"
    ns=dict(np=np,least_squares=least_squares,gammainc=gammainc,
            gammaincinv=gammaincinv,gammaln=gammaln,sersic_intensity=sersic_intensity,
            TOTAL_EDGES=np.array([0.,5.,10.,20.,30.,40.,50.,60.,75.]),
            COG_LIMITS=(60.,75.),COG_OUTER_SCALES=(None,50.,80.))
    for file,names in (("benchmark_kdg61_spatial_injection.py",{"total"}),
                      ("benchmark_bk5n_joint_scene.py",{"growth_curve_gls","structure_basis"})):
        tree=ast.parse((root/file).read_text(encoding="utf-8"))
        funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
        assert {n.name for n in funcs}==names
        exec(compile(ast.Module(body=funcs,type_ignores=[]),file,"exec"),ns)
    return ns


@pytest.mark.parametrize("outer",[None,50.])
def test_growth_gls_frozen_and_correlated_quadrature(outer):
    from lsbpipe.photometry.radial_models import fit_conditional_growth_curve_gls
    ns=_frozen_growth_gls()
    q,area=.67,.262**2
    radii=ns["TOTAL_EDGES"][1:]
    nodes=np.arange(.125,75.,.25)
    R=np.array([(nodes<r)*nodes*.25*2*np.pi*q/area for r in radii])
    p=np.array([[150.,24.,.75],[260.,27.,.9]])
    y=np.column_stack([R@sersic_intensity(nodes,F/ns["total"](1.,re,n,q,area),re,n)
                       for F,re,n in p])
    amp=np.array([15.,25.]) if outer is not None else np.zeros(2)
    if outer is not None:
        y+=np.column_stack([R@ns["structure_basis"](nodes,outer,q,area)*v for v in amp])
    T=np.kron(np.tril(np.ones((8,8))),np.eye(2))
    C=T@np.kron(np.eye(8),np.array([[.4,.15],[.15,.7]]))@T.T
    start=np.array([[140.,20.,1.],[250.,30.,1.]])
    ref=ns["growth_curve_gls"](y,C,[(nodes,R)]*2,q,area,75.,outer,start)
    got=fit_conditional_growth_curve_gls(y,C,[(nodes,R)]*2,
        radii_arcsec=radii,band_order=("g","r"),grid_id="synthetic",
        axis_ratio=q,pixel_area_arcsec2=area,limit_arcsec=75.,
        outer_re_arcsec=outer,initial=start,alternate_re_arcsec=[20.,35.])
    for key,value in ref.items():
        np.testing.assert_array_equal(got[key],value,err_msg=key)
    assert got["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(got["total_flux_nMgy"],p[:,0]+amp,rtol=1e-5,atol=1e-5)
    delta=(got["predicted_cumulative_flux_nMgy"]-y).ravel()
    np.testing.assert_allclose(got["objective"],delta@np.linalg.solve(C,delta),atol=1e-8)
    np.testing.assert_allclose(got["predicted_aperture_flux_at_limit_nMgy"]
        +got["extrapolation_model_tail_nMgy"],got["total_flux_nMgy"],atol=1e-12)
    assert not got["science_adopted"] and not got["covariance_calibrated"]


def test_growth_gls_signed_inputs_and_covariance_veto():
    from lsbpipe.photometry.radial_models import fit_conditional_growth_curve_gls
    radii=np.arange(1.,9.)
    nodes=np.arange(.5,8.,1.)
    R=np.array([nodes<r for r in radii],float)
    y=np.ones((8,2))
    y[0,0]=-1.
    kw=dict(radii_arcsec=radii,band_order=("g","r"),grid_id="synthetic",
        axis_ratio=.7,pixel_area_arcsec2=1.,limit_arcsec=8.,
        outer_re_arcsec=None,initial=[[10.,10.,1.],[10.,10.,1.]],
        alternate_re_arcsec=[20.,35.])
    blocked=fit_conditional_growth_curve_gls(y,np.zeros((16,16)),[(nodes,R)]*2,**kw)
    assert blocked["status"]=="BLOCKED_COVARIANCE"
    assert not blocked["science_adopted"]
    with pytest.raises(ValueError,match="response"):
        fit_conditional_growth_curve_gls(y,np.eye(16),[(nodes,R[::-1])]*2,**kw)
    with pytest.raises(ValueError,match="growth-curve inputs"):
        fit_conditional_growth_curve_gls(y,np.eye(16),[(nodes,R)]*2,**dict(kw,limit_arcsec=7.5))


def test_native_cumulative_response_frozen_and_asymmetric_psf_oracle():
    import ast
    from pathlib import Path
    from scipy.signal import fftconvolve
    from lsbpipe.photometry.annular_inference import native_cumulative_aperture_response
    root=Path(__file__).resolve().parents[1]/"scripts"
    ns=dict(np=np,fftconvolve=fftconvolve,NS=8)
    for file,names in (("benchmark_kdg61_annular.py",{"ellipse"}),
                      ("benchmark_bk5n_joint_scene.py",{"native_geometry_adjoint","radialize_adjoint"})):
        tree=ast.parse((root/file).read_text(encoding="utf-8"))
        funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
        assert {n.name for n in funcs}==names
        exec(compile(ast.Module(body=funcs,type_ignores=[]),file,"exec"),ns)
    y,x=np.indices((45,49),dtype=float)
    e,n=x-24.,y-22.
    r=np.hypot(e,n/.8)
    node=np.array([.37,-.29,.63,27.])
    rr=ns["ellipse"](e,n,node)[0]
    edges=np.array([0.,3.,7.,12.,16.])
    k=np.array([[0.,.1,0.],[.2,.3,.1],[0.,.3,0.]])
    geom=r<edges[-1]
    labels=np.where(geom,np.searchsorted(edges,r,side="right")-1,-1)
    counts=np.bincount(labels[geom],minlength=4)
    nodes,R=ns["radialize_adjoint"](ns["native_geometry_adjoint"](labels,counts,k,e,n),node)
    got=native_cumulative_aperture_response(r,rr,edges,k,radial_step_arcsec=.25,
                                          grid_id="synthetic",model_grid_id="synthetic")
    np.testing.assert_array_equal(got["radial_nodes_arcsec"],nodes)
    np.testing.assert_array_equal(got["ring_mean_response"],R)
    np.testing.assert_array_equal(got["geometric_ring_counts"],counts)
    np.testing.assert_array_equal(got["cumulative_flux_response"],np.cumsum(R*counts[:,None],axis=0))
    profile=sersic_intensity(nodes,.03,8.,1.2)-.0003
    direct=fftconvolve(np.interp(rr,nodes,profile),k,mode="same")
    np.testing.assert_allclose(got["cumulative_flux_response"]@profile,
        [direct[r<a].sum() for a in edges[1:]],rtol=1e-10,atol=1e-10)
    assert not got["science_adopted"] and not got["covariance_calibrated"]


def test_native_cumulative_response_vetoes_padding_and_grid():
    from lsbpipe.photometry.annular_inference import native_cumulative_aperture_response
    y,x=np.indices((21,21),dtype=float)
    r=np.hypot(x-10,y-10)
    k=np.ones((5,5))/25
    kw=dict(radial_step_arcsec=.25,grid_id="synthetic",model_grid_id="synthetic")
    with pytest.raises(ValueError,match="padding"):
        native_cumulative_aperture_response(r,r,[0,4,10],k,**kw)
    with pytest.raises(ValueError,match="grid"):
        native_cumulative_aperture_response(r,r,[0,4,8],k,**dict(kw,model_grid_id="other"))
    with pytest.raises(ValueError,match="Empty geometric ring"):
        native_cumulative_aperture_response(r,r,[0,.1,.2,8],k,**kw)


def _frozen_recovery13_metrics():
    import ast
    from pathlib import Path
    path=Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_robust_scale.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    names={"recovery13_score","recovery13b_decompose"}
    funcs=[n for n in tree.body if isinstance(n,ast.FunctionDef) and n.name in names]
    assert {n.name for n in funcs}==names
    ns=dict(np=np)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    return ns


@pytest.mark.parametrize("estimate,passed",[
    ([100.,200.],True),
    ([105.,190.],False),  # Both magnitudes pass, color fails.
    ([-1.,200.],False),
    ([0.,200.],False),
])
def test_recovery_flux_color_score_frozen_and_signed_gate(estimate,passed):
    from lsbpipe.photometry.radial_models import recovery_flux_color_score
    ref=_frozen_recovery13_metrics()["recovery13_score"](estimate,[100.,200.])
    kw=dict(band_order=("g","r"),max_abs_mag=.10,max_abs_color=.05)
    got=recovery_flux_color_score(estimate,[100.,200.],**kw)
    for k,v in ref.items():
        np.testing.assert_array_equal(got[k],v,err_msg=k)
    assert got["flux_color_pass"] is passed
    assert not got["science_adopted"] and not got["independent_validation"]
    if min(estimate)<=0:
        assert got["delta_mag"] is None and got["delta_color_gr"] is None
    with pytest.raises(ValueError,match="Invalid paired"):
        recovery_flux_color_score(estimate,[0.,200.],**kw)


def test_recovery_error_decomposition_frozen_and_pixel_oracle():
    from lsbpipe.photometry.radial_models import recovery_error_decomposition
    keep=np.array([[True,False],[True,False]])
    truth=np.array([[[1.,2.],[3.,5.]],[[7.,11.],[13.,17.]]])
    model=truth+2.
    background=np.ones_like(truth)*3.
    sky=np.array([2.,4.])
    compact=np.ones_like(truth)*.5
    L=np.array([[2.,0.],[2.,1.]])
    F=[np.zeros_like(keep),np.array([[False,False],[False,True]])]
    true_cum=np.array([truth[0].sum(axis=0),truth.sum(axis=(0,1))])
    restored=L@(truth+background-sky+compact)[keep]+np.array([model[m].sum(axis=0) for m in F])
    args=(L,F,keep,truth,model,background,sky,compact,true_cum,restored)
    ref=_frozen_recovery13_metrics()["recovery13b_decompose"](*args)
    kw=dict(band_order=("g","r"),grid_id="synthetic")
    got=recovery_error_decomposition(*args,**kw)
    for k,v in ref.items():
        np.testing.assert_array_equal(got[k],v,err_msg=k)
    np.testing.assert_array_equal(got["truth_donor_transfer_nMgy"],[[-2.,-3.],[-2.,-3.]])
    np.testing.assert_array_equal(got["fallback_model_bias_nMgy"],[[0.,0.],[2.,2.]])
    np.testing.assert_array_equal(got["residual_field_nMgy"],[[2.,-2.],[3.,-3.]])
    np.testing.assert_array_equal(got["compact_residual_nMgy"],[[1.,1.],[1.5,1.5]])
    np.testing.assert_array_equal(got["sum_nMgy"],restored-true_cum)
    assert not got["covariance_calibrated"] and not got["independent_validation"]
    with pytest.raises(AssertionError):
        recovery_error_decomposition(*args[:-1],restored+1.,**kw)
    bad=list(F)
    bad[1]=bad[1]|keep
    with pytest.raises(ValueError,match="fallback"):
        recovery_error_decomposition(L,bad,*args[2:],**kw)


def test_conditional_donor_switch_frozen_and_signed_oracle():
    import ast
    from pathlib import Path
    from lsbpipe.photometry.radial_models import conditional_donor_switch_response
    path=Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_robust_scale.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef) and v.name=="recovery13i_switch"]
    assert len(funcs)==1
    ns=dict(np=np)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    L=np.array([[1.,0.],[1.,2.]])
    L1=np.array([[1.,0.],[2.,1.]])
    F=[np.array([False,False,False]),np.array([False,False,True])]
    F1=[F[0].copy(),np.array([False,True,False])]
    retained=np.array([[-3.,6.],[5.,7.]])
    m0=np.array([[0.,0.],[2.,4.],[1.,3.]])
    m1=m0+1.
    args=(L,F,L1,F1,retained,m0,m1)
    kw=dict(band_order=("g","r"),grid_id="synthetic")
    got=conditional_donor_switch_response(*args,**kw)
    ref=ns["recovery13i_switch"](*args)
    for k,v in ref.items():
        np.testing.assert_array_equal(got[k],v,err_msg=k)
    np.testing.assert_array_equal(got["smooth_delta_nMgy"],[[0.,0.],[1.,1.]])
    np.testing.assert_array_equal(got["donor_switch_delta_nMgy"],[[0.,0.],[-7.,0.]])
    np.testing.assert_array_equal(got["total_delta_nMgy"],[[0.,0.],[-6.,1.]])
    np.testing.assert_array_equal(got["changed_weight_counts"],[0,2])
    np.testing.assert_array_equal(got["fallback_xor_counts"],[0,2])
    fixed=conditional_donor_switch_response(L,F,L,F,retained,m0,m1,**kw)
    np.testing.assert_array_equal(fixed["donor_switch_delta_nMgy"],np.zeros((2,2)))
    assert not got["covariance_calibrated"]


def test_conditional_donor_switch_invalid_area_and_mask():
    from lsbpipe.photometry.radial_models import conditional_donor_switch_response
    L=np.array([[1.],[2.]])
    F=np.array([[False,False],[False,True]])
    data=np.array([[-1.,2.]])
    m=np.ones((2,2))
    kw=dict(band_order=("g","r"),grid_id="synthetic")
    with pytest.raises(ValueError,match="reference aperture area"):
        conditional_donor_switch_response(L,F,L+1.,F,data,m,m,**kw)
    with pytest.raises(ValueError,match="cumulative donor switch"):
        conditional_donor_switch_response(L,F,L,F[::-1],data,m,m,**kw)
    bad=m.copy()
    bad[1,0]=np.nan
    with pytest.raises(ValueError,match="Nonfinite contributing"):
        conditional_donor_switch_response(L,F,L,F,data,m,bad,**kw)


@pytest.mark.parametrize("index",[1.,4.])
def test_native_finite_elliptical_template_frozen_and_psf_oracle(index):
    import ast
    from pathlib import Path
    from scipy.signal import fftconvolve
    from scipy.special import gammainc,gammaincinv
    from lsbpipe.photometry.radial_models import native_finite_elliptical_template
    path=Path(__file__).resolve().parents[1]/"scripts"/"benchmark_bk5n_joint_scene.py"
    tree=ast.parse(path.read_text(encoding="utf-8"))
    funcs=[v for v in tree.body if isinstance(v,ast.FunctionDef)
           and v.name=="finite_elliptical_template"]
    assert len(funcs)==1
    bands=("r","g")
    ns=dict(np=np,gammainc=gammainc,gammaincinv=gammaincinv,
            fftconvolve=fftconvolve,FIT_BANDS=bands)
    exec(compile(ast.Module(body=funcs,type_ignores=[]),str(path),"exec"),ns)
    kernel=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    kernels={"r":np.ones((1,1)),"g":kernel}
    args=((160,160),80.3,79.8,np.diag([-.262,.262]),
          dict(shape_r_arcsec=1.05,shape_e1=.23,shape_e2=.17),index,kernels)
    qa,images=native_finite_elliptical_template(*args,band_order=bands,grid_id="synthetic")
    ref,expected=ns["finite_elliptical_template"](*args)
    assert qa["status"]==ref["status"]=="FINITE_CATALOGUE_HYPOTHESIS"
    for key in ref:
        if key=="quadrature_checks":
            assert qa[key]==ref[key]
        else:
            np.testing.assert_array_equal(qa[key],ref[key],err_msg=key)
    for im,old in zip(images,expected):
        np.testing.assert_array_equal(im,old)
        np.testing.assert_allclose(im.sum(),1.,rtol=0,atol=1e-12)
    np.testing.assert_allclose(images[1],fftconvolve(images[0],kernel,mode="same"),
                               atol=1e-14,rtol=1e-12)
    assert 0<qa["analytic_intrinsic_fraction"]<1
    assert qa["band_order"]==bands and not qa["science_adopted"]
    assert qa["amplitude_kind"]=="FINITE_INTRINSIC_COMPONENT_FLUX"


def test_native_finite_elliptical_template_vetoes_crop_kernel_and_grid():
    from lsbpipe.photometry.radial_models import native_finite_elliptical_template
    source=dict(shape_r_arcsec=1.05,shape_e1=.23,shape_e2=.17)
    jac=np.diag([-.262,.262])
    kernels={"g":np.ones((1,1)),"r":np.ones((1,1))}
    kw=dict(band_order=("g","r"),grid_id="synthetic")
    with pytest.raises(ValueError,match="analytic crop"):
        native_finite_elliptical_template((160,160),3.,80.,jac,source,4.,kernels,**kw)
    with pytest.raises(ValueError,match="finite PSF"):
        native_finite_elliptical_template((160,160),80.,80.,jac,source,1.,
                                          dict(kernels,g=np.ones((3,3))),**kw)
    with pytest.raises(ValueError,match="metadata"):
        native_finite_elliptical_template((160,160),80.,80.,jac,source,1.,kernels,
                                          **dict(kw,grid_id=""))
    with pytest.raises(ValueError,match="Singular"):
        native_finite_elliptical_template((160,160),80.,80.,np.zeros((2,2)),source,
                                          1.,kernels,**kw)
