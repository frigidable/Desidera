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
