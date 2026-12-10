import json
import pytest
from lsbpipe.photometry.psf_growth_qa import inspect_stellar_growth


def assess(flux=(90., 98., 100.), **kw):
    args = dict(radii=(2.,3.,4.), signed_fluxes=flux,
                ratio_bounds=((.5,1.2),(.75,1.1)), sky_median=10.,
                sky_mad_sigma=1., sky_quantiles=(7.,13.), max_sky_tail_sigma=8.)
    args.update(kw)
    return inspect_stellar_growth(**args)


def test_clean_signed_growth():
    r = assess()
    assert r['status'] == 'WITHIN_DIAGNOSTIC_BOUNDS'
    assert r['signed_shell_fluxes'] == [8.,2.]
    assert r['finite_aperture_ratios'] == [.9,.98]
    assert not r['science_adopted'] and not r['sample_modified'] and not r['psf_validated']


def test_contaminated_growth_and_sky():
    r = assess((10., 100., 400.), sky_quantiles=(7., 600.))
    assert r['status'] == 'FLAGGED_DIAGNOSTIC'
    assert len(r['reasons']) == 3
    assert 'LOCAL_SKY_HEAVY_TAIL' in r['reasons']


def test_negative_shell_not_clipped():
    r = assess((100., 98., 97.))
    assert r['signed_shell_fluxes'] == [-2.,-1.]
    assert r['status'] == 'WITHIN_DIAGNOSTIC_BOUNDS'


@pytest.mark.parametrize('flux', [(0.,1.,2.),(-1.,1.,2.),(1.,2.,0.),(float('nan'),1.,2.)])
def test_unusable_flux(flux):
    r = assess(flux)
    assert r['status'] == 'UNDERCONSTRAINED'
    json.dumps(r,allow_nan=False)


@pytest.mark.parametrize('kw', [{'sky_mad_sigma':0.},{'sky_mad_sigma':float('nan')},{'sky_quantiles':(12.,13.)}])
def test_unusable_sky(kw):
    assert assess(**kw)['status'] == 'UNDERCONSTRAINED'


@pytest.mark.parametrize('kw', [{'radii':(2.,2.,4.)},{'ratio_bounds':((1.,.5),(.75,1.1))},{'max_sky_tail_sigma':0.}])
def test_bad_recipe(kw):
    with pytest.raises(ValueError):
        assess(**kw)


def test_common_flux_scale_and_sky_affine_invariance():
    a = assess()
    b = assess((180.,196.,200.),sky_median=25.,sky_mad_sigma=2.,sky_quantiles=(19.,31.))
    assert a['finite_aperture_ratios'] == b['finite_aperture_ratios']
    assert a['sky_tail_mad_units'] == b['sky_tail_mad_units']


import numpy as np
from lsbpipe.photometry.psf_growth_qa import measure_native_stellar_growth


def native_case():
    yy,xx=np.indices((81,81),dtype=float)
    im=5.+.02*(xx-40.2)-.01*(yy-39.8)
    im[40,40]+=100.
    return im,np.ones(im.shape,dtype=bool)


def native(im,valid,**kw):
    args=dict(center_xy=(40.2,39.8),fwhm_pix=5.,radii_fwhm=(1.,2.,3.),
              sky_inner_pix=21.25,sky_outer_pix=23.75,quadrature=16)
    args.update(kw)
    return measure_native_stellar_growth(im,valid,**args)


def test_native_plane_and_fractional_area():
    im,m=native_case()
    before=im.copy()
    q=native(im,m)
    assert q["status"]=="MEASURED_DIAGNOSTIC"
    for row,r in zip(q["apertures"],(5.,10.,15.)):
        assert row["full_support"]
        assert abs(row["sampled_area_pix2"]-np.pi*r*r)<.2
        assert row["signed_flux"]["plane"]==pytest.approx(100.,abs=1e-9)
    assert q["finite_aperture_ratios"]["plane"]==pytest.approx([1.,1.])
    np.testing.assert_array_equal(im,before)


def test_native_missing_core_not_restored():
    im,m=native_case()
    m[40,40]=False
    im[40,40]=np.nan
    q=native(im,m)
    assert q["finite_aperture_ratios"]["plane"] is None
    assert not q["apertures"][0]["full_support"]
    assert q["apertures"][0]["signed_flux"]["plane"]==pytest.approx(0.,abs=1e-9)


def test_native_signed_negative_flux():
    im,m=native_case()
    im[40,40]-=200.
    q=native(im,m)
    assert q["apertures"][0]["signed_flux"]["plane"]==pytest.approx(-100.,abs=1e-9)
    assert q["finite_aperture_ratios"]["plane"] is None


def test_native_missing_sky_and_stamp():
    im,m=native_case()
    m[:]=False
    assert native(im,m)["status"]=="BLOCKED_SKY_SUPPORT"
    assert native(im,m,center_xy=(5.,5.))["status"]=="BLOCKED_STAMP_SUPPORT"


@pytest.mark.parametrize("kw",[{"sky_inner_pix":15.},{"fwhm_pix":0.},{"quadrature":0}])
def test_native_bad_geometry(kw):
    im,m=native_case()
    with pytest.raises(ValueError):
        native(im,m,**kw)


def test_native_reject_nonfinite_valid_and_nonboolean():
    im,m=native_case()
    im[40,40]=np.nan
    with pytest.raises(ValueError):
        native(im,m)
    with pytest.raises(ValueError):
        native(im,m.astype(int))


def test_robust_sky_opt_in_preserves_legacy_and_clean_plane():
    im,m=native_case()
    old=native(im,m)
    new=native(im,m,robust_sky=True)
    extra=new.pop("robust_sky")
    assert new==old
    for name,fit in extra["models"].items():
        assert fit["status"]=="MEASURED_DIAGNOSTIC"
        assert fit["plane"]==pytest.approx([5.,.02,-.01],abs=1e-10)
        assert extra["aperture_fluxes"][name]==pytest.approx([100.]*3,abs=1e-8)


@pytest.mark.parametrize("asymmetric_mask",[False,True])
def test_robust_sky_contaminated_sector(asymmetric_mask):
    im,m=native_case()
    y,x=np.indices(im.shape,dtype=float); x-=40.2; y-=39.8
    r=np.hypot(x,y); th=np.mod(np.arctan2(y,x),2*np.pi)
    sky=(r>=21.25)&(r<23.75)
    im[sky&(th<np.pi/4)]+=30.
    if asymmetric_mask:
        m[sky&(th>np.pi)&(th<1.5*np.pi)]=False
    out=native(im,m,robust_sky=True)
    assert abs(out["apertures"][-1]["signed_flux"]["plane"]-100)>100
    extra=out["robust_sky"]
    for name,fit in extra["models"].items():
        assert fit["status"]=="MEASURED_DIAGNOSTIC"
        assert extra["aperture_fluxes"][name]==pytest.approx([100.]*3,abs=1e-5)
        assert len(fit["effective_weights"])==out["sky_pixels"]
    base=np.array(extra["models"]["sector_huber_plane"]["base_weights"])
    sec=np.array(extra["sector_index"])
    sums=[base[sec==i].sum() for i in np.unique(sec)]
    assert sums==pytest.approx([sums[0]]*len(sums))


def test_robust_sky_signed_and_partial_support():
    im,m=native_case(); im[40,40]-=200; m[40,41]=False
    extra=native(im,m,robust_sky=True)["robust_sky"]
    for name in extra["models"]:
        assert extra["aperture_fluxes"][name][0]<0
        assert extra["finite_aperture_ratios"][name] is None


def test_robust_sky_noisy_gradient_and_outliers():
    im,m=native_case(); rng=np.random.default_rng(42)
    y,x=np.indices(im.shape,dtype=float); r=np.hypot(x-40.2,y-39.8)
    sky=(r>=21.25)&(r<23.75)
    im[sky]+=rng.normal(0,.01,sky.sum()); im[sky&(x>59)&(y>40)]+=5.
    out=native(im,m,robust_sky=True)
    for name,fit in out["robust_sky"]["models"].items():
        assert fit["status"]=="MEASURED_DIAGNOSTIC"
        assert abs(fit["plane"][0]-5.)<.01
        assert abs(out["robust_sky"]["aperture_fluxes"][name][-1]-100)<8
