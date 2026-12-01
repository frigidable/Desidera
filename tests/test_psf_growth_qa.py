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
