import numpy as np
import pytest
from lsbpipe.photometry.synthetic_photometry import AB_FNU, C_A_S, ab_magnitude, band_properties, photon_ab_flux

B = np.array([4000., 4250., 5000., 5800., 6000.])
T = np.array([0., .4, .8, .3, 0.])
W = np.linspace(3800., 6200., 2401)


def test_flat_fnu_ab_zero():
    f = AB_FNU*C_A_S/W**2
    assert photon_ab_flux(W, f, B, T) == pytest.approx(1., rel=1e-7)


def test_flat_flambda_pivot_identity():
    f = 1e-9
    p = band_properties(B, T)['pivot_angstrom']
    assert photon_ab_flux(W, np.full_like(W, f), B, T) == pytest.approx(f*p*p/(C_A_S*AB_FNU), rel=1e-12)


def test_linear_flux_and_response_scaling():
    f = 1e-9*(W/5000)**2
    g = 2e-9*(W/5000)**-3
    a = photon_ab_flux(W, f, B, T)
    b = photon_ab_flux(W, g, B, T)
    assert photon_ab_flux(W, 2*f+g, B, T*.3) == pytest.approx(2*a+b, rel=1e-12)
    assert ab_magnitude(10**(-.4*22.5)) == pytest.approx(22.5)


@pytest.mark.parametrize('b,t', [(B[::-1],T), (B, T*-1), (B, T*0), (B, T*2)])
def test_invalid_band(b,t):
    with pytest.raises(ValueError): photon_ab_flux(W, np.ones_like(W), b,t)


def test_no_extrapolation():
    with pytest.raises(ValueError): photon_ab_flux(W[400:], np.ones_like(W[400:]), B,T)
