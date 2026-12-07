"""Photon-counting AB synthesis for explicitly supplied stellar spectra.

Wavelength: Angstrom; f_lambda: erg s^-1 cm^-2 Angstrom^-1 at the
requested distance. Throughput is dimensionless photon response, not
energy response. No extrapolation or automatic passband transformations.
"""
from __future__ import annotations
import numpy as np

C_A_S = 2.99792458e18
AB_FNU = 10**(-0.4*48.6)  # Legacy Surveys AB convention
NODES, WEIGHTS = np.polynomial.legendre.leggauss(8)


def _grid(wave, value):
    w, v = np.asarray(wave, float), np.asarray(value, float)
    if (w.ndim != 1 or len(w) < 2 or v.shape != w.shape or
            not np.isfinite(w).all() or not np.isfinite(v).all() or
            np.any(w <= 0) or np.any(np.diff(w) <= 0) or np.any(v < 0)):
        raise ValueError('Expected increasing positive wavelength and finite nonnegative values')
    return w, v


def _quadrature(knots):
    half = np.diff(knots)/2
    mid = (knots[1:] + knots[:-1])/2
    return (mid[:, None] + half[:, None]*NODES).ravel(), (half[:, None]*WEIGHTS).ravel()


def band_properties(wave, response):
    w, t = _grid(wave, response)
    if np.max(t) > 1 or not np.any(t > 0):
        raise ValueError('Expected nonzero fractional throughput in [0,1]')
    x, dx = _quadrature(w)
    q = np.interp(x, w, t)*dx
    return dict(pivot_angstrom=float(np.sqrt(np.sum(q*x)/np.sum(q/x))),
                integrated_throughput_angstrom=float(q.sum()),
                rectangular_width_angstrom=float(q.sum()/t.max()),
                peak=float(t.max()), edge_response=t[[0,-1]].tolist(),
                support_angstrom=w[[0,-1]].tolist())


def photon_ab_flux(wave, flux_lambda, band_wave, response):
    """Return flux in maggies using integral(lambda*f_lambda*T)/integral(T/lambda).

    Spectrum and passband are piecewise linear. Use their union of knots
    and Gauss-Legendre quadrature; integrate over the supplied band only.
    Require complete wavelength coverage even for very small edge leaks.
    """
    w, f = _grid(wave, flux_lambda)
    b, t = _grid(band_wave, response)
    if np.max(t) > 1 or not np.any(t > 0):
        raise ValueError('Expected nonzero fractional throughput in [0,1]')
    if w[0] > b[0] or w[-1] < b[-1]:
        raise ValueError('Spectrum must cover the entire supplied passband')
    knots = np.union1d(b, w[(w > b[0]) & (w < b[-1])])
    x, dx = _quadrature(knots)
    q = np.interp(x, b, t)*dx
    flux = np.sum(np.interp(x, w, f)*x*q)/(C_A_S*AB_FNU*np.sum(q/x))
    if not np.isfinite(flux) or flux < 0:
        raise ValueError('Invalid synthesized flux')
    return float(flux)


def ab_magnitude(maggies):
    f = np.asarray(maggies, float)
    if not np.isfinite(f).all() or np.any(f <= 0):
        raise ValueError('AB magnitude requires strictly positive flux')
    return -2.5*np.log10(f)
