"""Regression checks for the conditional SBF04E stress experiments."""
import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.integrate import quad


def load(name):
    path = Path(__file__).resolve().parents[1] / "scripts" / (name + ".py")
    spec = importlib.util.spec_from_file_location(name, path)
    module = importlib.util.module_from_spec(spec)
    spec.loader.exec_module(module)
    return module


lf = load("benchmark_bk5n_sbf04d_lf")
transfer = load("benchmark_bk5n_sbf04d_transfer")


@pytest.mark.parametrize("slope", [-.8, -.4, -1e-12, 0., 1e-12, .25, .8])
def test_analytic_integrals(slope):
    expected = quad(lambda m: 10**(slope*(m-23)), 24, 30)[0]
    np.testing.assert_allclose(lf.integral(slope, 24, 30), expected, rtol=1e-12)
    q = quad(lambda m: .01*10**(slope*(m-23)+.8*(22.5-m)), 24, 30)[0]
    np.testing.assert_allclose(lf.moment(.01, slope, 24, 30), q, rtol=1e-12)


def test_count_shape_recovery():
    edges = np.arange(21., 24.01, .5)
    counts = np.array([100*lf.integral(.37, a, b) for a,b in zip(edges[:-1],edges[1:])])
    assert lf.fit_counts(edges, counts, 21., 24.)["slope"] == pytest.approx(.37, abs=1e-5)


def test_white_expectation_with_mean_projection():
    m = np.zeros((128,128), bool)
    m[12:55, 15:71] = True
    w = np.fft.fft2(m.astype(float))
    exact = transfer.radial(1-abs(w)**2/m.sum()**2)
    np.testing.assert_allclose(transfer.expected(m.astype(float), m, np.ones(m.shape)), exact, atol=1e-12)


def test_constant_ivar_pair_weight():
    m = np.ones((128,128), bool)
    m[30:50, 60:80] = False
    np.testing.assert_allclose(transfer.covariance(np.full(m.shape, 2.), m), 4., atol=1e-12)


def test_signed_gls_projection():
    e = np.exp(-transfer.CENTERS)
    assert transfer.projection(-.003*e, e, np.eye(len(e))) == pytest.approx(-.003)
