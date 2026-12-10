import numpy as np
import pytest

from lsbpipe.photometry.sbf_closure import (
    compare_joint_fit, matrix_diagnostics, mixture_bounds,
)


def test_coherence_minimum_is_not_pure_ssp():
    s = [[1., 1.], [2., 1.]]
    q = [[[1., 1.], [1., 1.]], [[4., 2.], [2., 1.]]]
    b = mixture_bounds(s, q)
    np.testing.assert_allclose(b['coherence'], [np.sqrt(8/9), 1.], atol=1e-14)


def test_bounds_include_random_mixtures_and_extinction():
    rng = np.random.default_rng(21)
    f = rng.uniform(.1, 4, (15, 12, 2))
    n = rng.uniform(.01, 2, (15, 12))
    s = np.einsum('ij,ijk->ik', n, f)
    q = np.einsum('ij,ijk,ijl->ikl', n, f, f)
    b = mixture_bounds(s, q, extinction=(.20, .13))
    for w in rng.dirichlet(np.ones(len(s)), size=500):
        a = w @ s
        m = np.einsum('i,ijk->jk', w, q)
        rho = m[0, 1] / np.sqrt(m[0, 0] * m[1, 1])
        auto = m[0, 0] * a[1] / (m[1, 1] * a[0]) * 10**(-.4*.07)
        cross = rho * np.sqrt(auto)
        for k, v in [('coherence', rho), ('auto_ratio', auto), ('cross_ratio', cross)]:
            assert b[k][0] - 1e-12 <= v <= b[k][1] + 1e-12
    scale = rng.uniform(.01, 100, len(s))
    other = mixture_bounds(s * scale[:, None], q * scale[:, None, None], extinction=(.20, .13))
    for k in ('coherence', 'auto_ratio', 'cross_ratio'):
        np.testing.assert_allclose(b[k], other[k], rtol=1e-12)


def test_single_population_and_zero_cross():
    b = mixture_bounds([[2., 1.]], [[[8., 0.], [0., 3.]]])
    assert b['coherence'] == (0., 0.)
    assert b['cross_ratio'] == (0., 0.)
    np.testing.assert_allclose(b['auto_ratio'], [4/3, 4/3])


def test_psd_boundary_and_unconstrained_estimate_are_separate():
    a = compare_joint_fit([-.001, .012, .005], [.002, .008, .004])
    assert not a['unconstrained']['psd']
    assert a['unconstrained']['coherence'] is None
    assert a['constrained']['boundary'] and a['constraint_active']
    assert a['constrained']['coherence'] == pytest.approx(1.)
    assert not a['intrinsic_coherence_established'] and not a['science_adopted']
    signed = matrix_diagnostics([1., 1., -.5])
    assert signed['psd'] and not signed['nonnegative_cross']
    assert signed['coherence'] == -.5
    assert matrix_diagnostics([0., 0., 0.])['coherence'] is None


@pytest.mark.parametrize('s,q', [([[0,1]], [[[1,0],[0,1]]]),
    ([[1,1]], [[[1,2],[2,1]]]), ([[1,1]], [[[1,.1],[.2,1]]]),
    ([[1,1]], [[[1,-.1],[-.1,1]]]), ([[1,1]], [[[1,0],[0,0]]]),
    ([[1,1]], [[[1,0],[0,np.nan]]])])
def test_invalid_moments_rejected(s, q):
    with pytest.raises(ValueError):
        mixture_bounds(s, q)


def test_invalid_constrained_rejected():
    with pytest.raises(ValueError):
        compare_joint_fit([1.,1.,2.], [1.,1.,2.])
