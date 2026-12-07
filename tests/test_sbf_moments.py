import numpy as np
import pytest

from lsbpipe.photometry.sbf_moments import coherence, flux_moments, normalized_second_moment


def test_poisson_thinning_and_cross_moment():
    m = flux_moments([[2, 3], [1, 4]], [10, 2], retention=[.5, 0])
    np.testing.assert_allclose(m['first_full'], [22, 38])
    np.testing.assert_allclose(m['first_retained'], [10, 15])
    np.testing.assert_allclose(m['second_retained'], [[20, 30], [30, 45]])
    np.testing.assert_allclose(coherence(m['second_retained']), np.ones((2, 2)))


def test_mixture_additive_before_normalization():
    a = flux_moments([[2, 1]], [3])
    b = flux_moments([[1, 3]], [2])
    c = flux_moments([[2, 1], [1, 3]], [3, 2])
    for k in c:
        np.testing.assert_allclose(c[k], a[k] + b[k])
    s = normalized_second_moment(c['second_retained'], c['first_full'])
    assert np.linalg.eigvalsh(s).min() > 0
    assert 0 < coherence(c['second_retained'])[0, 1] < 1


def test_mass_and_distance_scaling():
    f = np.array([[1., 2.], [3., 1.]])
    n = np.array([4., 7.])
    a = flux_moments(f, n)
    b = flux_moments(f / 4, n * 10)
    sa = normalized_second_moment(a['second_retained'], a['first_full'])
    sb = normalized_second_moment(b['second_retained'], b['first_full'])
    np.testing.assert_allclose(sb, sa / 4)
    np.testing.assert_allclose(coherence(a['second_retained']), coherence(b['second_retained']))


def test_background_uses_galaxy_normalizer():
    q = flux_moments([[1., 2.]], [.25])['second_retained']
    np.testing.assert_allclose(normalized_second_moment(q, [4., 1.]), [[.0625, .25], [.25, 1.]])


@pytest.mark.parametrize('f,n,p', [([[1, 2]], [-1], None), ([[1, 2]], [1], [1.1]),
    ([[1, np.nan]], [1], None), ([[1, 2]], [1], [[1, 1]]), ([[1, -2]], [1], None)])
def test_bad_source_inputs(f, n, p):
    with pytest.raises(ValueError):
        flux_moments(f, n, retention=p)


def test_unphysical_matrix_and_zero_variance_rejected():
    for q in ([[1, 2], [2, 1]], [[1, -1], [-1, 1]], [[1, 0], [1, 1]]):
        with pytest.raises(ValueError):
            normalized_second_moment(q, [1, 1])
    with pytest.raises(ValueError):
        coherence([[1, 0], [0, 0]])
