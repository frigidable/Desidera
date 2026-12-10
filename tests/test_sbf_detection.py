import numpy as np
import pytest
from lsbpipe.photometry.sbf_detection import detection_statistic, monte_carlo_p


def test_exact_interior_and_zero():
    t=np.array([[.003,.012,.0045],[0.,0.,0.],[-.003,-.012,-.0045]])
    b=np.array([.02,.03,.005]); c=np.eye(3)*1e-4
    f=detection_statistic(np.eye(3),c,b+t,b)
    expected=np.array([sum(t[0]**2)/1e-4,0.,0.])
    np.testing.assert_allclose(f['lower'],expected,atol=1e-10)
    np.testing.assert_allclose(f['upper'],expected,atol=1e-9)
    np.testing.assert_allclose(f['physical'][0],t[0],atol=1e-10)


def test_noise_profile_is_shared():
    x=np.vstack([np.eye(3),np.zeros((3,3))]); b=np.array([.02,.03,.005,.02,.03,.005]); x=np.column_stack([x,b])
    y=np.array([1.2*b,.8*b,np.zeros(6)])
    f=detection_statistic(x,np.eye(6)*1e-4,y,b,free_noise=True)
    np.testing.assert_allclose(f['lower'],0.,atol=1e-10)
    np.testing.assert_allclose(f['upper'],0.,atol=1e-9)
    np.testing.assert_allclose(f['null'][:,3],[.2,-.2,-1.],atol=1e-12)


def test_rank_ties_and_resolution():
    np.testing.assert_allclose(monte_carlo_p([0,1,1,2],[0,1,1.1,3]),[1,.8,.4,.2])
    with pytest.raises(ValueError):monte_carlo_p([0,np.nan],[1])
    with pytest.raises(ValueError):monte_carlo_p([0,1],[-1])


def test_invalid_design():
    with pytest.raises(ValueError,match='Rank-deficient'):
        detection_statistic(np.ones((3,3)),np.eye(3),[[1,1,1]],[0,0,0])
    with pytest.raises(ValueError,match='nuisance'):
        detection_statistic(np.eye(4),np.eye(4),[[1,1,1,1]],[0,0,0,0],free_noise=True)


def test_correlated_metric_nested_objectives():
    rng=np.random.default_rng(312)
    x=rng.normal(size=(12,3)); b=np.ones(12); x=np.column_stack([x,b])
    a=rng.normal(size=(12,12)); c=a@a.T+np.eye(12)
    y=b+rng.normal(size=(80,12))
    f=detection_statistic(x,c,y,b,free_noise=True)
    ci=np.linalg.inv(c); u=y-b-f['null']@x.T; v=y-b-f['physical']@x.T
    direct=np.einsum('ij,jk,ik->i',u,ci,u)-np.einsum('ij,jk,ik->i',v,ci,v)
    np.testing.assert_allclose(f['lower'],np.maximum(0,direct),atol=1e-10)
    assert np.all(f['upper']>=f['lower'])
    assert np.all(f['physical'][:,3]>=-1)
