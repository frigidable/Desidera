import numpy as np
import pytest
from lsbpipe.photometry.sbf_confidence import profile_statistics, grid_envelope_p
from lsbpipe.photometry.sbf_detection import detection_statistic


def problem():
    rng=np.random.default_rng(91); x=rng.normal(size=(12,3)); b=np.ones(12)
    x=np.column_stack([x,b]); a=rng.normal(size=(12,12)); c=a@a.T+np.eye(12)
    y=b+rng.normal(size=(20,12))
    return x,c,y,b


def test_zero_matches_detection():
    x,c,y,b=problem(); f=profile_statistics(x,c,y,b,[[0,0,0]])
    g=detection_statistic(x,c,y,b,free_noise=True)
    for k in ('lower','upper'):np.testing.assert_allclose(f[k][:,0],g[k],atol=1e-10)


def test_profile_direct_objective():
    x,c,y,b=problem(); q=np.array([[.1,.2,.1],[.2,.1,0.]])
    f=profile_statistics(x,c,y,b,q); g=detection_statistic(x,c,y,b,free_noise=True)
    ci=np.linalg.inv(c); best=y-b-g['physical']@x.T
    for i,t in enumerate(q):
        r=y-b-t@x[:,:3].T; n=np.maximum(-1.,r@ci@b/(b@ci@b)); r=r-n[:,None]*b
        expected=np.einsum('ij,jk,ik->i',r,ci,r)-np.einsum('ij,jk,ik->i',best,ci,best)
        np.testing.assert_allclose(f['lower'][:,i],np.maximum(0,expected),atol=1e-10)
    assert np.all(f['upper']>=f['lower'])


def test_noise_boundary_and_exact_candidate():
    x,c,y,b=problem(); q=np.array([[.003,.012,.0045]])
    y=q@x[:,:3].T  # zero noise, nuisance exactly -1
    f=profile_statistics(x,c,y,b,q)
    np.testing.assert_allclose(f['lower'],0.,atol=1e-10)
    np.testing.assert_allclose(f['upper'],0.,atol=1e-9)


def test_envelope_ties_and_inversion():
    banks=np.array([[[0,1,1,2],[0,0,0,0]],[[0,0,0,1],[1,2,3,4]]])
    z=np.array([[1,3],[3,5],[0,0]])
    p=grid_envelope_p(banks,z)
    np.testing.assert_allclose(p,[[.8,.6],[.2,.2],[1,1]])
    assert np.all((p>.1)>=(p>.5))


def test_invalid_inputs():
    x,c,y,b=problem()
    with pytest.raises(ValueError,match='PSD'):profile_statistics(x,c,y,b,[[1,1,2]])
    with pytest.raises(ValueError,match='PSD'):profile_statistics(x,c,y,b,[[1,1,-.1]])
    with pytest.raises(ValueError,match='bank'):grid_envelope_p(np.zeros((2,3,4)),np.zeros((1,3)))
