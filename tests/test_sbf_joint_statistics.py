import numpy as np
import pytest
from lsbpipe.photometry.sbf_joint_statistics import conditional_gls, audit_evidence


def test_gls_matches_direct_full_covariance():
    rng=np.random.default_rng(12)
    x=rng.normal(size=(12,3))
    a=rng.normal(size=(12,12)); c=a@a.T+np.eye(12)
    b=rng.normal(size=12); y=rng.normal(size=(9,12))
    beta,chi2,cov=conditional_gls(x,c,y,b)
    ci=np.linalg.inv(c); ref=np.linalg.inv(x.T@ci@x)
    np.testing.assert_allclose(cov,ref)
    np.testing.assert_allclose(beta,(ref@x.T@ci@(y-b).T).T)
    r=y-b-beta@x.T
    np.testing.assert_allclose(chi2,np.einsum('ij,jk,ik->i',r,ci,r))
    assert np.any(beta<0)


@pytest.mark.parametrize('x,c', [([[1,1],[2,2]],np.eye(2)), (np.eye(2),[[1,2],[2,1]]),
    (np.eye(2),[[1,.5],[0,1]]), (np.eye(2),[[1,0],[0,np.nan]])])
def test_invalid_gls(x,c):
    with pytest.raises(ValueError):
        conditional_gls(x,c,[1,2],[0,0])


def test_legacy_estimator_evidence_matches_signed_gls():
    import sys
    from pathlib import Path
    sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
    from benchmark_bk5n_sbf05a_joint import estimator
    rng=np.random.default_rng(42)
    e=np.tile([1.,.4,.1],(3,1)); noise=np.tile([.1,.1,.1],(3,1))
    samples=rng.normal(size=(64,9))*.002
    y=noise+e*np.array([-.002,.012,.009])[:,None]
    for free in (False,True):
        detail={}
        fit,c=estimator(e,noise,samples,.1,free,evidence=detail)
        old,_=estimator(e,noise,samples,.1,free)
        for physical in (False,True):
            u,chi=fit(y,physical); v,cv=old(y,physical)
            np.testing.assert_array_equal(u,v); assert chi==cv
        u,chi=fit(y,False)
        v,cv,pcov=conditional_gls(detail['design'],c,y.ravel(),noise.ravel())
        np.testing.assert_allclose(u,v,atol=1e-10);np.testing.assert_allclose(chi,cv)
        np.testing.assert_allclose(pcov,detail['linear_parameter_covariance'],rtol=1e-10,atol=1e-14)


def test_unknown_evidence_schema():
    with pytest.raises(ValueError,match='schema'):
        audit_evidence({'schema':np.array('wrong')},{})
