import numpy as np
import pytest
from lsbpipe.photometry.sbf_psd_solver import certified_projection, project_cone


def test_projection_analytic():
    u=np.array([[1.,1.,.5],[-2.,-2.,1.],[0.,0.,2.],[1.,2.,-1.]])
    p,gap,it=certified_projection(u,np.diag([.5,.5,1.]))
    np.testing.assert_allclose(p,[[1.,1.,.5],[0.,0.,0.],[1.,1.,1.],[1.,2.,0.]],atol=1e-12)
    assert max(gap)<1e-12


def test_metric_and_nuisance():
    rng=np.random.default_rng(183); a=rng.normal(size=(4,4)); H=a@a.T+np.eye(4)
    u=rng.normal(size=(100,4))*2
    p,gap,it=certified_projection(u,H)
    assert np.all(p[:,:3]>=-1e-12) and np.all(p[:,3]>=-1.)
    assert np.all(p[:,0]*p[:,1]>=p[:,2]**2-1e-12)
    assert np.all(gap>=0) and np.max(it)<5000
    d=p-u; obj=.5*np.einsum('ij,ij->i',d@H,d)
    # Compare to feasible random candidates, not an independent optimum.
    for v in rng.normal(size=(100,4)):
        z=project_cone(v); q=np.array([z[0]+z[1],z[0]-z[1],z[2],z[3]-1])
        delta=q-u
        assert np.all(obj-gap <= .5*np.einsum('ij,ij->i',delta@H,delta)+1e-10)


def test_fail_closed():
    with pytest.raises(ValueError,match='SPD'):
        certified_projection([[1.,1.,1.]],np.diag([1.,1.,-1.]))
    with pytest.raises(ValueError,match='Uncertified'):
        certified_projection([[-1.,2.,2.]],np.diag([1.,3.,2.]),maxiter=1,tolerance=1e-14)
