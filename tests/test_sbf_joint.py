import sys
from pathlib import Path
import numpy as np
import pytest
scripts=Path(__file__).resolve().parents[1]/'scripts'
if scripts.is_dir():sys.path.insert(0,str(scripts))
import benchmark_bk5n_sbf05a_joint as j


def test_white_cross_expectation():
    rng=np.random.default_rng(2);m=np.zeros((j.N,j.N),bool);m[20:80,20:80]=True
    a=rng.uniform(.5,2,m.shape)*m;b=rng.uniform(.5,2,m.shape)*m
    w=j.fft2(m.astype(float));n=m.sum();ab=a*b
    ref=j.radial((ab.sum()*(1+abs(w)**2/n**2)-2*(w.conj()*j.fft2(ab)).real/n)/n)
    np.testing.assert_allclose(j.expected_pair(a,b,m,np.ones(m.shape)),ref,atol=1e-12)


@pytest.mark.parametrize('free',[False,True])
def test_joint_physical_constraints(free):
    rng=np.random.default_rng(3);e=np.tile(np.array([1.,.4,.1]),(3,1));noise=np.tile(np.array([.1,.1,.1]),(3,1))
    fit,_=j.estimator(e,noise,rng.normal(size=(100,9))*.001,.1,free)
    truth=np.array([.003,.012,.0045]);y=noise+e*truth[:,None]
    p,_=fit(y);np.testing.assert_allclose(p[:3],truth,atol=1e-10)
    bad=noise+e*np.array([-.002,.012,.009])[:,None]
    u,cu=fit(bad,False);p,cp=fit(bad)
    assert u[0]<0 and min(p[:3])>=-1e-10 and p[0]*p[1]>=p[2]**2-1e-11 and cp>=cu-1e-9
