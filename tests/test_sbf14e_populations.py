import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf14e_populations as s


def test_psd_and_poisson():
    q=np.array([.000002,.00005,1e-5])
    a=s.matrix(q)
    np.testing.assert_allclose(a@a.T,[[q[0],q[2]],[q[2],q[1]]],rtol=1e-12)
    k=np.zeros((3,3));k[1,1]=1
    z,n,lam,f=s.poisson(q,26.,np.random.default_rng(1),[k,k])
    np.testing.assert_allclose(lam*f*f,q[:2])
    np.testing.assert_allclose(z,(n-lam)*f[:,None,None],atol=1e-12)
    assert abs(n.mean()/lam-1)<.03


def test_moments():
    x=np.array([[[0.,1.],[0.,1.]],[[0.,2.],[0.,2.]]])
    np.testing.assert_allclose(s.moments(x,np.ones((2,2),bool)),[[.25,0.,-2.],[1.,0.,-2.]])
