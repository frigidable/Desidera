import numpy as np
import pytest
from scipy.optimize import nnls
from scipy.linalg import solve_triangular
from lsbpipe.photometry.sbf_population_profile import moment_ray,profile_rays


def test_moment_ray_scale_and_extinction():
    s=np.array([2.,3.]); q=np.array([[4.,3.],[3.,9.]])
    p=moment_ray(s,q); np.testing.assert_allclose(p,[.2,.3,.3/np.sqrt(6)])
    np.testing.assert_allclose(moment_ray(s*7,q*7),p)
    np.testing.assert_allclose(moment_ray(s,q,[1.,0.]),p*10**(-.4*np.array([1,0,.5])))
    with pytest.raises(ValueError):moment_ray(s,[[1,2],[2,1]])


@pytest.mark.parametrize('free',[False,True])
def test_exact_nnls(free):
    rng=np.random.default_rng(1); x=rng.normal(size=(12,3)); b=rng.normal(size=12); a=rng.normal(size=(12,12)); c=a@a.T+np.eye(12); L=np.linalg.cholesky(c)
    rays=np.array([[.1,.2,.1],[.2,.1,0.]])
    y=rng.normal(size=(40,12)); f=profile_rays(x,c,y,b,rays,free_noise=free)
    for j,r in enumerate(rays):
        z=x@r; design=np.column_stack([z,b]) if free else z[:,None]
        z=solve_triangular(L,design,lower=True)
        for i,yy in enumerate(y):
            v=solve_triangular(L,yy if free else yy-b,lower=True); p,res=nnls(z,v)
            np.testing.assert_allclose(f['chi2'][i,j],res**2,atol=1e-10)
            np.testing.assert_allclose(f['inverse_distance_squared'][i,j],p[0],atol=1e-10)
            if free:np.testing.assert_allclose(f['noise_scale'][i,j],p[1],atol=1e-10)


def test_exact_distance_and_zero():
    x=np.eye(3);b=np.array([.03,.02,.001]);r=np.array([[.1,.3,.1]])
    y=np.array([b+r[0]/16,b]); f=profile_rays(x,np.eye(3),y,b,r,free_noise=False)
    np.testing.assert_allclose(f['inverse_distance_squared'][:,0],[1/16,0],atol=1e-12)
    np.testing.assert_allclose(f['chi2'],0,atol=1e-12)
