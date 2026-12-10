import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf14c_peaks as c
from benchmark_bk5n_sbf14a_completeness import joint,recover


def test_global_patch_parity():
    rng=np.random.default_rng(1403);z=rng.normal(size=(2,64,64));s=rng.uniform(.1,1,z.shape)
    mu=np.array([.1,-.1]);ci=np.array([[1.,.1],[.1,1.]])
    p=c.peak_map(z,s,mu,ci)
    for y,x in rng.integers(5,59,size=(50,2)):
        q=np.s_[y-5:y+6,x-5:x+6]
        a=float(recover(joint(z[:,q[0],q[1]],s[:,q[0],q[1]],mu,ci)))
        b=float(p[y-3:y+4,x-3:x+4].max())
        np.testing.assert_allclose(a,b,atol=1e-12,rtol=1e-12)


def test_plateau_and_regions():
    p=np.full((20,20),-np.inf);p[4:6,4:6]=6;p[10,10]=4.5;p[16,16]=5.
    m=np.ones(p.shape,bool);m[4,4]=False
    np.testing.assert_array_equal(c.counts(p,[np.ones_like(m),m]),[[3,1],[2,0]])


def test_matched_no_extrapolation():
    a={(3,3,0,0):dict(pixels=100,peaks=[2,1]),(4,4,0,0):dict(pixels=50,peaks=[1,1])}
    b={(3,3,0,0):dict(pixels=200,peaks=[6,2]),(4,4,0,0):dict(pixels=127,peaks=[10,10])}
    r=c.matched(a,b)
    assert r['matched_pixels']==100 and r['target_pixels']==150
    assert r['observed']==[2,1] and r['expected']==[3.,1.]
