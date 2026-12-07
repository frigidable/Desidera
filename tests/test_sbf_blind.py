import sys
from pathlib import Path
import numpy as np
import pytest

scripts = Path(__file__).resolve().parents[1] / 'scripts'
if scripts.is_dir():
    sys.path.insert(0, str(scripts))
import benchmark_bk5n_sbf04g_blind as b


def kernel():
    y,x=np.mgrid[-15:16,-15:16]
    k=np.exp(-(x*x+y*y)/8.)
    return k/k.sum()


def test_injection_equals_image_convolution():
    k=kernel();f=b.filters(b.templates(k),np.ones((21,21),bool))[4].reshape(21,21)
    q,response=b.injected_response(k,f,.3,-.2)
    rng=np.random.default_rng(12);image=rng.normal(size=(101,101));ivar=rng.uniform(1,2,image.shape);valid=np.ones(image.shape,bool)
    original,n,v=b.score(image,ivar,valid,f)
    image[35:66,35:66]+=q
    changed,_,_=b.score(image,ivar,valid,f)
    np.testing.assert_allclose(b.patch(changed-original,50,50),response/b.patch(n,50,50),atol=1e-12)


def test_plane_projection_and_mask():
    k=kernel();f=b.filters(b.templates(k),np.ones((21,21),bool))[4].reshape(21,21)
    y,x=np.indices((65,65));v=np.ones(x.shape,bool);v[32,32]=False
    s,n,m=b.score(3+x-y,np.ones(x.shape),v,f)
    assert not m[32,32] and not m[22,22] and m[21,21]
    np.testing.assert_allclose(s[m],0,atol=1e-10)


def test_blind_peaks_and_support():
    s=np.zeros((61,61));s[30,30]=7;s[31,31]=6;s[45,45]=8;v=np.ones(s.shape,bool);v[45,45]=False
    p=b.peaks(s,v,5)
    assert p.sum()==1 and p[30,30]


def test_retained_energy_monotonic():
    k=kernel();m=np.ones(k.shape,bool)
    assert b.energy(k,m)==pytest.approx(1)
    e8=b.energy(k,m & ~np.pad(b.disk(8),7))
    e12=b.energy(k,m & ~np.pad(b.disk(12),3))
    assert 0<=e12<=e8<.001
