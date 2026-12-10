import importlib.util
from pathlib import Path

import numpy as np
import pytest
from scipy.spatial import cKDTree

path = Path(__file__).resolve().parents[1] / 'scripts' / 'benchmark_bk5n_sbf04f_selection.py'
if not path.exists():
    path = Path(__file__).with_name('benchmark_bk5n_sbf04f_selection.py')
spec = importlib.util.spec_from_file_location('selection', path)
s = importlib.util.module_from_spec(spec)
spec.loader.exec_module(s)


def test_filter_plane_and_unit_response():
    y,x = np.mgrid[-15:16,-15:16]
    k = np.exp(-(x*x+y*y)/8.)
    t = s.templates(k/k.sum())
    m = np.ones((21,21),bool); m[2:8,4:9] = False
    f = s.filters(t,m)
    yy,xx = np.indices(m.shape)
    np.testing.assert_allclose(f@(3+2*xx[m]-yy[m]),0,atol=1e-10)
    np.testing.assert_allclose(np.diag(f@t[:,m].T),1,atol=1e-12)


@pytest.mark.parametrize('color',[0.,.6,1.2])
def test_gls_normalization(color):
    train = np.random.default_rng(19).normal(size=(80,9,2)) @ np.array([[2.,.2],[0.,1.]])
    w = s.joint_weights(train,color)
    c = np.cov(train[:,4,:],rowvar=False)
    assert w@c@w == pytest.approx(1.)
    assert w@np.array([10**(-.4*color),1.]) > 0


def test_control_selection_depth_and_nonoverlap():
    pool = np.array([[0,20,20,0,3,3,0,0],[0,21,22,0,3,3,0,0],
                     [0,60,60,0,3,3,0,0],[1,20,20,0,3,3,0,0],
                     [1,80,80,0,3,3,1,1]],float)
    out = s.select(pool,cKDTree(pool[:,6:8]),[0,0],np.random.default_rng(1),10)
    assert len(out)==3 and (1,80,80) not in out
    for i,(b,y,x) in enumerate(out):
        for bb,yy,xx in out[:i]:
            assert b!=bb or abs(y-yy)>=s.SIZE or abs(x-xx)>=s.SIZE


def test_pool_phase_and_support():
    m=np.ones((270,270),bool); m[35:55,35:55]=False
    a=dict(prior_safe=m,nexp=np.full(m.shape,3),invvar_nMgy2=np.ones(m.shape))
    pool=s.candidate_pool(a,a,0)
    for b,y,x,p,g,r,*depth in pool:
        y,x=int(y),int(x)
        assert s.stamp(m,y,x).all()
        assert p==(y//128+x//128)%2
        assert y//128==(y-s.H)//128==(y+s.H)//128
        assert x//128==(x-s.H)//128==(x+s.H)//128
        np.testing.assert_allclose(depth,[0.,0.],atol=1e-12)
