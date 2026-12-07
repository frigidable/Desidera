import sys
from pathlib import Path
import numpy as np
from scipy.ndimage import binary_dilation

scripts=Path(__file__).resolve().parents[1]/'scripts'
if scripts.is_dir():sys.path.insert(0,str(scripts))
import benchmark_bk5n_sbf04h_masks as h


def test_mask_distance_equivalence():
    a=np.zeros((65,67));a[2,3]=5.5;a[35,32]=4.5
    v=np.ones_like(a,bool);v[0]=False;base=v.copy();base[20:22]=False
    got=h.mask_set(base,a,v)
    for m,(t,r) in zip(got[1:],h.POLICIES):
        np.testing.assert_array_equal(m,base&~binary_dilation(h.peaks(a,v,t),structure=h.disk(r)))
    for m in h.mask_set(base,np.zeros_like(a),v):np.testing.assert_array_equal(m,base)


def test_signed_cross_and_mean_projection():
    rng=np.random.default_rng(4);x=rng.normal(size=(h.N,h.N));m=np.zeros_like(x,bool);m[100:300,100:300]=True
    s=h.spectra(np.stack([x+4,-2*x+10]),m)
    np.testing.assert_allclose(s[1],4*s[0],atol=1e-12)
    np.testing.assert_allclose(s[2],-2*s[0],atol=1e-12)


def test_projection_unit_response():
    rng=np.random.default_rng(5);e=np.exp(-h.MID);w=h.weight(e,rng.normal(size=(48,25)))
    np.testing.assert_allclose(w@e[h.SEL],1.)
