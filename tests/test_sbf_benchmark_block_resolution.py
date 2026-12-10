import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from sbf_benchmark_block_resolution import split_from_parent, refine_split, ellipse_radius


def test_nested_split_keeps_physical_footprints():
    r=dict(block_size=64,tile_shape=(3,3),block_ids=[0,8],
           train=[True,False],holdout=[False,True])
    b,tr,te=split_from_parent(r,(192,192))
    for size in (32,16):
        fine,held=refine_split(tr,te,b,size)
        f=b//size
        assert fine.sum()==held.sum()==f*f
        assert not np.any(fine&held)
        assert np.all(fine[:f,:f]) and np.all(held[-f:,-f:])
    with pytest.raises(ValueError):
        refine_split(tr,te,64,24)
    with pytest.raises(ValueError):
        split_from_parent(dict(r,block_ids=[0,0]),(192,192))


def test_ellipse_radius_cardinal_convention():
    e=np.array([[0.,2.]])
    n=np.array([[2.,0.]])
    np.testing.assert_allclose(ellipse_radius(e,n,[0,0,.5,0]),[[2.,4.]])
