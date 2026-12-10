import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf12j_null as s


def test_factor_and_full_signed_cross():
    p=np.broadcast_to(np.array([2.,3.,-1.])[:,None,None],(3,s.N,s.N//2+1)).copy()
    a,b,e=s.factor(p)
    np.testing.assert_allclose(np.stack([a*a,b*b+e*e,a*b]),p)
    q=s.full(p)
    assert q.shape==(3,s.N,s.N)
    np.testing.assert_allclose(q[:,:,s.N//2+1:],p[:,:,1:-1][:,:,::-1])
    p[2]=3
    with pytest.raises(ValueError):s.factor(p)


def test_rescale_paired_masks():
    x=np.arange(48.).reshape(2,3,8)
    y=s.rescale(x,.8,1.2)
    np.testing.assert_allclose(y,x*np.array([.8,1.2,np.sqrt(.96)])[:,None])
