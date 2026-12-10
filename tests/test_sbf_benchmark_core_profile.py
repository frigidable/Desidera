import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from sbf_benchmark_core_profile import make_split, ramp, knot_values, robust_nonnegative


def test_core_split_has_buffer():
    from scipy.ndimage import distance_transform_cdt
    for b,p,buf,y,x in [(16,4,1,2,2),(8,6,2,5,4),(8,6,2,3,3)]:
        tr,te=make_split((1280,1280),b,p,buf,y,x)
        assert not np.any(tr&te)
        assert np.all(distance_transform_cdt(~te,metric="chessboard")[tr]>buf)
    with pytest.raises(ValueError):
        make_split((1281,1280),16,4,1,2,2)


def test_monotone_basis_and_nonnegative_fit():
    knots=np.array([0.,4.,8.,14.])
    radius=np.linspace(0,14,100)
    A=np.column_stack([ramp(radius,l,h) for l,h in zip(knots[:-1],knots[1:])])
    truth=np.array([.008,.003,.001])
    profile=A@truth
    np.testing.assert_allclose(profile,np.interp(radius,knots,knot_values(truth)),atol=1e-15)
    assert np.all(np.diff(profile)<=1e-15)
    train=np.arange(len(radius))%4!=0
    drops,_=robust_nonnegative(A,profile,train,.001)
    np.testing.assert_allclose(drops,truth,atol=1e-8)
    with pytest.raises(ValueError):knot_values([-1.,2.])
    with pytest.raises(ValueError):robust_nonnegative(np.ones((10,2)),np.ones(10),np.ones(10,bool),1.)
