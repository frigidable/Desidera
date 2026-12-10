import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf13g_extended as s


def test_infinite_profile_integral_and_edge():
    k=np.zeros((3,3));k[1,1]=1
    for n in (1.,4.):
        m=np.zeros((128,128),bool);m[20:50,20:50]=True
        p,c,ok=s.render((128,128),63.2,63.7,np.diag([-.262,.262]),.7,.2,.1,n,[k,k],[m])
        assert ok and .99<p[0].sum()<=1.005
        np.testing.assert_allclose(p[0],p[1],atol=1e-14)
    p,c,ok=s.render((64,64),-2.5,30.2,np.diag([-.262,.262]),1.,0.,0.,1.,[k,k])
    assert ok and .25<p[0].sum()<.28
