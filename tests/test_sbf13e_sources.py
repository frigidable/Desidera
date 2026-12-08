import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf13e_sources as s


def test_native_bilinear_and_geometry():
    k=np.zeros((3,3));k[1,1]=1
    p=s.point_response(k,3.25,4.5,(12,12))
    assert p.sum()==1
    np.testing.assert_allclose(p[4:6,3:5],[[.375,.125],[.375,.125]])
    m=np.zeros_like(p,bool);m[4:6,3]=True
    np.testing.assert_allclose(list(s.geometry(p,m).values()),[.9,.75])
    np.testing.assert_allclose(s.point_response(k,-.25,4,(12,12)).sum(),.75)
