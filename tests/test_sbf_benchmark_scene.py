import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import sbf_benchmark_scene as s


def test_signed_summary():
    q=s.summary([-3.,-1.,1.,np.nan])
    assert q["n"]==3 and q["median"]==-1 and q["mean"]==-1
    assert s.summary([np.nan])=={"n":0}


def test_native_geometry():
    from astropy.wcs import WCS
    w=WCS(naxis=2);w.wcs.crpix=[101.,101.]
    w.wcs.crval=[151.758333,67.828722];w.wcs.cdelt=[-.262/3600,.262/3600]
    w.wcs.ctype=["RA---TAN","DEC--TAN"]
    box,r=s.geometry(w,(201,201),(151.758333,67.828722),10.)
    x0,y0,x1,y1=box
    assert 0<=x0<x1<=201 and 0<=y0<y1<=201
    assert r.shape==(y1-y0,x1-x0)
    assert r[100-y0,100-x0]<1e-6
    assert r[100-y0,101-x0]==pytest.approx(.262,rel=1e-5)
    # Target far outside native image: no artificial padding.
    box,r=s.geometry(w,(201,201),(152.1,67.828722),10.)
    assert r.size==0
