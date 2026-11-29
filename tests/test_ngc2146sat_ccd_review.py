import sys
from pathlib import Path
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from review_ngc2146sat_ccd import codes,quantiles,cal_candidates,tile_diagnostics


def test_candidate_paths_are_explicit():
    for kind in ("psfex","sky"):
        urls=cal_candidates(kind)
        assert len(set(urls))==2
        assert all(u.endswith("/77870/90prime-77870035.fits") for u in urls)


def test_codes_and_empty_quantiles():
    assert codes(np.array([0,0,1,7,7]))=={"0":2,"1":1,"7":2}
    assert quantiles([np.nan])=={"n":0,"q":[]}


def test_tile_inventory_uses_dq_and_guards():
    rng=np.random.default_rng(21)
    im=rng.normal(size=(256,256))
    iv=np.ones_like(im)
    dq=np.zeros_like(im,dtype=int)
    center=(-1000,-1000)
    rows=tile_diagnostics(im,iv,dq,center,center,.45)
    assert len(rows)==1
    assert rows[0]["origin_xy"]==[64,64]
    assert .9<rows[0]["normalized_mad"]<1.1
    dq[100,100]=1
    assert tile_diagnostics(im,iv,dq,center,center,.45)==[]
