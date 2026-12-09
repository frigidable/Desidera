import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import sbf_benchmark_geometry as g


def test_target_partition_exact_identity():
    base=dict(brick="a",objid=1,primary=True,type="EXP",ref_cat="L4",ref_id=5)
    other=[dict(base,brick="b",objid=2),dict(base,objid=3,ref_id=6),
           dict(base,objid=4,ref_cat="G3",ref_id=5)]
    t,keep,excluded=g.partition([base]+other,"a",1)
    assert t==base and excluded==[base,other[0]] and keep==other[1:]
    with pytest.raises(ValueError):g.partition([base]+other,"a",99)


def test_model_half_light():
    row=g.model_flux(.01,60.,.8,.6,.262,60.)
    assert row["extrapolated_fraction"]==pytest.approx(.5,abs=1e-12)
    assert row["model_inside_ellipse_nMgy"]==pytest.approx(row["model_total_nMgy"]/2)


def test_sky_blocks_signed_and_same_support():
    y,x=np.mgrid[0:64,0:64]
    data={"g":{"image":np.full((64,64),-.1)},"r":{"image":np.full((64,64),.2)}}
    rows=g.sky_blocks(data,x+1,y+1,np.ones((64,64),bool),"test",(0,0,64,64))
    assert rows["g"][0]["n"]==4096
    assert rows["g"][0]["mean_nMgy_pix"]==pytest.approx(-.1)
    assert rows["r"][0]["mean_nMgy_pix"]==pytest.approx(.2)
    assert rows["g"][0]["design"]==rows["r"][0]["design"]
