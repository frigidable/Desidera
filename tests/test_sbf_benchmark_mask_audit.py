import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from sbf_benchmark_mask_audit import near_profile_bounds,support_table,group


def test_near_log_bounds_detects_false_active_mask():
    bounds=[[[1e-6,5,.35]]*2,[[1.,300,4.]]*2]
    c={"boundary":False,"log_profile_parameters":np.log(
        [[.002849,73.09,.350000016],[.999119,37.3,.5544]])}
    got=near_profile_bounds(c,bounds)
    assert {(v["band"],v["parameter"],v["side"]) for v in got}=={
        ("g","n","lower"),("r","I0","upper")}


def test_ring_support_no_central_pixels():
    n,e=np.mgrid[-20:21,-20:21]
    rad=np.hypot(n,e)
    region=rad<20
    rows=support_table(rad,e,n,region,{"old_final":rad>=10},20.,1.)
    assert rows[0]["stages"]["old_final"]["pixels"]==0
    assert rows[1]["stages"]["old_final"]["pixels"]>0
    for r in rows:
        stage=r["stages"]["old_final"]
        assert sum(stage["quadrants"])==stage["pixels"]


def test_source_group_diagnostic_not_membership():
    assert group(dict(primary=False,ref_cat="G3",type="PSF"))=="nonprimary"
    assert group(dict(primary=True,ref_cat="G3",type="PSF"))=="primary_G_reference"
    assert group(dict(primary=True,ref_cat="",type="PSF"))=="primary_other_PSF"
    assert group(dict(primary=True,ref_cat="L4",type="EXP"))=="primary_other_nonPSF"
