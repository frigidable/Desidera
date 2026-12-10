import sys
from pathlib import Path
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from sbf_benchmark_shred_protection import eligible, separation_arcsec, split_hypotheses, EXPLICIT_IDS


def row(i, **kwargs):
    return dict(dict(brick="1515p677",objid=i,primary=True,type="EXP",
                     ref_cat="",ref_id=0,ra=151.758333,dec=67.828722),**kwargs)


def test_protection_keeps_referenced_and_psf_masked():
    assert eligible(row(1))
    for change in (dict(type="PSF"),dict(primary=False),dict(ref_cat="G3"),
                   dict(ref_id=4),dict(type="DUP")):
        assert not eligible(row(1,**change))


def test_two_frozen_hypotheses():
    t=(151.758333,67.828722)
    rows=[row(i) for i in EXPLICIT_IDS]+[row(100),row(101,type="PSF"),
         row(102,dec=t[1]+.02),row(103,ref_cat="L4")]
    got=split_hypotheses(rows,"1515p677",t)
    assert {s["objid"] for s in got["eight_explicit"]}==EXPLICIT_IDS
    assert {s["objid"] for s in got["central_extended_30arcsec"]}==EXPLICIT_IDS|{100}
    with pytest.raises(ValueError):
        split_hypotheses(rows[1:],"1515p677",t)
    assert separation_arcsec(row(1,ra=t[0]),t)==pytest.approx(0.,abs=1e-9)
