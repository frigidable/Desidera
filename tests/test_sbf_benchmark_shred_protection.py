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


def test_target_preservation_retains_psf_and_references():
    from sbf_benchmark_shred_protection import target_preservation_hypotheses
    rows=[row(1,type="EXP"),row(2,type="PSF"),row(3,type="REX",primary=False),
          row(4,type="EXP",ref_cat="G3"),row(5,type="SER",ref_id=123),
          row(6,type="DEV"),row(7,type="DUP")]
    # Use the same frozen audit columns as the runner.
    for r in rows:r["shape_r_arcsec"]=1.
    contributors=rows[:5]+[rows[-1]]
    got=target_preservation_hypotheses(rows,contributors)
    assert {s["objid"] for s in got["psf_and_referenced_only"]}=={1,3}
    assert {s["objid"] for s in got["referenced_only"]}=={1,2,3}
    bad=[dict(rows[0],type="PSF")]
    with pytest.raises(ValueError):
        target_preservation_hypotheses(rows,bad)
    with pytest.raises(ValueError):
        target_preservation_hypotheses(rows,[rows[0],rows[0]])
