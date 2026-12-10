import importlib.util
from pathlib import Path
import numpy as np
import pytest

p=Path(__file__).resolve().parents[1]/"scripts"/"analyze_ngc2146sat_padova.py"
spec=importlib.util.spec_from_file_location("padova",p)
mod=importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_constant_magnitude_moments():
    a=np.array([[.1,0.,1.,2.,1.],[.2,2.,1.,2.,1.]])
    r,lf=mod.ssp((.001,-1.,9.),a)
    assert r["gr"]==pytest.approx(1)
    assert r["r"]["Mbar"]==pytest.approx(1)
    assert lf["r"].sum()==pytest.approx(2)


def test_segment_integral_and_binning():
    m=np.array([-3.,1.,-1.]); w=np.array([.1,.8])
    for step in (.05,.025):
        x,c=mod.luminosity_function(m,w,step)
        assert c.sum()==pytest.approx(w.sum())
        for p in (1,2):
            exact=mod.segment_moments(m,w,p).sum()
            assert c@10**(-.4*p*x)==pytest.approx(exact,rel=.001)


def test_monotonic_imf_required():
    with pytest.raises(ValueError):
        mod.ssp((.001,-1.,9.),[[.1,2,1,2,1],[.2,1,1,2,1]])


def test_snr_unknown_white_and_distance():
    E=np.array([.01,.05,.2,.8])
    assert mod.snr(0,.01,10,E)==0
    assert mod.snr(.01,.01,10,E)>0
    assert mod.snr(.01,.01,10,np.ones(4))==0
    assert mod.amplitude(-1,4.5)/mod.amplitude(-1,16.1)==pytest.approx((16.1/4.5)**2)


def test_parser_original_columns(tmp_path):
    f=tmp_path/"grid.dat"
    f.write_text("# PARSEC COLIBRI Kroupa SDSS AB\n"
                 "# Zini MH logAge Mini int_IMF label gmag rmag\n"
                 ".001 -1 9 .1 0 1 2 1\n"
                 ".001 -1 9 .2 2 1 2 1\n")
    groups,meta=mod.read_isochrones(f)
    assert len(groups)==1
    assert len(groups[(.001,-1.,9.)])==2
    assert meta["header_provenance_tokens_only"]


def test_small_tp_agb_reversal_and_faint_rows_retained():
    a=np.array([[.1,0,1,2,1],[2.,1.,8,2,1],
                [2.-2e-7,1.-3e-9,8,60,55],[3.,2.,8,3,2]])
    r,lf=mod.ssp((.001,-1.,8.2),a)
    assert r["number_represented_per_initial_Msun"]==pytest.approx(2)
    assert r["tp_agb_rounding_policy"]["backwards_intervals"]==1
    assert r["tp_agb_rounding_policy"]["extreme_faint_rows"]==1
    a[2,2]=1
    with pytest.raises(ValueError):
        mod.ssp((.001,-1.,8.2),a)


def test_label9_gap_sensitivity_not_adopted():
    a=np.array([[.1,0,1,2,1],[.2,1,8,0,-1],
                [.3,1.1,9,35,35],[.4,2,8,1,0]])
    r,lf=mod.ssp((.001,-1.,9.),a)
    assert r["label9_adjacent_interval_count"]==2
    assert r["label9_adjacent_imf_weight"]==pytest.approx(1)
    assert r["r"]["label9_omission_sensitivity"]["L1"]<r["r"]["L1"]
