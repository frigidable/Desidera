import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import sbf_benchmark_psf as p


def inputs():
    obj={"id":"DEV-KDG64"}
    hit={"name":"1515p677"}
    plan={"settings":{"release":"dr11"},"cases":[{"object":obj,"manifest":{"bricks":[hit]}}]}
    report={"cases":[{"object":obj,"coverage":[{"brick":"1515p677","band":b,
        "regions":[{"label":"target","estimated_footprint_fraction":.999,"usable_pixels":100}]}
        for b in ("g","r")]}]}
    return plan,report


def test_explicit_brick_release_and_coverage():
    plan,r=inputs()
    assert p.select_case(plan,r,"DEV-KDG64","1515p677")[1]["name"]=="1515p677"
    with pytest.raises(ValueError,match="absent"):
        p.select_case(plan,r,"DEV-KDG64","1518p680")
    plan["settings"]["release"]="dr9"
    with pytest.raises(ValueError,match="DR11"):
        p.select_case(plan,r,"DEV-KDG64","1515p677")
    plan["settings"]["release"]="dr11"
    r["cases"][0]["coverage"][1]["regions"][0]["estimated_footprint_fraction"]=.94
    with pytest.raises(ValueError,match="coverage"):
        p.select_case(plan,r,"DEV-KDG64","1515p677")


def test_clean_preserves_signed_and_nonfinite():
    assert p.clean({"v":np.array([-2.,np.nan,np.inf,1.])})=={"v":[-2.,None,None,1.]}
