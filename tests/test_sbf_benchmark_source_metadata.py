import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from sbf_benchmark_source_metadata import ab_mag, significance, finite_scalar, derived, FIELDS


def test_catalogue_evidence_no_invalid_flux_or_ivar():
    assert ab_mag(100.,1.)==pytest.approx(17.5)
    assert ab_mag(100.,1.,.5)==pytest.approx(17.5-2.5*np.log10(2))
    for f,v,t in [(0,1,1),(1,0,1),(1,None,1),(1,1,0),(1,1,1.1),(np.nan,1,1)]:
        assert ab_mag(f,v,t) is None
    assert significance(-2.,4.)==4.
    assert significance(1.,0.) is None
    assert finite_scalar(np.int64(100000000000000003))==100000000000000003
    assert finite_scalar(np.nan) is None
    assert finite_scalar(np.array([1.,2.])) is None


def test_missing_catalogue_columns_remain_missing():
    raw={k.lower():None for k in FIELDS}
    assert all(v is None for v in derived(raw).values())
