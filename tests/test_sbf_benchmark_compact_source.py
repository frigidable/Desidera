import sys
from pathlib import Path
import numpy as np
import pytest
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from sbf_benchmark_compact_source import source_template


def test_compact_template_flux_and_centroid():
    k=np.array([[0,.1,0],[.1,.6,.1],[0,.1,0]])
    yy,xx=np.indices((81,81))
    for sigma in (0.,2.,5.):
        a=source_template((81,81),39.3,40.7,sigma,k)
        assert np.all(a>=0)
        assert a.sum()==pytest.approx(1.,abs=1e-8)
        assert (a*xx).sum()==pytest.approx(39.3,abs=1e-5)
        assert (a*yy).sum()==pytest.approx(40.7,abs=1e-5)
    with pytest.raises(ValueError):
        source_template((81,81),0,40,0,k)
