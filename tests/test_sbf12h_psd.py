import sys
from pathlib import Path
import numpy as np
import pytest

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf12h_psd as s
import benchmark_bk5n_sbf12f_sky as old


def test_shape_variants_and_baseline():
    rng=np.random.default_rng(1208)
    x=rng.normal(size=(2,384,384))
    x[1]=.4*x[0]+np.sqrt(.84)*x[1]
    m=rng.random(x.shape)>.1
    bank=s.lag_bank(x,m)
    ref,_=old.model(old.tiles(x,m))
    for L,t in s.MODELS:
        p,meta=s.estimate(bank,list(bank),L,t)
        assert np.min(p[:2])>=0
        assert np.max(abs(p[2])-np.sqrt(p[0]*p[1]))<=1e-14
        np.testing.assert_allclose(p[:2].mean((1,2)),meta['variance'],rtol=1e-12)
        np.testing.assert_allclose(p,p[:,(-np.arange(s.N))%s.N][:,:,(-np.arange(s.N))%s.N],atol=1e-12)
        if (L,t)==s.MODELS[0]:np.testing.assert_allclose(p,ref,rtol=1e-12,atol=1e-12)
    with pytest.raises(ValueError):s.estimate(bank,[],16,'rect')


def test_insufficient_lag_pairs():
    x=np.ones((2,128,128));m=np.zeros_like(x,dtype=bool)
    bank=s.lag_bank(x,m)
    with pytest.raises(ValueError):s.estimate(bank,list(bank),48,'cosine')
