import sys
from pathlib import Path
import numpy as np
from scipy.fft import fft2

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
from benchmark_bk5n_sbf12d_calibration import combine,spectral_terms,TRUTHS,SCALES


def test_all_differential_scales_match_direct_masked_fft():
    rng=np.random.default_rng(42)
    n=rng.normal(size=(2,32,32));s=rng.normal(size=n.shape);m=rng.random((32,32))>.3
    t=spectral_terms(n,s,m,lambda a:a.ravel(),slice(None))
    for a in SCALES:
        z=n*np.sqrt(a)[:,None,None]+s
        z=np.where(m,z,0);z-=m*z.sum(axis=(-2,-1),keepdims=True)/m.sum()
        f=fft2(z,axes=(-2,-1))
        direct=np.stack([abs(f[0])**2,abs(f[1])**2,(f[0]*f[1].conj()).real]).reshape(3,-1)/m.sum()
        np.testing.assert_allclose(combine(t,a),direct,rtol=2e-8,atol=2e-11)


def test_injected_matrices_are_psd():
    for t in TRUTHS:
        assert min(t)>=0 and t[0]*t[1]>=t[2]**2-1e-15
