import numpy as np
import pytest
from lsbpipe.photometry.sbf_diagnostic import (
    power2d, radial_power, white_expectation, transfer_trials, control_tiles)


def test_masked_fft_parseval_and_constant_offset():
    rng=np.random.default_rng(2)
    v=rng.normal(size=(21,24)); m=rng.random(v.shape)>.2
    p=power2d(v,m)
    assert p.mean()==pytest.approx(v[m].var())
    np.testing.assert_allclose(p,power2d(v+13,m),atol=1e-12)
    v[~m]=np.nan
    np.testing.assert_allclose(p,power2d(v,m),atol=1e-12)


def test_white_expectation_constant_and_heteroscedastic():
    rng=np.random.default_rng(3)
    m=rng.random((8,9))>.3
    v=np.ones(m.shape)*2.
    np.testing.assert_allclose(white_expectation(v,m),
        2*(1-abs(np.fft.fft2(m)/m.sum())**2),atol=1e-12)
    v=rng.uniform(.2,3,m.shape)
    expected=white_expectation(v,m)
    accum=np.mean([power2d(rng.normal(size=m.shape)*np.sqrt(v),m)
                   for _ in range(3000)],axis=0)
    np.testing.assert_allclose(accum,expected,rtol=.08,atol=.03)


def test_transfer_pair_closure_and_distance_scaling():
    rng=np.random.default_rng(4)
    shape=(64,64); intrinsic=np.ones(shape)*.01
    k=np.array([[1,2,1],[2,4,2],[1,2,1]],float)/16
    from scipy.signal import fftconvolve
    model=fftconvolve(intrinsic,k,mode="same")
    m=np.zeros(shape,bool); m[8:-8,8:-8]=True
    out=transfer_trials(intrinsic,model,rng.normal(0,.006,shape),k,
        {"a":m},{"near":.0128,"far":.001},n_template=16,n_trials=12)["a"]
    for a,b in zip(out["trials"]["near"],out["trials"]["far"]):
        assert a["paired_delta_nMgy"]==pytest.approx(12.8*b["paired_delta_nMgy"])
        assert a["paired_delta_nMgy"]==pytest.approx(
            (a["single_plus_delta_nMgy"]+a["single_minus_delta_nMgy"])/2)


def test_controls_disjoint_and_exact_mask():
    rng=np.random.default_rng(6)
    model=np.ones((32,32)); m=np.ones(model.shape,bool); m[:4]=False
    iv=np.ones(model.shape)
    sky=rng.normal(size=(128,128)); si=np.ones(sky.shape)
    safe=np.ones(sky.shape,bool)
    out=control_tiles(model,iv,model,m,sky,si,safe,size=32,buffer=16)
    assert out["n_disjoint_control_boxes"]==2
    row=out["target_tiles"][0]
    for r in row["controls"]:
        x,y=r["origin_window_xy"]
        p,_=radial_power(power2d(sky[y:y+32,x:x+32],m))
        np.testing.assert_allclose(p,r["power_nMgy"],equal_nan=True)
    a,b=[r["origin_window_xy"] for r in row["controls"]]
    assert max(abs(a[0]-b[0]),abs(a[1]-b[1]))>=64
