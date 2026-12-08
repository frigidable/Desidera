import sys
from pathlib import Path
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf12f_sky as s


def test_blocked_spatial_guard_and_white_recovery():
    rng=np.random.default_rng(22)
    x=rng.normal(size=(2,768,768))
    x[1]=.3*x[0]+np.sqrt(.91)*x[1]
    m=rng.random(x.shape)>.12
    r=s.blocked(x,m)
    f=[g for g in r['folds'] if g['status']=='EVALUATED']
    assert len(f)==9 and len(r['tiles'])==36
    for g in f:
        i,j=g['group']
        assert all(not(2*i-1<=ii<=2*i+2 and 2*j-1<=jj<=2*j+2) for ii,jj in g['training_tiles'])
    a=np.array([g['auto_scale'] for g in f])
    assert np.all(abs(np.median(a,axis=0)-1)<.1)


def test_mask_projected_white_spectrum_exact():
    rng=np.random.default_rng(18)
    x=rng.normal(size=(2,128,128))
    mask=rng.random((128,128))>.2
    p=np.ones((3,512,512))*np.array([1,2,.2])[:,None,None]
    _,e=s.observed_expected(x,mask,p)
    pad=np.zeros((512,512));pad[:128,:128]=mask
    expected=s.radial(1-abs(s.fft2(pad))**2/mask.sum()**2)[s.SEL]
    np.testing.assert_allclose(e,np.array([1,2,.2])[:,None]*expected,rtol=1e-12,atol=1e-12)
