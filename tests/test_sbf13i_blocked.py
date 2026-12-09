import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf13i_blocked as s


def test_nested_bounds_and_gauss():
    r=dict(jacobian=[[-.262,.001],[.001,.262]],sersic_index=4.,
           shape_r_arcsec=1.55946,shape_e1=-.00092579,shape_e2=-.107038)
    A,ln,bn,n,*_=s.profile(r)
    x,y=np.meshgrid(np.arange(8.,24.),np.arange(-8.,8.));x=x.ravel();y=y.ravel()
    l,h=s.enclosure(x,y,A,ln,bn,n,16);l2,h2=s.enclosure(x,y,A,ln,bn,n,32)
    z=s.gauss(x,y,A,ln,bn,n,8)
    assert np.all(l2>=l-1e-14) and np.all(h2<=h+1e-14)
    assert np.all(z>=l2-1e-14) and np.all(z<=h2+1e-14)
    assert (h2-l2).sum()/z.sum()<.03


def test_spectral_bound():
    rng=np.random.default_rng(1310)
    m=rng.random((512,512))<.08;e=rng.uniform(0,.001,(2,512,512))
    z=np.where(m,e*rng.uniform(-1,1,e.shape),0)
    z-=m*z.sum((1,2),keepdims=True)/m.sum()
    f=np.fft.fftfreq(512);idx=np.digitize(np.hypot(f[:,None],f[None,:]).ravel(),np.arange(0,.501,.02))-1
    c=np.bincount(idx,minlength=26)[2:10]
    p=np.array([np.bincount(idx,weights=abs(a.ravel())**2,minlength=26)[2:10]/c/m.sum() for a in np.fft.fft2(z)])
    assert np.all(p<=s.spectral_bound(e,m,c))


def test_remote_extreme_ellipse():
    r=dict(jacobian=[[-.26199752198123627,.0009561638811985307],[.0009557198445954661,.26199762349119216]],
        sersic_index=1.,shape_r_arcsec=13.073073387145996,shape_e1=-.9991499781608582,
        shape_e2=.01908527873456478,screen_distance_pix=913.1675761337108,flux_nMgy=[.06346818804740906,4942.34375])
    rho,raw=s.remote_bound(r,(15.5,15.5))
    np.testing.assert_allclose(rho,17.861597252347348,rtol=1e-12)
    np.testing.assert_allclose(raw,[3.273314711167998e-15,2.5489693344388194e-10],rtol=1e-10)
