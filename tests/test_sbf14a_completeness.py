import sys
from pathlib import Path
import numpy as np
sys.path.insert(0,str(Path(__file__).resolve().parents[1]/'scripts'))
import benchmark_bk5n_sbf14a_completeness as s


def test_exact_score_injection_and_flux():
    rng=np.random.default_rng(14);k=np.exp(-np.sum(np.indices((31,31)).astype(float).__sub__(15)**2,axis=0)/8);k/=k.sum()
    a=rng.normal(size=(96,96));iv=rng.uniform(.5,2,a.shape);ok=rng.random(a.shape)>.05
    f=s.make_field([a,a],[iv,iv],[ok,ok],[k,k],np.ones_like(ok),[np.full_like(a,3),np.full_like(a,3)])
    y,x=48,48;inj=s.injected_kernel(k,1.5,.2,-.3);np.testing.assert_allclose(inj.sum(),1,atol=1e-12)
    b=a.copy();b[y-22:y+23,x-22:x+23]+=inj
    direct=s.maps(b,iv,ok,k)['score']-f['bands'][0]['score']
    delta=s.delta_patch(f,y,x,1.5,.2,-.3)
    np.testing.assert_allclose(delta[0],direct[y-5:y+6,x-5:x+6],rtol=1e-10,atol=1e-12)


def test_local_recovery():
    a=np.zeros((2,11,11));a[0,5,5]=6;a[1,1,1]=9
    assert s.recover(a)[0]==6 and s.recover(a)[1]==0


def test_guard_and_joint():
    tr,te=s.train_selector((384,384),0)
    assert not np.any(tr&te)
    z=np.ones((2,11,11));v=s.joint(z,z,np.zeros(2),np.eye(2))
    np.testing.assert_allclose(v,np.sqrt(2))
