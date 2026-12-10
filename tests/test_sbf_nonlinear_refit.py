import sys
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
scripts=Path(__file__).resolve().parents[1]/'scripts'
if scripts.is_dir():sys.path.insert(0,str(scripts))
import benchmark_bk5n_sbf05b_nonlinear as n


def test_effective_radius():
    y,x=np.indices((30,40));r=np.hypot(x-20,y-15);p=[.013,20.,.81]
    np.testing.assert_allclose(n.effective_radius(n.intensity(r,p),p),r,atol=1e-12)


def test_local_adjoint_asymmetric_edges():
    y,x=np.indices((12,14));r=(x+y)*.25
    labels=np.full(x.shape,-1);labels[:4,:6]=0;labels[7:,8:]=1;labels[3:6,8:11]=2
    k=np.arange(1.,10.).reshape(3,3);k/=k.sum();nodes,A=n.radial_response(labels,r,k,.25)
    counts=np.bincount(labels[labels>=0]);p=[.01,20.,.8]
    expected=n.group_mean(fftconvolve(n.intensity(r,p),k,mode='same'),labels,counts)
    np.testing.assert_allclose(A@n.intensity(nodes,p),expected,atol=1e-14)
    assert A.sum(1)[0]<1


def test_nonlinear_recovery():
    r=np.linspace(0,60,40);ops=[(r,np.eye(len(r)))]*2
    truth=np.r_[np.log([.012,22.,.8,.019,25.,.9]),1.,2.]
    compact=np.column_stack([np.exp(-r*r/2),np.exp(-r*r/3)])*.001
    data=np.column_stack([n.intensity(r,p) for p in np.exp(truth[:6].reshape(2,3))])+compact*truth[6:]
    start=truth+np.array([.1,-.1,.1,-.1,.1,-.1,.1,.2])
    z,cost=n.fit(data,np.full_like(data,.0001),ops,compact,start)
    np.testing.assert_allclose(z,truth,atol=1e-7)
    assert cost<1e-12
