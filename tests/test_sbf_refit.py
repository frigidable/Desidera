import sys
from pathlib import Path
import numpy as np
from scipy.special import gammaincinv
from scipy.signal import fftconvolve
scripts=Path(__file__).resolve().parents[1]/'scripts'
if scripts.is_dir():sys.path.insert(0,str(scripts))
import benchmark_bk5n_sbf05b_refit as r


def test_group_mean():
    labels=np.array([[0,0,-1],[1,1,1]])
    x=np.array([[1.,3,99],[3,6,9]])
    np.testing.assert_allclose(r.group_mean(x,labels,np.array([2,3])),[2,6])


def test_exact_tangent_projection():
    y,x=np.indices((40,40));rad=np.hypot(x-20,y-20);p=np.array([.01,10.,.8]);i=p[0]*np.exp(-gammaincinv(2*p[2],.5)*(rad/p[1])**(1/p[2]));k=np.ones((3,3))/9
    g=fftconvolve(i,k,mode='same');c=np.exp(-((x-19)**2+(y-20)**2)/3)*.01
    B=r.basis(i,g,c,p,k);labels=(y//4)*10+x//4;iv=np.ones_like(i)*1e6
    sl=np.s_[3:35,3:35]
    for sky in (False,True):
        for area in (False,True):
            inv,b,count,_=r.operator(B,labels,iv,.001,sl,sky,area)
            t=np.arange(len(b))*.03+.01
            z=np.einsum('i,iyx->yx',t,B[:len(b)])
            np.testing.assert_allclose(inv@r.group_mean(z,labels,count),t,atol=1e-12)
            np.testing.assert_allclose(np.einsum('i,iyx->yx',t,b),z[sl],atol=1e-12)
