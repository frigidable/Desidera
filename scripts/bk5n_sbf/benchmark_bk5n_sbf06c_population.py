"""Reproduce the SBF-06C old-SSP pilot, using pinned public data.
Run: python benchmark_bk5n_sbf06c_population.py --g bass-g.txt --r bass-r.txt --output result.json
Network access to raw.githubusercontent.com is needed unless --cache contains inputs.
This is an unmasked, scaled-solar C3K calculation, not an adopted distance.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
from urllib.request import urlopen

import numpy as np

FS = 'cconroy20/fsps/91342d6966268bb2496d16646e9f86934aed51af'
ISO = 'graham02ben/dwarf_detection/c87a106135afb7f9206196f524de6ee6e8caaa03'
BASE = 'SPECTRA/C3K/c3k_lr/'
Z = np.array([-2.25, -2., -1.75, -1.5])
C = 2.99792458e18
K = 3.828e33 / (4*np.pi*(10*3.0856775814913673e18)**2*10**(-.4*48.6))
BLOB = {
    'c3k_lr.lambda': 'ef46cd0869fc8d88f0cc7bcde42d8572da311915',
    'logt.dat': '9cf271ce27a33fb6e20d3349c0095a9e952212ea',
    'logg.dat': '3f109b3033b6bb7565cdf9ffd2cecf05801805c3',
    'c3k_lr_feh-2.25_afe+0.0.spec.bin': '4b8c0590d262573963b3417a32a34d0b1dfec958',
    'c3k_lr_feh-2.00_afe+0.0.spec.bin': '900e3d7ef7e4325924f4d90ca7e56a387eb63294',
    'c3k_lr_feh-1.75_afe+0.0.spec.bin': 'e1e7e01bc0bba28fd20226cc56b179d376b69437',
    'c3k_lr_feh-1.50_afe+0.0.spec.bin': '230cad5707038faf7bb210dd68c5ab57d757d6af',
    'Isochrone_mp_-1.8.txt': 'bbfd2eee3c2d5c1bd56f5d7e4bf685009ae99f6f',
    'Isochrone_mp_-1.7.txt': '4541704df52e97b8d39e8e9bcd03aad85971a6a4',
    'Isochrone_mp_-1.6.txt': '15513879266f9796b072a2d9c03b7182a581c609',
    'Isochrone_mp_-1.5.txt': '3e724ac817affa78126063f0aefdddb3c7901e14',
}
EXPECTED = np.array([-1.1526638884542546,-1.1446669438578403,-1.1330911362761729,-1.117074352347539])
PASS = ['6e42218fac15b94b9797d0fdb299f86cf3207362b341b782a1aa15a4cd75b8e0','6794fcb4d14b69a493f54e5717f5fc1a82c16e755ce2b1706b98e5b8d1e4d2f0']


def blob_sha(b):
    return hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()


def fetch(repo, path, cache):
    name=Path(path).name
    f=cache/name if cache else None
    if f is not None and f.exists():
        b=f.read_bytes()
    else:
        with urlopen('https://raw.githubusercontent.com/'+repo+'/'+path,timeout=90) as r:
            b=r.read()
    if blob_sha(b)!=BLOB[name]:
        raise ValueError('Git blob hash mismatch: '+name)
    if f is not None and not f.exists():
        f.write_bytes(b)
    return b


def trap_weights(w):
    d=np.diff(w)
    return np.r_[d,0]/2+np.r_[0,d]/2


def band_weights(w,b,v):
    # Integrate linearly interpolated f_nu T/lambda on the union of knots.
    assert w[0]<=b[0]<b[-1]<=w[-1]
    x=np.unique(np.r_[b,w[(w>b[0])&(w<b[-1])]])
    q=trap_weights(x)*np.interp(x,b,v)/x
    i=np.clip(np.searchsorted(w,x,side='right')-1,0,len(w)-2)
    t=(x-w[i])/(w[i+1]-w[i])
    out=np.bincount(i,weights=q*(1-t),minlength=len(w))+np.bincount(i+1,weights=q*t,minlength=len(w))
    return out/q.sum()


def summarize(flux,weights):
    m1=weights@flux
    m2=(flux.T*weights)@flux
    return m1,m2,-2.5*np.log10(np.diag(m2)/m1)


def run(g,r,cache):
    bands=[]
    for path,digest in zip((g,r),PASS):
        b=path.read_bytes()
        if hashlib.sha256(b).hexdigest()!=digest:
            raise ValueError('Passband digest mismatch: '+str(path))
        a=np.loadtxt(io.BytesIO(b));bands.append(a[:,[0,3]])
    w,t,g=[np.loadtxt(io.BytesIO(fetch(FS,BASE+n,cache)),usecols=0) for n in ('c3k_lr.lambda','logt.dat','logg.dat')]
    assert (len(w),len(t),len(g))==(1936,80,14)
    bw=np.array([band_weights(w,a[:,0],a[:,1]) for a in bands]);bolw=trap_weights(w)*C/w**2
    grid=[];counts=[]
    for z in Z:
        name=f'c3k_lr_feh{z:.2f}_afe+0.0.spec.bin'
        x=np.frombuffer(fetch(FS,BASE+name,cache),dtype='<f4').reshape(len(g),len(t),len(w))
        bol=x@bolw;v=x@bw.T;ratio=bol*4*np.pi/(5.670374419e-5*10**(4*t[None,:]))
        valid=(x[:,:,np.searchsorted(w,5000)-1]>1e-30)&(ratio>.5)&(ratio<2)&(v.min(axis=2)>0)
        v=np.divide(v*K,bol[:,:,None],out=np.full_like(v,np.nan),where=valid[:,:,None]);grid.append(v);counts.append(int(valid.sum()))
    grid=np.array(grid)
    def interp(points):
        out=[]
        for point in points:
            indices=[]
            for axis,v in zip((Z,g,t),point):
                if not axis[0]<=v<=axis[-1]:raise ValueError('Out-of-grid star')
                j=min(np.searchsorted(axis,v,side='right')-1,len(axis)-2)
                u=(v-axis[j])/(axis[j+1]-axis[j]);indices.append(((j,1-u),(j+1,u)))
            val=np.zeros(2)
            for iz,wz in indices[0]:
                for ig,wg in indices[1]:
                    for it,wt in indices[2]:
                        if wz*wg*wt>0:val+=wz*wg*wt*grid[iz,ig,it]
            out.append(val)
        return np.array(out)
    rows=[]
    for mh in (-1.8,-1.7,-1.6,-1.5):
        name=f'Isochrone_mp_{mh:.1f}.txt'
        a=np.loadtxt(io.BytesIO(fetch(ISO,'Isochrone/'+name,cache)))
        if not np.all(a[:,1]==mh) or not np.all(a[:,2]==10.07918):raise ValueError('Isochrone identity mismatch')
        d=np.diff(a[:,4]);assert np.all(d>=0)
        valid=(a[:-1,6]>-9)&(a[1:,6]>-9)
        q=np.where(valid,d,0);wt=(np.r_[q,0]+np.r_[0,q])/2
        a=a[wt>0];wt=wt[wt>0]
        if np.any((a[:,9]==7)&(a[:,7]<3.6)):raise ValueError('Cool TP-AGB requires separate atmosphere library')
        flux=interp(a[:,[1,8,7]])*10**a[:,6,None]
        if not np.isfinite(flux).all():raise ValueError('Missing spectral interpolation corner')
        m1,m2,M=summarize(flux,wt)
        ph={str(int(p)):float(np.sum(wt[a[:,9]==p]*flux[a[:,9]==p,1]**2)/m2[1,1]) for p in np.unique(a[:,9])}
        rows.append(dict(MH=mh,age_Gyr=10**(10.07918-9),M=M.tolist(),color=float(-2.5*np.log10(m1[0]/m1[1])),m1=m1.tolist(),m2=m2.tolist(),rho=float(m2[0,1]/np.sqrt(m2[0,0]*m2[1,1])),phase_r2=ph,excluded_IMF_gap=float(d[~valid].sum())))
    np.testing.assert_allclose([r['M'][1] for r in rows],EXPECTED,rtol=0,atol=2e-6)
    return dict(status='OLD_SSP_NATIVE_BASS_PILOT_NOT_ADOPTED',rows=rows,valid_grid_nodes=counts,git_blobs=BLOB,passband_sha256=PASS,science_adopted=False)


def self_test():
    w=np.arange(4000.,8001.,10.);b=np.array([4100.,4500.,6000.]);v=np.array([0.,1.,0.]);q=band_weights(w,b,v)
    np.testing.assert_allclose(q.sum(),1,atol=1e-14)
    np.testing.assert_allclose(q@np.full(w.size,2.),2,atol=1e-14)
    m1,m2,M=summarize(np.array([[1.,2.],[1.,2.]]),np.array([.1,.9]))
    np.testing.assert_allclose(m1,[1,2]);np.testing.assert_allclose(m2,[[1,2],[2,4]])
    np.testing.assert_allclose(M,[0,-2.5*np.log10(2)])


if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--g',type=Path);p.add_argument('--r',type=Path);p.add_argument('--output',type=Path);p.add_argument('--cache',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args()
    self_test()
    if a.self_test: print('Synthetic invariants passed');raise SystemExit(0)
    if not all((a.g,a.r,a.output)):p.error('--g, --r and --output required')
    if a.cache is not None:a.cache.mkdir(parents=True,exist_ok=True)
    result=run(a.g,a.r,a.cache)
    with a.output.open('x',encoding='utf8') as f:json.dump(result,f,indent=2,allow_nan=False)
    print(result['status'])
