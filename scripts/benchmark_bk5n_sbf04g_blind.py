"""Blind joint-band peaks and supplemental-mask pilot; no science adoption."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from scipy.ndimage import maximum_filter, binary_dilation, shift, uniform_filter
from scipy.signal import fftconvolve
from scipy.spatial import cKDTree
from benchmark_bk5n_sbf04f_selection import HASHES, BANDS, COLORS, MAGS, read_npz, filters, templates

H=30
RADII=(8,12)

def disk(r):
    y,x=np.mgrid[-r:r+1,-r:r+1];return y*y+x*x<=r*r

def score(image,ivar,valid,f):
    ok=valid&np.isfinite(image)&np.isfinite(ivar)&(ivar>0)
    full=uniform_filter(ok.astype(float),21)>=1-1e-10
    full[:10]=full[-10:]=False;full[:,:10]=full[:,-10:]=False
    var=np.divide(1.,ivar,out=np.zeros_like(ivar),where=ok)
    n=np.sqrt(np.maximum(fftconvolve(var,f[::-1,::-1]**2,mode='same'),0))
    full &= n>0
    s=fftconvolve(np.where(ok,image,0.),f[::-1,::-1],mode='same')
    return np.divide(s,n,out=np.zeros_like(s),where=full),n,full

def joint(s,n,mu,ci):
    z=s-mu[:,None,None];a=np.full(z.shape[1:],-np.inf)
    for color in COLORS:
        t=np.array([10**(-.4*color),1.])[:,None,None]/np.maximum(n,1e-15)
        w=np.einsum('ij,jyx->iyx',ci,t)
        a=np.maximum(a,np.sum(w*z,axis=0)/np.sqrt(np.sum(w*t,axis=0)))
    return a

def peaks(s,v,threshold):
    z=np.where(v,s,-np.inf)
    return v&(z>threshold)&(z==maximum_filter(z,size=5,mode='constant',cval=-np.inf))

def patch(a,y,x,h=H):return a[...,y-h:y+h+1,x-h:x+h+1]
def energy(k,m):return float(np.sum(k[m]**2)/np.sum(k*k))

def injected_response(k,f,dy,dx):
    q=shift(k,(dy,dx),order=1,mode='constant');q/=q.sum()
    return q,np.pad(fftconvolve(q,f[::-1,::-1],mode='full'),5)

def run(a):
    for p,h in zip((a.sbf_inputs,a.sources,a.psf_audit),HASHES):
        if hashlib.sha256(p.read_bytes()).hexdigest()!=h:raise ValueError('Frozen input differs: '+str(p))
    with zipfile.ZipFile(a.sbf_inputs) as z:o=read_npz(z,'arrays.npz')
    with zipfile.ZipFile(a.sources) as z:d=[[read_npz(z,n) for n in ('target_g.npz','target_r.npz')]]+[[read_npz(z,f'sky_{b}_{i}.npz') for b in BANDS] for i in range(2)]
    with zipfile.ZipFile(a.psf_audit) as z:k=[read_npz(z,'kernels.npz')[b+'_empirical'] for b in BANDS]
    f=[filters(templates(v),np.ones((21,21),bool))[4].reshape(21,21) for v in k];maps=[]
    for i,ds in enumerate(d):
        ss=[];nn=[];vv=[]
        for b,di,ff in zip(BANDS,ds,f):
            image=di['image_nMgy'].copy()
            if i==0:
                for name in ('convolved_model_nMgy','compact_model_nMgy','sky_model_nMgy'):image-=o['target_'+b+'_'+name]
            s,n,v=score(image,di['invvar_nMgy2'],di['valid']&di['owned'],ff);ss.append(s);nn.append(n);vv.append(v)
        base=ds[0]['prior_safe']&ds[1]['prior_safe']
        if i==0:
            base=o['target_common_support']&~o['target_catalogue_stratum']
            for b in BANDS:base &= ~o['target_'+b+'_compact_veto']
        maps.append(dict(s=np.stack(ss),n=np.stack(nn),v=np.logical_and.reduce(vv),base=base,ne=np.stack([di['nexp'] for di in ds])))
    train=[];pools={}
    for i,v in enumerate(maps[1:],1):
        y,x=np.indices(v['v'].shape);phase=(y//128+x//128+i)%2
        ok=v['base']&v['v']&(y%128>=H)&(y%128<128-H)&(x%128>=H)&(x%128<128-H)&(y%4==0)&(x%4==0)
        ok[:H]=ok[-H:]=False;ok[:,:H]=ok[:,-H:]=False
        train.append(v['s'][:,ok&(phase==0)].T)
        for g,r in ((3,3),(3,4),(4,3),(4,4)):
            yy,xx=np.where(ok&(phase==1)&(v['ne'][0]==g)&(v['ne'][1]==r))
            pools.setdefault((g,r),[]).append(np.column_stack((np.full(len(yy),i),yy,xx,np.log(v['n'][:,yy,xx].T))))
    tr=np.concatenate(train);mu=np.median(tr,axis=0);mad=1.4826*np.median(abs(tr-mu),axis=0);good=np.all(abs(tr-mu)<=4*mad,axis=1);cov=np.cov(tr[good].T);ci=np.linalg.inv(cov)
    census=[];rad=o['target_reference_radius_arcsec']
    for i,v in enumerate(maps):
        p=peaks(joint(v['s'],v['n'],mu,ci),v['v'],a.threshold)
        base=v['base'] if i else v['base']&(rad>=5)&(rad<35)
        census.append(dict(field=i,base_pixels=int(base.sum()),eligible=int((base&v['v']).sum()),peaks_on_base=int((p&base).sum()),all_valid_peaks=int(p.sum()),removed={str(r):int((base&binary_dilation(p,structure=disk(r))).sum()) for r in RADII}))
    pools={k:np.concatenate(v) for k,v in pools.items()};trees={k:cKDTree(v[:,3:]) for k,v in pools.items() if len(v)}
    rng=np.random.default_rng(70407);v=maps[0];ok=v['base']&v['v'];ok[:H]=ok[-H:]=False;ok[:,:H]=ok[:,-H:]=False
    pairs=[];used=[];sky=[];coverage=[]
    for lo,hi in ((5,20),(20,35),(35,50)):
        for g,r in ((3,3),(3,4),(4,3),(4,4)):
            yx=np.argwhere(ok&(rad>=lo)&(rad<hi)&(v['ne'][0]==g)&(v['ne'][1]==r));rng.shuffle(yx);n=0
            if (g,r) in trees:
                for y,x in yx:
                    if n>=24:break
                    if any(abs(y-u)<21 and abs(x-w)<21 for u,w in used):continue
                    ids=trees[g,r].query_ball_point(np.log(v['n'][:,y,x]),r=np.log(1.25),p=np.inf);rng.shuffle(ids)
                    for j in ids:
                        i,yy,xx=pools[g,r][j,:3].astype(int)
                        if any(i==ii and abs(yy-u)<21 and abs(xx-w)<21 for ii,u,w in sky):continue
                        used.append((y,x));sky.append((i,yy,xx));pairs.append((lo,hi,g,r,int(y),int(x),int(i),int(yy),int(xx)));n+=1;break
            coverage.append(dict(ring=[lo,hi],nexp=[g,r],eligible=len(yx),pairs=n))
    rows=[]
    for lo,hi,g,r,y,x,i,yy,xx in pairs:
        dy,dx=rng.uniform(-.5,.5,2);kr,response=zip(*(injected_response(kk,ff,dy,dx) for kk,ff in zip(k,f)));response=np.stack(response)
        for field,cy,cx in ((0,y,x),(i,yy,xx)):
            v=maps[field];s=patch(v['s'],cy,cx);n=patch(v['n'],cy,cx);valid=patch(v['v'],cy,cx);m=patch(v['base'],cy,cx,15)
            bp=peaks(joint(s,n,mu,ci),valid,a.threshold)
            def retained(p,r):return energy(kr[1],m&~binary_dilation(p,structure=disk(r))[15:46,15:46])
            for color in COLORS:
                row=dict(ring=[lo,hi],nexp=[g,r],target_yx=[y,x],field=field,yx=[cy,cx],color=color,prior_energy=energy(kr[1],m),baseline_energy={str(r):retained(bp,r) for r in RADII},baseline_match=bool(bp[27:34,27:34].any()),matched=[],retained={str(r):[] for r in RADII})
                for mag in MAGS:
                    flux=10**(.4*(22.5-mag));delta=response*np.array([flux*10**(-.4*color),flux])[:,None,None]
                    p=peaks(joint(s+np.divide(delta,n,out=np.zeros_like(delta),where=valid[None,:,:]),n,mu,ci),valid,a.threshold)
                    row['matched'].append(bool(p[27:34,27:34].any()))
                    for r0 in RADII:row['retained'][str(r0)].append(retained(p,r0))
                rows.append(row)
    out=dict(status='BLIND_PEAK_SUPPLEMENTAL_MASK_PILOT_NOT_ADOPTED',hashes=HASHES,threshold=a.threshold,calibration_samples=len(tr),calibration_kept=int(good.sum()),mu=mu.tolist(),covariance=cov.tolist(),census=census,coverage=coverage,magnitudes=MAGS.tolist(),colors=COLORS,rows=rows,science_adopted=False,completeness_measured=False,contamination_measured=False,distance_measured=False,limitations=['Blind peak detector, not Tractor; injection match in 7x7 box.','Fixed scene, variance and PSF, no deblending or source photon noise.','Supplemental circles on frozen masks; not reconstruction of original catalogue masks.','Squared PSF energy is a local variance proxy, not Fourier response.','Selected matched centers, overlapping stamps and shared exposures; no independent confidence intervals.'])
    with a.output.open('x',encoding='utf-8') as file:json.dump(out,file,indent=2,allow_nan=False)
    print(json.dumps(dict(calibration=len(tr),census=census,coverage=coverage,pairs=len(pairs)),indent=2))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','sources','psf-audit','output'):p.add_argument('--'+name,type=Path,required=True)
    p.add_argument('--threshold',type=float,default=5.)
    a=p.parse_args()
    if not np.isfinite(a.threshold) or a.threshold<=0:raise ValueError('Invalid threshold')
    run(a)
if __name__=='__main__':main()
