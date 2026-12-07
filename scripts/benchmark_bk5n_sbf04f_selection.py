"""Paired g/r source sensitivity on BK5N and matched control stamps.
Not blind detection, Tractor completeness, mask retention or a correction.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.ndimage import shift, uniform_filter
from scipy.spatial import cKDTree

HASHES = ('aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8',
          '24e97be5ddeea0deb1cd9a52070e045b26cfe9acdeda51fd31df67d6c500beeb',
          '59166b2ecb6628f8782a090e89f86148f8e19f6600a36dd60885b7c40390662a')
H = 10
SIZE = 21
BANDS = ('g', 'r')
COLORS = (0., .6, 1.2)
MAGS = np.arange(22., 26.01, .5)
OFFSETS = [(y,x) for y in range(-1,2) for x in range(-1,2)]


def read_npz(z, name):
    with np.load(io.BytesIO(z.read(name)), allow_pickle=False) as a:
        return {k:a[k] for k in a.files}


def stamp(a,y,x):
    return a[y-H:y+H+1,x-H:x+H+1]


def templates(k):
    if k.shape != (31,31) or not np.isfinite(k).all() or not np.isclose(k.sum(),1):
        raise ValueError('Invalid PSF')
    return np.array([shift(k,(y,x),order=1,mode='constant')[5:26,5:26] for y,x in OFFSETS])


def filters(t,m):
    """Unit response to matching templates after local plane projection."""
    y,x = np.indices(m.shape)
    q = np.linalg.qr(np.column_stack((np.ones(m.sum()),x[m],y[m])))[0]
    a = t[:,m]
    a = a - (a@q)@q.T
    norm = np.sum(a*a,axis=1)
    if np.any(norm<=0): raise ValueError('Degenerate filter')
    return a/norm[:,None]


def joint_weights(train,color):
    c = np.cov(train[:,4,:],rowvar=False)
    if np.linalg.eigvalsh(c).min() <= 0: raise ValueError('Singular covariance')
    s = np.array([10**(-.4*color),1.])
    w = np.linalg.solve(c,s)
    return w/np.sqrt(w@s)


def candidate_pool(g,r,brick):
    m = g['prior_safe'] & r['prior_safe']
    full = uniform_filter(m.astype(float),SIZE) >= 1-1e-10
    full[:H]=full[-H:]=False; full[:,:H]=full[:,-H:]=False
    y,x = np.where(full)
    inside = (y%128>=H)&(y%128<128-H)&(x%128>=H)&(x%128<128-H)&(y%4==0)&(x%4==0)
    y,x=y[inside],x[inside]
    phase=((y//128+x//128+brick)%2).astype(int)
    nex=np.column_stack([g['nexp'][y,x],r['nexp'][y,x]])
    d=[]
    for a in (g,r):
        iv=a['invvar_nMgy2']; var=np.divide(1.,iv,out=np.zeros_like(iv),where=iv>0)
        d.append(np.log(uniform_filter(var,SIZE)[y,x]))
    return np.column_stack([np.full(len(y),brick),y,x,phase,nex,*d])


def select(pool,tree,depth,rng,n):
    idx=tree.query_ball_point(depth,r=np.log(1.25),p=np.inf)
    rng.shuffle(idx); chosen=[]
    for i in idx:
        b,y,x=pool[i,:3].astype(int)
        if any(b==bb and abs(y-yy)<SIZE and abs(x-xx)<SIZE for bb,yy,xx in chosen):continue
        chosen.append((b,y,x))
        if len(chosen)==n:break
    return chosen


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for k in ('sbf-inputs','sources','psf-audit','output'):p.add_argument('--'+k,type=Path,required=True)
    a=p.parse_args(); paths=(a.sbf_inputs,a.sources,a.psf_audit)
    for path,digest in zip(paths,HASHES):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:raise ValueError('Frozen input differs: '+str(path))
    with zipfile.ZipFile(paths[0]) as z: old=read_npz(z,'arrays.npz')
    with zipfile.ZipFile(paths[1]) as z:
        controls=[tuple(read_npz(z,f'sky_{b}_{i}.npz') for b in BANDS) for i in range(2)]
    with zipfile.ZipFile(paths[2]) as z: ker=read_npz(z,'kernels.npz')
    t=[templates(ker[b+'_empirical']) for b in BANDS]
    pool=np.concatenate([candidate_pool(*c,i) for i,c in enumerate(controls)])
    trees={}
    for g in (3,4):
        for r in (3,4):
            for phase in (0,1):
                sub=pool[(pool[:,3]==phase)&(pool[:,4]==g)&(pool[:,5]==r)]
                if len(sub):trees[g,r,phase]=(sub,cKDTree(sub[:,6:8]))
    m=old['target_common_support']&~old['target_catalogue_stratum']
    for b in BANDS:m &= ~old['target_'+b+'_compact_veto']
    rad=old['target_reference_radius_arcsec']
    ne=[old['target_'+b+'_nexp'] for b in BANDS]
    iv=[old['target_'+b+'_ivar_nMgy2'] for b in BANDS]
    residual=[]
    for b in BANDS:
        q='target_'+b+'_';residual.append(old[q+'image_nMgy']-old[q+'convolved_model_nMgy']-old[q+'compact_model_nMgy']-old[q+'sky_model_nMgy'])
    good=m&(uniform_filter(m.astype(float),SIZE)>=.65)&(rad>=5)&(rad<50)
    good[:H]=good[-H:]=False;good[:,:H]=good[:,-H:]=False
    rng=np.random.default_rng(70406); rows=[]; coverage=[]
    for lo,hi in ((5,20),(20,35),(35,50)):
        for g,r in ((3,3),(3,4),(4,3),(4,4)):
            coords=np.argwhere(good&(rad>=lo)&(rad<hi)&(ne[0]==g)&(ne[1]==r))
            rng.shuffle(coords); attempted=0; taken=0; blocks=set(); chosen=[]
            for y,x in coords:
                if taken>=24 or attempted>=250:break
                if any(abs(y-yy)<SIZE and abs(x-xx)<SIZE for yy,xx in chosen):continue
                mm=stamp(m,y,x); depth=np.log([np.mean(1/stamp(v,y,x)[mm]) for v in iv])
                if (g,r,0) not in trees or (g,r,1) not in trees:continue
                attempted+=1
                train=select(*trees[g,r,0],depth,rng,40)
                test=select(*trees[g,r,1],depth,rng,12)
                if len(train)<24 or len(test)<8:continue
                chosen.append((y,x));taken+=1;blocks.add((int(y//64),int(x//64)))
                f=[filters(v,mm) for v in t]
                def score(points):
                    return np.stack([np.stack([ff@stamp(controls[b][j]['image_nMgy'],yy,xx)[mm] for j,ff in enumerate(f)],axis=1) for b,yy,xx in points])
                tr=score(train); te=score(test)
                tar=np.stack([ff@stamp(v,y,x)[mm] for ff,v in zip(f,residual)],axis=1)
                dy,dx=rng.uniform(-.5,.5,2)
                injection=np.stack([ff@shift(ker[b+'_empirical'],(dy,dx),order=1,mode='constant')[5:26,5:26][mm] for b,ff in zip(BANDS,f)],axis=1)
                for color in COLORS:
                    w=joint_weights(tr,color); ctr=np.mean(tr[:,4,:],axis=0)
                    trj=(tr-ctr)@w; tej=(te-ctr)@w; tj=(tar-ctr)@w
                    threshold=float(np.quantile(trj.max(axis=1),.95))
                    response=(injection*np.array([10**(-.4*color),1.]))@w
                    row=dict(ring=[lo,hi],nexp=[g,r],yx=[int(y),int(x)],block=[int(y//64),int(x//64)],color=color,mask_fraction=float(mm.mean()),train=len(train),test=len(test),target_null=bool(tj.max()>threshold),control_null=float(np.mean(tej.max(axis=1)>threshold)),threshold=threshold,target=[],control=[])
                    for mag in MAGS:
                        flux=10**(.4*(22.5-mag))
                        row['target'].append(bool((tj+flux*response).max()>threshold))
                        row['control'].append(float(np.mean((tej+flux*response).max(axis=1)>threshold)))
                    rows.append(row)
            coverage.append(dict(ring=[lo,hi],nexp=[g,r],eligible=len(coords),attempted=attempted,accepted=taken,blocks=len(blocks)))
    result=dict(status='PAIRED_LOCAL_SENSITIVITY_NOT_ADOPTED',input_sha256=list(HASHES),magnitudes=MAGS.tolist(),colors=list(COLORS),coverage=coverage,rows=rows,science_adopted=False,completeness_measured=False,contamination_measured=False,distance_measured=False,limitations=['Known position, nine centroid hypotheses, local plane projection; not blind source finding.','Same target mask applied to matched control stamps; matching uses central NEXP and full-stamp variance proxy, not exact covariance.','Calibration and test regions separated within each brick; controls reused and target stamps may overlap across strata; rates descriptive.','No deblending, model refit, injection photon noise, actual catalogue selection or mask regeneration.','Fixed empirical PSFs; no spatial PSF variation or actual population LF.'])
    with a.output.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,allow_nan=False)
    print(json.dumps(coverage,indent=2))


if __name__=='__main__':main()
