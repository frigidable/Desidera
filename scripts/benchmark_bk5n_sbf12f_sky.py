"""SBF12F: spatially blocked sky-spectrum audit of the frozen SBF01 export.

Conditional transfer diagnostics, not independent observations or a confidence
region for noise at the galaxy. No changes to scene or masks.
"""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile
import numpy as np
from scipy.fft import fft2, ifft2
from scipy.signal import fftconvolve

INPUT_SHA = 'aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
N, T, L = 512, 128, 16
EDGES = np.arange(0, .501, .02)
MID = (EDGES[:-1]+EDGES[1:])/2
SEL = (MID>=.04)&(MID<=.20)
f = np.fft.fftfreq(N)
IDX = np.digitize(np.hypot(f[:,None],f[None,:]).ravel(), EDGES)-1
OK = (IDX>=0)&(IDX<25)
COUNT = np.bincount(IDX[OK], minlength=25)


def radial(a):
    return np.bincount(IDX[OK], weights=a.ravel()[OK], minlength=25)/COUNT


def lag(a):
    return fftconvolve(a,a[::-1,::-1],mode='full')[T-1-L:T+L,T-1-L:T+L]


def tiles(x,m):
    """Per-tile sufficient lag sums: g, r and signed cross on common support."""
    x=np.asarray(x,float); m=np.asarray(m,bool)
    if x.ndim!=3 or x.shape[0]!=2 or x.shape!=m.shape or not np.isfinite(x[m]).all():
        raise ValueError('Invalid sky arrays')
    result=[]
    for i in range(x.shape[1]//T):
        for j in range(x.shape[2]//T):
            sl=np.s_[i*T:(i+1)*T,j*T:(j+1)*T]
            z=x[:,sl[0],sl[1]]; v=m[:,sl[0],sl[1]]; common=v[0]&v[1]
            masks=[v[0],v[1],common]
            den=np.zeros((3,2*L+1,2*L+1));num=den.copy()
            for ch,mask in enumerate(masks):
                if mask.sum()<.1*T*T:continue
                den[ch]=lag(mask.astype(float))
                if ch<2:num[ch]=lag(np.where(mask,z[ch],0.))
                else:
                    a,b=np.where(mask,z,0.)
                    num[ch]=(lag(a+b)-lag(a-b))/4
            result.append(dict(i=i,j=j,num=num,den=den,common=int(common.sum())))
    return result


def model(items):
    if not items:raise ValueError('No training tiles')
    den=np.sum([t['den'] for t in items],axis=0)
    n=np.sum([t['num'] for t in items],axis=0)
    if den.min()<100:raise ValueError('Insufficient training lag pairs')
    c=n/den
    def raw(v):
        a=np.zeros((N,N));a[N//2-L:N//2+L+1,N//2-L:N//2+L+1]=v
        return fft2(np.fft.ifftshift(a)).real
    auto=[]
    for v in c[:2]:
        p=np.maximum(raw(v),0.)
        if p.mean()<=0 or v[L,L]<=0:raise ValueError('Invalid auto variance')
        auto.append(p*v[L,L]/p.mean())
    a,b=auto;cross=raw(c[2]);bound=np.sqrt(a*b)
    p=np.stack([a,b,np.clip(cross,-bound,bound)])
    if not np.isfinite(p).all():raise ValueError('Invalid PSD')
    return p,dict(lag_pairs_min=float(den.min()),variance=[float(v[L,L]) for v in c[:2]],cross_clip_fraction=float(np.mean(abs(cross)>bound)))


def observed_expected(z,m,p):
    """Zero-pad one native 128-square tile, same mean projection in both terms."""
    mask=np.zeros((N,N),bool);mask[:T,:T]=m
    x=np.zeros((2,N,N));x[:,:T,:T]=np.where(m,z,0.)
    n=int(mask.sum());x-=mask*x.sum(axis=(-2,-1),keepdims=True)/n
    F=fft2(x,axes=(-2,-1));obs=np.array([radial(abs(F[0])**2),radial(abs(F[1])**2),radial((F[0]*F[1].conj()).real)])/n
    # SBF05A expected_pair for a=b=mask (unit IVAR-normalized field).
    A=fft2(mask.astype(float));power=abs(A)**2;corr=ifft2(power).real
    ex=[]
    for pp in p:
        c=ifft2(pp).real;raw=fft2(corr*c).real
        ca=mask*ifft2(pp*A).real
        pred=(raw-2*(A.conj()*fft2(ca)).real/n+power*ca.sum()/n**2)/n
        ex.append(radial(pred))
    obs=obs[:,SEL];ex=np.array(ex)[:,SEL]
    if not np.isfinite(obs).all() or not np.isfinite(ex).all() or np.any(ex[:2]<=0):raise ValueError('Invalid heldout spectra')
    return obs,ex


def metrics(obs,ex):
    w=COUNT[SEL].astype(float);w/=w.sum()
    o=obs@w;e=ex@w;a=o[:2]/e[:2]
    return dict(auto_scale=a.tolist(),g_over_r_scale=float(a[0]/a[1]) if a[1]>0 else None,
        auto_bin_ratio=(obs[:2]/ex[:2]).tolist(),
        cross_excess=float((o[2]-ex[2]@w)/np.sqrt(e[0]*e[1])),
        cross_bin_excess=((obs[2]-ex[2])/np.sqrt(ex[0]*ex[1])).tolist())


def blocked(x,m):
    items=tiles(x,m);rows=[];folds=[]
    # 256-square heldout groups; omit every training tile touching a
    # 128-pixel border around the group, not just the heldout tile itself.
    full,full_meta=model(items)
    for gi,gj in sorted({(t['i']//2,t['j']//2) for t in items}):
        held=[t for t in items if (t['i']//2,t['j']//2)==(gi,gj) and t['common']>=.1*T*T]
        train=[t for t in items if not (2*gi-1<=t['i']<=2*gi+2 and 2*gj-1<=t['j']<=2*gj+2)]
        usable=[sum(bool(t['den'][ch,L,L]>=.1*T*T) for t in train) for ch in range(3)]
        rec=dict(group=[gi,gj],heldout_tiles=[[t['i'],t['j']] for t in held],training_tiles=[[t['i'],t['j']] for t in train],training_eligible=usable)
        if not held or min(usable)<4:
            folds.append(dict(rec,status='INSUFFICIENT_SUPPORT'));continue
        try:p,meta=model(train)
        except ValueError as exc:
            folds.append(dict(rec,status='INSUFFICIENT_LAG_MODEL',reason=str(exc)));continue
        spectra=[];pred=[];weights=[]
        for t in held:
            i,j=t['i'],t['j'];sl=np.s_[i*T:(i+1)*T,j*T:(j+1)*T]
            mask=m[0,sl[0],sl[1]]&m[1,sl[0],sl[1]]
            o,e=observed_expected(x[:,sl[0],sl[1]],mask,p)
            rows.append(dict(group=[gi,gj],tile=[i,j],pixels=t['common'],observed=o.tolist(),expected=e.tolist(),**metrics(o,e)))
            spectra.append(o);pred.append(e);weights.append(t['common'])
        o=np.average(spectra,axis=0,weights=weights);e=np.average(pred,axis=0,weights=weights)
        folds.append(dict(rec,status='EVALUATED',model=meta,pixels=sum(weights),observed=o.tolist(),expected=e.tolist(),**metrics(o,e)))
    return dict(shape=list(x.shape[1:]),tiles_total=len(items),tiles_common_eligible=sum(t['common']>=.1*T*T for t in items),full_model=full_meta,folds=folds,tiles=rows)


def audit_arrays(d,summary):
    from astropy.io.fits import Header
    from astropy.wcs import WCS
    result=[]
    for brick in range(2):
        x=[];m=[];ww=[];bricknames=[]
        for b in ('g','r'):
            p=f'sky_{b}_{brick}_';iv=d[p+'ivar_nMgy2'];res=d[p+'residual_nMgy']
            mask=d[p+'safe']&(iv>0)&(d[p+'fit_group_labels']>=0)&np.isin(d[p+'nexp'],[3,4])
            x.append(np.where(mask,res,0.)*np.sqrt(np.where(mask,iv,0.)));m.append(mask)
            meta=next(r for r in summary['sky_pieces'] if r['prefix']==p)
            if list(iv.shape)!=meta['shape']:raise ValueError('Sky metadata shape mismatch')
            ww.append(WCS(Header.fromstring(meta['wcs_header'],sep='\n')).celestial);bricknames.append(meta['brick'])
        if x[0].shape!=x[1].shape or bricknames[0]!=bricknames[1]:raise ValueError('Sky band grid or brick mismatch')
        h,w=x[0].shape;xx,yy=np.meshgrid(np.linspace(0,w-1,5),np.linspace(0,h-1,5));a,b=ww[0].pixel_to_world_values(xx,yy);u,v=ww[1].world_to_pixel_values(a,b)
        delta=float(np.max(np.hypot(u-xx,v-yy)))
        if not np.isfinite(delta) or delta>1e-4:raise ValueError('Sky band WCS mismatch')
        result.append(dict(brick=brick,brick_name=bricknames[0],max_wcs_mismatch_pix=delta,**blocked(np.array(x),np.array(m))))
    return result


def write_report(out, report):
    """Validate complete JSON before creating the exclusive output file."""
    payload=json.dumps(report,indent=2,allow_nan=False)
    with out.open('x',encoding='utf8') as f:f.write(payload)


def main():
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sbf-inputs',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True);a=p.parse_args()
    out=a.output_dir/'BK5N_SBF12F_sky_audit.json'
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing output directory and unused output')
    sha=hashlib.sha256(a.sbf_inputs.read_bytes()).hexdigest()
    if sha!=INPUT_SHA:raise ValueError('Frozen SBF01 hash differs')
    with zipfile.ZipFile(a.sbf_inputs) as z:
        summary=json.loads(z.read('result.json'))
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as ar:
            d={k:ar[k] for k in ar.files if k.startswith(('sky_g_','sky_r_'))}
    result=audit_arrays(d,summary)
    report=dict(status='SPATIAL_SKY_TRANSFER_DIAGNOSTIC_NOT_ADOPTED',science_adopted=False,distance_measured=False,input_sha256=sha,frequency_centers=MID[SEL].tolist(),tile_size=T,group_size=2*T,guard=T,bricks=result,limitations=['Sky pixels already used in global scene fit; holdout only from noise PSD estimation.','Spatial folds share training data; neither tiles nor bricks asserted independent.','Pooled NEXP 3/4, fixed IVAR and safe masks; no additional target photon noise or contamination.','Ratios are descriptive out-of-block residual diagnostics, not calibrated nuisance bounds at galaxy.','No extrapolation from external sky to target or automatic restriction of p-value grid.'])
    write_report(out,report)
    print(out,hashlib.sha256(out.read_bytes()).hexdigest(),flush=True)

if __name__=='__main__':main()
