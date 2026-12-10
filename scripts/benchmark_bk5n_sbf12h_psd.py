"""Guarded sky PSD shape variants and frozen target-window transfer, not adoption."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.fft import fft2
from scipy.signal import fftconvolve

N,T,MAXL=512,128,48
MODELS=((16,'rect'),(32,'rect'),(32,'cosine'),(48,'cosine'))
INPUT_SHA='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
SKY_SHA='489edb0b52e741fc86ad63a612ef413792e63b540896737951ac0c1c72c0cda8'
RECOVERY_SHA='fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d'


def sha(p):
    return hashlib.sha256(p.read_bytes()).hexdigest()


def lag_bank(x,m):
    """Cache raw lag sums once, using historical native support and tile origin."""
    x=np.asarray(x,float);m=np.asarray(m,bool)
    if x.ndim!=3 or x.shape[0]!=2 or x.shape!=m.shape or not np.isfinite(x[m]).all():
        raise ValueError('Invalid sky arrays')
    def lag(a):return fftconvolve(a,a[::-1,::-1],mode='full')[T-1-MAXL:T+MAXL,T-1-MAXL:T+MAXL]
    out={}
    for i in range(x.shape[1]//T):
        for j in range(x.shape[2]//T):
            sl=np.s_[i*T:(i+1)*T,j*T:(j+1)*T];z=x[:,sl[0],sl[1]];v=m[:,sl[0],sl[1]]
            num=np.zeros((3,2*MAXL+1,2*MAXL+1));den=num.copy()
            for ch,mask in enumerate((v[0],v[1],v[0]&v[1])):
                if mask.sum()<.1*T*T:continue
                den[ch]=lag(mask.astype(float))
                if ch<2:num[ch]=lag(np.where(mask,z[ch],0.))
                else:
                    a,b=np.where(mask,z,0.);num[ch]=(lag(a+b)-lag(a-b))/4
            out[i,j]=(num,den)
    return out


def estimate(bank,keys,L,taper):
    if (L,taper) not in MODELS or not keys:raise ValueError('Invalid PSD hypothesis')
    sl=np.s_[MAXL-L:MAXL+L+1,MAXL-L:MAXL+L+1]
    num=np.sum([bank[tuple(k)][0][:,sl[0],sl[1]] for k in keys],axis=0)
    den=np.sum([bank[tuple(k)][1][:,sl[0],sl[1]] for k in keys],axis=0)
    if den.min()<100:raise ValueError('Insufficient lag pairs')
    c=num/den
    if taper=='cosine':
        w=.5*(1+np.cos(np.pi*np.arange(-L,L+1)/L));c=c*w[:,None]*w[None,:]
    def raw(v):
        a=np.zeros((N,N));a[N//2-L:N//2+L+1,N//2-L:N//2+L+1]=v
        return fft2(np.fft.ifftshift(a)).real
    p0=np.stack([raw(v) for v in c]);auto=[]
    for v,ps in zip(c[:2],p0[:2]):
        p=np.maximum(ps,0.)
        if p.mean()<=0 or v[L,L]<=0:raise ValueError('Invalid auto PSD')
        auto.append(p*v[L,L]/p.mean())
    a,b=auto;bound=np.sqrt(a*b);cross=np.clip(p0[2],-bound,bound)
    p=np.stack([a,b,cross])
    if not np.isfinite(p).all():raise ValueError('Nonfinite PSD')
    return p,dict(lag_pairs_min=float(den.min()),variance=c[:2,L,L].tolist(),
        auto_clip_fraction=np.mean(p0[:2]<0,axis=(1,2)).tolist(),
        cross_clip_fraction=float(np.mean(abs(p0[2])>bound)),
        cross_clip_rms=float(np.sqrt(np.mean((cross-p0[2])**2))))


def run(d,sky,ev):
    from benchmark_bk5n_sbf12f_sky import observed_expected,metrics,SEL
    from benchmark_bk5n_sbf05a_joint import expected_pair
    from benchmark_bk5n_sbf04h_masks import spectra
    from scipy.ndimage import distance_transform_edt
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2
    sl=np.s_[cy-N//2:cy+N//2,cx-N//2:cx+N//2]
    base=d['target_common_support']&(rad>=5)&(rad<35);veto=d['target_catalogue_stratum'].copy()
    g=[];iv=[];valid=[];res=[]
    for b in ('g','r'):
        q='target_'+b+'_';i=d[q+'ivar_nMgy2'];ok=d[q+'valid']&(i>0);model=d[q+'convolved_model_nMgy']
        base &= ok&np.isin(d[q+'nexp'],[3,4])&(model>0);veto |= d[q+'compact_veto']
        g.append(model[sl]);iv.append(i[sl]);valid.append(ok[sl]);res.append((d[q+'image_nMgy']-model-d[q+'compact_model_nMgy']-d[q+'sky_model_nMgy'])[sl])
    dist=distance_transform_edt(~veto);masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925]:raise ValueError('Mask census changed')
    root=np.sqrt(np.maximum(g,1e-100));sigma=np.sqrt(np.divide(1.,iv,out=np.zeros_like(root),where=np.asarray(valid)&(np.asarray(iv)>0)))/root
    obs=np.stack([spectra(np.asarray(res)/root,m)[:,SEL] for m in masks]);np.testing.assert_allclose(obs,ev['observed'],rtol=2e-8,atol=2e-11)
    def transfer(p):return np.array([[expected_pair(sigma[i],sigma[j],m,pp)[SEL] for (i,j),pp in zip(((0,0),(1,1),(0,1)),p)] for m in masks])
    rows=[];arrays={'observed':obs,'mask_pixels':np.array([m.sum() for m in masks])}
    for b,br in enumerate(sky['bricks']):
        x=[];m=[]
        for band in ('g','r'):
            q=f'sky_{band}_{b}_';i=d[q+'ivar_nMgy2'];ok=d[q+'safe']&(i>0)&(d[q+'fit_group_labels']>=0)&np.isin(d[q+'nexp'],[3,4])
            x.append(np.where(ok,d[q+'residual_nMgy'],0.)*np.sqrt(np.where(ok,i,0.)));m.append(ok)
        x=np.array(x);m=np.array(m);bank=lag_bank(x,m)
        for mi,(L,taper) in enumerate(MODELS):
            p,meta=estimate(bank,list(bank),L,taper);pred=transfer(p)
            if mi==0:np.testing.assert_allclose(pred,ev[f'brick{b}_noise_prediction'],rtol=2e-8,atol=2e-11)
            arrays[f'b{b}_m{mi}_psd_half']=p[:,:,:N//2+1];arrays[f'b{b}_m{mi}_target_prediction']=pred
            folds=[]
            for f in br['folds']:
                if f['status']!='EVALUATED':continue
                try:fp,fmeta=estimate(bank,f['training_tiles'],L,taper)
                except ValueError as exc:
                    if mi==0:raise
                    folds.append(dict(group=f['group'],status='INSUFFICIENT_LAG_MODEL',reason=str(exc)));continue
                oo=[];ee=[];w=[]
                for i,j in f['heldout_tiles']:
                    s=np.s_[i*T:(i+1)*T,j*T:(j+1)*T];mask=m[0,s[0],s[1]]&m[1,s[0],s[1]]
                    o,e=observed_expected(x[:,s[0],s[1]],mask,fp);oo.append(o);ee.append(e);w.append(int(mask.sum()))
                o=np.average(oo,axis=0,weights=w);e=np.average(ee,axis=0,weights=w)
                np.testing.assert_allclose(o,f['observed'],rtol=2e-8,atol=2e-11)
                if mi==0:np.testing.assert_allclose(e,f['expected'],rtol=2e-8,atol=2e-11)
                folds.append(dict(group=f['group'],status='EVALUATED',pixels=sum(w),model=fmeta,observed=o.tolist(),expected=e.tolist(),target_prediction=transfer(fp).tolist(),**metrics(o,e)))
            rows.append(dict(brick=b,model_index=mi,lag=L,taper=taper,full_model=meta,target_prediction=pred.tolist(),folds=folds))
            print('brick',b,'model',mi,'done',flush=True)
    return rows,arrays


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('sbf-inputs','sky-audit','recovery','output-dir'):p.add_argument('--'+key,type=Path,required=True)
    a=p.parse_args();out=a.output_dir/'BK5N_SBF12H_RETURN.zip'
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing output dir and unused archive name')
    for path,want in ((a.sbf_inputs,INPUT_SHA),(a.sky_audit,SKY_SHA),(a.recovery,RECOVERY_SHA)):
        if sha(path)!=want:raise ValueError('Frozen input differs: '+path.name)
    sky=json.loads(a.sky_audit.read_text(encoding='utf8'))
    with zipfile.ZipFile(a.recovery) as z:
        with np.load(io.BytesIO(z.read('BK5N_SBF12B_evidence.npz')),allow_pickle=False) as ar:ev={k:ar[k] for k in ar.files}
    with zipfile.ZipFile(a.sbf_inputs) as z:
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as ar:d={k:ar[k] for k in ar.files}
    rows,arrays=run(d,sky,ev)
    report=dict(status='SKY_PSD_SHAPE_TRANSFER_DIAGNOSTIC_NOT_ADOPTED',science_adopted=False,distance_measured=False,input_sha256=INPUT_SHA,sky_sha256=SKY_SHA,recovery_sha256=RECOVERY_SHA,models=MODELS,rows=rows,limitations=['External sky previously used in global scene fit; guarded holdout only for PSD training.','Finite lag/taper choices are predeclared sensitivity hypotheses, not a calibrated target nuisance family.','Full-scene mean predictions and fold predictions only; new null simulations required for p-values.','No change to photometry, masks, or native PSF.'])
    buf=io.BytesIO();np.savez_compressed(buf,**arrays);raw=buf.getvalue();report['evidence_sha256']=hashlib.sha256(raw).hexdigest();payload=json.dumps(report,indent=2,allow_nan=False)
    with zipfile.ZipFile(out,'x',compression=zipfile.ZIP_DEFLATED) as z:z.writestr('BK5N_SBF12H_summary.json',payload);z.writestr('BK5N_SBF12H_evidence.npz',raw)
    print(out,sha(out),flush=True)

if __name__=='__main__':main()
