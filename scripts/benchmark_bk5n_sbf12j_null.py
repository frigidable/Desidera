"""SBF12J: independent null banks for all frozen sky PSD hypotheses.

Simulation only. No scientific significance or distance adoption.
"""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np

N=512
SEED=120910
INPUT_SHA='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
RECOVERY_SHA='fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d'
SHAPE_SHA='1385a9242e875d885932fa3430f28b26d5a7ec3a7723ca5e124b10dd192088f3'
SCALES=np.array([(g,r) for g in (.8,.9,1.,1.1,1.2) for r in (.8,.9,1.,1.1,1.2)])


def sha(path):
    h=hashlib.sha256()
    with path.open('rb') as f:
        for chunk in iter(lambda:f.read(1024*1024),b''):h.update(chunk)
    return h.hexdigest()


def factor(p):
    """Real symmetric cross PSD, exact covariance factor on rFFT grid."""
    p=np.asarray(p,float)
    if p.shape!=(3,N,N//2+1) or not np.isfinite(p).all() or np.any(p[:2]<0):
        raise ValueError('Invalid half PSD')
    g,r,c=p; bound=np.sqrt(g*r)
    if np.any(abs(c)>bound+1e-12*np.maximum(bound,1.)):
        raise ValueError('Non-PSD cross spectrum')
    for j in (0,N//2):
        np.testing.assert_allclose(p[:,:,j],p[:,(-np.arange(N))%N,j],rtol=1e-10,atol=1e-12)
    a=np.sqrt(g);b=np.divide(c,a,out=np.zeros_like(a),where=a>0)
    e=np.sqrt(np.maximum(r-b*b,0.))
    np.testing.assert_allclose(np.stack([a*a,b*b+e*e,a*b]),p,rtol=1e-10,atol=1e-12)
    return a,b,e


def full(p):
    return np.concatenate([p,p[:,(-np.arange(N))%N,1:-1][:,:,::-1]],axis=2)


def rescale(s,ag,ar):
    if min(ag,ar)<0:raise ValueError('Negative noise scale')
    return s*np.array([ag,ar,np.sqrt(ag*ar)])[:,None]


def read_receipt(path,report,member):
    with zipfile.ZipFile(path) as z:
        j=json.loads(z.read(report));raw=z.read(member)
    if hashlib.sha256(raw).hexdigest()!=j['evidence_sha256'] or j['science_adopted']:
        raise ValueError('Receipt differs')
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        return {k:a[k] for k in a.files}


def run(d,ev,sh,counts):
    from scipy.ndimage import distance_transform_edt
    from benchmark_bk5n_sbf04h_masks import SEL,spectra,draw_noise
    from benchmark_bk5n_sbf05a_joint import expected_pair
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
    np.testing.assert_allclose(obs,sh['observed'],rtol=2e-8,atol=2e-11)
    np.testing.assert_array_equal(sh['mask_pixels'],ev['mask_pixels'])
    streams=np.random.SeedSequence(SEED).spawn(16)
    bank=dict(schema=np.array('DESIDERA_SBF12J_NULL_V1'),seed=np.array(SEED),
              counts=np.array(counts),scales=SCALES,observed=obs,mask_pixels=ev['mask_pixels'])
    rows=[]
    for brick in range(2):
        for mi in range(4):
            key=f'b{brick}_m{mi}';p=sh[key+'_psd_half'];model=factor(p)
            pred=transfer(full(p))
            np.testing.assert_allclose(pred,sh[key+'_target_prediction'],rtol=2e-8,atol=2e-11)
            bank[key+'_prediction']=pred
            for split,n in enumerate(counts):
                rng=np.random.default_rng(streams[brick*8+mi*2+split])
                samples=[]
                for i in range(n):
                    z=draw_noise(model,rng)*sigma
                    s=np.stack([spectra(z,m)[:,SEL] for m in masks])
                    if i==0:
                        for ag,ar in ((.8,1.2),(1.1,.9)):
                            direct=np.stack([spectra(z*np.sqrt([ag,ar])[:,None,None],m)[:,SEL] for m in masks])
                            np.testing.assert_allclose(rescale(s,ag,ar),direct,rtol=2e-8,atol=2e-11)
                    if not np.isfinite(s).all():raise ValueError('Nonfinite simulated spectrum')
                    samples.append(s)
                    if (i+1)%128==0:print(key,split,i+1,'/',n,flush=True)
                bank[key+f'_s{split}']=np.array(samples)
                rows.append(dict(brick=brick,model_index=mi,split=split,draws=n))
                print(key,split,'complete',flush=True)
    return rows,bank


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for key in ('sbf-inputs','recovery','shape','output-dir'):
        p.add_argument('--'+key,type=Path,required=True)
    p.add_argument('--pilot',action='store_true');a=p.parse_args()
    tag='BK5N_SBF12J_PILOT' if a.pilot else 'BK5N_SBF12J'
    out=a.output_dir/(tag+'_RETURN.zip')
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing directory and unused output')
    for path,want in ((a.sbf_inputs,INPUT_SHA),(a.recovery,RECOVERY_SHA),(a.shape,SHAPE_SHA)):
        if sha(path)!=want:raise ValueError('Frozen input differs: '+path.name)
    ev=read_receipt(a.recovery,'BK5N_SBF12B_native_psf.json','BK5N_SBF12B_evidence.npz')
    sh=read_receipt(a.shape,'BK5N_SBF12H_summary.json','BK5N_SBF12H_evidence.npz')
    with zipfile.ZipFile(a.sbf_inputs) as z:
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as ar:
            d={k:ar[k] for k in ar.files if k.startswith('target_')}
    counts=(64,32) if a.pilot else (1024,256)
    rows,bank=run(d,ev,sh,counts)
    report=dict(status='SHAPE_CONDITIONAL_NULL_BANK_NOT_ADOPTED',science_adopted=False,
        distance_measured=False,seed=SEED,pilot=a.pilot,counts=counts,
        input_sha256=INPUT_SHA,recovery_sha256=RECOVERY_SHA,shape_sha256=SHAPE_SHA,
        rows=rows,reference_model_index=2,
        limitations=['External sky PSD shapes, fixed target window and IVAR; stationary Gaussian fields.',
        'Eight discrete shapes and 25 discrete scale pairs, not exhaustive or a confidence set.',
        'Reference statistic to use L32 cosine offset per brick and original SBF12B fixed metric.',
        'No stellar injections in this stage; no power, distance coverage or astronomical detection.'])
    buf=io.BytesIO();np.savez_compressed(buf,**bank);raw=buf.getvalue()
    report['evidence_sha256']=hashlib.sha256(raw).hexdigest()
    payload=json.dumps(report,indent=2,allow_nan=False)
    with zipfile.ZipFile(out,'x',compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr(tag+'_summary.json',payload);z.writestr(tag+'_evidence.npz',raw)
    print(out,sha(out),flush=True)

if __name__=='__main__':main()
