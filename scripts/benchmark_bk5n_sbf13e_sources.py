"""Frozen source-by-source geometric retention and compact-model audit."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np

N=512
PARENT='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
SOURCE='24e97be5ddeea0deb1cd9a52070e045b26cfe9acdeda51fd31df67d6c500beeb'
RECOVERY='fad61feb46ad9c826c664f43cd74ead923d0927045a92b174658ecf44c22629d'


def sha(b):return hashlib.sha256(b).hexdigest()


def point_response(k,x,y,shape=(N,N)):
    """Bilinear deposition on the fixed native grid, finite PSF, no recentering."""
    k=np.asarray(k,float)
    if k.ndim!=2 or any(n%2!=1 for n in k.shape) or not np.isfinite(k).all():
        raise ValueError('Invalid PSF')
    ix,iy=int(np.floor(x)),int(np.floor(y));hx,hy=k.shape[1]//2,k.shape[0]//2
    out=np.zeros(shape)
    for dy in (0,1):
        for dx in (0,1):
            w=(1-abs(x-ix-dx))*(1-abs(y-iy-dy))
            x0,y0=ix+dx-hx,iy+dy-hy;x1,y1=x0+k.shape[1],y0+k.shape[0]
            l,r=max(0,x0),min(shape[1],x1);b,t=max(0,y0),min(shape[0],y1)
            if r>l and t>b:out[b:t,l:r]+=w*k[b-y0:t-y0,l-x0:r-x0]
    return out


def geometry(p,m):
    e=float(np.sum(p*p))
    if e<=0:raise ValueError('Zero point response')
    return dict(energy_fraction=float(np.sum(p[m]**2)/e),flux_fraction=float(p[m].sum()/p.sum()))


def compact_sensitivity(res,comp,root,iv,m):
    from benchmark_bk5n_sbf04h_masks import spectra,SEL
    z=np.where(m,res/root,0.);c=np.where(m,comp/root,0.)
    o=spectra(z,m)[:,SEL];v=spectra(c,m)[:,SEL]
    plus=spectra(z+c,m)[:,SEL];minus=spectra(z-c,m)[:,SEL]
    cross=(plus-minus)/2
    np.testing.assert_allclose((plus+minus)/2,o+v,rtol=1e-9,atol=1e-12)
    bound=.01*np.mean(1/(iv[:,m]*root[:,m]**2),axis=1)
    cvar=np.var(c[:,m],axis=1)
    if np.any(abs(comp[:,m])*np.sqrt(iv[:,m])>.10000001) or np.any(cvar>bound+1e-14):
        raise ValueError('Frozen compact veto inconsistent')
    return dict(observed=o.tolist(),compact_self=v.tolist(),linear_cross=cross.tolist(),
        undo_subtraction=plus.tolist(),double_subtraction=minus.tolist(),
        compact_mean_projected_variance=cvar.tolist(),compact_variance_bound=bound.tolist(),
        max_compact_over_sigma=np.max(abs(comp[:,m])*np.sqrt(iv[:,m]),axis=1).tolist())


def run(d,summary,g,r,meta,cat,ev):
    from scipy.ndimage import distance_transform_edt
    from benchmark_bk5n_sbf04h_masks import spectra,SEL
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2
    sy,sx=cy-N//2,cx-N//2;sl=np.s_[sy:sy+N,sx:sx+N]
    base=d['target_common_support']&(rad>=5)&(rad<35);veto=d['target_catalogue_stratum'].copy()
    models=[];ivs=[];comps=[];res=[];kernels=[]
    for b in ('g','r'):
        q='target_'+b+'_';iv=d[q+'ivar_nMgy2'];model=d[q+'convolved_model_nMgy'];comp=d[q+'compact_model_nMgy']
        base &= d[q+'valid']&(iv>0)&np.isin(d[q+'nexp'],[3,4])&(model>0);veto |= d[q+'compact_veto']
        models.append(model[sl]);ivs.append(iv[sl]);comps.append(comp[sl]);res.append((d[q+'image_nMgy']-model-comp-d[q+'sky_model_nMgy'])[sl])
        k=d[q+'psf_kernel'];np.testing.assert_array_equal(k,ev['psf_'+b]);kernels.append(k)
    dist=distance_transform_edt(~veto);masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925]:raise ValueError('Mask census differs')
    root=np.sqrt(np.maximum(models,1e-100));iv=np.array(ivs);comp=np.array(comps);res=np.array(res)
    checks=[compact_sensitivity(res,comp,root,iv,m) for m in masks]
    np.testing.assert_allclose(np.array([c['observed'] for c in checks]),ev['observed'],rtol=2e-8,atol=2e-11)
    census=(rad>=5)&(rad<35)
    for v in (g,r):census &= v['valid']&v['owned']&np.isfinite(v['invvar_nMgy2'])&(v['invvar_nMgy2']>0)&np.isin(v['nexp'],[3,4])
    if census.sum()!=36671:raise ValueError('SBF13C footprint differs')
    x0,y0,_,_=meta['window_xyxy'];rows=[];nc=0
    # Primary catalogue only; include neighboring point footprints touching mask.
    for j in np.flatnonzero(cat['brick_primary']):
        x,y=float(cat['bx'][j]-x0),float(cat['by'][j]-y0)
        if not np.isfinite([x,y]).all():raise ValueError('Nonfinite catalogue position')
        ix,iy=int(np.rint(x)),int(np.rint(y))
        inside=0<=iy<rad.shape[0] and 0<=ix<rad.shape[1]
        in_census=bool(inside and census[iy,ix]);nc+=int(in_census)
        hx=max(k.shape[1]//2 for k in kernels)+2;hy=max(k.shape[0]//2 for k in kernels)+2
        if not in_census and not (sx-hx<=x<sx+N+hx and sy-hy<=y<sy+N+hy):continue
        p=np.array([point_response(k,x-sx,y-sy) for k in kernels])
        overlap=any(np.any(p[:,m]!=0) for m in masks)
        if not in_census and not overlap:continue
        flux=np.array([cat['flux_g'][j],cat['flux_r'][j]],float);fiv=np.array([cat['flux_ivar_g'][j],cat['flux_ivar_r'][j]],float)
        valid=np.isfinite(flux)&np.isfinite(fiv)&(fiv>0)&(flux>0)
        fr=lambda t:float(t) if np.isfinite(t) else None
        typ=str(np.char.strip(np.asarray(cat['type'][j]).astype('U')))
        row=dict(objid=int(cat['objid'][j]),type=typ,ra=float(cat['ra'][j]),dec=float(cat['dec'][j]),
            xy=[x,y],reference_radius_arcsec=float(rad[iy,ix]) if inside else None,
            in_census=in_census,flux_nMgy=[fr(v) for v in flux],flux_ivar=[fr(v) for v in fiv],
            rmag=float(22.5-2.5*np.log10(flux[1])) if valid[1] else None,
            gr=float(-2.5*np.log10(flux[0]/flux[1])) if valid.all() else None,
            snr=[fr(f*np.sqrt(i)) if i>0 else None for f,i in zip(flux,fiv)],masks=[])
        for m in masks:
            info=dict(center_kept=bool(0<=iy-sy<N and 0<=ix-sx<N and m[iy-sy,ix-sx]),
                geometry=[geometry(v,m) if np.sum(v*v)>0 and abs(v.sum())>1e-14 else None for v in p])
            if valid.all():
                info['full_catalogue_flux_point_proxy_spectrum']=spectra(p*flux[:,None,None]/root,m)[:,SEL].tolist()
            row['masks'].append(info)
        rows.append(row)
    if nc!=15:raise ValueError('SBF13C source count differs')
    return dict(compact_hypothesis=summary['parent_recipe']['compact_hypothesis'],
        compact_flux_nMgy=summary['compact_flux_nMgy'],compact_image_sum_nMgy=[float(d['target_'+b+'_compact_model_nMgy'].sum()) for b in ('g','r')],
        mask_pixels=[int(m.sum()) for m in masks],census_count=nc,compact_checks=checks,sources=rows)


def main():
    from astropy.io import fits
    from astropy.wcs import WCS
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sources','sbf-inputs','recovery','output-dir'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();out=a.output_dir/'BK5N_SBF13E_sources.json'
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing directory and unused output')
    for path,want in ((a.sources,SOURCE),(a.sbf_inputs,PARENT),(a.recovery,RECOVERY)):
        if sha(path.read_bytes())!=want:raise ValueError('Frozen input differs: '+path.name)
    def arrays(raw):
        with np.load(io.BytesIO(raw),allow_pickle=False) as ar:return {k:ar[k] for k in ar.files}
    with zipfile.ZipFile(a.sbf_inputs) as z:
        summary=json.loads(z.read('result.json'));d=arrays(z.read('arrays.npz'))
    with zipfile.ZipFile(a.recovery) as z:ev=arrays(z.read('BK5N_SBF12B_evidence.npz'))
    with zipfile.ZipFile(a.sources) as z:
        s=json.loads(z.read('result.json'));pieces={v['member']:v for v in s['pieces']};meta=pieces['target_g.npz']
        if s['parent_sha256']!=PARENT or meta['window_xyxy']!=pieces['target_r.npz']['window_xyxy']:raise ValueError('Source grid identity differs')
        g,r=[arrays(z.read('target_'+b+'.npz')) for b in ('g','r')]
        member=next(v['member'] for v in s['catalogues'] if v['brick']==meta['brick'])
        with fits.open(io.BytesIO(z.read(member)),memmap=False) as h:
            t=next(t for t in h if isinstance(t,fits.BinTableHDU)).data
            cat={k:np.array(t[k]) for k in ('objid','bx','by','ra','dec','brick_primary','type','flux_g','flux_r','flux_ivar_g','flux_ivar_r')}
    w=WCS(fits.Header.fromstring(meta['wcs_header'],sep='\n')).celestial
    x,y=w.world_to_pixel_values(cat['ra'],cat['dec']);x0,y0,_,_=meta['window_xyxy'];delta=np.hypot(x-cat['bx']+x0,y-cat['by']+y0)
    if not np.isfinite(delta).all() or delta.max()>.01:raise ValueError('Tractor parity differs')
    report=dict(status='FROZEN_SOURCE_RETENTION_DIAGNOSTIC_NOT_ADOPTED',science_adopted=False,distance_measured=False,
        input_sha256=PARENT,source_sha256=SOURCE,recovery_sha256=RECOVERY,**run(d,summary,g,r,meta,cat,ev),
        limitations=['Point proxy uses entire catalogue flux, not measured residual flux; extended morphologies not modeled and proxy is not an upper bound.',
        'Geometric fractions relative to point footprint on the 512 crop; not catalogue completeness.',
        'Undo/double subtraction is a fixed-scene algebraic sensitivity, not refitting or a physical amplitude uncertainty.',
        'No new masks, photometry, membership inference or independent source/noise calibration.'])
    payload=json.dumps(report,indent=2,allow_nan=False)
    with out.open('x',encoding='utf8') as f:f.write(payload)
    print(out,sha(out.read_bytes()),flush=True)

if __name__=='__main__':main()
