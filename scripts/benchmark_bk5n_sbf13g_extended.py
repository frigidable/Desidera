"""SBF13G: analytic catalogue morphology hypotheses in the frozen SBF window."""
import argparse, io, json, zipfile
from pathlib import Path
import numpy as np
from scipy.special import gammaincinv,gammaln
from scipy.signal import fftconvolve
from numpy.polynomial.legendre import leggauss
from benchmark_bk5n_sbf13e_sources import N,PARENT,SOURCE,RECOVERY,sha,point_response

POINT_SHA='093446cb46584c999ae0d6c975a91c3020239c691d87696548c145c5b568cb37'


def profile_pixels(shape,x,y,jac,re,e1,e2,n,order):
    jac=np.asarray(jac,float);e=np.hypot(e1,e2)
    if not (0<re and 0<=e<.95 and .2<=n<=8) or not np.isfinite(jac).all() or abs(np.linalg.det(jac))<=0:
        raise ValueError('Invalid profile geometry')
    q=(1-e)/(1+e);pa=-.5*np.arctan2(e2,e1);bn=gammaincinv(2*n,.5)
    lognorm=2*n*np.log(bn)-np.log(2*np.pi*q*n*re**2)-gammaln(2*n)+np.log(abs(np.linalg.det(jac)))
    yy,xx=np.indices(shape,dtype=float);xx-=x;yy-=y
    near=(abs(xx)<=3)&(abs(yy)<=3);a=np.zeros(shape)
    for region,k in ((~near,order),(near,4*order)):
        u,v=xx[region],yy[region];z=np.zeros_like(u);nodes,weights=leggauss(k);nodes*=.5;weights*=.5
        for dx,wx in zip(nodes,weights):
            for dy,wy in zip(nodes,weights):
                X=u+dx;Y=v+dy;E=jac[0,0]*X+jac[0,1]*Y;H=jac[1,0]*X+jac[1,1]*Y
                rr=np.hypot(E*np.sin(pa)+H*np.cos(pa),(E*np.cos(pa)-H*np.sin(pa))/q)/re
                z+=wx*wy*np.exp(lognorm-bn*rr**(1/n))
        a[region]=z
    return a


def render(shape,x,y,jac,re,e1,e2,n,kernels,masks=()):
    hy=max(k.shape[0]//2 for k in kernels);hx=max(k.shape[1]//2 for k in kernels)
    padded=(shape[0]+2*hy,shape[1]+2*hx)
    old=None;checks=[]
    for order in (2,4,8,16):
        a=profile_pixels(padded,x+hx,y+hy,jac,re,e1,e2,n,order)
        p=np.array([fftconvolve(a,k,mode='same')[hy:hy+shape[0],hx:hx+shape[1]] for k in kernels])
        if p.min() < -1e-12 or not np.isfinite(p).all():raise ValueError('Invalid integrated template')
        p=np.maximum(p,0.)
        if old is not None:
            err=np.abs(p-old).sum(axis=(1,2));scale=np.maximum(p.sum(axis=(1,2)),1e-15)
            me=np.array([np.abs(p[:,m]-old[:,m]).sum(axis=1) for m in masks]).reshape(-1,2)
            ms=np.array([p[:,m].sum(axis=1) for m in masks]).reshape(-1,2)
            checks.append(dict(order=order,relative_l1=(err/scale).tolist(),absolute_l1=err.tolist(),padded_flux=float(a.sum()),mask_l1=me.tolist(),mask_flux=ms.tolist()))
            if a.sum()<=1.005 and np.all(err<=5e-4*scale+1e-12) and np.all(me<=.005*ms+1e-12):
                return p,checks,True
        old=p
    return p,checks,False


def run(d,summary,meta,cat,ev,w,prior):
    from scipy.ndimage import distance_transform_edt
    from benchmark_bk5n_sbf04h_masks import spectra,SEL
    rad=d['target_reference_radius_arcsec'];y,x=np.where(rad<=50);cy=(y.min()+y.max())//2;cx=(x.min()+x.max())//2
    sy,sx=cy-N//2,cx-N//2;sl=np.s_[sy:sy+N,sx:sx+N]
    base=d['target_common_support']&(rad>=5)&(rad<35);veto=d['target_catalogue_stratum'].copy()
    models=[];comps=[];res=[];kernels=[]
    for b in ('g','r'):
        q='target_'+b+'_';iv=d[q+'ivar_nMgy2'];model=d[q+'convolved_model_nMgy'];comp=d[q+'compact_model_nMgy']
        base &= d[q+'valid']&(iv>0)&np.isin(d[q+'nexp'],[3,4])&(model>0);veto |= d[q+'compact_veto']
        models.append(model[sl]);comps.append(comp[sl]);res.append((d[q+'image_nMgy']-model-comp-d[q+'sky_model_nMgy'])[sl])
        k=d[q+'psf_kernel'];np.testing.assert_array_equal(k,ev['psf_'+b]);kernels.append(k)
    dist=distance_transform_edt(~veto);masks=[(base&(dist>j))[sl] for j in (0,2)]
    if [int(m.sum()) for m in masks]!=[19248,16925]:raise ValueError('Mask census differs')
    root=np.sqrt(np.maximum(models,1e-100));res=np.array(res);comp=np.array(comps)
    obs=np.array([spectra(res/root,m)[:,SEL] for m in masks]);np.testing.assert_allclose(obs,ev['observed'],rtol=2e-8,atol=2e-11)
    np.testing.assert_allclose(obs,np.array([v['observed'] for v in prior['compact_checks']]),rtol=2e-8,atol=2e-11)
    known={v['objid']:v for v in prior['sources']}
    if len(known)!=22 or sum(v['in_census'] for v in known.values())!=15:raise ValueError('Prior census differs')
    if summary['parent_recipe']['compact_hypothesis']!=prior['compact_hypothesis'] or prior['compact_hypothesis']['source_id']!="('1508p682', 3541, '', 0)":
        raise ValueError('Compact identity differs')
    x0,y0,_,_=meta['window_xyxy'];yy,xx=np.where(masks[0]);pad=max(max(k.shape)//2 for k in kernels)+2
    sums={n:np.zeros((2,N,N)) for n in ('known_annulus','known_noncentral','additional_noncentral','all_noncentral','central_SER','point_class','extended_noncentral')}
    rows=[];screened=0;seen=set();replaced=False
    for j in np.flatnonzero(cat['brick_primary']):
        oid=int(cat['objid'][j]);typ=str(np.char.strip(np.asarray(cat['type'][j]).astype('U')))
        x,y=float(cat['bx'][j]-x0),float(cat['by'][j]-y0);u,v=x-sx,y-sy
        re,e1,e2,ncat=(float(cat[k][j]) for k in ('shape_r','shape_e1','shape_e2','sersic'))
        delta=np.hypot(max(xx.min()-u,0,u-xx.max()),max(yy.min()-v,0,v-yy.max()))
        if oid not in known:
            # Finite diagnostic candidate screen, not an upper bound on far tails.
            reach=24*re/.20 if np.isfinite(re) and re>0 and typ!='PSF' else 0.
            if delta>pad+reach:screened+=1;continue
        if oid in seen:raise ValueError('Duplicate primary source id')
        seen.add(oid)
        flux=np.array([cat['flux_g'][j],cat['flux_r'][j]],float);fiv=np.array([cat['flux_ivar_g'][j],cat['flux_ivar_r'][j]],float)
        valid=np.isfinite(flux)&np.isfinite(fiv)&(flux>0)&(fiv>0);f=np.where(valid,flux,0.)
        fr=lambda a:float(a) if np.isfinite(a) else None
        row=dict(objid=oid,type=typ,known=oid in known,in_census=bool(oid in known and known[oid]['in_census']),
                 xy=[x,y],shape_r_arcsec=fr(re),shape_e1=fr(e1),shape_e2=fr(e2),catalogue_sersic=fr(ncat),
                 flux_nMgy=[fr(a) for a in flux],band_flux_used=valid.tolist(),screen_distance_pix=float(delta))
        if oid in known:
            np.testing.assert_allclose([x,y],known[oid]['xy'],atol=1e-8,rtol=0)
            if typ!=known[oid]['type']:raise ValueError('Prior morphology differs')
        try:
            if typ=='PSF':p=np.array([point_response(k,u,v) for k in kernels]);row['quadrature_checks']=[]
            elif typ in ('REX','EXP','DEV','SER'):
                n={'REX':1.,'EXP':1.,'DEV':4.,'SER':ncat}[typ]
                if typ=='REX':e1=e2=0.
                center=w.pixel_to_world(x,y)
                neighbor=w.pixel_to_world(np.array([x-.5,x+.5,x,x]),np.array([y,y,y-.5,y+.5]))
                east,north=center.spherical_offsets_to(neighbor);E=east.arcsec;H=north.arcsec
                jac=np.array([[E[1]-E[0],E[3]-E[2]],[H[1]-H[0],H[3]-H[2]]])
                row.update(sersic_index=float(n),axis_ratio=float((1-np.hypot(e1,e2))/(1+np.hypot(e1,e2))) if np.isfinite([e1,e2]).all() else None,jacobian=jac.tolist())
                p,checks,ok=render((N,N),u,v,jac,re,e1,e2,n,kernels,masks);row['quadrature_checks']=checks
                if not ok:row['status']='BLOCKED_QUADRATURE';rows.append(row);continue
            else:row['status']='UNSUPPORTED_MORPHOLOGY';rows.append(row);continue
        except ValueError as exc:
            row['status']='BLOCKED_PROFILE';row['reason']=str(exc);rows.append(row);continue
        image=p*f[:,None,None]
        row.update(status='MODELED_HYPOTHESIS',crop_unit_flux=p.sum(axis=(1,2)).tolist(),masks=[])
        for i,m in enumerate(masks):
            spec=spectra(image/root,m)[:,SEL]
            if typ=='PSF' and oid in known and valid.all():
                np.testing.assert_allclose(spec,known[oid]['masks'][i]['full_catalogue_flux_point_proxy_spectrum'],rtol=2e-8,atol=2e-11)
            row['masks'].append(dict(unit_flux=p[:,m].sum(axis=1).tolist(),unit_energy=np.sum(p[:,m]**2,axis=1).tolist(),spectrum=spec.tolist()))
        rows.append(row)
        if oid==3540:sums['central_SER']+=image;continue
        sums['all_noncentral']+=image
        sums['known_noncentral' if oid in known else 'additional_noncentral']+=image
        sums['point_class' if typ=='PSF' else 'extended_noncentral']+=image
        if row['in_census']:sums['known_annulus']+=image
        if oid==3541:replaced=bool(valid.all())
        print('source',oid,typ,'modeled',flush=True)
    if not set(known)<=seen:raise ValueError('Missing prior catalogue sources')
    # A full-catalogue replacement hypothesis, only if the original compact source was rendered in both bands.
    scenarios={name:[spectra(im/root,m)[:,SEL].tolist() for m in masks] for name,im in sums.items()}
    replacement=None
    if replaced:
        delta=sums['all_noncentral']-comp
        replacement=[]
        for i,m in enumerate(masks):
            s=spectra(delta/root,m)[:,SEL];plus=spectra((res+delta)/root,m)[:,SEL];minus=spectra((res-delta)/root,m)[:,SEL]
            np.testing.assert_allclose((plus+minus)/2,obs[i]+s,rtol=1e-9,atol=1e-12)
            replacement.append(dict(hypothesis_self=s.tolist(),plus=plus.tolist(),minus=minus.tolist(),linear_cross=((plus-minus)/2).tolist()))
    return dict(mask_pixels=[int(m.sum()) for m in masks],observed=obs.tolist(),compact_hypothesis=prior['compact_hypothesis'],
        screened_primary_sources=screened,candidate_count=len(rows),sources=rows,coherent_full_flux_spectra=scenarios,
        full_noncentral_replacement_sensitivity=replacement,
        central_identity_adopted=False,all_candidates_modeled=all(v['status']=='MODELED_HYPOTHESIS' and all(v['band_flux_used']) for v in rows))


def main():
    from astropy.io import fits
    from astropy.wcs import WCS
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sources','sbf-inputs','recovery','point-audit','output-dir'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args();out=a.output_dir/'BK5N_SBF13G_extended.json'
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing directory and unused output')
    for path,want in ((a.sources,SOURCE),(a.sbf_inputs,PARENT),(a.recovery,RECOVERY),(a.point_audit,POINT_SHA)):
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
            cat={k:np.array(t[k]) for k in ('objid','bx','by','ra','dec','brick_primary','type','flux_g','flux_r','flux_ivar_g','flux_ivar_r','shape_r','shape_e1','shape_e2','sersic')}
    w=WCS(fits.Header.fromstring(meta['wcs_header'],sep='\n')).celestial
    x,y=w.world_to_pixel_values(cat['ra'],cat['dec']);x0,y0,_,_=meta['window_xyxy'];delta=np.hypot(x-cat['bx']+x0,y-cat['by']+y0)
    if not np.isfinite(delta).all() or delta.max()>.01:raise ValueError('Tractor parity differs')
    report=dict(status='EXTENDED_SOURCE_HYPOTHESIS_DIAGNOSTIC_NOT_ADOPTED',science_adopted=False,distance_measured=False,
        input_sha256=PARENT,source_sha256=SOURCE,recovery_sha256=RECOVERY,point_sha256=POINT_SHA,**run(d,summary,meta,cat,ev,w,json.loads(a.point_audit.read_text(encoding='utf8'))),
        limitations=['Analytic infinite Sersic hypotheses with local affine WCS and frozen finite PSF; not exact Tractor renderer or measured residual flux.',
        'Additional primary-source candidates screened at 24 Re using conservative diagnostic pixel scale .20 arcsec/pixel, not an exhaustive tail bound; other bricks and undetected sources not included.',
        'Nonpositive or invalid band flux set to zero only in diagnostic sum; blocked morphology or quadrature excluded and enumerated. No upper bound on missing power.',
        'Central SER 3540 retained separately as possible diffuse counterpart, not subtracted; DEV 3541 replacement subtracts existing POINT once. No actual refit, subtraction, new masks or science adoption.'])
    payload=json.dumps(report,indent=2,allow_nan=False)
    with out.open('x',encoding='utf8') as f:f.write(payload)
    print(out,sha(out.read_bytes()),flush=True)

if __name__=='__main__':main()
