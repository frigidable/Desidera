"""Matched-depth gross Tractor counts, not a residual-contamination correction."""
import argparse, hashlib, io, json, zipfile
from pathlib import Path
import numpy as np

SOURCE_SHA='24e97be5ddeea0deb1cd9a52070e045b26cfe9acdeda51fd31df67d6c500beeb'
PARENT_SHA='aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8'
EDGES=np.arange(18.,26.01,.5)
MIN_CONTROL=1000


def digest(b):return hashlib.sha256(b).hexdigest()
def read(z,k):
    with np.load(io.BytesIO(z.read(k)),allow_pickle=False) as a:return {n:a[n] for n in a.files}


def cell_keys(g,r,region):
    a,b=g['invvar_nMgy2'],r['invvar_nMgy2'];ng,nr=g['nexp'],r['nexp']
    m=region.copy()
    for v in (g,r):m &= v['valid']&v['owned']
    m &= np.isfinite(a)&np.isfinite(b)&(a>0)&(b>0)&np.isin(ng,[3,4])&np.isin(nr,[3,4])
    y,x=np.where(m)
    k=np.column_stack([ng[m],nr[m],np.floor(np.log10(a[m])/.25),np.floor(np.log10(b[m])/.25)]).astype(np.int64)
    unique,inv,count=np.unique(k,axis=0,return_inverse=True,return_counts=True)
    lab=np.full(m.shape,-1,np.int32);lab[y,x]=inv
    return lab,unique,count


def catalogue(cat,lab,keys,count,meta):
    x0,y0,_,_=meta['window_xyxy'];x=np.rint(cat['bx']-x0);y=np.rint(cat['by']-y0)
    h,w=lab.shape;ok=np.isfinite(x)&np.isfinite(y)&(x>=0)&(x<w)&(y>=0)&(y<h)&cat['brick_primary']
    ii=np.flatnonzero(ok);labels=lab[y[ii].astype(int),x[ii].astype(int)];ii=ii[labels>=0];labels=labels[labels>=0]
    fr=cat['flux_r'][ii];fg=cat['flux_g'][ii];ir=cat['flux_ivar_r'][ii];ig=cat['flux_ivar_g'][ii]
    typ=np.char.strip(cat['type'][ii].astype('U'));psf=typ=='PSF'
    valid=np.isfinite(fr)&(fr>0)&np.isfinite(ir)&(ir>0)
    mag=np.full(len(ii),np.inf);mag[valid]=22.5-2.5*np.log10(fr[valid]);sn=np.zeros(len(ii));sn[valid]=fr[valid]*np.sqrt(ir[valid])
    goodg=np.isfinite(fg)&(fg>0)&np.isfinite(ig)&(ig>0);color=np.full(len(ii),np.nan);both=valid&goodg;color[both]=-2.5*np.log10(fg[both]/fr[both])
    subsets={'all':valid,'sn5':valid&(sn>=5),'psf_sn5':valid&(sn>=5)&psf,'extended_or_other_sn5':valid&(sn>=5)&~psf,'red_1p5_sn5':valid&(sn>=5)&goodg&(color>=1.5),'g_nonpositive_or_invalid_sn5':valid&(sn>=5)&~goodg}
    out={}
    for j,k in enumerate(keys):
        here=labels==j;row={'pixels':int(count[j]),'area_arcmin2':float(count[j]*meta['pixel_area_arcsec2']/3600),'catalogue_rows':int(here.sum()),'subsets':{}}
        for n,use in subsets.items():
            a=here&use
            row['subsets'][n]={'counts':np.histogram(mag[a],EDGES)[0].tolist(),'gross_r_flux2':np.histogram(mag[a],EDGES,weights=fr[a].astype(float)**2)[0].tolist()}
        out[tuple(map(int,k))]=row
    return out


def compare(target,control):
    common=[k for k in target if k in control and control[k]['pixels']>=MIN_CONTROL]
    area=sum(target[k]['area_arcmin2'] for k in common);total=sum(v['area_arcmin2'] for v in target.values())
    result={'target_area_arcmin2':total,'matched_area_arcmin2':area,'coverage':area/total if total else None,'matched_cells':len(common),'cells':[],'subsets':{}}
    if not common:return result
    for k in common:result['cells'].append({'key':list(k),'target':target[k],'control':control[k]})
    for n in target[common[0]]['subsets']:
        row={}
        for col in ('counts','gross_r_flux2'):
            t=sum(np.array(target[k]['subsets'][n][col],float) for k in common)
            b=sum(np.array(control[k]['subsets'][n][col],float)*target[k]['area_arcmin2']/control[k]['area_arcmin2'] for k in common)
            row[col]={'target':t.tolist(),'scaled_control':b.tolist(),'excess':(t-b).tolist()}
        result['subsets'][n]=row
    return result


def main():
    from astropy.io import fits
    from astropy.wcs import WCS
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--sources',type=Path,required=True);p.add_argument('--sbf-inputs',type=Path,required=True);p.add_argument('--output-dir',type=Path,required=True);a=p.parse_args()
    out=a.output_dir/'BK5N_SBF13C_catalogue.json'
    if not a.output_dir.is_dir() or out.exists():p.error('Need existing directory and unused output')
    for path,want in ((a.sources,SOURCE_SHA),(a.sbf_inputs,PARENT_SHA)):
        if digest(path.read_bytes())!=want:raise ValueError('Frozen input differs: '+path.name)
    with zipfile.ZipFile(a.sbf_inputs) as z:
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as ar:rad=ar['target_reference_radius_arcsec']
    with zipfile.ZipFile(a.sources) as z:
        s=json.loads(z.read('result.json'));manifest=json.loads(z.read('manifest.json'))
        if s['parent_sha256']!=PARENT_SHA or s['science_adopted'] or z.testzip() is not None:raise ValueError('Invalid source receipt')
        for k,v in manifest['files_sha256'].items():
            if digest(z.read(k))!=v:raise ValueError('Member differs: '+k)
        pieces={v['member']:v for v in s['pieces']};cats={}
        for v in s['catalogues']:
            with fits.open(io.BytesIO(z.read(v['member'])),memmap=False) as h:
                t=next(t for t in h if isinstance(t,fits.BinTableHDU)).data
                cats[v['brick']]={k:np.array(t[k]) for k in ('bx','by','ra','dec','brick_primary','type','flux_g','flux_r','flux_ivar_g','flux_ivar_r')}
        fields={};census=[]
        for name in ('target','sky_0','sky_1'):
            gn='target_g.npz' if name=='target' else 'sky_g_'+name[-1]+'.npz';rn=gn.replace('_g','_r');g,r=read(z,gn),read(z,rn);gm,rm=pieces[gn],pieces[rn]
            if gm['brick']!=rm['brick'] or gm['window_xyxy']!=rm['window_xyxy'] or g['valid'].shape!=r['valid'].shape:raise ValueError('Band grids differ')
            wg,wr=[WCS(fits.Header.fromstring(v['wcs_header'],sep='\n')).celestial for v in (gm,rm)]
            h,w=g['valid'].shape;xx,yy=np.meshgrid(np.linspace(0,w-1,5),np.linspace(0,h-1,5));u,v=wr.world_to_pixel_values(*wg.pixel_to_world_values(xx,yy))
            if np.max(np.hypot(u-xx,v-yy))>1e-4:raise ValueError('Band WCS differs')
            cat=cats[gm['brick']];x,y=wg.world_to_pixel_values(cat['ra'],cat['dec']);x0,y0,_,_=gm['window_xyxy'];delta=np.hypot(x-cat['bx']+x0,y-cat['by']+y0)
            if not np.isfinite(delta).all() or delta.max()>.01:raise ValueError('Tractor BX/BY parity failed')
            if name=='target':
                if rad.shape!=g['valid'].shape:raise ValueError('Target radius grid differs')
                regions={'inner':(rad>=5)&(rad<20),'outer':(rad>=20)&(rad<35),'annulus':(rad>=5)&(rad<35),'adjacent':(rad>=35)&(rad<50)}
            else:
                cx,cy=wg.world_to_pixel_values(151.167917,68.255556);yy,xx=np.ogrid[:h,:w];rr=np.hypot(xx-cx,yy-cy)*.262;regions={'sky':(rr>=120)&(rr<200)}
            for label,region in regions.items():
                lab,keys,count=cell_keys(g,r,region);v=catalogue(cat,lab,keys,count,gm);fields[name,label]=v
                census.append({'field':name,'region':label,'pixels':sum(t['pixels'] for t in v.values()),'catalogue_rows':sum(t['catalogue_rows'] for t in v.values()),'cells':len(v),'brick':gm['brick'],'bxby_max_pix':float(delta.max())})
            del g,r
    rows=[dict(region=region,control=sky,**compare(fields['target',region],fields[sky,'sky'])) for region in ('inner','outer','annulus','adjacent') for sky in ('sky_0','sky_1')]
    report={'status':'MATCHED_GROSS_TRACTOR_CENSUS_NOT_ADOPTED','science_adopted':False,'distance_measured':False,'source_sha256':SOURCE_SHA,'parent_sha256':PARENT_SHA,'mag_edges':EDGES.tolist(),'ivar_log10_bin':.25,'min_control_pixels':MIN_CONTROL,'census':census,'rows':rows,'limitations':['No source masks applied for catalogue census; valid owned pixels only. No completeness or false-positive calibration.','Positive observed flux selection, no dust correction; red subset not a color-complete sample.','Gross flux squared of catalogued sources, not residual variance after masking/subtraction. Not an upper bound on unresolved excess.','Target and sky use distinct radial definitions; matched NEXP and pixel IVAR strata, not complete matching of detectability or local galaxy background.','Bricks may share exposures. No independent confidence intervals.']}
    payload=json.dumps(report,indent=2,allow_nan=False)
    with out.open('x',encoding='utf8') as f:f.write(payload)
    print(out,digest(out.read_bytes()),flush=True)

if __name__=='__main__':main()
