"""Frozen BK5N SBF05A distance-closure audit; CFHT proxies, not BASS calibration."""
import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile
import numpy as np
from scipy.ndimage import distance_transform_edt

HASHES = (
    'aca194c884584f50790fe59e8488ac155a05f7b897576f8542fdb5eee2a3b4b8',
    '24e97be5ddeea0deb1cd9a52070e045b26cfe9acdeda51fd31df67d6c500beeb',
    '5c8fe7f9d0af85c87e05c19f5274782ab06c3810c59d0c9454db2d125c341dd9',
)
REF_D = 3.72
CAL = {'Carlsten2021_CFHT': (-3., 4.21), 'Li2026_CFHT': (-2.753, 3.638)}
LI_COV = np.array([[.3804, -.8507], [-.8507, 1.9705]])


def dust(blob, anchor):
    # Only the exact frozen, fixed-width Tractor table (verified outer SHA).
    # Validate offsets against its actual FITS headers rather than guessing.
    def header(start):
        h = {}
        for i in range(start, len(blob), 80):
            c = blob[i:i+80].decode('ascii'); key = c[:8].strip()
            if key == 'END':
                return h, start + ((i+80-start+2879)//2880)*2880
            if c[8:10] == '= ':
                h[key] = c[10:].split('/')[0].strip().strip("'").strip()
        raise ValueError('No FITS END')
    h, start = header(0)
    if h['NAXIS'] != '0': raise ValueError('Unexpected primary data')
    h, start = header(start)
    if (h['XTENSION'] != 'BINTABLE' or int(h['NAXIS1']) != 2687 or
            int(h['NAXIS2']) != 3828 or int(h['PCOUNT']) != 0 or
            int(h['GCOUNT']) != 1): raise ValueError('Unexpected table')
    # Scalar field offsets checked for this frozen table; all have unit scale.
    import re
    sizes = dict(A=1,L=1,B=1,I=2,J=4,K=8,E=4,D=8)
    fields = {}; offset = 0
    for n in range(1,int(h['TFIELDS'])+1):
        f = re.fullmatch(r'(\d*)([ALBIJKED])',h[f'TFORM{n}'])
        if f is None: raise ValueError('Unsupported fixed-width field')
        count,typ = int(f[1] or 1),f[2]
        fields[h[f'TTYPE{n}']] = (offset,typ,count,n)
        offset += count*sizes[typ]
    if offset != 2687: raise ValueError('Row width differs')
    def col(name, typ):
        off,t,count,n = fields[name]
        if t != typ or count != 1 or float(h.get(f'TSCAL{n}',1)) != 1 or float(h.get(f'TZERO{n}',0)) != 0:
            raise ValueError('Unexpected column '+name)
        return np.ndarray((3828,),dtype={'D':'>f8','E':'>f4','L':'S1'}[t],buffer=blob,offset=start+off,strides=(2687,))
    ra,dec = col('ra','D'),col('dec','D')
    # Exact great-circle distance, using catalog coordinates.
    dr = np.deg2rad(ra-anchor[0]);dd = np.deg2rad(dec-anchor[1]);d0=np.deg2rad(anchor[1]);d1=np.deg2rad(dec)
    theta = np.rad2deg(2*np.arcsin(np.sqrt(np.clip(np.sin(dd/2)**2+np.cos(d0)*np.cos(d1)*np.sin(dr/2)**2,0,1))))*3600
    out=[]
    for radius in (30,60,120,200):
        m=(theta<radius)&(col('brick_primary','L')==b'T')
        if not m.any():raise ValueError('No nearby dust samples')
        vals=np.stack([col(n,'E')[m] for n in ('ebv','mw_transmission_g','mw_transmission_r')],axis=1)
        if not np.isfinite(vals).all() or np.any(vals[:,1:]<=0) or np.any(vals[:,1:]>1):raise ValueError('Invalid dust values')
        out.append(dict(radius_arcsec=radius,n=int(m.sum()),min_median_max=np.quantile(vals,[0,.5,1],axis=0).tolist()))
    return out


def distance(P,A,M):
    return 10**((22.5-2.5*np.log10(P)-A-M-25)/5)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ('sbf-inputs','sources','joint','output'):p.add_argument('--'+name,type=Path,required=True)
    a=p.parse_args()
    for path,h in zip((a.sbf_inputs,a.sources,a.joint),HASHES):
        if hashlib.sha256(path.read_bytes()).hexdigest()!=h:raise ValueError('Frozen input differs: '+str(path))
    with zipfile.ZipFile(a.sbf_inputs) as z:
        receipt=json.loads(z.read('result.json'))
        with np.load(io.BytesIO(z.read('arrays.npz')),allow_pickle=False) as f:D={k:f[k] for k in f.files}
    with zipfile.ZipFile(a.sources) as z:d=dust(z.read('tractor-1508p682.fits'),receipt['input_evidence']['anchor_icrs'])
    ebv,tg,tr=d[1]['min_median_max'][1];A=-2.5*np.log10([tg,tr]);mu=5*np.log10(REF_D)+25
    rad=D['target_reference_radius_arcsec'];base=D['target_common_support'].copy();veto=D['target_catalogue_stratum'].copy();F=[];G=[]
    for b in 'gr':
        q='target_'+b+'_';base &= D[q+'valid']&(D[q+'ivar_nMgy2']>0)&np.isin(D[q+'nexp'],[3,4])&(D[q+'convolved_model_nMgy']>0);veto |= D[q+'compact_veto']
        F.append(D[q+'image_nMgy']-D[q+'sky_model_nMgy']-D[q+'compact_model_nMgy']);G.append(D[q+'convolved_model_nMgy'])
    dist=distance_transform_edt(~veto);phot=[];lookup={}
    for lo,hi in ((5,20),(20,35),(5,35),(35,50)):
        for dilation in (-1,0,2):
            m=base&(rad>=lo)&(rad<hi)&(dist>dilation);f=np.array([x[m].sum() for x in F]);g=np.array([x[m].sum() for x in G]);c=-2.5*np.log10([f[0]/f[1],g[0]/g[1]])
            row=dict(ring=[lo,hi],dilation=dilation,pixels=int(m.sum()),observed_flux_nMgy=f.tolist(),model_flux_nMgy=g.tolist(),fractional_residual=(f/g-1).tolist(),observed_model_color=c.tolist(),observed_model_color0=(c-A[0]+A[1]).tolist())
            phot.append(row)
            if (lo,hi)==(5,35):lookup[dilation]=row
    joint=json.loads(a.joint.read_text());rows=[]
    for row in joint['rows']:
        photrow=lookup[row['dilation']];assert photrow['pixels']==row['pixels'];P=row['physical'][1]
        for color_name,c in zip(('pixels','model'),photrow['observed_model_color0']):
            for name,(alpha,beta) in CAL.items():
                M=alpha+beta*c;p_ref=10**(.4*(22.5-mu-A[1]-M));delta=P-p_ref
                rr=dict(brick=row['brick'],dilation=row['dilation'],shrink=row['shrink'],free_noise=row['free_noise'],color_kind=color_name,color0=c,calibration=name,absolute_mag=M,p0=P,expected_p0_at_ref=p_ref,excess_vs_ref=delta,conditional_sd=row['validation_sd'][1],distance_Mpc=distance(P,A[1],M),absolute_mag_at_ref=22.5-2.5*np.log10(P)-A[1]-mu)
                if name.startswith('Li'):rr['coefficient_sigma_mag']=float(np.sqrt(np.array([1,c])@LI_COV@np.array([1,c])))
                rows.append(rr)
    # HSC color + published approximate cross-system relations; not native BASS.
    c=( (.81-.006)/1.045+.0319 )/1.53
    Mi=-1.73;Mr=Mi+.92*c+.243
    result=dict(status='DISTANCE_CLOSURE_PROXY_NOT_ADOPTED',input_sha256=HASHES,dust=d,ebv=ebv,extinction_gr=A.tolist(),photometry=phot,reference_distance_Mpc=REF_D,rows=rows,hsc_transfer=dict(color_HSC_gi=.81,inferred_CFHT_gr=c,absolute_i=Mi,proxy_absolute_r=Mr,proxy_p0_at_ref=float(10**(.4*(22.5-mu-A[1]-Mr)))),science_adopted=False,distance_measured=False,limitations=['CFHT color and fluctuation transformations applied as BASS proxies only; no calibrated native transfer.','Tractor dust sampled near target; not independent extinction measurement.','TRGB used only as closure reference. BK5N belongs to CFHT calibration sample.','No adopted color, contamination correction or calibrated joint uncertainties; alternate fits not independent.','Kim & Lee 2021 arXiv v1 tables 1 and 2 disagree on BK5N/KDG64 TRGB labels; use table 1 distance 3.72 Mpc as illustrative reference and table 2 i fluctuation as printed.'])
    with a.output.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,allow_nan=False)

if __name__=='__main__':main()
