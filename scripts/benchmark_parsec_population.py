"""Read unmodified CMD PARSEC v1.2S/COLIBRI ASCII isochrones, no science adoption.

Run with explicit AB magnitude columns and photometric system metadata.
No extrapolation outside the returned mass grid or across dark gap markers.
"""
import argparse, hashlib, json
from pathlib import Path
import numpy as np


def read_cmd(path, columns):
    required={'Zini','logAge','Mini','int_IMF','label','logL',*columns}
    header=None;rows=[]
    for line in path.read_text(encoding='utf-8-sig').splitlines():
        line=line.strip()
        if not line:continue
        if line.startswith('#'):
            names=line[1:].split()
            if required <= set(names):
                if len(set(names))!=len(names):raise ValueError('Duplicate columns')
                if header is not None and header!=names:raise ValueError('Changed CMD header')
                header=names
            continue
        if header is None:raise ValueError('Required CMD header not found')
        vals=line.split()
        if len(vals)!=len(header):raise ValueError('Inconsistent row width')
        rows.append([float(vals[header.index(k)]) for k in ('Zini','logAge','Mini','int_IMF','label','logL',*columns)])
    if not rows:raise ValueError('No isochrones')
    rows=np.array(rows)
    if not np.isfinite(rows).all():raise ValueError('Nonfinite CMD rows')
    return rows


def quadrature(mass,cumulative,label,logl):
    """Trapezoidal endpoint weights in cumulative IMF number coordinate.

    Preserve table order; do not sort, invent end bins, or bridge dark gaps.
    int_IMF differences are expected numbers per initially formed solar mass.
    """
    m,c,l,ll=map(lambda v:np.asarray(v,float),(mass,cumulative,label,logl))
    if m.ndim!=1 or len(m)<2 or any(v.shape!=m.shape for v in (c,l,ll)) or not np.isfinite([m,c,l,ll]).all():raise ValueError('Invalid isochrone arrays')
    if np.any(m<=0) or np.any(np.diff(m)<0) or np.any(np.diff(c)<0) or np.any(l!=np.rint(l)):raise ValueError('Unordered IMF or invalid labels')
    delta=np.diff(c);gap=(l==9)&(ll<=-9.)
    omitted=gap[:-1]|gap[1:]
    d=np.where(omitted,0.,delta)
    w=np.r_[d/2,0.]+np.r_[0.,d/2]
    if w.sum()<=0:raise ValueError('Empty weighted isochrone')
    return w,float(delta[omitted].sum())


def main():
    from lsbpipe.photometry.sbf_moments import flux_moments, normalized_second_moment, coherence
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--input',type=Path,required=True);p.add_argument('--output',type=Path,required=True)
    p.add_argument('--columns',nargs='+',required=True);p.add_argument('--system',required=True)
    p.add_argument('--imf',required=True);p.add_argument('--unreddened-ab',action='store_true',required=True)
    a=p.parse_args()
    if len(a.columns)<2 or len(set(a.columns))!=len(a.columns):raise ValueError('Distinct magnitude columns required')
    data=read_cmd(a.input,a.columns);keys=np.unique(data[:,:2],axis=0);out=[]
    for z,age in keys:
        r=data[(data[:,0]==z)&(data[:,1]==age)]
        w,gap=quadrature(*r[:,2:6].T);use=w>0
        if np.any(abs(r[use,6:])>=90):raise ValueError('Possible missing magnitude sentinel with nonzero weight')
        f=10**(-.4*r[use,6:]);n=w[use]
        moments=flux_moments(f,n);first=moments['first_full'];second=moments['second_retained'];q=normalized_second_moment(second,first)
        stage={}
        for l in np.unique(r[use,4]):
            s=r[use,4]==l;m=flux_moments(f[s],n[s]);stage[str(int(l))]=dict(first_fraction=(m['first_full']/first).tolist(),second_diagonal_fraction=(np.diag(m['second_retained'])/np.diag(second)).tolist())
        out.append(dict(Zini=float(z),logAge=float(age),mass_range=[float(r[:,2].min()),float(r[:,2].max())],number=float(n.sum()),omitted_gap_number=gap,absolute_integrated_mag=(-2.5*np.log10(first)).tolist(),absolute_sbf_mag=(-2.5*np.log10(np.diag(q))).tolist(),first=first.tolist(),second=second.tolist(),coherence=coherence(second).tolist(),stage=stage))
    result=dict(status='ISOCHRONE_MOMENTS_NOT_CALIBRATED',input_sha256=hashlib.sha256(a.input.read_bytes()).hexdigest(),system_declared_by_caller=a.system,imf_declared_by_caller=a.imf,columns=a.columns,unreddened_AB_declared=True,ssp=out,science_adopted=False,distance_measured=False,limitations=['CMD v1.2S/COLIBRI and AB provenance must be verified externally.','No extrapolation outside available masses or across dark-gap markers.','Stage labels approximate; trapezoidal resolution convergence required.','No retention, extinction, binary model, phase sampling validation or passband transformation.','No native BASS calibration unless input passbands independently established.'])
    with a.output.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,allow_nan=False)
    print('SSP',len(out),'output',a.output)
if __name__=='__main__':main()
