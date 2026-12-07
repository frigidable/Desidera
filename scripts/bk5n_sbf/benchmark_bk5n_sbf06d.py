"""BK5N SBF-06D: reproduce moment-mixture audit and process PARSEC CMD tables.
No TRGB fit. No new photometry. Python 3.10+, numpy.
Offline: python benchmark_bk5n_sbf06d.py --pilot BK5N_SBF06C_native_BASS_pilot.json --output BK5N_SBF06D_replay.json
Optional: --archive to fetch six pinned DECam tables; --cmd-grid FILE --bands gmag imag to process a new downloaded CMD table.
Do not treat the output as an adopted distance. CMD table photometric system is reported, not inferred from band names.
"""
import argparse, hashlib, io, json, re
from pathlib import Path
from urllib.request import urlopen
import numpy as np

ISO='https://raw.githubusercontent.com/graham02ben/dwarf_detection/c87a106135afb7f9206196f524de6ee6e8caaa03/Isochrone/'
BLOBS={-1.9:'b216604bf847a9d3888cfebf08e4faadd08caeb9',-1.8:'bbfd2eee3c2d5c1bd56f5d7e4bf685009ae99f6f',-1.7:'4541704df52e97b8d39e8e9bcd03aad85971a6a4',-1.6:'15513879266f9796b072a2d9c03b7182a581c609',-1.5:'3e724ac817affa78126063f0aefdddb3c7901e14',-1.4:'4a88ece2af9e93dc47dc9dfeb01e7ff74dae6641'}
PHASE={0:'PMS',1:'MS',2:'SGB',3:'RGB',4:'CHeB1',5:'CHeB2',6:'CHeB3',7:'EAGB',8:'TPAGB',9:'post-AGB'}

def serial(x):
    if isinstance(x,np.ndarray): return x.tolist()
    if isinstance(x,np.generic): return x.item()
    raise TypeError(type(x))

def summary(s,q):
    if np.any(s<=0) or np.any(np.diag(q)<=0): raise ValueError('Nonpositive moments')
    v=np.diag(q)/s
    return dict(m1=s,m2=q,M=-2.5*np.log10(v),color_first_minus_last=-2.5*np.log10(s[0]/s[-1]),ratio_first_second=v[0]/v[1],rho=q[0,1]/np.sqrt(q[0,0]*q[1,1]))

def moments(f,w): return summary(w@f,(f.T*w)@f)

def pilot(path):
    j=json.loads(path.read_text(encoding='utf8')); rows=j['rows']; z=np.array([r['MH'] for r in rows]); s=np.array([r['m1'] for r in rows]); q=np.array([r['m2'] for r in rows]); M=np.array([r['M'] for r in rows]); ext=np.array(j['extinction_gr']); atten=10**(-.4*(ext[0]-ext[1])); w=np.exp(-.5*((z+1.6)/.32)**2); w/=w.sum()
    m=summary(w@s,np.einsum('i,ijk->jk',w,q)); k=np.where(np.isclose(z,-1.6))[0].item(); d=np.array(rows[k]['distance_scenarios_Mpc']); dm=d*10**(.2*(M[k,1]-m['M'][1])); bound=atten*10**(-.4*np.array([M[:,0].max()-M[:,1].min(),M[:,0].min()-M[:,1].max()])); r0=10**(-.4*(M[k,0]-M[k,1]))*atten
    return dict(input_sha256=hashlib.sha256(path.read_bytes()).hexdigest(),MH=z,relative_coefficients=w,warning='Truncated Gaussian sensitivity test, coefficients on stored moments, not reconstructed formed-mass MDF',mixture=m,ratio_observed_frame=m['ratio_first_second']*atten,any_nonnegative_mixture_bound=bound,central_ratio_observed_frame=r0,observed_ratio=[.113,.102],relative_g_power_if_r_correct=np.array([.113,.102])/r0,distance_scenarios_Mpc=dm,distance_median_Mpc=np.median(dm),distance_range_Mpc=[dm.min(),dm.max()],baseline_median_Mpc=np.median(d),HSC_reference=dict(g_i=.81,g_i_error=.02,Mi=-1.73,Mi_reported_error=.03,D_TRGB=3.71,D_TRGB_error=.10,mi_extinction_corrected=-1.73+25+5*np.log10(3.71)),science_adopted=False)

def parse_cmd(data,bands):
    txt=data.decode('utf8'); headers=[l for l in txt.splitlines() if l.startswith('#')]; matches=[l for l in headers if re.match(r'^#\s*Zini\s+MH\s+logAge\s',l)]
    if not matches: raise ValueError('CMD header not identified')
    cols=matches[0].lstrip('#').split(); ix={k:cols.index(k) for k in ('MH','logAge','Mini','int_IMF','logL','label',*bands)}; a=np.loadtxt(io.StringIO(txt),ndmin=2)
    if a.shape[1]!=len(cols): raise ValueError('Column mismatch')
    output=[]
    for mh,age in np.unique(a[:,[ix['MH'],ix['logAge']]],axis=0):
        x=a[(a[:,ix['MH']]==mh)&(a[:,ix['logAge']]==age)]; lum=x[:,ix['logL']]; p=x[:,ix['label']].astype(int); d=np.diff(x[:,ix['int_IMF']]); valid=lum>-9
        if np.any(d<0) or np.any(np.diff(x[:,ix['Mini']])<-1e-9): raise ValueError('Nonmonotonic isochrone')
        q=np.where(valid[:-1]&valid[1:],d,0); w=(np.r_[q,0]+np.r_[0,q])/2; keep=w>0
        f=np.zeros((len(x),len(bands))); mags=x[:,[ix[b] for b in bands]]; f[keep]=10**(-.4*mags[keep]); base=moments(f,w)
        gap=float(d[~(valid[:-1]&valid[1:])].sum()); flags=[]
        if not np.any((p==8)&keep): flags.append('NO_WEIGHTED_TPAGB')
        if gap>1e-3: flags.append('LARGE_EXCLUDED_IMF_GAP')
        end={}; k=np.flatnonzero(valid)[-1]
        if k==len(x)-2 and not valid[-1]:
            ff=10**(-.4*mags[k]); delta=d[k]
            for frac in (0,.5,1): end[str(frac)]=summary(base['m1']+frac*delta*ff,base['m2']+frac*delta*np.outer(ff,ff))['M']
        phase={PHASE.get(int(v),str(v)):float((w[p==v]*f[p==v,1]**2).sum()/base['m2'][1,1]) for v in np.unique(p)}
        cuts={str(c):moments(f,w*(mags[:,0]>=c))['M'] for c in (-5.5,-5,-4.5,-4,-3.5)}
        output.append(dict(MH=mh,age_Gyr=10**(age-9),n=len(x),bands=bands,base=base,flags=flags,endpoint_sensitivity=end,excluded_IMF_gap=gap,phase_second_band=phase,bright_cut_sensitivity=cuts,brightest_first_band=float(mags[keep,0].min())))
    return dict(sha256=hashlib.sha256(data).hexdigest(),metadata=headers[:14],rows=output,warning='Absolute bright cuts are population diagnostics only; not an observational completeness model. Endpoint brackets are numerical scenarios, not physical bounds. Check IMF normalization before combining new SSPs.')

def archive():
    result=[]
    for mh,digest in BLOBS.items():
        with urlopen(ISO+f'Isochrone_mp_{mh:.1f}.txt',timeout=45) as response: b=response.read()
        assert hashlib.sha1(f'blob {len(b)}\0'.encode()+b).hexdigest()==digest
        result.append(dict(blob=digest,**parse_cmd(b,['gmag','rmag','imag'])))
    return result

def selftest():
    r=moments(np.array([[1.,2.],[1.,2.]]),np.array([.3,.7])); np.testing.assert_allclose(r['M'],[0,-2.5*np.log10(2)])
    sample=b'# Photometric system: TEST\n# Zini MH logAge Mini int_IMF logL label gmag rmag\n0.001 -1.6 10 0.1 0 1 3 0 0\n0.001 -1.6 10 0.2 1 2 8 0 -1\n0.001 -1.6 10 0.3 2 -9.999 9 99 99\n'; x=parse_cmd(sample,['gmag','rmag'])['rows'][0]; assert x['excluded_IMF_gap']==1 and 'LARGE_EXCLUDED_IMF_GAP' in x['flags']; assert x['endpoint_sensitivity']['1'][1]<x['endpoint_sensitivity']['0'][1]

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--pilot',type=Path);p.add_argument('--archive',action='store_true');p.add_argument('--cmd-grid',type=Path);p.add_argument('--bands',nargs='+',default=['gmag','imag']);p.add_argument('--output',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest();out=dict(status='PARTIAL_PASS_OLD_MDF_ONLY',science_adopted=False)
    if a.pilot:out['pilot_audit']=pilot(a.pilot)
    if a.archive:out['archive']=archive()
    if a.cmd_grid:out['new_grid']=parse_cmd(a.cmd_grid.read_bytes(),a.bands)
    if a.output:
        with a.output.open('x',encoding='utf8') as f:json.dump(out,f,indent=2,default=serial,allow_nan=False)
    else: print(json.dumps(out,indent=2,default=serial,allow_nan=False))
