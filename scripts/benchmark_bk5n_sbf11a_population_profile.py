"""SBF11A: actual population moment grids on synthetic spectral experiments."""
import argparse,hashlib,json,zipfile
from pathlib import Path
import numpy as np
from lsbpipe.photometry.sbf_population_profile import moment_ray,profile_rays
from lsbpipe.photometry.sbf_calibration import synthetic_design,draw_spectra
from lsbpipe.photometry.sbf_detection import detection_statistic


def load_libraries(root):
    p=root/'DESIDERA_BK5N_SBF_EVIDENCE_CORE_20261208.zip'
    with zipfile.ZipFile(p) as z: par=json.loads(z.read('BK5N_SBF06E_native_results.json'))
    mist=json.loads((root/'BK5N_SBF08_audit.json').read_text())
    ext=json.loads((root/'BK5N_SBF06C_native_BASS_pilot.json').read_text())['extinction_gr']
    libs={}
    for name,rows in [('PARSEC_native', [r for r in par['native'] if not r['flags'] and 6<=r['age']<=13]),('MIST_hybrid',[r for r in mist['rows'] if r['complete'] and 6<=r['age']<=13])]:
        s=[];q=[];labels=[];single=[];base=[]
        for r in rows:
            for ep,m in (r['scenarios'].items() if name=='PARSEC_native' else [('hybrid',r['hybrid'])]):
                label=[r['age'],r.get('MH',r.get('feh')),ep]
                single.append(len(s)); s.append(m['m1']);q.append(m['m2']);labels.append([label])
                if ep in ('0.0','hybrid'):base.append(len(s)-1)
        ns=len(s); S=np.array(s); Q=np.array(q); i,j=np.triu_indices(len(base),1); i=np.array(base)[i];j=np.array(base)[j]
        # Mixtures are weighted by r-light fraction, using joint moments.
        for f in (.25,.5,.75):
            a=(1-f)/S[i,1];b=f/S[j,1];s.extend(a[:,None]*S[i]+b[:,None]*S[j]);q.extend(a[:,None,None]*Q[i]+b[:,None,None]*Q[j]);labels.extend([labels[ii]+labels[jj]+[f] for ii,jj in zip(i,j)])
        libs[name]=dict(rays=moment_ray(s,q,ext),labels=labels,single=ns,base=base)
    return libs,ext


def run(root,draws=256):
    libs,ext=load_libraries(root)
    with np.load(root/'BK5N_SBF10E_evidence.npz',allow_pickle=False) as ev:
        X=ev['design'];C=ev['covariance'];b=ev['offset'];examples=ev['example_spectra'].reshape(3,-1)
    e,noise,m=synthetic_design(); assert np.array_equal(b,noise.ravel())
    rows=[]; injected=[]; rng=np.random.SeedSequence(110110).spawn(3)
    for name,lib in libs.items():
        # Nearest sampled age/metallicity to 10 Gyr, -1.5; fixed truth independent of observations.
        idx=min(lib['base'],key=lambda i:abs(lib['labels'][i][0][0]-10)+abs(lib['labels'][i][0][1]+1.5))
        r=lib['rays'][idx];t=r/r[1]*.015
        injected.append((name,lib['labels'][idx],t,float(np.sqrt(r[1]/.015))))
    injected.append(('weak_g_control',None,np.array([.0015,.015,.98*np.sqrt(.0015*.015)]),None))
    def fit(y,free):
        uncon=detection_statistic(X if free else X[:,:3],C,y,b,free_noise=free);pred=uncon['physical']@ (X if free else X[:,:3]).T+b
        res=y-pred; best=np.einsum('ij,jk,ik->i',res,np.linalg.inv(C),res)
        out={}
        for name,lib in libs.items():
            r=lib['rays']; idx=[]; vals=[]; d2=[]; noise_scale=[]; single=[]
            for batch in np.array_split(y,max(1,int(np.ceil(len(y)/32)))):
                f=profile_rays(X[:,:3],C,batch,b,r,free_noise=free);ix=np.argmin(f['chi2'],axis=1);k=np.arange(len(batch));idx.extend(ix);vals.extend(f['chi2'][k,ix]);d2.extend(f['inverse_distance_squared'][k,ix]);noise_scale.extend(f['noise_scale'][k,ix]);single.extend(np.min(f['chi2'][:,:lib['single']],axis=1))
            delta=np.array(vals)-best
            if np.any(delta < -2*uncon['gap']-1e-8):raise ValueError('Library objective below unrestricted beyond tolerance')
            out[name]=dict(best_index=[int(i) for i in idx],best_labels=[lib['labels'][i] for i in idx],delta_chi2=np.maximum(delta,0).tolist(),single_delta_chi2=np.maximum(np.array(single)-best,0).tolist(),distance_Mpc=[float(1/np.sqrt(a)) if a>0 else None for a in d2],noise_scale=noise_scale)
        return out
    for free in (False,True):
        rows.append(dict(free_noise=free,examples=fit(examples,free),experiments=[dict(truth=name,model=label,moments=t.tolist(),true_distance_Mpc=D,profiles=fit(draw_spectra(np.random.default_rng(stream),t,e,noise,m,draws).reshape(draws,-1),free)) for (name,label,t,D),stream in zip(injected,rng)]))
    return dict(status='POPULATION_PROFILE_SYNTHETIC_NOT_ADOPTED',science_adopted=False,distance_measured=False,seed=110110,draws=draws,extinction=ext,library_counts={k:dict(single=v['single'],base=len(v['base']),total=len(v['rays']),auto_ratio_range=[float((v['rays'][:,0]/v['rays'][:,1]).min()),float((v['rays'][:,0]/v['rays'][:,1]).max())]) for k,v in libs.items()},inputs_sha256={n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in ['DESIDERA_BK5N_SBF_EVIDENCE_CORE_20261208.zip','BK5N_SBF08_audit.json','BK5N_SBF06C_native_BASS_pilot.json','BK5N_SBF10E_evidence.npz']},rows=rows,limitations=['Actual archived population moments, synthetic spectral covariance and observations only.','Finite old SSP and two-component r-light mixtures; no integrated-colour selection or likelihood for population parameters.','PARSEC strict native versus MIST hybrid; model/system differences not isolated.','Profile objective excess not a calibrated composite p-value. Distances conditional and synthetic only.'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);p.add_argument('--draws',type=int,default=256);a=p.parse_args();result=run(a.root,a.draws)
    with a.output.open('x',encoding='utf8') as f:json.dump(result,f,indent=2,allow_nan=False)
