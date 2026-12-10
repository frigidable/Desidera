"""SBF07B v3: moment-level control gate on archived real responses; resumable
COLIBRI pilot. Original data are read-only. Partial paired results are retained.
No TRGB fit. Requires original 06E, 07B v1/v2 and control_audit scripts.
"""
import argparse, json, tempfile, shutil, re
from pathlib import Path
import numpy as np
import benchmark_bk5n_sbf06e as e
import benchmark_bk5n_sbf06e_native as n
import benchmark_bk5n_sbf07b as b
import benchmark_bk5n_sbf07b_v2 as v2
import benchmark_bk5n_sbf07b_control_audit as ca

# Engineering tolerances, not observational errors. About 5x the measured
# control scatter; preserve phase coverage and flag equality as hard gates.
TOL={'M_mag':0.005,'m1_relative':0.001,'m2_relative':0.005,
     'gap_absolute':1e-6,'gap_relative':0.03}

def metrics(old,new):
    if set(old)!=set(new): raise ValueError('Endpoint scenarios differ')
    out={k:0. for k in ('M_mag','m1_relative','m2_relative')}
    for ep,x in old.items():
        y=new[ep]
        for field,key in [('M','M_mag'),('m1','m1_relative'),('m2','m2_relative')]:
            u=np.asarray(x[field]);v=np.asarray(y[field]);
            if u.shape!=v.shape or not np.isfinite(u).all() or not np.isfinite(v).all():raise ValueError('Invalid moment arrays')
            if field!='M' and (np.any(u<=0) or np.any(v<=0)):raise ValueError('Nonpositive moment')
            d=np.abs(v-u) if field=='M' else np.abs(v/u-1)
            out[key]=max(out[key],float(d.max()))
    for k,val in out.items():
        if val>TOL[k]:raise ValueError(f'{k}={val} > {TOL[k]}')
    return out

def header(raw,model,sys,z):
    heads,rows=e.parse(raw,e.SYSTEMS[sys][1]);e.validate_grid(rows,b.AGES,[z],f'{model}/{sys}/{z}')
    track=next(h for h in heads if 'isochrones based on' in h.lower())
    t=re.sub(r'[^a-z0-9]','',track.lower())
    if 'parsecreleasev12s' not in t or 'colibri' not in t:raise ValueError('Wrong PARSEC/COLIBRI header '+track)
    expected={'CONTROL':{'s37','s35','pr16'},'PR16':{'pr16'},'S35':{'s35'},'S07':{'s07'}}[model]
    if {x for x in ('s37','s35','s07','pr16') if x in t}!=expected:raise ValueError('Wrong COLIBRI header '+track)
    allhead=' '.join(heads[:14]).lower()
    if not all(x in allhead for x in ('kroupa','unresolved binaries','thermal pulse cycles included','eta=0.2','using ybc')):raise ValueError('Unexpected IMF/pulses/BC header')
    phot=' '.join(h for h in heads if 'Photometric system:' in h).lower()
    if not any(x in phot for x in (('decam',) if sys=='decam' else ('hsc','hyper suprime'))):raise ValueError('Wrong photometry '+phot)
    return heads,rows

def controls(root,dest):
    orig=root/'BK5N_CMD_grid';logs=dest/'diagnostics'
    opts=json.loads((dest/'cmd_options.json').read_text(encoding='utf8'))
    template=json.loads((orig/'decam_-1.7_-1.3_old.json').read_text(encoding='utf8'))['form']
    cache=root/'C3K' if (root/'C3K').is_dir() else orig/'C3K'
    ref=json.loads((root/'BK5N_SBF06E_native_results.json').read_text(encoding='utf8'));rmap={(r['age'],r['MH']):r for r in ref['native']}
    axes,grid,hashes=n.library(root/'bass-g.txt',root/'bass-r.txt',cache)
    if hashes!=ref['spectral_hashes']:raise ValueError('C3K/passband hash mismatch')
    out={'status':'CONTROL_PASS','tolerances':TOL,'controls':{},'paired_physical_hashes':{}}
    paired={}
    for sys in b.SYSTEMS:
        for z,chunk in [(-1.8,'-2.2_-1.8'),(-1.4,'-1.7_-1.3')]:
            stem=logs/f'control_{sys}_{z:+.1f}'.replace('.','p')
            raw=stem.with_suffix('.response.dat').read_bytes();q=json.loads(stem.with_suffix('.request.json').read_text(encoding='utf8'))
            if q!=v2.query(template,opts,v2.CONTROL,sys,z):raise ValueError('Archived control request differs '+str(stem))
            oldfile=orig/f'{sys}_{chunk}_old.txt';old=oldfile.read_bytes();meta=json.loads(oldfile.with_suffix('.json').read_text(encoding='utf8'))
            if e.sha(old)!=meta['sha256']:raise ValueError('Reference hash mismatch '+str(oldfile))
            allowed={'isoc_ageupp','isoc_dage','isoc_metlow','isoc_metupp','isoc_dmet'}
            if any(k not in allowed for k in set(q)|set(meta['form']) if q.get(k)!=meta['form'].get(k)):raise ValueError('Changed physical settings')
            _,rr=header(raw,'CONTROL',sys,z);_,oo=e.parse(old,e.SYSTEMS[sys][1]);details=ca.compare(old,raw,sys)
            entries=[]
            for d in details:
                k=tuple(d['key']);x=oo[k];y=rr[k]
                if d['nodes'][0]!=d['nodes'][1] or d['phase_counts'][0]!=d['phase_counts'][1] or x['flags']!=y['flags']:raise ValueError('Control phase/flag mismatch '+str(k))
                if not np.array_equal(*d['Zini_values']):raise ValueError('Control Zini mismatch '+str(k))
                if abs(x['gap']-y['gap'])>max(TOL['gap_absolute'],TOL['gap_relative']*abs(x['gap'])):raise ValueError('Control IMF gap mismatch '+str(k))
                entries.append({'key':k,'node_hash_equal':d['physical_hash_equal'],'metrics':metrics(x['scenarios'],y['scenarios'])})
            if len(entries)!=4:raise ValueError('Control coverage')
            paired[sys,z]=rr
            if sys=='decam':
                with tempfile.TemporaryDirectory() as td:
                    (Path(td)/'decam_control.txt').write_bytes(raw);nn=n.synth(Path(td),axes,grid)
                for item in entries:
                    k=tuple(item['key']);u=rmap[k];v=nn[k]
                    if u['flags']!=v['flags']:raise ValueError('Native flags changed '+str(k))
                    item['BASS_metrics']=metrics(u['scenarios'],v['scenarios'])
            out['controls'][f'{sys}/{z}']={'reference_sha256':e.sha(old),'response_sha256':e.sha(raw),'rows':entries,'form':q}
            print('CONTROL PASS (archived response)',sys,z,flush=True)
    for z in (-1.8,-1.4):
        a,c=paired['decam',z],paired['hsc',z]
        if not all(a[k]['physical_hash']==c[k]['physical_hash'] for k in a):raise ValueError('New cross-filter physical grid mismatch')
        out['paired_physical_hashes'][str(z)]=True
    e.dump(root/'BK5N_SBF07B_control_v3.json',out)
    return out,template,opts

def run(root,dest,output):
    ctrl,template,oldopts=controls(root,dest)
    import truststore;truststore.inject_into_ssl()
    import requests
    logs=dest/'diagnostics';report={'status':'IN_PROGRESS','controls':ctrl,'requests':{},'diagnostic_YBC':{},'paired':{},'requested_physical_SSP':48}
    status=dest/'run_status_v3.json'
    def save():e.dump(status,report)
    save()
    with requests.Session() as sess:
        resp=sess.get(e.URL,timeout=60);resp.raise_for_status();_,opts=e.form_data(resp.text);e.dump(dest/'cmd_options_v3.json',opts)
        # Ensure live form still supports exactly the archived control configuration.
        for sys in b.SYSTEMS:
            for z in (-1.8,-1.4):
                if v2.query(template,opts,v2.CONTROL,sys,z)!=ctrl['controls'][f'{sys}/{z}']['form']:raise ValueError('Live CMD options changed')
        for model,(track,zs) in b.MODELS.items():
            folder=dest/model;folder.mkdir(exist_ok=True)
            for sys in b.SYSTEMS:
                # Probe the critical missing-TPAGB metallicity first.
                for z in sorted(zs,key=lambda z:(z!=-1.4,z)):
                    key=f'{model}/{sys}/{z:+.1f}';stem=logs/('v3_'+key.replace('/','_').replace('.','p'));q=v2.query(template,opts,track,sys,z)
                    p=folder/f'{sys}_{z:+.1f}.txt';m=p.with_suffix('.json');validator=lambda raw:header(raw,model,sys,z)
                    if p.exists() and m.exists():
                        raw=p.read_bytes();meta=json.loads(m.read_text(encoding='utf8'))
                        if meta['form']==q and meta['sha256']==e.sha(raw):
                            validator(raw);report['requests'][key]={'ok':True,'cache':True,**meta};save();print('CACHE',key,flush=True);continue
                        raise ValueError('Cache configuration/hash mismatch '+str(p))
                    result,raw=v2.attempt(sess,q,stem,validator);report['requests'][key]=result;save()
                    if result['ok']:
                        p.write_bytes(raw);e.dump(m,{k:v for k,v in result.items() if k!='ok'});print('OK',key,len(result['actual_grid']),flush=True)
                    elif result['error_type']=='Rejected':
                        # Diagnostic only. Never mix alternate BC with original.
                        dq=v2.query(template,opts,track,sys,z,'YBC');dr,_=v2.attempt(sess,dq,logs/('v3_'+key.replace('/','_').replace('.','p')+'_YBC'),validator);report['diagnostic_YBC'][key]=dr;save()
                        print('SERVER REJECTION: remaining metallicities for this track/system skipped',flush=True);break
    # Analyze every complete, physically matched pair, not just complete models.
    paired={}
    for model,(track,zs) in b.MODELS.items():
        for z in zs:
            if not all(report['requests'].get(f'{model}/{s}/{z:+.1f}',{}).get('ok') for s in b.SYSTEMS):continue
            grids=[header((dest/model/f'{s}_{z:+.1f}.txt').read_bytes(),model,s,z)[1] for s in b.SYSTEMS]
            if any(grids[0][k]['physical_hash']!=grids[1][k]['physical_hash'] for k in grids[0]):
                report['paired'][f'{model}/{z:+.1f}']='CROSS_FILTER_HASH_MISMATCH';continue
            report['paired'][f'{model}/{z:+.1f}']='PASS';paired.setdefault(model,[]).append(z)
    count=4*sum(map(len,paired.values()));report['paired_physical_SSP']=count;report['status']='FULL' if count==48 else ('PARTIAL' if count else 'BLOCKED');save()
    if not count:print('No paired alternative SSP; inspect run_status_v3.json. No science adoption.',flush=True);return
    # Stage only accepted pairs in temporary directory; original files unchanged.
    original=b.MODELS; original_validator=b.validated
    with tempfile.TemporaryDirectory() as td:
        tmp=Path(td)
        for model,zs in paired.items():
            (tmp/model).mkdir()
            for z in zs:
                for s in b.SYSTEMS:
                    p=dest/model/f'{s}_{z:+.1f}.txt'
                    shutil.copy2(p,tmp/model/p.name);shutil.copy2(p.with_suffix('.json'),tmp/model/p.with_suffix('.json').name)
        try:
            b.MODELS={model:(original[model][0],zs) for model,zs in paired.items()};b.validated=header;b.analyze(root,tmp,output)
        finally:b.MODELS=original;b.validated=original_validator
    result=json.loads(output.read_text(encoding='utf8'));result['acquisition_status']=report['status'];result['requested_physical_SSP']=48;result['paired_physical_SSP']=count;e.dump(output,result)

def selftest(root,dest):
    controls(root,dest)
    x={'0.0':{'m1':[1.,2.],'m2':[[1.,2.],[2.,4.]],'M':[0.,0.]}}
    metrics(x,x)
    y=json.loads(json.dumps(x));y['0.0']['M'][0]=.01
    try:metrics(x,y)
    except ValueError:pass
    else:raise AssertionError('Bad moment accepted')
    print('SBF07B v3 tests PASS (real archived controls + negative test; no live alternative requests)',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['selftest','run']);p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--dest',type=Path,default=Path('BK5N_CMD_SBF07B'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF07B_colibri_pilot.json'));a=p.parse_args()
    if a.mode=='selftest':selftest(a.root,a.dest)
    else:run(a.root,a.dest,a.output)
