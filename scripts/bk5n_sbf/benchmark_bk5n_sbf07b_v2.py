"""SBF07B resilient acquisition, preserving original BC settings for science.
Requires the existing SBF06E and SBF07B files. No changes to the original grid.
Alternate YBC is a diagnostic probe only, not silently included in the pilot.
"""
import argparse, gzip, json, re, time
from pathlib import Path
from urllib.parse import urljoin, urlparse
import numpy as np
import benchmark_bk5n_sbf06e as e
import benchmark_bk5n_sbf07b as b

CONTROL='parsec_CAF09_v1.2S_S_LMC_08_web'
ORIGINAL_BC='YBCnewVega'

class Rejected(RuntimeError): pass

def query(template, opts, track, system, z, bc=ORIGINAL_BC):
    p=e.select_value(opts,'photsys_file',lambda v,l:v.lower().endswith('/tab_mag_'+e.SYSTEMS[system][0]+'.dat'))
    if track not in {v for v,l in opts['track_colibri']}: raise ValueError('Absent COLIBRI option '+track)
    if bc not in {v for v,l in opts['photsys_version']}: raise ValueError('Absent BC option '+bc)
    return {**template,'track_colibri':track,'photsys_file':p,'photsys_version':bc,
            'isoc_agelow':'6000000000.0','isoc_ageupp':'12000000000.0','isoc_dage':'2e9',
            'isoc_metlow':f'{z:.1f}','isoc_metupp':f'{z:.1f}','isoc_dmet':'0.0'}

def get_response(sess,q,stem):
    from bs4 import BeautifulSoup
    e.dump(stem.with_suffix('.request.json'),q)
    # Retain the actual POST response even if CMD returns an error with HTTP 200.
    res=sess.post(e.URL,data=q,timeout=240)
    stem.with_suffix('.html').write_bytes(res.content)
    res.raise_for_status(); soup=BeautifulSoup(res.text,'html.parser')
    links=[urljoin(res.url,a['href']) for a in soup.select('a[href]') if re.search(r'output\d+[^/]*\.dat(?:\.gz)?$',a['href'])]
    if not links:
        t=soup.get_text(' ',strip=True); errors=re.findall(r'Error\s*:[^\n]{0,350}',t,re.I)
        raise Rejected(errors[0] if errors else 'No output link: '+t[-1500:])
    link=links[0]; u=urlparse(link)
    if u.scheme!='https' or u.hostname!=urlparse(e.URL).hostname:raise ValueError('Unexpected output URL: '+link)
    rr=sess.get(link,timeout=120);rr.raise_for_status();raw=rr.content
    if raw.startswith(b'\x1f\x8b'):raw=gzip.decompress(raw)
    stem.with_suffix('.response.dat').write_bytes(raw)
    return raw,link

def check_control(raw,sys,z,base):
    heads,rows=e.parse(raw,e.SYSTEMS[sys][1]);e.validate_grid(rows,b.AGES,[z],f'CONTROL/{sys}/{z}')
    header=' '.join(heads[:14]); normalized=re.sub(r'[^a-z0-9]','',header.lower())
    if not all(x in normalized for x in ('parsec','colibri','s37','s35','pr16','kroupa','unresolvedbinaries')):raise ValueError('Control header mismatch')
    phot=' '.join(h for h in heads if 'Photometric system:' in h).lower()
    if not any(x in phot for x in (('decam',) if sys=='decam' else ('hsc','hyper suprime'))):raise ValueError('Wrong control photometry')
    # Original control must match physical nodes AND photometric moments.
    for k,r in rows.items():
        if r['physical_hash']!=base[k]['physical_hash']:raise ValueError('Control physical nodes differ: '+str(k))
        for ep,s in r['scenarios'].items():
            for field in ('m1','m2','M'): np.testing.assert_allclose(s[field],base[k]['scenarios'][ep][field],rtol=1e-10,atol=1e-12)
    return heads,rows

def attempt(sess,q,stem,validator):
    try:
        raw,link=get_response(sess,q,stem); heads,rows=validator(raw)
        return dict(ok=True,sha256=e.sha(raw),form=q,output_url=link,header=heads[:14],actual_grid=sorted(rows)),raw
    except Exception as exc:
        result=dict(ok=False,form=q,error_type=type(exc).__name__,error=str(exc));e.dump(stem.with_suffix('.failure.json'),result)
        print('FAIL',stem.name,type(exc).__name__,str(exc)[:450],flush=True)
        return result,None
    finally: time.sleep(1)

def acquisition(root,dest):
    import truststore;truststore.inject_into_ssl()
    import requests
    orig=root/'BK5N_CMD_grid'; template=json.loads((orig/'decam_-1.7_-1.3_old.json').read_text(encoding='utf8'))['form']
    for k,v in {'track_parsec':'parsec_CAF09_v1.2S','track_colibri':CONTROL,'photsys_version':ORIGINAL_BC,'imf_file':'tab_imf/imf_kroupa_orig.dat','n_inTPC':'10','eta_reimers':'0.2','extinction_av':'0'}.items():
        if template[k]!=v:raise ValueError('Original setup changed: '+k)
    dest.mkdir(exist_ok=True,parents=True); logs=dest/'diagnostics';logs.mkdir(exist_ok=True)
    report={'status':'IN_PROGRESS','control':{},'requests':{},'diagnostic_YBC':{},'complete_models':[]}
    def save():e.dump(dest/'run_status.json',report)
    with requests.Session() as sess:
        resp=sess.get(e.URL,timeout=60);resp.raise_for_status();_,opts=e.form_data(resp.text);e.dump(dest/'cmd_options.json',opts)
        for sys in b.SYSTEMS:
            ref,_=e.load_grid(orig,sys)
            for z in (-1.8,-1.4):
                q=query(template,opts,CONTROL,sys,z); key=f'{sys}/{z:+.1f}'
                result,_=attempt(sess,q,logs/('control_'+key.replace('/','_').replace('.','p')),lambda raw:check_control(raw,sys,z,ref));report['control'][key]=result;save()
                if result['ok']:print('CONTROL PASS',key,flush=True)
        for model,(track,zs) in b.MODELS.items():
            folder=dest/model;folder.mkdir(exist_ok=True)
            for sys in b.SYSTEMS:
                if not report['control'][f'{sys}/{zs[0]:+.1f}']['ok']:
                    print('SKIP',model,sys,'original control failed',flush=True);continue
                for z in zs:
                    key=f'{model}/{sys}/{z:+.1f}';stem=logs/key.replace('/','_').replace('.','p');q=query(template,opts,track,sys,z)
                    out=folder/f'{sys}_{z:+.1f}.txt';meta=out.with_suffix('.json')
                    if out.exists() and meta.exists():
                        raw=out.read_bytes();m=json.loads(meta.read_text(encoding='utf8'))
                        # Permit the previous script's formatting of numeric fields only.
                        same={k:v for k,v in m['form'].items() if k not in ('isoc_agelow','isoc_ageupp','isoc_dage','isoc_dmet')}=={k:v for k,v in q.items() if k not in ('isoc_agelow','isoc_ageupp','isoc_dage','isoc_dmet')}
                        if same and m['sha256']==e.sha(raw):
                            b.validated(raw,model,sys,z);report['requests'][key]=dict(ok=True,cache=True,**m);save();print('CACHE',key,flush=True);continue
                        raise ValueError('Existing file differs from requested configuration: '+str(out))
                    result,raw=attempt(sess,q,stem,lambda raw:b.validated(raw,model,sys,z));report['requests'][key]=result;save()
                    if result['ok']:
                        e.dump(meta,{k:v for k,v in result.items() if k!='ok'});out.write_bytes(raw);print('OK',key,len(result['actual_grid']),flush=True)
                    elif result['error_type']=='Rejected':
                        # Diagnose whether switching ONLY the BC library resolves rejection.
                        # Never put this alternative into the original science grid.
                        dq=query(template,opts,track,sys,z,'YBC');dr,_=attempt(sess,dq,logs/(key.replace('/','_').replace('.','p')+'_YBC'),lambda raw:b.validated(raw,model,sys,z));report['diagnostic_YBC'][key]=dr;save()
                        if dr['ok']:print('DIAGNOSTIC YBC PASS',key,'not used in science grid',flush=True)
                        # Avoid repeatedly submitting the same rejected system/track pair.
                        print('SKIP remaining metallicities for this track/system in this run',flush=True);break
        for model,(_,zs) in b.MODELS.items():
            if all(report['requests'].get(f'{model}/{s}/{z:+.1f}',{}).get('ok') for s in b.SYSTEMS for z in zs):report['complete_models'].append(model)
        report['status']='FULL' if len(report['complete_models'])==len(b.MODELS) else 'PARTIAL_OR_BLOCKED';save()
    return report

def analyze_available(root,dest,output,report):
    # Original analysis supports a subset of models with exactly the same schema.
    available=report['complete_models']
    if not available:print('No complete paired DECam/HSC models; inspect run_status.json',flush=True);return
    original=b.MODELS
    try:
        b.MODELS={k:original[k] for k in available};b.analyze(root,dest,output)
        r=json.loads(output.read_text(encoding='utf8'));r['requested_models']=list(original);r['completed_models']=available;r['acquisition_status']=report['status'];e.dump(output,r)
    finally:b.MODELS=original

def selftest(root):
    import unittest.mock as mock
    orig=root/'BK5N_CMD_grid';opts=json.loads((orig/'cmd_form_options.json').read_text(encoding='utf8'));template=json.loads((orig/'decam_-1.7_-1.3_old.json').read_text(encoding='utf8'))['form']
    q=query(template,opts,CONTROL,'decam',-1.8);p=query(template,opts,b.MODELS['PR16'][0],'decam',-1.8);assert {k for k in q if q[k]!=p[k]}=={'track_colibri'}
    d=query(template,opts,b.MODELS['PR16'][0],'decam',-1.8,'YBC');assert {k for k in p if p[k]!=d[k]}=={'photsys_version'}
    # Simulated server-side rejection must be captured, even with HTTP 200.
    import tempfile
    with tempfile.TemporaryDirectory() as td:
        stem=Path(td)/'rejected';sess=mock.Mock();res=sess.post.return_value;res.text='<html><p>Error: Photometric system still not available among YBC tab</p></html>';res.content=res.text.encode();res.url=e.URL
        try:get_response(sess,p,stem)
        except Rejected as exc:assert 'Photometric system' in str(exc)
        else:raise AssertionError('Rejection not detected')
        assert stem.with_suffix('.html').exists() and stem.with_suffix('.request.json').exists()
    print('SBF07B v2 local query + error capture tests PASS (not live)',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['selftest','run','analyze']);p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--dest',type=Path,default=Path('BK5N_CMD_SBF07B'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF07B_colibri_pilot.json'));a=p.parse_args();selftest(a.root)
    if a.mode=='run':report=acquisition(a.root,a.dest);analyze_available(a.root,a.dest,a.output,report)
    elif a.mode=='analyze':report=json.loads((a.dest/'run_status.json').read_text(encoding='utf8'));analyze_available(a.root,a.dest,a.output,report)
