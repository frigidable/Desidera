"""SBF07B targeted COLIBRI comparison; use in existing BK5N_SBF06E directory.
Download 48 physical SSPs (96 tables) from CMD3.8 with same IMF, photometry,
RGB eta, pulse resolution, zero extinction, differing COLIBRI prescription only.
Pilot, not final SFH fit. No TRGB. Original SBF06E/G data are read-only.
"""
import argparse,json,sys,time
from pathlib import Path
import numpy as np
import benchmark_bk5n_sbf06e as e

AGES=np.array([6.,8.,10.,12.]); MODELS={
 'PR16':('parsec_CAF09_v1.2S_NOV13',[-1.8,-1.6,-1.5,-1.4,-1.3,-1.0]),
 'S35':('parsec_CAF09_v1.2S_S35',[-1.4,-1.3,-1.0]),
 'S07':('parsec_CAF09_v1.2S_S07',[-1.4,-1.3,-1.0])}
SYSTEMS=('decam','hsc')

def validated(raw,model,sys,z):
    heads,rows=e.parse(raw,e.SYSTEMS[sys][1]);e.validate_grid(rows,AGES,[z],f'{model}/{sys}/{z}')
    header=' '.join(heads[:14]);
    if not ('PARSEC' in header and 'COLIBRI' in header and 'Kroupa' in header and 'unresolved binaries' in header):raise ValueError('Model or IMF header mismatch')
    # Exact COLIBRI choice is recorded in the request. Reject unexpected header;
    # allow whitespace/underscore differences, not a different prescription.
    import re
    normalized=re.sub(r'[^a-z0-9]','',header.lower())
    if model.lower() not in normalized:raise ValueError(f'Header does not identify {model}: {header[:500]}')
    if model=='PR16' and ('s37' in normalized or 's35' in normalized or 's07' in normalized):raise ValueError('Unexpected combined COLIBRI track header')
    if model in ('S35','S07') and ('s37' in normalized or 'pr16' in normalized or ('s07' if model=='S35' else 's35') in normalized):raise ValueError('Unexpected combined COLIBRI track header')
    phot=' '.join(h for h in heads if 'Photometric system:' in h).lower()
    if not any(x in phot for x in (('decam',) if sys=='decam' else ('hsc','hyper suprime'))):raise ValueError('Wrong photometric system')
    return heads,rows

def query_for(template,model,z,sys):
    return {**template,'track_colibri':MODELS[model][0], 'photsys_file':f'YBC_tab_mag_odfnew/tab_mag_{e.SYSTEMS[sys][0]}.dat', 'isoc_agelow':'6000000000','isoc_ageupp':'12000000001','isoc_dage':'2000000000','isoc_metlow':f'{z:.1f}','isoc_metupp':f'{z:.1f}','isoc_dmet':'0'}

def acquire(root,dest):
    import truststore;truststore.inject_into_ssl()
    import requests
    orig=root/'BK5N_CMD_grid';template=json.loads((orig/'decam_-1.7_-1.3_old.json').read_text(encoding='utf8'))['form']
    assert template['track_parsec']=='parsec_CAF09_v1.2S' and template['track_colibri']=='parsec_CAF09_v1.2S_S_LMC_08_web' and template['imf_file']=='tab_imf/imf_kroupa_orig.dat' and template['n_inTPC']=='10' and template['eta_reimers']=='0.2' and template['extinction_av']=='0'
    dest.mkdir(exist_ok=True,parents=True)
    with requests.Session() as sess:
        resp=sess.get(e.URL,timeout=60);resp.raise_for_status();_,opts=e.form_data(resp.text);e.dump(dest/'cmd_options.json',opts)
        for model,(value,zs) in MODELS.items():
            if value not in {v for v,l in opts['track_colibri']}:raise ValueError('Requested track absent: '+value)
            folder=dest/model;folder.mkdir(exist_ok=True)
            for sys in SYSTEMS:
                for z in zs:
                    query=query_for(template,model,z,sys);out=folder/f'{sys}_{z:+.1f}.txt';meta=out.with_suffix('.json')
                    if out.exists():
                        if not meta.exists():raise ValueError('Missing manifest: '+str(out))
                        raw=out.read_bytes();m=json.loads(meta.read_text());assert m['sha256']==e.sha(raw) and m['form']==query;_,rows=validated(raw,model,sys,z);print('CACHE',model,out.name,len(rows),flush=True);continue
                    raw,link=e.fetch_cmd(sess,query)
                    # Preserve response on validation failure for diagnosis, without marking cache valid.
                    pending=out.with_suffix('.pending.dat');pending.write_bytes(raw)
                    heads,rows=validated(raw,model,sys,z)
                    e.dump(meta,dict(sha256=e.sha(raw),form=query,output_url=link,header=heads[:14],actual_grid=sorted(rows)))
                    pending.replace(out);print('OK',model,out.name,len(rows),flush=True);time.sleep(1)

def analyze(root,dest,output):
    import benchmark_bk5n_sbf06e_native as n
    orig=root/'BK5N_CMD_grid';cache=root/'C3K' if (root/'C3K').is_dir() else orig/'C3K'
    ref=json.loads((root/'BK5N_SBF06E_native_results.json').read_text());rmap={(r['age'],r['MH']):r for r in ref['native']};h0,_=e.load_grid(orig,'hsc');d0,_=e.load_grid(orig,'decam');axes,grid,hashes=n.library(root/'bass-g.txt',root/'bass-r.txt',cache);assert hashes==ref['spectral_hashes']
    rows=[];sources={}
    for model,(_,zs) in MODELS.items():
        folder=dest/model
        for sys in SYSTEMS:
            for z in zs:
                path=folder/f'{sys}_{z:+.1f}.txt';raw=path.read_bytes();m=json.loads(path.with_suffix('.json').read_text());assert m['sha256']==e.sha(raw) and m['form']['track_colibri']==MODELS[model][0];validated(raw,model,sys,z);sources[str(path.relative_to(dest))]=e.sha(raw)
        h,_=e.load_grid(folder,'hsc');d,_=e.load_grid(folder,'decam');b=n.synth(folder,axes,grid);keys=e.expected_keys(AGES,zs);assert all(set(g)==keys for g in (h,d,b))
        for k in sorted(keys):
            assert len({g[k]['physical_hash'] for g in (h,d,b)})==1
            base=rmap[k];alt=b[k];r=dict(model=model,age=k[0],MH=k[1],baseline_flags=base['flags'],alternative_flags=alt['flags'],baseline_gap=d0[k]['gap'],alternative_gap=d[k]['gap'],baseline_TP_weight=d0[k]['tpagb_weight'],alternative_TP_weight=d[k]['tpagb_weight'],baseline_HSC=h0[k]['scenarios'],alternative_HSC=h[k]['scenarios'],baseline_BASS=base.get('scenarios'),alternative_BASS=alt.get('scenarios'),baseline_DECam=d0[k]['scenarios'],alternative_DECam=d[k]['scenarios'])
            rows.append(r)
        print(model,'SSP',len(keys),'TP present',sum('NO_TPAGB' not in d[k]['flags'] for k in keys),'strict native',sum(not b[k]['flags'] and not h[k]['flags'] for k in keys),flush=True)
    e.dump(output,dict(status='ALTERNATIVE_COLIBRI_PILOT_NOT_ADOPTED',science_adopted=False,sources=sources,spectral_hashes=hashes,rows=rows,limitations=['pilot only; same C3K caveats; no Johnson V; not full SFH test','NO_TPAGB is diagnostic, not proof of unphysical models','YBC HSC uses its own AGB atmospheres; BASS C3K flagged where special spectra needed']))
    print('Wrote',output)

def selftest(root):
    template=json.loads((root/'BK5N_CMD_grid'/'decam_-1.7_-1.3_old.json').read_text())['form'];q=query_for(template,'PR16',-1.4,'hsc');assert q['track_colibri']=='parsec_CAF09_v1.2S_NOV13' and q['imf_file']==template['imf_file'] and q['isoc_dmet']=='0';assert sum(len(z)*len(AGES) for _,z in MODELS.values())==48
    # Validate actual schema using archived CMD block reduced to the pilot ages, with synthetic track header change only.
    p=root/'BK5N_CMD_grid'/'decam_-1.7_-1.3_old.txt';text=p.read_text();lines=text.splitlines();head=[l for l in lines if l.startswith('#')];header=next(l for l in head if l.startswith('# Zini')); ix=header.lstrip('#').split();a=np.loadtxt(p);rows=a[(a[:,ix.index('MH')]==-1.4)&np.isin(np.round(10**(a[:,ix.index('logAge')]-9),3),AGES)];assert len(rows)>0
    from io import StringIO
    f=StringIO();np.savetxt(f,rows,fmt='%.12g');hh=[l for l in head[:14] if not l.startswith('# isochrones based')];hh.insert(1,'# isochrones based on PARSEC release v1.2S + COLIBRI PR16');raw=('\n'.join(hh)+'\n'+f.getvalue()).encode();_,r=validated(raw,'PR16','decam',-1.4);assert len(r)==4
    try:validated(raw,'S07','decam',-1.4)
    except ValueError:pass
    else:raise AssertionError('Wrong model header accepted')
    print('SBF07B local query/schema tests PASS (not a live download)',flush=True)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['selftest','download','analyze','run']);p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--dest',type=Path,default=Path('BK5N_CMD_SBF07B'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF07B_colibri_pilot.json'));a=p.parse_args();selftest(a.root)
    if a.mode in ('download','run'):acquire(a.root,a.dest)
    if a.mode in ('analyze','run'):analyze(a.root,a.dest,a.output)
