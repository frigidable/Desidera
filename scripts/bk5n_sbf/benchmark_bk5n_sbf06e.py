"""BK5N SBF06E: observed colors, CMD acquisition, and HSC/DECam/V CSP grid.
Requires numpy; download additionally requests and beautifulsoup4. No TRGB fit.
The CMD branch uses native HSC and DECam/YBC, NOT BASS. The BASS comparison
is deliberately labelled a proxy until native stellar spectra are synthesized.
"""
import argparse, gzip, hashlib, io, json, re, time
from pathlib import Path
from urllib.parse import urljoin, urlparse
import numpy as np

URL='https://stev.oapd.inaf.it/cgi-bin/cmd_3.8'
SYSTEMS={'hsc':('hsc',('gmag','imag')),'decam':('decam',('gmag','rmag','imag')),'v':('ubvrijhk',('Vmag',))}
AGE=np.arange(6,13.01,.5); CTRL=np.arange(2,3.01,.5); MH=np.round(np.arange(-2.2,-.79,.1),1)

# CMD 3.8 returned -2.192 for the requested lower endpoint -2.200.
# Keep the server's actual MH in parse(), load_grid(), and native synthesis.
# This explicit exception is used only for coverage validation.
CMD_MH_MAP={-2.2:-2.192}

def expected_keys(ages,metallicities):
    return {(round(float(a),3),CMD_MH_MAP.get(round(float(z),3),round(float(z),3)))
            for a in ages for z in metallicities}

def validate_grid(rows,ages,metallicities,context):
    expected=expected_keys(ages,metallicities)
    actual=set(rows)
    if actual!=expected:
        raise ValueError(f'Grid mismatch {context}: missing={sorted(expected-actual)}; unexpected={sorted(actual-expected)}')
    return [{'requested_MH':round(float(z),3),'actual_MH':CMD_MH_MAP.get(round(float(z),3),round(float(z),3))} for z in metallicities]

def dump(path,obj):
    def default(x):
        if isinstance(x,np.ndarray):return x.tolist()
        if isinstance(x,np.generic):return x.item()
        raise TypeError(type(x))
    path.write_text(json.dumps(obj,indent=2,default=default,allow_nan=False),encoding='utf8')

def sha(b):return hashlib.sha256(b).hexdigest()

def audit(pilot,old):
    p=json.loads(pilot.read_text(encoding='utf8')); d=json.loads(old.read_text(encoding='utf8'))
    r=next(x for x in p['rows'] if x['MH']==-1.6)
    D=np.array(r['distance_scenarios_Mpc']); mr=r['M'][1]+25+5*np.log10(D)
    h=d['pilot_audit']['HSC_reference']; mi=h['mi_extinction_corrected']
    ratio=np.array(d['pilot_audit']['observed_ratio']); ext=np.array(p['extinction_gr']); gr=-2.5*np.log10(ratio)-ext[0]+ext[1]
    dec=next(x for x in d['archive_js_results']['rows'] if x['MH']==-1.6)
    M=np.array(dec['M_gr_i']); ri=mr-mi
    # Ratio of intrinsic fluctuation luminosities. No distance fitted.
    # Bounds on g/i use the envelope (not paired scenarios).
    gi=np.array([gr.min()+ri.min(),gr.max()+ri.max()]); gi0=M[0]-M[2]
    return dict(status='OBSERVABLE_CLOSURE_ONLY',science_adopted=False,
        input_sha256={pilot.name:sha(pilot.read_bytes()),old.name:sha(old.read_bytes())},
        HSC_i_m0=mi,BASS_r_m0=mr,BASS_r_m0_median=np.median(mr),
        BASS_r_minus_HSC_i=ri,ri_median=np.median(ri),ri_range=[ri.min(),ri.max()],
        BASS_gr_fluctuation_color0=gr,gi_envelope_unpaired=gi,
        DECam_proxy_colors=[M[0]-M[1],M[1]-M[2],gi0],
        gi_ratio_observed_over_proxy=10**(-.4*(gi[::-1]-gi0)),
        required_Mi_if_r_pilot_calibration=r['M'][1]-ri,
        note='HSC apparent SBF reconstructed from published M and adopted TRGB; no TRGB likelihood. Cross-instrument colors assume comparable populations/apertures. Scenario envelope not confidence interval. DECam is not BASS/HSC.')

def parse(data,bands):
    txt=data.decode('utf8'); heads=[l for l in txt.splitlines() if l.startswith('#')]
    hs=[l for l in heads if re.match(r'^#\s*Zini\s+MH\s+logAge\s',l)]
    if not hs:raise ValueError('Missing CMD column header')
    names=hs[0].lstrip('#').split()
    if any(h.lstrip('#').split()!=names for h in hs):raise ValueError('Mixed column headers')
    ix={k:names.index(k) for k in ('MH','logAge','Mini','int_IMF','logL','label',*bands)}
    a=np.loadtxt(io.StringIO(txt),ndmin=2)
    if a.shape[1]!=len(names):raise ValueError('Column mismatch')
    out={}
    for mh,age in np.unique(a[:,[ix['MH'],ix['logAge']]],axis=0):
        x=a[(a[:,ix['MH']]==mh)&(a[:,ix['logAge']]==age)]
        dm=np.diff(x[:,ix['Mini']]); di=np.diff(x[:,ix['int_IMF']]); live=x[:,ix['logL']]>-9
        if np.any(dm< -1e-9) or np.any(di<0):raise ValueError('Nonmonotonic IMF/mass')
        ok=live[:-1]&live[1:]; q=np.where(ok,di,0.); w=(np.r_[q,0]+np.r_[0,q])/2
        keep=w>0; mag=x[:,[ix[b] for b in bands]]; phase=x[:,ix['label']].astype(int)
        flags=[]
        if not keep.any():raise ValueError('No live weighted stars')
        if not np.isfinite(mag[keep]).all() or np.any(np.abs(mag[keep])>60):raise ValueError('Invalid magnitudes')
        if not np.any(keep&(phase==8)):flags.append('NO_TPAGB')
        gap=di[~ok].sum()
        if gap>1e-3:flags.append('LARGE_IMF_GAP')
        f=10**(-.4*mag[keep]); s=w[keep]@f; v=(f.T*w[keep])@f
        # Endpoint sensitivity: only small final gap, never extrapolate across a large mass interval.
        scenarios={}
        for e in (0.,.5,1.):
            S=s.copy(); Q=v.copy()
            if e and gap<=1e-3 and len(x)>1 and live[-2] and not live[-1]:
                ff=10**(-.4*mag[-2]); S+=e*di[-1]*ff; Q+=e*di[-1]*np.outer(ff,ff)
            scenarios[str(e)]={'m1':S,'m2':Q,'M':-2.5*np.log10(np.diag(Q)/S)}
        key=(round(float(10**(age-9)),3),round(float(mh),3))
        if key in out:raise ValueError('Duplicate age/MH key')
        out[key]={'flags':flags,'gap':gap,'scenarios':scenarios,'n':len(x),'tpagb_weight':w[phase==8].sum(),'physical_hash':sha(np.ascontiguousarray(x[:,[ix[k] for k in ('Mini','int_IMF','logL','label')]],dtype='<f8').tobytes())}
    return heads,out

def load_grid(path,system):
    bands=SYSTEMS[system][1]; result={}; sources=[]
    for f in sorted(path.glob(system+'_*.txt')):
        raw=f.read_bytes(); heads,rows=parse(raw,bands)
        if any(k in result for k in rows):raise ValueError('Duplicate age/MH across files')
        if not any('PARSEC' in h and 'COLIBRI' in h for h in heads):raise ValueError('Wrong evolution tracks '+str(f))
        phot=' '.join(h for h in heads if 'Photometric system:' in h).lower()
        valid={'hsc':('hsc','hyper suprime'),'decam':('decam',),'v':('ubv','johnson','bessell')}[system]
        if not any(v in phot for v in valid):raise ValueError('Photometric system mismatch '+str(f)+': '+phot)
        result.update(rows);sources.append({'file':f.name,'sha256':sha(raw),'n':len(rows),'metadata':heads[:14]})
    return result,sources

def form_data(html):
    from bs4 import BeautifulSoup
    soup=BeautifulSoup(html,'html.parser'); forms=soup.find_all('form')
    form=next((f for f in forms if f.find(attrs={'name':'track_parsec'})),None)
    if form is None:raise RuntimeError('CMD input form not found')
    defaults={}; choices={}
    for el in form.select('input[name],select[name]'):
        n=el['name']
        if el.name=='select':
            ops=el.find_all('option'); choices[n]=[(o.get('value',o.get_text(strip=True)),o.get_text(' ',strip=True)) for o in ops]
            sel=next((o for o in ops if o.has_attr('selected')),ops[0]);defaults[n]=sel.get('value',sel.get_text(strip=True))
        elif el.get('type')=='radio':
            choices.setdefault(n,[]).append((el.get('value',''),' '.join(el.parent.stripped_strings)))
            if el.has_attr('checked'):defaults[n]=el.get('value','')
        elif el.get('type') not in ('submit','reset','button','file','checkbox'):defaults[n]=el.get('value','')
        elif el.get('type')=='checkbox' and el.has_attr('checked'):defaults[n]=el.get('value','1')
    return defaults,choices

def select_value(choices,name,predicate):
    vals=[v for v,label in choices.get(name,[]) if predicate(v,label)]
    if len(vals)!=1:raise RuntimeError(f'Ambiguous or absent option {name}: {vals}; available {choices.get(name)}')
    return vals[0]

def fetch_cmd(sess,args):
    from bs4 import BeautifulSoup
    res=sess.post(URL,data=args,timeout=240);res.raise_for_status()
    soup=BeautifulSoup(res.text,'html.parser')
    links=[urljoin(res.url,a['href']) for a in soup.select('a[href]') if re.search(r'output\d+[^/]*\.dat(?:\.gz)?$',a['href'])]
    if not links:raise RuntimeError('CMD no output: '+soup.get_text(' ',strip=True)[:1000])
    link=links[0]
    if urlparse(link).scheme!='https' or urlparse(link).hostname!=urlparse(URL).hostname:raise RuntimeError('Unexpected output URL: '+link)
    rr=sess.get(link,timeout=120);rr.raise_for_status();raw=rr.content
    if raw.startswith(b'\x1f\x8b'):raw=gzip.decompress(raw)
    return raw,link

def get_complete_block(fetch,args,bands,ages,chunk,context):
    """Keep actual MH; retry missing complete metallicity columns separately.
    Small padding avoids decimal stepping dropping an inclusive endpoint.
    Do not interpolate, accept missing cells or change physical model settings.
    """
    expected=expected_keys(ages,chunk)
    parts=[]; present=set()
    def collect(query,allowed):
        raw,link=fetch(query); heads,rows=parse(raw,bands)
        if not any('Kroupa' in h and 'unresolved binaries' in h for h in heads):raise ValueError('IMF header does not match pilot')
        if not set(rows)<=allowed or present.intersection(rows):raise ValueError(f'Unexpected or duplicate grid cells {context}: {sorted(set(rows)-allowed)}')
        parts.append((raw,{'form':query,'output_url':link,'sha256':sha(raw),'actual_grid':sorted(rows)}));present.update(rows)
    query={**args,'isoc_metupp':f'{float(chunk[-1])+0.00001:.5f}'}
    collect(query,expected)
    for z in chunk:
        column=expected_keys(ages,[z]); absent=column-present
        if not absent:continue
        if absent!=column:raise ValueError(f'Incomplete age column {context}: {sorted(absent)}')
        print(f'RETRY {context}: missing metallicity {z:+.1f}; requesting individually',flush=True)
        query={**args,'isoc_metlow':f'{z:.1f}','isoc_metupp':f'{z:.1f}','isoc_dmet':'0'}
        collect(query,column)
    raw=b'\n'.join(part.rstrip(b'\r\n') for part,_ in parts)+b'\n' if len(parts)>1 else parts[0][0]
    heads,rows=parse(raw,bands); mapping=validate_grid(rows,ages,chunk,context)
    return raw,heads,rows,mapping,parts

def acquire(path):
    import requests
    from bs4 import BeautifulSoup
    path.mkdir(parents=True,exist_ok=True); sess=requests.Session()
    res=sess.get(URL,timeout=60);res.raise_for_status(); base,opts=form_data(res.text)
    dump(path/'cmd_form_options.json',opts)
    # Select explicit legacy PARSEC and latest matching COLIBRI S37/S35/PR16, never silently substitute an IMF.
    tr=select_value(opts,'track_parsec',lambda v,l:v=='parsec_CAF09_v1.2S')
    col=select_value(opts,'track_colibri',lambda v,l: v=='parsec_CAF09_v1.2S_S_LMC_08_web' or ('S_37' in l and 'S_35' in l and 'PR16' in l))
    imf=select_value(opts,'imf_file',lambda v,l:v=='tab_imf/imf_kroupa_orig.dat' and 'unresolved binaries' in l.lower())
    config=dict(track_parsec=tr,track_colibri=col,track_postagb='no',eta_reimers='0.2',n_inTPC='10',imf_file=imf,extinction_av='0',output_kind='0',output_evstage='1',isoc_isagelog='0',isoc_ismetlog='1',submit_form='Submit')
    for sys,(nick,bands) in SYSTEMS.items():
        pv=select_value(opts,'photsys_file',lambda v,l: v.lower().endswith('/tab_mag_'+nick+'.dat'))
        for chunk in np.array_split(MH,3):
            for tag,ages in [('old',AGE),('young_control',CTRL)]:
                out=path/f'{sys}_{chunk[0]:+.1f}_{chunk[-1]:+.1f}_{tag}.txt'
                if out.exists():
                    meta=out.with_suffix('.json')
                    raw=out.read_bytes()
                    if not meta.exists() or json.loads(meta.read_text(encoding='utf8'))['sha256']!=sha(raw):raise RuntimeError('Existing cache lacks valid manifest: '+str(out))
                    heads,rows=parse(raw,bands)
                    validate_grid(rows,ages,chunk,out.name)
                    if not any('Kroupa' in h and 'unresolved binaries' in h for h in heads):raise ValueError('IMF header does not match pilot')
                    print('CACHE',out.name,len(rows),flush=True)
                    continue
                args={**base,**config,'photsys_file':pv,'isoc_agelow':str(ages[0]*1e9),'isoc_ageupp':str(ages[-1]*1e9),'isoc_dage':'5e8','isoc_metlow':str(chunk[0]),'isoc_metupp':str(chunk[-1]),'isoc_dmet':'0.1'}
                raw,heads,rows,mapping,parts=get_complete_block(lambda query:fetch_cmd(sess,query),args,bands,ages,chunk,out.name)
                provenance=[]
                for i,(original,record) in enumerate(parts):
                    record=dict(record)
                    if len(parts)>1:
                        # Keep original server responses outside the *.txt glob used by analysis.
                        part=out.with_suffix(f'.part{i+1}.dat');part.write_bytes(original);record['raw_file']=part.name
                    provenance.append(record)
                out.write_bytes(raw);dump(out.with_suffix('.json'),{'sha256':sha(raw),'form':provenance[0]['form'],'output_url':provenance[0]['output_url'],'header':heads[:14],'metallicity_mapping':mapping,'actual_grid':sorted(rows),'requests':provenance})
                print(out.name,len(rows),flush=True);time.sleep(1)

def csp(s1,q1,s2,q2,frac,v1,v2):
    # Coefficients chosen to enforce V-light fraction exactly; normalization cancels.
    a=(1-frac)/v1;b=frac/v2
    s=a*s1+b*s2;q=a*q1+b*q2
    return s,-2.5*np.log10(np.diag(q)/s)

def analyze(path,output,obs):
    grids={};sources={}
    for name in SYSTEMS:grids[name],sources[name]=load_grid(path,name)
    expected=expected_keys(np.r_[AGE,CTRL],MH)
    common=set.intersection(*(set(g) for g in grids.values()));good=sorted(k for k in common if not any(grids[s][k]['flags'] for s in grids) and len({grids[s][k]['physical_hash'] for s in grids})==1)
    missing={s:sorted(expected-set(g)) for s,g in grids.items()}; bad=sorted(common-set(good))
    if not good:raise RuntimeError('No unflagged matched SSPs')
    if any(missing.values()) or any(set(g)-expected for g in grids.values()):
        raise RuntimeError(f'Incomplete or unexpected grid: missing={missing}; unexpected={ {s:sorted(set(g)-expected) for s,g in grids.items()} }')
    # Do not assume equal mass-normalization of distinct photometric tables: same CMD setup and IMF must be verified.
    # Pair old (10-13 Gyr) with intermediate (6-<10 Gyr); separate 2-3 Gyr control.
    old=[k for k in good if 10<=k[0]<=13]; inter=[k for k in good if 6<=k[0]<10 or 2<=k[0]<=3]
    counters={}; best=[]
    for endpoint in ('0.0','0.5','1.0'):
        for group in ('intermediate','young_control'):
            best_group=[]; n=0;ncolor=0; nproxy=0
            for k in old:
                for l in inter:
                    if (l[0]<4)!=(group=='young_control'):continue
                    a={s:grids[s][k]['scenarios'][endpoint] for s in grids}; b={s:grids[s][l]['scenarios'][endpoint] for s in grids}
                    for f in (.0,.1,.2,.3,.4,.5):
                        v1=a['v']['m1'][0];v2=b['v']['m1'][0]
                        # Approximate check on cross-table isochrone sampling, not a proof of identity.
                        h,hm=csp(a['hsc']['m1'],a['hsc']['m2'],b['hsc']['m1'],b['hsc']['m2'],f,v1,v2)
                        _,dm=csp(a['decam']['m1'],a['decam']['m2'],b['decam']['m1'],b['decam']['m2'],f,v1,v2)
                        gi=-2.5*np.log10(h[0]/h[1]); gr=dm[0]-dm[1]; ri=dm[1]-hm[1]; n+=1
                        if abs(gi-.81)>.04:continue
                        ncolor+=1; score=(gr-np.mean(obs['BASS_gr_fluctuation_color0']))**2+(ri-obs['ri_median'])**2
                        if min(obs['BASS_gr_fluctuation_color0'])<=gr<=max(obs['BASS_gr_fluctuation_color0']) and min(obs['ri_range'])<=ri<=max(obs['ri_range']):nproxy+=1
                        if len(best_group)<10 or score<best_group[-1]['proxy_score']:
                            best_group.append(dict(old=k,second=l,V_light_fraction=f,HSC_gi=gi,HSC_Mi=hm[1],DECam_Mgr=dm[:2],proxy_gr=gr,proxy_ri=ri,proxy_score=score))
                            best_group=sorted(best_group,key=lambda x:x['proxy_score'])[:10]
            counters[endpoint+'_'+group]={'tried':n,'HSC_color_within_0p04':ncolor,'proxy_color_envelope_matches':nproxy};best.extend(dict(endpoint=endpoint,group=group,**x) for x in best_group)
    dump(output,dict(status='PROXY_GRID_ONLY_NO_DISTANCE_ADOPTED',sources=sources,metallicity_mapping=CMD_MH_MAP,missing=missing,flagged=bad,good=len(good),counts=counters,closest_proxy_models=best,warning='DECam g,r are proxies, not BASS. Color envelope is not a statistical likelihood. V fraction assumes identical IMF normalization across tables. No TRGB fit.'))

def selftest():
    b=b'# Zini MH logAge Mini int_IMF logL label gmag imag\n0.001 -1.6 10 0.1 0 1 3 0 -1\n0.001 -1.6 10 0.2 1 2 8 0 -1\n0.001 -1.6 10 0.3 1.00001 -9.999 9 99 99\n'
    _,x=parse(b,('gmag','imag')); r=x[(10.,-1.6)];np.testing.assert_allclose(r['scenarios']['0.0']['M'],[0,-1]);assert not r['flags']
    s=np.array([1.,2.]);q=np.outer(s,s); S,M=csp(s,q,2*s,2*q,.3,1,2);np.testing.assert_allclose(S,s);np.testing.assert_allclose(M,-2.5*np.log10(s))
    chunk=MH[:5]
    got={(float(age),float(z)) for age in AGE for z in (-2.192,-2.1,-2.0,-1.9,-1.8)}
    assert len(got)==75
    validate_grid(got,AGE,chunk,'observed CMD endpoint regression')
    for wrong in (got-{(6.,-2.192)}, (got-{(6.,-2.192)})|{(6.,-2.18)}):
        try:validate_grid(wrong,AGE,chunk,'invalid grid regression')
        except ValueError:pass
        else:raise AssertionError('Invalid grid accepted')
    assert len(expected_keys(np.r_[AGE,CTRL],MH))==270
    # Mock the actual missing -0.8 column with all 15 ages; then recover it.
    def mock_raw(ages,zs):
        lines=['# IMF: Kroupa corrected for unresolved binaries','# Zini MH logAge Mini int_IMF logL label gmag imag']
        for z in zs:
            for a in ages:
                age=np.log10(a*1e9)
                for m,w,L,phase in [(0.1,0,1,3),(0.2,1,2,8),(0.3,1.00001,-9.999,9)]:
                    lines.append(f'0.001 {z} {age:.8f} {m} {w} {L} {phase} 0 -1')
        return ('\n'.join(lines)+'\n').encode()
    calls=[]
    def fake(query):
        calls.append(query)
        zs=MH[-5:-1] if len(calls)==1 else [-0.8]
        return mock_raw(AGE,zs),'https://stev.oapd.inaf.it/tmp/output1.dat'
    raw,heads,rows,mapping,parts=get_complete_block(fake,{'isoc_metlow':'-1.2','isoc_metupp':'-0.8','isoc_dmet':'0.1'},('gmag','imag'),AGE,MH[-5:],'missing upper endpoint test')
    assert len(rows)==75 and len(parts)==2 and calls[0]['isoc_metupp']=='-0.79999' and calls[1]['isoc_dmet']=='0' and calls[1]['isoc_metlow']=='-0.8'
    # A complete padded block requires no additional request.
    raw,heads,rows,mapping,parts=get_complete_block(lambda q:(mock_raw(AGE,MH[-5:]),'mock'),{},('gmag','imag'),AGE,MH[-5:],'complete block test')
    assert len(rows)==75 and len(parts)==1
    # A missing age is not silently repaired or accepted.
    try:get_complete_block(lambda q:(mock_raw(AGE[:-1],MH[-5:]),'mock'),{},('gmag','imag'),AGE,MH[-5:],'missing age test')
    except ValueError:pass
    else:raise AssertionError('Incomplete age accepted')
    print('Synthetic tests PASS (CMD metallicity mapping and missing upper endpoint recovery)')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('mode',choices=['audit','download','analyze','selftest']);p.add_argument('--pilot',type=Path,default=Path('BK5N_SBF06C_native_BASS_pilot.json'));p.add_argument('--previous',type=Path,default=Path('BK5N_SBF06D_moment_audit.json'));p.add_argument('--grid',type=Path,default=Path('BK5N_CMD_grid'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF06E_results.json'));a=p.parse_args();selftest()
    if a.mode=='audit':dump(a.output,audit(a.pilot,a.previous))
    elif a.mode=='download':acquire(a.grid)
    elif a.mode=='analyze':analyze(a.grid,a.output,audit(a.pilot,a.previous))
