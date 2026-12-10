"""Offline audit of rejected SBF07B control requests. Does not modify grids."""
import argparse,json,re,io
from pathlib import Path
import numpy as np
import benchmark_bk5n_sbf06e as e

def arrays(raw):
    t=raw.decode('utf8'); names=next(l.lstrip('#').split() for l in t.splitlines() if re.match(r'^#\s*Zini\s+MH\s+logAge\s',l))
    x=np.loadtxt(io.StringIO(t),ndmin=2); ix={v:i for i,v in enumerate(names)}
    groups={}
    for mh,age in np.unique(x[:,[ix['MH'],ix['logAge']]],axis=0):
        groups[(round(float(10**(age-9)),3),round(float(mh),3))]=x[(x[:,ix['MH']]==mh)&(x[:,ix['logAge']]==age)]
    return ix,groups

def compare(old,new,system):
    ia,a=arrays(old); ib,b=arrays(new); _,ma=e.parse(old,e.SYSTEMS[system][1]); _,mb=e.parse(new,e.SYSTEMS[system][1]); out=[]
    for k in sorted(b):
        if k not in a: out.append({'key':k,'error':'missing reference key'});continue
        x,y=a[k],b[k]; r={'key':k,'nodes':[len(x),len(y)],'physical_hash_equal':ma[k]['physical_hash']==mb[k]['physical_hash'],'phase_counts':[ {str(int(p)):int(np.sum(t[:,j['label']]==p)) for p in np.unique(t[:,j['label']])} for t,j in ((x,ia),(y,ib))], 'flags':[ma[k]['flags'],mb[k]['flags']], 'gap':[ma[k]['gap'],mb[k]['gap']], 'delta_M':{}, 'delta_m1_relative':{}, 'delta_m2_relative':{}}
        for s,u in ma[k]['scenarios'].items():
            v=mb[k]['scenarios'][s];r['delta_M'][s]=v['M']-u['M'];r['delta_m1_relative'][s]=(v['m1']-u['m1'])/u['m1'];r['delta_m2_relative'][s]=(v['m2']-u['m2'])/u['m2']
        r['Zini_values']=[np.unique(t[:,j['Zini']]) for t,j in ((x,ia),(y,ib))]
        if len(x)==len(y) and np.array_equal(x[:,ia['label']],y[:,ib['label']]):
            r['aligned_column_diff']={}
            for c in ['Mini','int_IMF','logL','logTe','logg','Mass',*e.SYSTEMS[system][1]]:
                d=y[:,ib[c]]-x[:,ia[c]];r['aligned_column_diff'][c]={'n_changed':int(np.count_nonzero(d)),'max_abs':float(np.max(np.abs(d)))}
        else:r['aligned_column_diff']=None
        out.append(r)
    return out

def run(root):
    grid=root/'BK5N_CMD_grid'; diag=root/'BK5N_CMD_SBF07B'/'diagnostics'; report={'status':'DIAGNOSTIC_ONLY_NO_ACCEPTANCE','controls':{}}
    for s in ('decam','hsc'):
        for z,chunk in [(-1.8,'-2.2_-1.8'),(-1.4,'-1.7_-1.3')]:
            stem=diag/f'control_{s}_{z:+.1f}'.replace('.','p'); raw=stem.with_suffix('.response.dat'); req=stem.with_suffix('.request.json'); old=grid/f'{s}_{chunk}_old.txt'; meta=old.with_suffix('.json'); key=f'{s}/{z}'
            if not raw.exists() or not req.exists():report['controls'][key]={'error':'missing response or request'};continue
            a=json.loads(meta.read_text(encoding='utf8'))['form'];b=json.loads(req.read_text(encoding='utf8')); r={'request_diff':{k:[a.get(k),b.get(k)] for k in sorted(a.keys()|b.keys()) if a.get(k)!=b.get(k)},'sha256':[e.sha(old.read_bytes()),e.sha(raw.read_bytes())]}
            try:r['rows']=compare(old.read_bytes(),raw.read_bytes(),s)
            except Exception as exc:r['error']=str(exc)
            report['controls'][key]=r
            print(key, 'request differences:', list(r['request_diff']))
            for t in r.get('rows',[]):print(' ',t['key'], 'nodes',t.get('nodes'),'dM',t.get('delta_M',{}).get('0.0'),'hash match',t.get('physical_hash_equal'))
    e.dump(root/'BK5N_SBF07B_control_audit.json',report)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path('.'));a=p.parse_args();run(a.root)
