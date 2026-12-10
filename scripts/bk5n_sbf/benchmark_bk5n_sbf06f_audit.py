"""Offline audit of the downloaded BK5N SBF06E grid. Run beside SBF06E files.
No new photometry, no TRGB fit, no BASS synthesis. Diagnostic flagged grid is NOT valid calibration.
"""
import argparse, collections, json
from pathlib import Path
import numpy as np
import benchmark_bk5n_sbf06e as e

def main(root, output):
    p=root/'BK5N_CMD_grid'; obs=e.audit(root/'BK5N_SBF06C_native_BASS_pilot.json',root/'BK5N_SBF06D_moment_audit.json')
    gs={k:e.load_grid(p,k)[0] for k in e.SYSTEMS}; expected=e.expected_keys(np.r_[e.AGE,e.CTRL],e.MH)
    for g in gs.values(): assert set(g)==expected
    assert all(len({g[k]['physical_hash'] for g in gs.values()})==1 for k in expected)
    manifest={f.name:e.sha(f.read_bytes())==json.loads(f.with_suffix('.json').read_text(encoding='utf8'))['sha256'] for f in p.glob('*.txt')}; assert len(manifest)==18 and all(manifest.values())
    good=sorted(k for k in expected if not any(g[k]['flags'] for g in gs.values())); bad=sorted(expected-set(good)); scans={};bounds={}
    for ep in ('0.0','0.5','1.0'):
        for label,keys in [('strict',good),('all_diagnostic',sorted(expected))]:
            old=[k for k in keys if k[0]>=10]; intermediate=[k for k in keys if 6<=k[0]<10]; young=[k for k in keys if k[0]<4]
            for grp,second in [('intermediate',intermediate),('young_control',young)]:
                rows=[]
                for k in old:
                    for l in second:
                        a,b=({s:g[key]['scenarios'][ep] for s,g in gs.items()} for key in (k,l))
                        for f in (0,.1,.2,.3,.4,.5):
                            v1=a['v']['m1'][0]; v2=b['v']['m1'][0]
                            H,HM=e.csp(a['hsc']['m1'],a['hsc']['m2'],b['hsc']['m1'],b['hsc']['m2'],f,v1,v2)
                            _,D=e.csp(a['decam']['m1'],a['decam']['m2'],b['decam']['m1'],b['decam']['m2'],f,v1,v2)
                            gi=-2.5*np.log10(H[0]/H[1]); gr=D[0]-D[1]; ri=D[1]-HM[1]
                            rows.append([*k,*l,f,gi,gr,ri,D[1],HM[1],10**(.2*(obs['BASS_r_m0_median']-D[1]-25)),10**(.2*(obs['HSC_i_m0']-HM[1]-25))])
                r=np.array(rows); c=r[abs(r[:,5]-.81)<=.04]
                def ranges(q): return np.stack((q[:,5:].min(0),q[:,5:].max(0)),axis=1) if len(q) else None
                match=(c[:,6]>=min(obs['BASS_gr_fluctuation_color0']))&(c[:,6]<=max(obs['BASS_gr_fluctuation_color0']))&(c[:,7]>=min(obs['ri_range']))&(c[:,7]<=max(obs['ri_range']))
                scans[f'{ep}_{label}_{grp}']=dict(n=len(r),color_pass=len(c),nonzero_second_color_pass=int(sum(c[:,4]>0)),fraction_0p2_0p4_color_pass=int(sum((c[:,4]>=.2)&(c[:,4]<=.4))),joint_color_pass=int(sum(match)),ranges_all=ranges(r),ranges_color_pass=ranges(c),best_color_pass=c[np.argmin((c[:,6]-np.mean(obs['BASS_gr_fluctuation_color0']))**2+(c[:,7]-obs['ri_median'])**2)] if len(c) else None)
        for label,keys in [('strict_6_13',[k for k in good if k[0]>=6]),('strict_all',good)]:
            M=np.array([gs['decam'][k]['scenarios'][ep]['M'] for k in keys]);bounds[f'{ep}_{label}']=dict(Mmin=M.min(0),Mmax=M.max(0),arbitrary_nonnegative_mix_gr_upper=float(M[:,0].max()-M[:,1].min()))
    e.dump(output,dict(status='PROXY_CLOSURE_FAIL_NATIVE_PENDING',manifest=manifest,n_cells=len(expected),good=len(good),flagged=[dict(age=k[0],MH=k[1],flags=gs['hsc'][k]['flags'],gap=gs['hsc'][k]['gap']) for k in bad],physical_node_match=True,columns=['old_age','old_MH','second_age','second_MH','V_light_fraction','HSC_gi','proxy_gr','proxy_ri','DECam_Mr','HSC_Mi','proxy_Dr_median','HSC_Di'],range_columns=['HSC_gi','proxy_gr','proxy_ri','DECam_Mr','HSC_Mi','proxy_Dr_median','HSC_Di'],scans=scans,bounds=bounds,obs=obs,warning='DECam proxy only; all_diagnostic includes invalid TPAGB/IMF grids and cannot calibrate distances. Endpoint scenarios not posterior. No adopted distance.'))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF06F_audit.json'));a=p.parse_args();main(a.root,a.output)
