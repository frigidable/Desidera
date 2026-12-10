"""Offline phase audit of SBF06G, no distance fit. Requires the original E/G archives
unpacked together (see SBF06G). All stress tests are counterfactual, not calibrations."""
import argparse, json, sys, io, hashlib
from pathlib import Path
import numpy as np

def summary(a):
    a=np.asarray(a);return [float(a.min()),float(np.median(a)),float(a.max())]

def main(root,output):
    root=root.resolve();sys.path.insert(0,str(root))
    import benchmark_bk5n_sbf06e as e
    import benchmark_bk5n_sbf06e_native as n
    p=root/'BK5N_CMD_grid';cache=root/'C3K' if (root/'C3K').exists() else p/'C3K'
    ref=json.loads((root/'BK5N_SBF06E_native_results.json').read_text());rmap={(r['age'],r['MH']):r for r in ref['native']}
    axes,grid,hashes=n.library(root/'bass-g.txt',root/'bass-r.txt',cache)
    assert hashes==ref['spectral_hashes']
    obs=e.audit(root/'BK5N_SBF06C_native_BASS_pilot.json',root/'BK5N_SBF06D_moment_audit.json');target=min(obs['BASS_gr_fluctuation_color0']);R=10**(.4*target)
    out=[]; sources={}
    for path in sorted(p.glob('decam_*.txt')):
        raw=path.read_bytes();sources[path.name]=e.sha(raw);assert sources[path.name]==json.loads(path.with_suffix('.json').read_text())['sha256']
        text=raw.decode();names=next(l for l in text.splitlines() if l.startswith('# Zini')).lstrip('#').split();idx={v:names.index(v) for v in names}; a=np.loadtxt(io.StringIO(text))
        for z,age in np.unique(a[:,[idx['MH'],idx['logAge']]],axis=0):
            x=a[(a[:,idx['MH']]==z)&(a[:,idx['logAge']]==age)];k=(round(float(10**(age-9)),3),round(float(z),3));refrow=rmap[k]; live=x[:,idx['logL']]>-9;delta=np.diff(x[:,idx['int_IMF']]);ok=live[:-1]&live[1:];d=np.where(ok,delta,0);w=(np.r_[d,0]+np.r_[0,d])/2;keep=w>0;xx=x[keep];ww=w[keep];ph=xx[:,idx['label']].astype(int)
            f,bad=n.interp(axes,grid,xx[:,[idx['MH'],idx['logg'],idx['logTe']]]);assert not bad.any();f*=10**xx[:,idx['logL'],None]
            s=ww@f;q=(f.T*ww)@f;np.testing.assert_allclose(s,refrow['scenarios']['0.0']['m1'],rtol=1e-11);np.testing.assert_allclose(q,refrow['scenarios']['0.0']['m2'],rtol=1e-11)
            def moments(mask):
                v=f[mask];weight=ww[mask];return weight@v,(v.T*weight)@v
            phases={}
            for label in sorted(set(ph)):
                mask=ph==label;S,Q=moments(mask);phases[str(label)]=dict(n=int(mask.sum()),N_per_initial_mass=ww[mask].sum(),m1=S,m2=Q,first_fraction=S/s,second_fraction=np.diag(Q)/np.diag(q))
            A=np.isin(ph,[7,8]);T=ph==8;rgb=ph==3
            def stress(mask):
                S,Q=moments(mask);other_s=s-S;other_q=q-Q
                # zero g flux of selected phase, holding all r fluxes fixed
                Lg=other_q[0,0]/other_s[0];Lr=q[1,1]/s[1];color=2.5*np.log10(Lr/Lg)
                # Minimize Lg(x)=(c+a*x^2)/(d+b*x) for 0<=x<=1.
                a,b,c,d=Q[0,0],S[0],other_q[0,0],other_s[0]
                xopt=float(np.clip(c*b/(a*d+np.sqrt((a*d)**2+a*b*b*c)),0,1)) if a>0 and b>0 else 0.
                max_color=2.5*np.log10(Lr/((c+a*xopt*xopt)/(d+b*xopt)))
                # hold all g fixed; multiply r stellar fluxes of phase by x; solve exact quadratic
                required=R*q[0,0]/s[0]
                # a*x^2-b*x+c=0
                aa=Q[1,1];bb=required*S[1];cc=other_q[1,1]-required*other_s[1]
                roots=np.roots([aa,-bb,cc]) if aa>0 else []
                good=[float(t.real) for t in roots if abs(t.imag)<1e-10 and t.real>=1]
                scale=min(good) if good else None
                return dict(first_fraction=S/s,second_fraction=np.diag(Q)/np.diag(q),color_if_g_phase_dark=color,max_color_uniform_g_dimming=max_color,optimal_g_flux_factor=xopt,r_flux_factor_at_fixed_g=scale,r_mag_shift=None if scale is None else -2.5*np.log10(scale))
            i=np.flatnonzero(live)[-1];out.append(dict(age=k[0],MH=k[1],Zini=x[0,idx['Zini']],flags=refrow['flags'],n_tp=int(T.sum()),gap=delta[~ok].sum(),last_live_Mini=x[i,idx['Mini']],last_live_mass=x[i,idx['Mass']],last_live_label=int(x[i,idx['label']]),last_live_logL=x[i,idx['logL']],last_row_Mini=x[-1,idx['Mini']],last_row_mass=x[-1,idx['Mass']],last_row_label=int(x[-1,idx['label']]),phases=phases,stress={'RGB':stress(rgb),'TPAGB':stress(T),'ALL_AGB':stress(A)},M=-2.5*np.log10(np.diag(q)/s)))
    assert len(out)==270
    strict=[r for r in out if not r['flags'] and r['age']>=6];assert len(strict)==105
    summaries={}
    for ph in ('RGB','TPAGB','ALL_AGB'):
        rows=[r['stress'][ph] for r in strict];summaries[ph]={f'{q}_{b}':summary([r[q][i] for r in rows]) for q in ('first_fraction','second_fraction') for i,b in enumerate('gr')};summaries[ph].update({q:summary([r[q] for r in rows if r[q] is not None]) for q in ('color_if_g_phase_dark','max_color_uniform_g_dimming','optimal_g_flux_factor','r_flux_factor_at_fixed_g','r_mag_shift')})
    gap=[r for r in out if 'NO_TPAGB' in r['flags']];good=[r for r in out if 'NO_TPAGB' not in r['flags']]
    gaps={name:{q:summary([r[q] for r in rr]) for q in ('gap','last_live_Mini','last_row_Mini','last_live_mass','last_live_logL','Zini')} for name,rr in [('missing_TPAGB',gap),('present_TPAGB',good)]}
    e.dump(output,dict(status='PHASE_AUDIT_CONDITIONAL_NOT_ADOPTED',science_adopted=False,source_sha256=sources,spectral_hashes=hashes,target_gr=target,strict_old_n=len(strict),phase_summary=summaries,gap_summary=gaps,rows=out,limitations=['endpoint 0 only, phase decomposition depends on quadrature allocation','zero g flux or r-only scaling is not a physical atmospheric model','strict 6-13 Gyr only for phase summaries','no distance calibration adopted']))
    print(json.dumps(dict(phase_summary=summaries,gap_summary=gaps),indent=2));print('Wrote',output)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF07A_phase_audit.json'));a=p.parse_args();main(a.root,a.output)
