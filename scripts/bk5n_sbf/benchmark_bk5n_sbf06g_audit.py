"""Offline SBF06G audit. Run with --root containing SBF06E archive and native archive.
Unpack both into same root (Windows zip separators normalized if needed), C3K at root or grid/C3K.
No network, no new photometry, no TRGB fit. Flagged cells diagnostic only.
"""
import argparse, json, hashlib, collections, sys
from pathlib import Path
import numpy as np

def pair_bound(a,b,c,d):
    """Maximum symmetrized pair coefficient ratio bounds (w.a)(w.b)/(w.c)(w.d)."""
    a,b,c,d=map(np.asarray,(a,b,c,d))
    assert all(np.all(np.isfinite(x)) and np.all(x>0) for x in (a,b,c,d))
    q=(np.outer(a,b)+np.outer(b,a))/(np.outer(c,d)+np.outer(d,c))
    i,j=np.unravel_index(q.argmax(),q.shape)
    return float(2.5*np.log10(q[i,j])),[int(i),int(j)]

def main(root,output):
    root=root.resolve();sys.path.insert(0,str(root))
    import benchmark_bk5n_sbf06e as e
    import benchmark_bk5n_sbf06e_native as n
    from benchmark_bk5n_sbf06c_population import blob_sha, PASS
    p=root/'BK5N_CMD_grid';cache=root/'C3K' if (root/'C3K').is_dir() else p/'C3K'
    ref=json.loads((root/'BK5N_SBF06E_native_results.json').read_text())
    assert all(hashlib.sha256((cache/k).read_bytes()).hexdigest()==v['sha256'] and blob_sha((cache/k).read_bytes())==v['git_blob'] for k,v in ref['spectral_hashes'].items())
    assert len(ref['spectral_hashes'])==10
    assert [e.sha((root/f'bass-{b}.txt').read_bytes()) for b in ('g','r')]==PASS
    axes,grid,hashes=n.library(root/'bass-g.txt',root/'bass-r.txt',cache)
    assert hashes==ref['spectral_hashes']
    native=n.synth(p,axes,grid); h,hs=e.load_grid(p,'hsc');v,vs=e.load_grid(p,'v');d,ds=e.load_grid(p,'decam');obs=e.audit(root/'BK5N_SBF06C_native_BASS_pilot.json',root/'BK5N_SBF06D_moment_audit.json')
    expected=e.expected_keys(np.r_[e.AGE,e.CTRL],e.MH);assert all(set(g)==expected for g in (native,h,v,d));assert all(len({g[k]['physical_hash'] for g in (native,h,v,d)})==1 for k in expected)
    assert hs==ref['hsc_sources'] and vs==ref['v_sources']
    manifest={f.name:e.sha(f.read_bytes())==json.loads(f.with_suffix('.json').read_text(encoding='utf8'))['sha256'] for f in p.glob('*.txt')};assert len(manifest)==18 and all(manifest.values())
    search=n.search(native,h,v,obs);assert json.loads(json.dumps(search))==ref['search']
    diff={q:0. for q in ('M','m1','m2')}; strict=[]
    for row in ref['native']:
        k=(row['age'],row['MH']);r=native[k];assert r['flags']==row['flags'] and r['physical_hash']==row['physical_hash'];assert r['unsupported_count']==row['unsupported_count'] and r['special_agb_count']==row['special_agb_count']
        if not any(g[k]['flags'] for g in (native,h,v,d)):strict.append(k)
        for ep in ('0.0','0.5','1.0'):
            for q in diff:
                a,b=np.asarray(row['scenarios'][ep][q]),np.asarray(r['scenarios'][ep][q]);np.testing.assert_allclose(a,b,rtol=1e-11,atol=1e-13);diff[q]=max(diff[q],float(np.max(np.abs(a-b))))
    groups={'strict_6_13':[k for k in strict if k[0]>=6],'strict_all':strict,'diagnostic_6_13':[k for k in sorted(expected) if k[0]>=6],'diagnostic_all':sorted(expected)}
    results={}
    def range_(a):return [np.min(a,axis=0),np.max(a,axis=0)]
    for ep in ('0.0','0.5','1.0'):
        for name,keys in groups.items():
            def arr(g,q):return np.array([g[k]['scenarios'][ep][q] for k in keys])
            S,Q,M=arr(native,'m1'),arr(native,'m2'),arr(native,'M');H,J,HM=arr(h,'m1'),arr(h,'m2'),arr(h,'M');D=arr(d,'M')
            gr=M[:,0]-M[:,1];ri=M[:,1]-HM[:,1];gi=-2.5*np.log10(H[:,0]/H[:,1]);rho=Q[:,0,1]/np.sqrt(Q[:,0,0]*Q[:,1,1])
            bg,ij=pair_bound(Q[:,1,1],S[:,0],S[:,1],Q[:,0,0]);br,ijr=pair_bound(J[:,1,1],S[:,1],H[:,1],Q[:,1,1]);
            assert bg>=gr.max()-1e-12 and br>=ri.max()-1e-12
            dr=10**(.2*(obs['BASS_r_m0_median']-M[:,1]-25));di=10**(.2*(obs['HSC_i_m0']-HM[:,1]-25));dr_all=10**(.2*(np.asarray(obs['BASS_r_m0'])[:,None]-M[None,:,1]-25))
            results[f'{ep}_{name}']=dict(n=len(keys),M_BASS_minmax=range_(M),M_HSC_i_minmax=range_(HM[:,1]),gr_ssp_minmax=range_(gr),ri_ssp_minmax=range_(ri),gi_ssp_minmax=range_(gi),rho_ssp_minmax=range_(rho),gr_pair_upper=bg,gr_pair_keys=[keys[i] for i in ij],ri_pair_upper=br,ri_pair_keys=[keys[i] for i in ijr],BASS_minus_DECam_minmax=range_(M-D[:,:2]),D_r_median_amplitude_Mpc=range_(dr),D_r_all_amplitudes_Mpc=[float(dr_all.min()),float(dr_all.max())],D_i_Mpc=range_(di),D_r_over_D_i_minmax=range_(dr/di))
    flags=collections.Counter('|'.join(x['flags']) or 'PASS' for x in native.values())
    # Same-age crosscheck vs pilot (new CMD version; no forced identity).
    pilot=json.loads((root/'BK5N_SBF06C_native_BASS_pilot.json').read_text());comparison=[dict(MH=x['MH'],M_pilot=x['M'],M_new=native[12.,x['MH']]['scenarios']['0.0']['M'],delta=np.asarray(native[12.,x['MH']]['scenarios']['0.0']['M'])-x['M'],flags=native[12.,x['MH']]['flags']) for x in pilot['rows']]
    e.dump(output,dict(status='NATIVE_COLOR_CLOSURE_FAIL_CONDITIONAL_GRID',science_adopted=False,spectral_hashes=hashes,passband_hashes=PASS,manifest=manifest,replay_max_abs_diff=diff,search=search,flags=flags,strict_keys=strict,results=results,obs=obs,pilot_comparison=comparison,warning='Pair bounds valid for arbitrary nonnegative mixtures within each endpoint scenario; no extrapolation or population beyond sampled SSP. Diagnostic grids include invalid tracks/special AGB spectra. No covariance-aware observational significance or adopted distance.'))
    print('OFFLINE REPLAY PASS:',len(strict),'strict SSP; output',output)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF06G_audit.json'));a=p.parse_args();main(a.root,a.output)
