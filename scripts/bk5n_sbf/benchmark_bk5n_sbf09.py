"""SBF-09A: distance-free moment closure, no photometry or covariance inference.
Inputs: native archive JSON, SBF06G strict keys, MIST audit, pilot and SBF06D.
Secondary observed envelopes transcribed from earlier SBF06C summary, NOT paired data.
"""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np

def pair_bounds(a,b,c,d):
    ab=np.outer(a,b);cd=np.outer(c,d);r=(ab+ab.T)/(cd+cd.T)
    return [float(r.min()),float(r.max())]

def rho_exact_min(Q):
    # Normalize by Qrr: convex hull in x=Qgg/Qrr, y=Qgr/Qrr.
    # For fixed x, minimize y on hull boundary; at most two SSP suffice.
    x=Q[:,0,0]/Q[:,1,1];y=Q[:,0,1]/Q[:,1,1]
    best=(float('inf'),None)
    for i in range(len(x)):
        for j in range(i,len(x)):
            dx=x[j]-x[i];dy=y[j]-y[i];ts=[0.,1.]
            if dx*dy!=0:
                t=(dx*y[i]-2*dy*x[i])/(dx*dy)
                if 0<t<1:ts.append(t)
            for t in ts:
                r=(y[i]+t*dy)/np.sqrt(x[i]+t*dx)
                if r<best[0]:best=(float(r),[i,j,t])
    # rho upper bound max SSP: sum Qgr <= maxrho sum sqrt(Qgg Qrr) <= maxrho sqrt(sum Qgg sum Qrr)
    return best[0],float(np.max(y/np.sqrt(x))),best[1]

def group(rows,ext):
    S=np.array([r[1]['m1'][:2] for r in rows]);Q=np.array([np.asarray(r[1]['m2'])[:2,:2] for r in rows]);assert (S>0).all() and (Q>0).all()
    assert np.linalg.eigvalsh(Q).min()>=-1e-12
    a=10**(-.4*np.asarray(ext));P=Q/np.sqrt(S[:,:,None]*S[:,None,:])*np.sqrt(a[:,None]*a[None,:])*.1 # at 1 Mpc, AB nMgy
    rho0,rho1,pair=rho_exact_min(Q)
    z=pair_bounds(Q[:,0,0],S[:,1],Q[:,1,1],S[:,0]);z=np.asarray(z)*a[0]/a[1]
    # Cross ratio bound from rho and auto ratio; also independent positive ratios of moments.
    c=(Q[:,0,1]/Q[:,1,1]);s=S[:,1]/S[:,0];cross_ind=np.array([c.min()*np.sqrt(s.min()),c.max()*np.sqrt(s.max())])*np.sqrt(a[0]/a[1]);cross=[max(rho0*np.sqrt(z[0]),cross_ind[0]),min(rho1*np.sqrt(z[1]),cross_ind[1])]
    ssprho=Q[:,0,1]/np.sqrt(Q[:,0,0]*Q[:,1,1]);sspa=P[:,0,0]/P[:,1,1];sspc=P[:,0,1]/P[:,1,1]
    return dict(n=len(rows),rho_SSP_range=[ssprho.min(),ssprho.max()],rho_any_mix_range=[rho0,rho1],rho_min_pair=[rows[pair[0]][0],rows[pair[1]][0],pair[2]],auto_ratio_any_mix_bound=z.tolist(),cross_ratio_any_mix_bound=cross,auto_ratio_SSP_range=[sspa.min(),sspa.max()],cross_ratio_SSP_range=[sspc.min(),sspc.max()])

def main(root,out):
    names=['BK5N_SBF06G_NATIVE.zip','BK5N_SBF06G_audit.json','BK5N_SBF08_audit.json','BK5N_SBF06C_native_BASS_pilot.json','BK5N_SBF06D_moment_audit.json']
    hashes={n:hashlib.sha256((root/n).read_bytes()).hexdigest() for n in names}
    with zipfile.ZipFile(root/names[0]) as z: native=json.loads(z.read('BK5N_SBF06E_native_results.json'))['native']
    g,m,p,d=[json.loads((root/n).read_text()) for n in names[1:]];strict={tuple(k) for k in g['strict_keys']};ext=p['extinction_gr']; groups={}
    for ep in ['0.0','0.5','1.0']:
        for name,rows in [('strict_old',[r for r in native if (r['age'],r['MH']) in strict and r['age']>=6]),('strict_all',[r for r in native if (r['age'],r['MH']) in strict]),('diagnostic_all',native)]:
            groups['PARSEC_'+ep+'_'+name]=group([([r['age'],r['MH']],r['scenarios'][ep]) for r in rows],ext)
    for system in ['decam','hybrid']:
        for name,rows in [('old',[r for r in m['rows'] if r['complete'] and r['age']>=6]),('all',[r for r in m['rows'] if r['complete']])]:
            # For DECam only: BASS extinction applied as approximation, not a native DECam correction.
            groups['MIST_'+system+'_'+name]=group([([r['age'],r['feh']],r[system]) for r in rows],ext)
    lo=np.array([.00142,.01253,.00421]);hi=np.array([.00214,.01701,.00501]);ratios=np.array(d['pilot_audit']['observed_ratio']);obs=dict(source='secondary prior SBF06C assistant summary; no row-level measurement table',Pgg_Prr_Pgr_min=lo.tolist(),Pgg_Prr_Pgr_max=hi.tolist(),rho_unpaired_envelope=[lo[2]/np.sqrt(hi[0]*hi[1]),hi[2]/np.sqrt(lo[0]*lo[1])],auto_ratio_unpaired_envelope=[lo[0]/hi[1],hi[0]/lo[1]],cross_ratio_unpaired_envelope=[lo[2]/hi[1],hi[2]/lo[1]],fixed_ratio_secondary=ratios.tolist(),fixed_rho_envelopes_using_unpaired_r_and_cross_ranges=[[lo[2]/(np.sqrt(r)*hi[1]),hi[2]/(np.sqrt(r)*lo[1])] for r in ratios])
    central=p['rows'][2];pref=np.array(central['P_ref_at_3p72_nMgy']);dr=np.array(central['distance_scenarios_Mpc']);pr=pref[1]*(3.72/dr)**2
    diag=dict(pilot_rho=central['rho'],pilot_ratio=pref[0]/pref[1],pilot_cross_ratio=pref[2]/pref[1],r_amplitudes_reconstructed=pr.tolist(),r_amplitude_range=[pr.min(),pr.max()],g_amplitude_transfer_if_r_fixed=np.sqrt(ratios/(pref[0]/pref[1])).tolist(),cross_ratio_prediction_after_g_only_transfer=(central['rho']*np.sqrt(ratios)).tolist(),pilot_distance_envelopes_from_unpaired_P=[[float(3.72*np.sqrt(v/h)),float(3.72*np.sqrt(v/l))] for v,l,h in zip(pref,lo,hi)])
    # The rounded earlier summary omits the largest of the 16 reconstructed r amplitudes.
    hi[1]=max(hi[1],pr.max());lo[1]=min(lo[1],pr.min())
    obs['Prr_conservative_max']=float(hi[1]);obs['rho_unpaired_conservative_envelope']=[lo[2]/np.sqrt(hi[0]*hi[1]),hi[2]/np.sqrt(lo[0]*lo[1])]
    obs['auto_ratio_conservative_envelope']=[lo[0]/hi[1],hi[0]/lo[1]];obs['cross_ratio_conservative_envelope']=[lo[2]/hi[1],hi[2]/lo[1]]
    diag['pilot_distance_envelopes_extended_r']=[[float(3.72*np.sqrt(v/h)),float(3.72*np.sqrt(v/l))] for v,l,h in zip(pref,lo,hi)]
    for k,v in groups.items():
        v['uncorrelated_r_only_excess_cross_ratio_upper_at_fixed_ratios']=(ratios*v['rho_any_mix_range'][1]/np.sqrt(v['auto_ratio_any_mix_bound'][0])).tolist()
        v['auto_ratio_disjoint_even_unpaired']=bool(v['auto_ratio_any_mix_bound'][0]>obs['auto_ratio_conservative_envelope'][1] or v['auto_ratio_any_mix_bound'][1]<obs['auto_ratio_conservative_envelope'][0]);v['cross_ratio_disjoint_even_unpaired']=bool(v['cross_ratio_any_mix_bound'][0]>obs['cross_ratio_conservative_envelope'][1] or v['cross_ratio_any_mix_bound'][1]<obs['cross_ratio_conservative_envelope'][0]);v['rho_disjoint_even_unpaired']=bool(v['rho_any_mix_range'][0]>obs['rho_unpaired_conservative_envelope'][1] or v['rho_any_mix_range'][1]<obs['rho_unpaired_conservative_envelope'][0]);v['g_power_ratio_max_if_r_correct_fixed']=float(ratios.max()/v['auto_ratio_any_mix_bound'][0])
    result=dict(status='MODEL_CLOSURE_COMPUTED_OBSERVATIONAL_COVARIANCE_BLOCKED',science_adopted=False,input_sha256=hashes,observations=obs,pilot=diag,groups=groups,limitations=['Observed amplitudes are rounded independent extrema from earlier summary, not paired scenarios or uncertainties.','MIST hybrid uses DECam fallback; applying BASS extinction to DECam is illustrative.','Bounds assume same aperture, correct normalization and identical stellar selection in each filter. No likelihood or statistical rejection.','No TRGB fit: 3.72 Mpc is reference scale from pilot only.'])
    out.write_text(json.dumps(result,indent=2,allow_nan=False),encoding='utf8'); print(result['status']);print(json.dumps(obs,indent=1));print(json.dumps(diag,indent=1));
    for k,v in groups.items():print(k,v['n'],v['rho_any_mix_range'],v['auto_ratio_any_mix_bound'],v['cross_ratio_any_mix_bound'],v['auto_ratio_disjoint_even_unpaired'],v['cross_ratio_disjoint_even_unpaired'])

def selftest():
    q=np.array([[[1.,1.],[1.,1.]],[[4.,2.],[2.,1.]]]);a,b,_=rho_exact_min(q);assert abs(a-np.sqrt(8/9))<1e-12 and b==1
    assert pair_bounds(np.ones(2),np.ones(2),np.ones(2),np.ones(2))==[1.,1.]
    print('SBF09 synthetic tests PASS')
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF09A_audit.json'));p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest();
    if not a.self_test:main(a.root,a.output)
