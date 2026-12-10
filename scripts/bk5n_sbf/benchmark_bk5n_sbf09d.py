"""Audit archived BK5N joint estimates; diagnostics only, no image fit or distance adoption."""
import argparse
import hashlib
import json
import math
from pathlib import Path
from statistics import median

INPUTS = ('BK5N_SBF05A_joint.json','BK5N_SBF05B2_nonlinear.json','BK5N_SBF06A_distance_closure.json','BK5N_SBF06C_native_BASS_pilot.json','BK5N_SBF09A_audit.json')

def require(condition, message):
    if not condition:
        raise ValueError(message)

def stats(values):
    return [min(values),median(values),max(values)]

def key(row):
    return (row['brick'],row['dilation'],row['shrink'],row['free_noise'])

def matrix_metrics(values):
    g,r,c=values[:3]
    require(all(math.isfinite(v) for v in (g,r,c)), 'Nonfinite matrix')
    det=g*r-c*c
    return {'determinant':det, 'rho':c/math.sqrt(g*r) if g>0 and r>0 else None,
            'auto_ratio':g/r if r>0 else None,'cross_ratio':c/r if r>0 else None}

def audit(root):
    raw={n:(root/n).read_bytes() for n in INPUTS}
    joint,nl,closure,pilot,old=(json.loads(raw[n]) for n in INPUTS)
    require(joint['status']=='JOINT_CONDITIONAL_PSD_GLS_NOT_ADOPTED','Unexpected joint status')
    require(all(not d.get('science_adopted',False) for d in (joint,nl,closure,pilot,old)), 'Unexpected adoption')
    fits={}
    for row in closure['rows']:
        k=key(row); v=(row['p0'],row['conditional_sd'])
        require(k not in fits or fits[k]==v,'Inconsistent repeated r fit')
        fits[k]=v
    require(len(closure['rows'])==64 and len(fits)==16,'Unexpected r fit coverage')
    require(len(joint['rows'])==16 and len({key(r) for r in joint['rows']})==16,'Unexpected joint fit coverage')
    pref=next(r['P_ref_at_3p72_nMgy'] for r in pilot['rows'] if r['MH']==-1.6)
    ref_ratio=pref[0]/pref[1];ref_rho=pref[2]/math.sqrt(pref[0]*pref[1]);ext=pilot['extinction_gr']
    rows=[]
    for row in joint['rows']:
        k=key(row); x=row['physical'][:3];u=row['unconstrained'][:3];sd=row['validation_sd'][:3]
        require(fits[k]==(x[1],sd[1]),'SBF05A / SBF06A exact join failed')
        require(all(v>0 and math.isfinite(v) for v in x+sd),'Nonpositive physical estimate or SD')
        m=matrix_metrics(x); um=matrix_metrics(u)
        require(m['rho']<=1+1e-6,'Physical solution violates PSD tolerance')
        boundary=abs(1-m['rho'])<=1e-6
        gain=math.sqrt(m['auto_ratio']/ref_ratio)
        pred=ref_rho*math.sqrt(x[0]*x[1])
        rows.append(dict(brick=k[0],dilation=k[1],shrink=k[2],free_noise=k[3],physical=x,unconstrained=u,conditional_validation_sd=sd,physical_metrics=m,unconstrained_metrics=um,psd_boundary=boundary,unconstrained_non_psd=u[0]<0 or u[1]<0 or um['determinant']<0,delta_chi2=row['chi2_physical']-row['chi2_unconstrained'],conditional_amplitude_over_sd=[a/b for a,b in zip(x,sd)],validation_mean_bias_fraction=[a/b-1 for a,b in zip(row['validation_mean'][:3],joint['truth'])],intrinsic_sbf_gr=-2.5*math.log10(m['auto_ratio'])-(ext[0]-ext[1]),relative_g_gain_if_r_fixed=gain,pilot_cross_predicted_after_relative_gain=pred,pilot_cross_residual_fraction=x[2]/pred-1,pilot_channel_D_Mpc=[3.72*math.sqrt(a/b) for a,b in zip(pref,x)]))
    group_bounds={}
    for name,g in old['groups'].items():
        ar,cr=g['auto_ratio_any_mix_bound'],g['cross_ratio_any_mix_bound']
        group_bounds[name]={'auto_ratio_bound':ar,'cross_ratio_bound':cr,'n_outside_auto_central':sum(not ar[0]<=r['physical_metrics']['auto_ratio']<=ar[1] for r in rows),'n_outside_cross_central':sum(not cr[0]<=r['physical_metrics']['cross_ratio']<=cr[1] for r in rows)}
    summary={n:stats([r['physical'][i] for r in rows]) for i,n in enumerate(('Pgg','Prr','Pgr'))}
    for n in ('rho','auto_ratio','cross_ratio'):summary[n]=stats([r['physical_metrics'][n] for r in rows])
    for n in ('intrinsic_sbf_gr','relative_g_gain_if_r_fixed','pilot_cross_residual_fraction','delta_chi2'):summary[n]=stats([r[n] for r in rows])
    for n in ('conditional_amplitude_over_sd','pilot_channel_D_Mpc','validation_mean_bias_fraction'):
        summary[n]=[stats([r[n][i] for r in rows]) for i in range(3)]
    summary['n_psd_boundary']=sum(r['psd_boundary'] for r in rows)
    summary['n_unconstrained_non_psd']=sum(r['unconstrained_non_psd'] for r in rows)
    summary['interior_rho']=stats([r['physical_metrics']['rho'] for r in rows if not r['psd_boundary']])
    return dict(status='JOINT_CENTRAL_CLOSURE_RESTORED_COVARIANCE_BLOCKED',science_adopted=False,distance_measured=False,channel_order=['gg','rr','gr'],input_sha256={n:hashlib.sha256(b).hexdigest() for n,b in raw.items()},summary_order=['min','median','max'],n_exact_join=len(rows),summary=summary,rows=rows,model_central_comparison=group_bounds,nonlinear_transfer=nl['rows'],nonlinear_limitations=nl['limitations'],joint_limitations=joint['limitations'],limitations=['No full spectral covariance, parameter covariance or individual Monte Carlo draws in the joint JSON; condition numbers and marginal SD are not sufficient to reconstruct them.','PSD-boundary solutions do not establish intrinsic rho=1. Marginal amplitude/SD ratios are not calibrated detection significance.','All configurations are correlated. Model-bound mismatch of central estimates is not a statistical rejection.','SBF09A used incomplete rounded observational ranges; superseded by exact rows here. SBF08 hybrid not native BASS.','Relative gain is a counterfactual with r fixed, not an identified correction. Reference 3.72 Mpc cancels as a normalization; no TRGB fit or adopted distance.'])

def selftest():
    assert matrix_metrics([1,4,2])['rho']==1
    assert matrix_metrics([1,4,3])['determinant']<0
    assert matrix_metrics([-1,4,1])['rho'] is None
    assert matrix_metrics([1,4,1])['rho']==.5

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--output',type=Path);p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if not a.self_test:
        if a.output is None:p.error('--output is required')
        result=audit(a.root)
        with a.output.open('x',encoding='utf-8') as f:json.dump(result,f,indent=2,allow_nan=False);f.write('\n')
        print(result['status'],result['summary'])
    else:print('SBF09D synthetic invariants PASS')
