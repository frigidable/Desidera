"""Offline audit of SBF06A r-band closure. No observational refitting.
Run: python benchmark_bk5n_sbf09c.py --root .
Requires the two named JSON files; Python standard library only.
"""
import argparse, hashlib, itertools, json, math, statistics
from pathlib import Path

KEYS = ('brick', 'dilation', 'shrink', 'free_noise')

def triple(x):
    x = list(x)
    return [min(x), statistics.median(x), max(x)]

def audit(root):
    names = ['BK5N_SBF06A_distance_closure.json', 'BK5N_SBF06C_native_BASS_pilot.json']
    raw = [(root/n).read_bytes() for n in names]
    obs, pilot = map(json.loads, raw)
    groups = {}
    for row in obs['rows']:
        groups.setdefault(tuple(row[k] for k in KEYS), []).append(row)
    assert set(groups) == set(itertools.product([0,1],[0,2],[.1,.3],[False,True]))
    for group in groups.values():
        assert len(group) == 4
        assert len({(r['color_kind'],r['calibration']) for r in group}) == 4
        assert len({(r['p0'],r['conditional_sd']) for r in group}) == 1
    model = next(r for r in pilot['rows'] if r['MH'] == -1.6)
    pg,pr,pc = model['P_ref_at_3p72_nMgy']
    dref = obs['reference_distance_Mpc']
    assert dref == 3.72
    fits = []
    for k,group in sorted(groups.items()):
        r=group[0]; p,s=r['p0'],r['conditional_sd']
        assert p>s>0
        d=dref*math.sqrt(pr/p)
        fits.append(dict(zip(KEYS,k)) | dict(Prr=p,conditional_sd=s,Prr_over_sd=p/s,
            D_pilot_Mpc=d,D_linear_sd_Mpc=d*s/(2*p),
            D_at_Prr_plus_minus_sd_Mpc=[dref*math.sqrt(pr/(p+s)),dref*math.sqrt(pr/(p-s))],
            M_r_at_reference=r['absolute_mag_at_ref']))
    # Verify previous reconstruction of measured amplitudes without fitting TRGB.
    assert max(abs(a-b) for a,b in zip(sorted(f['D_pilot_Mpc'] for f in fits),sorted(model['distance_scenarios_Mpc']))) < 1e-10
    paired={}
    for key in KEYS:
        matched={}
        for f in fits:
            matched.setdefault(tuple(f[k] for k in KEYS if k!=key),{})[f[key]]=f['Prr']
        assert all(len(v)==2 for v in matched.values())
        changes=[100*(v[max(v)]/v[min(v)]-1) for v in matched.values()]
        paired[key]=dict(min_median_max_percent=triple(changes),n=len(changes),individual_percent=changes)
    proxy=[]
    for color,cal in sorted({(r['color_kind'],r['calibration']) for r in obs['rows']}):
        a=[r for r in obs['rows'] if (r['color_kind'],r['calibration'])==(color,cal)]
        proxy.append(dict(color_kind=color,calibration=cal,absolute_mag=triple(r['absolute_mag'] for r in a),distance_Mpc=triple(r['distance_Mpc'] for r in a)))
    normalization=[]
    for r in obs['photometry']:
        if r['ring'] != [5,35]: continue
        g,b=r['fractional_residual']
        normalization.append(dict(dilation=r['dilation'],pixels=r['pixels'],pixel_color0=r['observed_model_color0'][0],model_color0=r['observed_model_color0'][1],fractional_residual_gr=[g,b],
            relative_field_gain_if_spatially_constant=math.sqrt((1+g)/(1+b)),
            auto_ratio_correction_if_spatially_constant=(1+b)/(1+g)))
    # Secondary rounded amplitudes from previous SBF09B report, NOT present in SBF06A.
    secondary=[]
    for brick,g,c in [(0,.00142,.00421),(1,.00153,.00477)]:
        r=next(f for f in fits if f['brick']==brick and f['dilation']==0 and f['shrink']==.1 and not f['free_noise'])['Prr']
        a=math.sqrt((g/r)/(pg/pr)); rho=c/math.sqrt(g*r); pred=a*pc/pr*r
        secondary.append(dict(brick=brick,Pgg_rounded=g,Prr_exact=r,Pgr_rounded=c,rho=rho,
            rho_rounding_only=[(c-5e-6)/math.sqrt((g+5e-6)*r),(c+5e-6)/math.sqrt((g-5e-6)*r)],
            relative_field_gain=a,Pgr_predicted=pred,relative_cross_difference_percent=100*(c/pred-1)))
    hsc=obs['hsc_transfer']['proxy_p0_at_ref']
    return dict(status='R_BAND_RECOVERED_JOINT_COVARIANCE_BLOCKED',science_adopted=False,
        input_sha256={n:hashlib.sha256(b).hexdigest() for n,b in zip(names,raw)},n_input_rows=len(obs['rows']),n_unique_fits=len(fits),
        fits=fits,summary={k:triple(f[k] for f in fits) for k in ('Prr','conditional_sd','Prr_over_sd','D_pilot_Mpc','D_linear_sd_Mpc','M_r_at_reference')},
        D_conditional_endpoint_envelope_Mpc=[min(f['D_at_Prr_plus_minus_sd_Mpc'][0] for f in fits),max(f['D_at_Prr_plus_minus_sd_Mpc'][1] for f in fits)],
        matched_factor_effects=paired,cfht_proxy=proxy,photometric_normalization_test=normalization,
        HSC_proxy_reference_residual_over_conditional_sd=triple((f['Prr']-hsc)/f['conditional_sd'] for f in fits),
        secondary_pair_diagnostics=secondary,
        limitations=obs['limitations']+['No Pgg, Pgr or joint covariance in SBF06A. Secondary rounded values are not independently confirmed.', 'Fits are correlated. Conditional distance envelopes are not confidence intervals.', 'Normalization test assumes spatially constant flux correction; no constraint on local or Fourier-dependent transfer.', 'Pilot reference distance is only a units convention for predicted amplitude scaling. No fitting to TRGB.'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('.'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF09C_audit.json'));a=p.parse_args()
    d=audit(a.root);a.output.write_text(json.dumps(d,indent=2,allow_nan=False)+'\n',encoding='utf8')
    print('PASS: 64 rows, 16 unique fits; SBF06C distance reconstruction verified; joint covariance unavailable.')
