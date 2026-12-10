"""SBF11B: cross-system integrated-color constraints on archived moments."""
import argparse,hashlib,json,zipfile,sys
from pathlib import Path
import numpy as np
from lsbpipe.photometry.sbf_population_colors import color_bounds,light_fraction_bounds
from lsbpipe.photometry.sbf_population_profile import moment_ray
sys.path.insert(0,str(Path(__file__).resolve().parent/'bk5n_sbf'))
from benchmark_bk5n_sbf06e import parse


def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()


def load(root):
    with zipfile.ZipFile(root/'DESIDERA_BK5N_SBF_EVIDENCE_CORE_20261208.zip') as z:
        par=json.loads(z.read('BK5N_SBF06E_native_results.json'))
    grids={}
    with zipfile.ZipFile(root/'BK5N_SBF06E_COMPLETE.zip') as z:
        for system,bands in [('hsc',('gmag','imag')),('v',('Vmag',))]:
            d={}; manifest={r['file']:r['sha256'] for r in par[system+'_sources']}
            for path in z.namelist():
                name=path.replace('\\','/').split('/')[-1]
                if name.startswith(system+'_') and name.endswith('.txt'):
                    raw=z.read(path)
                    if hashlib.sha256(raw).hexdigest()!=manifest.pop(name):raise ValueError('CMD source hash mismatch')
                    _,rows=parse(raw,bands)
                    if set(d)&set(rows):raise ValueError('Duplicate CMD cell')
                    d.update(rows)
            if manifest:raise ValueError('Missing CMD tables')
            grids[system]=d
    mist=json.loads((root/'BK5N_SBF08_audit.json').read_text())
    ext=json.loads((root/'BK5N_SBF06C_native_BASS_pilot.json').read_text())['extinction_gr']
    libs={}
    for ep in ('0.0','0.5','1.0'):
        rows=[]
        for r in par['native']:
            if r['flags']:continue
            k=(r['age'],r['MH']); h=grids['hsc'][k];v=grids['v'][k]
            if h['flags'] or v['flags'] or len({h['physical_hash'],v['physical_hash'],r['physical_hash']})!=1:
                raise ValueError('Unmatched native population rows')
            m=r['scenarios'][ep]; rows.append((k[0],k[1],m['m1']+h['scenarios'][ep]['m1'].tolist()+v['scenarios'][ep]['m1'].tolist(),m['m2']))
        libs['PARSEC_'+ep]=rows
    libs['MIST_hybrid']=[(r['age'],r['feh'],r['hybrid']['m1']+r['hsc']['m1']+r['v']['m1'],r['hybrid']['m2']) for r in mist['rows'] if r['complete']]
    return libs,ext


def run(root):
    libs,ext=load(root); obs=json.loads((root/'BK5N_SBF06A_distance_closure.json').read_text()); audit=json.loads((root/'BK5N_SBF06D_moment_audit.json').read_text())
    h=audit['pilot_audit']['HSC_reference']; gi=h['g_i']; gi_tol=2*h['g_i_error'];
    phot=[p for p in obs['photometry'] if p['ring']==[5,35] and p['dilation'] in (0,2)]
    centers=np.mean([p['observed_model_color0'] for p in phot],axis=0); gr,model=centers
    amp=np.median([r['p0'] for r in obs['rows']]); rows=[]; finite={}; rich=[]
    for name,raw in libs.items():
        a=np.array([r[0] for r in raw]); z=np.array([r[1] for r in raw]); S=np.array([r[2] for r in raw]); Q=np.array([r[3] for r in raw]);
        for scope,sel in [('old',a>=6),('old_metal_support',(a>=6)&(z>=-2)&(z<=-1.3)),('all_complete',np.ones(len(a),bool))]:
            ss=S[sel];aa=a[sel];zz=z[sel];qq=Q[sel]
            if not len(ss):continue
            hsc=[(2,3,gi-gi_tol,gi+gi_tol)]; cases=[('none',[],[]),('HSC',hsc,[]),('HSC_Vintermediate',hsc,[(4,(aa>=6)&(aa<10),.2,.4)])]
            for kind,center in [('pixels',gr),('model',model)]:
                for tol in (.03,.06,.10):
                    c=[(0,1,center-tol,center+tol)]
                    cases.extend([(kind+'_'+str(tol),c,[]),('HSC_'+kind+'_'+str(tol),hsc+c,[]),('HSC_V_'+kind+'_'+str(tol),hsc+c,[(4,(aa>=6)&(aa<10),.2,.4)])])
            for tag,colors,fractions in cases:
                bnd=color_bounds(ss,0,1,colors=colors,fractions=fractions)
                # HSC extrema also available even when gr is not selected.
                hbound=color_bounds(ss,2,3,colors=colors,fractions=fractions)
                if bnd['feasible']!=hbound['feasible']:raise ValueError('Inconsistent feasibility')
                row=dict(library=name,scope=scope,selection=tag,n_ssp=len(ss),feasible=bnd['feasible'])
                if bnd['feasible']:
                    row.update(gr=bnd['range_mag'],gi=hbound['range_mag'],witnesses=[[[float(aa[i]),float(zz[i]),float(w)] for i,w in enumerate(weights) if w>1e-9] for weights in bnd['red_light_weights']])
                rows.append(row)
            if scope!='old':continue
            for tag,colors,fractions in cases:
                if tag not in ('HSC','HSC_pixels_0.03','HSC_pixels_0.06','HSC_V_pixels_0.06'):continue
                for band in (1,4):
                    out=light_fraction_bounds(ss,band,zz> -1.3,colors=colors,fractions=fractions)
                    if out['feasible']:
                        out['witnesses']=[[[float(aa[i]),float(zz[i]),float(w)] for i,w in enumerate(weights) if w>1e-9] for weights in out.pop('band_light_weights')]
                    rich.append(dict(library=name,selection=tag,band=('r' if band==1 else 'V'),**out))
            # Match exactly SBF11A finite library: pure SSP all endpoint scenarios,
            # mixtures only at endpoint 0.0 (or MIST). Counts by endpoint separate.
            if name in ('PARSEC_0.0','MIST_hybrid'):
                i,j=np.triu_indices(len(ss),1); Slist=[ss];Qlist=[qq]; A0=[aa];A1=[aa];Z0=[zz];Z1=[zz]; VF=[((aa>=6)&(aa<10)).astype(float)]
                for f in (.25,.5,.75):
                    w0=(1-f)/ss[i,1];w1=f/ss[j,1];s0=w0[:,None]*ss[i];s1=w1[:,None]*ss[j];Slist.append(s0+s1);Qlist.append(w0[:,None,None]*qq[i]+w1[:,None,None]*qq[j]);A0.append(aa[i]);A1.append(aa[j]);Z0.append(zz[i]);Z1.append(zz[j]); VF.append((s0[:,4]*((aa[i]>=6)&(aa[i]<10))+s1[:,4]*((aa[j]>=6)&(aa[j]<10)))/(s0[:,4]+s1[:,4]))
                fs=np.concatenate(Slist); fq=np.concatenate(Qlist);vfrac=np.concatenate(VF); z0=np.concatenate(Z0);z1=np.concatenate(Z1)
            else:fs=ss;fq=qq;vfrac=((aa>=6)&(aa<10)).astype(float);z0=z1=zz
            g=-2.5*np.log10(fs[:,0]/fs[:,1]);h=-2.5*np.log10(fs[:,2]/fs[:,3]); rays=moment_ray(fs[:,:2],fq,ext);D=np.sqrt(rays[:,1]/amp);R=rays[:,0]/rays[:,1];C=rays[:,2]/rays[:,1];mask_h=abs(h-gi)<=gi_tol;mask_g=abs(g-gr)<=.06;mask_v=(vfrac>=.2)&(vfrac<=.4);mask_z=(z0>=-2)&(z0<=-1.3)&(z1>=-2)&(z1<=-1.3)
            # Store only envelopes and counts. D is a diagnostic fixed-r amplitude scale.
            finite[name]={}
            for tag,m in [('all',np.ones(len(g),bool)),('HSC',mask_h),('BASS_pixels',mask_g),('both',mask_h&mask_g),('both_V',mask_h&mask_g&mask_v),('both_metal_support',mask_h&mask_g&mask_z),('both_V_metal_support',mask_h&mask_g&mask_v&mask_z),('HSC_model',mask_h&(abs(g-model)<=.06))]:
                finite[name][tag]=dict(n=int(m.sum()),gr_range=[float(g[m].min()),float(g[m].max())] if m.any() else None,gi_range=[float(h[m].min()),float(h[m].max())] if m.any() else None,auto_ratio_range=[float(R[m].min()),float(R[m].max())] if m.any() else None,cross_ratio_range=[float(C[m].min()),float(C[m].max())] if m.any() else None,conditional_D_r_range=[float(D[m].min()),float(D[m].max())] if m.any() else None)
    names=['DESIDERA_BK5N_SBF_EVIDENCE_CORE_20261208.zip','BK5N_SBF06E_COMPLETE.zip','BK5N_SBF08_audit.json','BK5N_SBF06C_native_BASS_pilot.json','BK5N_SBF06D_moment_audit.json','BK5N_SBF06A_distance_closure.json']
    return dict(status='POPULATION_COLOR_FEASIBILITY_NOT_ADOPTED',science_adopted=False,distance_measured=False,observations=dict(HSC_gi=gi,HSC_halfwidth=gi_tol,BASS_pixels_gr=float(gr),BASS_model_gr=float(model),Prr_median_nMgy=float(amp)),input_sha256={n:sha(root/n) for n in names},linear_programs=rows,finite_grid=finite,rich_light_fraction=rich,limitations=['Color boxes are diagnostic tolerances, not joint likelihood or confidence intervals. HSC and BASS aperture equivalence not established.','MIST hybrid includes DECam fallback. PARSEC endpoint choices never mixed.','Metal support [-2,-1.3] and 6–<10 Gyr V-light fraction 20–40% are sensitivity choices, not measured mass MDF or hard ages.','All complete includes young controls, not a continuous age grid. No TRGB used. Conditional r-only distance scales are not adopted.'])

if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--output',type=Path,required=True);a=p.parse_args();d=run(a.root)
    with a.output.open('x',encoding='utf8') as f:json.dump(d,f,indent=2,allow_nan=False)
