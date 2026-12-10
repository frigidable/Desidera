"""Offline MIST v1.2 audit; hybrid BASS/DECam is explicitly not pure native BASS."""
import argparse, hashlib, json, zipfile
from pathlib import Path
import numpy as np
from benchmark_bk5n_sbf06e_native import library,interp
from benchmark_bk5n_sbf06e import dump,load_grid

def read(z,e,bands):
    raw=z.read(e['returned_path']); assert hashlib.sha256(raw).hexdigest()==e['sha256']
    blocks={}; cols=None
    for block in raw.split(b'# number of EEPs, cols =')[1:]:
        lines=block.splitlines(); n=int(lines[0].split()[0]); cols=lines[2].decode().lstrip('#').split(); ls=[l for l in lines[3:] if l.strip() and not l.startswith(b'#')]
        assert len(ls)==n
        t=round(float(ls[0].split()[1]),5)
        if not (9.3<=t<=9.45 or 9.8<=t<=10.1):continue
        a=np.loadtxt(ls,ndmin=2); assert a.shape==(n,len(cols));assert np.allclose(a[:,1],t,atol=1e-8,rtol=0) and np.allclose(a[:,7],e['feh']);assert t not in blocks
        blocks[t]=(a[:,list(range(9))+[len(cols)-1]],a[:,[cols.index(b) for b in bands]])
    assert len(blocks)==11
    return blocks

def weights(m):
    # Continuous Kroupa IMF, arbitrary shared normalization.
    F=np.where(m<=.5,(.1**(-.3)-m**(-.3))/.3,(.1**(-.3)-.5**(-.3))/.3+.5*(.5**(-1.3)-m**(-1.3))/1.3)
    d=np.diff(F);assert np.all(d>=0)
    return (np.r_[d,0]+np.r_[0,d])/2,d

def moment(f,w):
    s=w@f;q=(f.T*w)@f
    return dict(m1=s,m2=q,M=-2.5*np.log10(q.diagonal()/s))

def bounds(rows,band,obs):
    a=np.array([r[band]['m1'] for r in rows]);b=np.array([np.diag(r[band]['m2']) for r in rows]);m=np.array([r[band]['M'] for r in rows]);mi=np.array([r['hsc']['M'][1] for r in rows]);gi=np.array([-2.5*np.log10(r['hsc']['m1'][0]/r['hsc']['m1'][1]) for r in rows]);D=10**(.2*(obs['BASS_r_m0_median']-m[:,1]-25));Di=10**(.2*(obs['HSC_i_m0']-mi-25));
    R=(b[:,1,None]*a[None,:,0]+a[:,0,None]*b[None,:,1])/(a[:,1,None]*b[None,:,0]+b[:,0,None]*a[None,:,1]);i,j=np.unravel_index(R.argmax(),R.shape)
    return dict(max_color=2.5*np.log10(R.max()),pair=[[rows[k]['age'],rows[k]['feh']] for k in (i,j)],M_range=[m.min(axis=0),m.max(axis=0)],D_range=[D.min(),D.max()],Di_range=[Di.min(),Di.max()],gi_range=[gi.min(),gi.max()],ri_range=[(m[:,1]-mi).min(),(m[:,1]-mi).max()])

def main(archive,root,out):
    obs=json.loads((root/'BK5N_SBF06E_results.json').read_text());cache=root/'C3K' if (root/'C3K').is_dir() else root/'BK5N_CMD_grid'/'C3K';assert all((cache/f'c3k_lr_feh{v:.2f}_afe+0.0.spec.bin').exists() for v in np.arange(-2.25,-.749,.25));axes,g,hashes=library(root/'bass-g.txt',root/'bass-r.txt',cache)
    rows=[]
    with zipfile.ZipFile(archive) as z:
        man=json.loads(z.read('MIST_manifest.json'));data={}
        for sys,bands in [('DECam',['DECam_g','DECam_r','DECam_i']),('HSC',['hsc_g','hsc_i']),('UBVRIplus',['Bessell_V'])]:
            data[sys]={}
            for e in man['systems'][sys]['members']:
                for t,v in read(z,e,bands).items():data[sys][(e['feh'],t)]=v
            print(sys,len(data[sys]),flush=True)
        assert set(data['DECam'])==set(data['HSC'])==set(data['UBVRIplus'])
        for (feh,t),(phys,mag) in sorted(data['DECam'].items()):
            for sys in ('HSC','UBVRIplus'):assert np.array_equal(phys,data[sys][(feh,t)][0])
            mass=phys[:,2];phase_raw=phys[:,-1].astype(int);phase=phase_raw.copy();phase[(phys[:,0]>=1409)&(phase_raw==5)]=6;assert np.all(np.diff(mass)>=0)
            w,d=weights(mass);f=10**(-.4*mag);hf=10**(-.4*data['HSC'][(feh,t)][1]);vf=10**(-.4*data['UBVRIplus'][(feh,t)][1]);assert np.isfinite(f).all()
            r=dict(feh=feh,logage=t,age=10**(t-9),n=len(w),phase_relabel_count=int((phase!=phase_raw).sum()),phases={str(p):int((phase==p).sum()) for p in np.unique(phase)},complete=all(p in phase for p in (2,3,4,5,6)) and phys[-1,0]==1710,decam=moment(f,w),hsc=moment(hf,w),v=moment(vf,w))
            r['phase_Q_fraction']={str(p):np.sum(w[phase==p,None]*f[phase==p]**2,axis=0)/np.diag(r['decam']['m2']) for p in np.unique(phase)}
            qlin=r['decam']['m2']-((np.diff(f,axis=0).T*d)@np.diff(f,axis=0))/6;r['linear_flux_quadrature_delta_M']=-2.5*np.log10(np.diag(qlin)/np.diag(r['decam']['m2']))
            special=np.isin(phase,[4,5])&(phys[:,4]<3.6)
            nf,bad=interp(axes,g,np.column_stack([np.full(len(w),feh),phys[:,5],phys[:,4]]));nf*=10**phys[:,6,None];bad|=~np.isfinite(nf).all(axis=1)|(nf<=0).any(axis=1);fallback=bad|special
            r['hybrid']=moment(np.where(fallback[:,None],f[:,:2],nf),w);r['unsupported_count']=int(bad.sum());r['special_cool_agb_count']=int(special.sum());r['fallback_Q_fraction_DECam']=np.sum(w[fallback,None]*f[fallback,:2]**2,axis=0)/np.diag(r['decam']['m2'])[:2];r['fallback_S_fraction_DECam']=np.sum(w[fallback,None]*f[fallback,:2],axis=0)/r['decam']['m1'][:2]
            if not bad.any():r['native_raw']=moment(nf,w)
            r['hsc_mask']={str(c):moment(hf,w*(data['HSC'][(feh,t)][1][:,0]>=c))['M'] for c in [-5.5,-4.5,-3.5]};rows.append(r)
    full=[r for r in rows if r['complete']];old=[r for r in full if r['age']>=6];print('complete',len(full),'old',len(old),flush=True)
    res={name:{b:bounds(sel,b,obs) for b in ('decam','hybrid')} for name,sel in [('old',old),('all',full),('metalpoor_old',[r for r in old if -2<=r['feh']<=-1.5])]}
    color_sel=[r for r in old if abs(-2.5*np.log10(r['hsc']['m1'][0]/r['hsc']['m1'][1])-.81)<=.04]
    res['HSC_color_selected_old']={b:bounds(color_sel,b,obs) for b in ('decam','hybrid')}
    res['HSC_color_selected_old']['n']=len(color_sel)
    res['old']['fallback_Q_quantiles']=np.quantile([r['fallback_Q_fraction_DECam'] for r in old],[0,.5,1],axis=0)
    res['old']['phase_Q_median']={p:np.median([r['phase_Q_fraction'][p] for r in old],axis=0) for p in ('2','3','4','5','6')}
    res['old']['max_quadrature_delta_M']=np.max([r['linear_flux_quadrature_delta_M'] for r in old],axis=0)
    res['old']['max_HSC_mask_delta_M']=np.max([np.abs(r['hsc_mask']['-3.5']-r['hsc_mask']['-5.5']) for r in old],axis=0)
    res['old']['pure_C3K_n']=sum('native_raw' in r for r in old)
    pgrid,_=load_grid(root/'BK5N_CMD_grid','decam')
    res['matched_10Gyr']=[dict(feh=z,MIST=next(r['decam']['M'] for r in old if r['age']==10 and r['feh']==z),PARSEC=pgrid[(10.,z)]['scenarios']['0.0']['M'],PARSEC_flags=pgrid[(10.,z)]['flags']) for z in (-2.,-1.5,-1.)]
    counts={};best={}
    for band in ('decam','hybrid'):
        for group in ('intermediate','young'):
            first=[r for r in full if r['age']>=10];second=[r for r in full if (6<=r['age']<10 if group=='intermediate' else r['age']<4)];n=nc=nm=0;top=[];gr_max=-99
            for a in first:
                for b in second:
                    for f in np.linspace(0,.5,11):
                        wa=(1-f)/a['v']['m1'][0];wb=f/b['v']['m1'][0]
                        def mix(sys):
                            s=wa*a[sys]['m1']+wb*b[sys]['m1'];q=wa*a[sys]['m2']+wb*b[sys]['m2'];return s,-2.5*np.log10(np.diag(q)/s)
                        H,HM=mix('hsc');S,M=mix(band);gi=-2.5*np.log10(H[0]/H[1]);gr=M[0]-M[1];ri=M[1]-HM[1];n+=1
                        if abs(gi-.81)>.04:continue
                        nc+=1;gr_max=max(gr_max,gr);nm+=int(2.301102764<=gr<=2.412298444 and obs['ri_range'][0]<=ri<=obs['ri_range'][1]);score=(gr-2.3567)**2+(ri-obs['ri_median'])**2
                        top.append(dict(score=score,old=[a['age'],a['feh']],second=[b['age'],b['feh']],fV=f,gi=gi,gr=gr,ri=ri,M=M))
            counts[band+'_'+group]=dict(tried=n,color_pass=nc,both_pass=nm,max_gr_color_pass=gr_max);best[band+'_'+group]=sorted(top,key=lambda x:x['score'])[:5]
    dump(out,dict(status='MIST_PROXY_AND_HYBRID_NOT_ADOPTED',science_adopted=False,manifest=man,spectral_hashes=hashes,rows=rows,summary=res,counts=counts,best=best,notes=['Three MIST -2.0 phase labels continued as 5 beyond EEP 1408; phase bins inferred from matching complete table sequences, not independent evolutionary tracks.','Hybrid uses DECam fallback for unsupported C3K and cool AGB; not native BASS.','IMF continuous Kroupa slopes 1.3,2.3; not identical binary-corrected PARSEC prescription.','Young logage 9.30 included (1.995 Gyr); no age interpolation.','MIST tabulated AGB spectra not independently validated.']))
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--archive',type=Path,default=Path('BK5N_SBF08_MIST_RETURN.zip'));p.add_argument('--root',type=Path,default=Path('bk5n_audit_work'));p.add_argument('--output',type=Path,default=Path('BK5N_SBF08_audit.json'));a=p.parse_args();main(a.archive,a.root,a.output)
