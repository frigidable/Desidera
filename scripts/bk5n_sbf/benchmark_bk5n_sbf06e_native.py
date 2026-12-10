"""Direct BASS C3K synthesis for new CMD grid; explicitly incomplete AGB physics.
Use the original hash-matched BASS response files. No photometric color conversion.
All inputs fetched at the pinned FSPS commit, original four spectral hashes verified.
No TRGB fit. Unsupported spectral nodes are rejected, not extrapolated.
"""
import argparse, hashlib, io, json
from pathlib import Path
from urllib.request import urlopen
import numpy as np
from benchmark_bk5n_sbf06c_population import FS, BASE, BLOB, PASS, K, C, trap_weights, band_weights, blob_sha
from benchmark_bk5n_sbf06e import sha,dump,parse,load_grid,csp,audit

Z=np.arange(-2.25,-.749,.25)

def raw(name,cache):
    p=cache/name
    if not p.exists():
        with urlopen('https://raw.githubusercontent.com/'+FS+'/'+BASE+name,timeout=180) as r:b=r.read()
        if name in BLOB and blob_sha(b)!=BLOB[name]:raise ValueError('Git blob mismatch: '+name)
        p.write_bytes(b)
    b=p.read_bytes()
    if name in BLOB and blob_sha(b)!=BLOB[name]:raise ValueError('Git blob mismatch: '+name)
    return b

def interp(axes,grid,points):
    p=np.asarray(points); out=np.zeros((len(p),grid.shape[-1])); bad=np.zeros(len(p),bool); inds=[]; weights=[]
    for i,ax in enumerate(axes):
        val=p[:,i];bad|=(val<ax[0])|(val>ax[-1]);j=np.clip(np.searchsorted(ax,val,side='right')-1,0,len(ax)-2)
        inds.append(j);weights.append((val-ax[j])/(ax[j+1]-ax[j]))
    for i in (0,1):
        for j in (0,1):
            for k in (0,1):
                bits=(i,j,k);w=np.prod([weights[d] if b else 1-weights[d] for d,b in enumerate(bits)],axis=0); v=grid[tuple(inds[d]+b for d,b in enumerate(bits))];use=w>0;bad|=use&~np.isfinite(v).all(axis=1);out[use]+=w[use,None]*v[use]
    return out,bad

def library(gpath,rpath,cache):
    cache.mkdir(parents=True,exist_ok=True); hashes={}; bands=[]
    for p,d in zip((gpath,rpath),PASS):
        b=p.read_bytes();assert sha(b)==d,'Passband digest mismatch: '+str(p);a=np.loadtxt(io.BytesIO(b));bands.append(a[:,[0,3]])
    def get(n):
        b=raw(n,cache);hashes[n]={'sha256':sha(b),'git_blob':blob_sha(b)};return b
    w,t,g=[np.loadtxt(io.BytesIO(get(n)),usecols=0) for n in ('c3k_lr.lambda','logt.dat','logg.dat')]
    assert (len(w),len(t),len(g))==(1936,80,14)
    bw=np.array([band_weights(w,b[:,0],b[:,1]) for b in bands]);bolw=trap_weights(w)*C/w**2; grid=[]
    for z in Z:
        name=f'c3k_lr_feh{z:.2f}_afe+0.0.spec.bin';x=np.frombuffer(get(name),dtype='<f4').reshape(len(g),len(t),len(w));bol=x@bolw;v=x@bw.T;ratio=bol*4*np.pi/(5.670374419e-5*10**(4*t[None,:])); valid=(x[:,:,np.searchsorted(w,5000)-1]>1e-30)&(ratio>.5)&(ratio<2)&(v.min(axis=2)>0)
        grid.append(np.divide(v*K,bol[:,:,None],out=np.full_like(v,np.nan),where=valid[:,:,None]))
    return (Z,g,t),np.array(grid),hashes

def synth(path,axes,grid):
    result={}
    for file in sorted(path.glob('decam_*.txt')):
        b=file.read_bytes();txt=b.decode('utf8');_,meta=parse(b,('gmag','rmag','imag'));h=next(l for l in txt.splitlines() if l.startswith('# Zini'));cols=h.lstrip('#').split();ix={n:cols.index(n) for n in ('MH','logAge','Mini','int_IMF','logL','logTe','logg','label','C_O','tau1m')};a=np.loadtxt(io.StringIO(txt),ndmin=2)
        for z,age in np.unique(a[:,[ix['MH'],ix['logAge']]],axis=0):
            x=a[(a[:,ix['MH']]==z)&(a[:,ix['logAge']]==age)];key=(round(float(10**(age-9)),3),round(float(z),3));base=meta[key];flags=list(base['flags']);di=np.diff(x[:,ix['int_IMF']]);live=x[:,ix['logL']]>-9;d=np.where(live[:-1]&live[1:],di,0.);w=(np.r_[d,0]+np.r_[0,d])/2;keep=w>0;xx=x[keep];ww=w[keep];p=xx[:,ix['label']];agb=(p==7)|(p==8);special=agb&((xx[:,ix['logTe']]<3.6)|(xx[:,ix['C_O']]>1)|(xx[:,ix['tau1m']]>0))
            # C3K has no special cool/carbon AGB library or circumstellar dust.
            if special.any():flags.append('SPECIAL_AGB_ATMOSPHERE_OR_DUST_REQUIRED')
            f,bad=interp(axes,grid,xx[:,[ix['MH'],ix['logg'],ix['logTe']]]);f*=10**xx[:,ix['logL'],None]
            if bad.any():flags.append('MISSING_SPECTRAL_INTERPOLATION')
            if key in result:raise ValueError('Duplicate native grid cell')
            out=dict(flags=flags,physical_hash=base['physical_hash'],n=len(xx),unsupported_count=int(bad.sum()),special_agb_count=int(special.sum()))
            if not bad.any() and np.isfinite(f).all() and (f>0).all():
                s=ww@f;q=(f.T*ww)@f;sc={}
                for e in (0.,.5,1.):
                    S=s.copy();Q=q.copy()
                    if e and base['gap']<=1e-3 and live[-2] and not live[-1] and keep[-2]:
                        ff=f[-1];S+=e*di[-1]*ff;Q+=e*di[-1]*np.outer(ff,ff)
                    sc[str(e)]=dict(m1=S,m2=Q,M=-2.5*np.log10(np.diag(Q)/S))
                out['scenarios']=sc
            else:out['flags'].append('NO_NATIVE_MOMENTS')
            result[key]=out
    return result

def search(native,hsc,vgrid,obs):
    common=set(native)&set(hsc)&set(vgrid); good=sorted(k for k in common if not any(g[k]['flags'] for g in (native,hsc,vgrid)) and len({g[k]['physical_hash'] for g in (native,hsc,vgrid)})==1)
    old=[k for k in good if 10<=k[0]<=13]; inter=[k for k in good if 6<=k[0]<10 or 2<=k[0]<=3]; counts={};best=[]
    for ep in ('0.0','0.5','1.0'):
        for group in ('intermediate','young_control'):
            n=nc=nm=0; top=[]
            for k in old:
                for l in inter:
                    if (l[0]<4)!=(group=='young_control'):continue
                    a,b=({s:g[key]['scenarios'][ep] for s,g in [('bass',native),('hsc',hsc),('v',vgrid)]} for key in (k,l))
                    for f in (0,.1,.2,.3,.4,.5):
                        v1=a['v']['m1'][0];v2=b['v']['m1'][0];_,M=csp(a['bass']['m1'],a['bass']['m2'],b['bass']['m1'],b['bass']['m2'],f,v1,v2);H,HM=csp(a['hsc']['m1'],a['hsc']['m2'],b['hsc']['m1'],b['hsc']['m2'],f,v1,v2);gi=-2.5*np.log10(H[0]/H[1]);gr=M[0]-M[1];ri=M[1]-HM[1];n+=1
                        if abs(gi-.81)>.04:continue
                        nc+=1; score=(gr-np.mean(obs['BASS_gr_fluctuation_color0']))**2+(ri-obs['ri_median'])**2
                        match=min(obs['BASS_gr_fluctuation_color0'])<=gr<=max(obs['BASS_gr_fluctuation_color0']) and min(obs['ri_range'])<=ri<=max(obs['ri_range']);nm+=int(match)
                        if len(top)<10 or score<top[-1]['score']:
                            dist=10**(.2*(obs['BASS_r_m0']-M[1]-25));top.append(dict(old=k,second=l,V_light_fraction=f,HSC_gi=gi,M_BASS=M,M_HSC=HM,gr=gr,ri=ri,score=score,scenario_D_median=np.median(dist),scenario_D_range=[dist.min(),dist.max()]));top=sorted(top,key=lambda x:x['score'])[:10]
            counts[ep+'_'+group]={'tried':n,'HSC_color_pass':nc,'both_SBF_colors_envelope_pass':nm};best.extend(dict(endpoint=ep,group=group,**x) for x in top)
    return dict(good_cells=len(good),rejected_cells=sorted(common-set(good)),counts=counts,best=best,warning='No covariance-aware likelihood; nonmatching apertures and full population systematics still unresolved. Strict special AGB rejection can bias grid coverage. No TRGB fit.')

def selftest():
    ax=np.array([0.,1.]);g=np.array([[[[i+j+k] for k in ax] for j in ax] for i in ax]);v,b=interp((ax,ax,ax),g,[[.2,.3,.4],[1.,1.,1.],[2.,0.,0.]]);np.testing.assert_allclose(v[:2,0],[.9,3]);assert list(b)==[False,False,True]
    print('Native interpolation synthetic tests PASS')

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--g',type=Path);p.add_argument('--r',type=Path);p.add_argument('--grid',type=Path,default=Path('BK5N_CMD_grid'));p.add_argument('--cache',type=Path,default=Path('BK5N_CMD_grid')/'C3K');p.add_argument('--output',type=Path,default=Path('BK5N_SBF06E_native_results.json'));p.add_argument('--pilot',type=Path,default=Path('BK5N_SBF06C_native_BASS_pilot.json'));p.add_argument('--previous',type=Path,default=Path('BK5N_SBF06D_moment_audit.json'));p.add_argument('--self-test',action='store_true');a=p.parse_args();selftest()
    if not a.self_test:
        if not a.g or not a.r:p.error('--g and --r required')
        axes,grid,hashes=library(a.g,a.r,a.cache);native=synth(a.grid,axes,grid);h,hs=load_grid(a.grid,'hsc');v,vs=load_grid(a.grid,'v');obs=audit(a.pilot,a.previous)
        dump(a.output,dict(status='C3K_NATIVE_CANDIDATES_NOT_ADOPTED',science_adopted=False,spectral_hashes=hashes,native=[dict(age=k[0],MH=k[1],**r) for k,r in sorted(native.items())],hsc_sources=hs,v_sources=vs,search=search(native,h,v,obs)))
