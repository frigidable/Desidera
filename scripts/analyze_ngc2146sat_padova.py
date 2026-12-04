"""Conditional PARSEC/COLIBRI SSP and two-component SBF forecast.

Read unmodified CMD isochrone tables, derive marginal luminosity functions
from adjacent cumulative-IMF intervals, and compare direct moments with
binned moments. SDSS AB is a proxy, not BASS. No age or distance adoption.
"""
from __future__ import annotations
import argparse
import gzip
import hashlib
import json
from pathlib import Path
import numpy as np
from scipy.optimize import brentq

HASHES={
 "baseline":"a27c94ab76f98d0409adb7c17f3c41a77ae22570e5db574f31bf611c0f21e68f",
 "pilot":"cf1841b180bb3930134d2b03315b01eff63d5543d280b4e53637cf2717245b1f",
 "ccd_review":"a70ee6bf9e4fe067625f3d9a1a75101f83713f7792c0ad6293406410f69e8e7c",
 "ccd_evaluation":"ddc826e8c16179172a4dce8ab90fbfaa194febc91ab3de5e7e083529ad9acd1d"}
AG,AR=.30534089167416095,.20568233679980039
DISTANCES=(4.5,16.1)
REQUIRED=("Zini","MH","logAge","Mini","int_IMF","label","gmag","rmag")
MASS_FRACTIONS=(.001,.003,.01,.03,.1,.3,.5)
AGES=np.arange(70,102)/10.
METALS=np.arange(-22,1,2)/10.
FREQ_BANDS={"fixed":(.04,.20),"exploratory_lower":(.02,.20),
            "exploratory_all_low":(0.,.20)}


def digest(raw):
    return hashlib.sha256(raw).hexdigest()


def load_frozen(path,key):
    raw=path.read_bytes()
    if digest(raw)!=HASHES[key]:
        raise ValueError("Frozen report changed: "+key)
    return json.loads(raw)


def read_isochrones(path):
    raw=path.read_bytes()
    data=gzip.decompress(raw) if raw[:2]==b"\x1f\x8b" else raw
    text=data.decode("utf-8-sig")
    header=None; comments=[]; groups={}; previous=None
    for number,line in enumerate(text.splitlines(),1):
        line=line.strip()
        if not line:
            continue
        if line.startswith("#"):
            fields=line[1:].split()
            comments.append(line)
            if set(REQUIRED)<=set(fields):
                if len(set(fields))!=len(fields) or (header is not None and header!=fields):
                    raise ValueError("Ambiguous/changing CMD columns")
                header=fields
            continue
        if header is None:
            raise ValueError("Missing CMD isochrone header")
        parts=line.split()
        if len(parts)!=len(header):
            raise ValueError(f"Malformed data line {number}")
        selected=[float(parts[header.index(k)]) for k in REQUIRED]
        if not np.isfinite(selected).all():
            raise ValueError(f"Nonfinite required data line {number}")
        key=tuple(selected[:3])
        if key!=previous and key in groups:
            raise ValueError("Repeated noncontiguous isochrone group")
        groups.setdefault(key,[]).append(selected[3:])
        previous=key
    if not groups:
        raise ValueError("No CMD rows")
    evidence="\n".join(comments).lower()
    for token in ("parsec","colibri","kroupa","sdss"):
        if token not in evidence:
            raise ValueError("Missing model provenance token: "+token)
    # The original submission parameters remain user-supplied; header tokens
    # alone do not establish the exact track version, extinction or IMF variant.
    return groups,{"sha256":digest(raw),"bytes":len(raw),
                   "columns":header,"header_comments":list(dict.fromkeys(comments))[:100],
                   "header_provenance_tokens_only":True}


def segment_moments(mag,w,p):
    """Exact integral for magnitude linear in cumulative IMF within segment."""
    bright=np.minimum(mag[:-1],mag[1:])
    a=.4*np.log(10.)*p*np.abs(np.diff(mag))
    ratio=np.ones_like(a)
    nz=a>0
    ratio[nz]=-np.expm1(-a[nz])/a[nz]
    return w*10**(-.4*p*bright)*ratio


def luminosity_function(mag,w,step):
    """Uniform in magnitude on each linear segment; no histogram of rows."""
    n=int(round(35/step))
    edges=np.linspace(-15.,20.,n+1)
    counts=np.zeros(n)
    for m0,m1,weight in zip(mag[:-1],mag[1:],w):
        if weight==0:
            continue
        lo,hi=sorted((m0,m1))
        if hi==lo:
            i=np.searchsorted(edges,lo,side="right")-1
            if lo==edges[-1]:
                i=n-1
            if 0<=i<n:
                counts[i]+=weight
            continue
        a=max(0,np.searchsorted(edges,lo,side="right")-1)
        b=min(n,np.searchsorted(edges,hi,side="left"))
        if b>a:
            overlap=np.maximum(0,np.minimum(hi,edges[a+1:b+1])-np.maximum(lo,edges[a:b]))
            counts[a:b]+=weight*overlap/(hi-lo)
    centers=(edges[:-1]+edges[1:])/2
    return centers,counts


def ssp(key,rows):
    z,mh,age=key
    a=np.asarray(rows,float)
    mass,imf,phase,g,r=a.T
    if len(a)<2 or not np.isfinite(a).all() or np.any(imf<0):
        raise ValueError("Invalid isochrone values")
    # Measured CMD rounding-scale inversions in the supplied grid are all
    # internal to TP-AGB. Do not sort, delete rows, or silently repair other
    # phases or larger excursions.
    dm,di=np.diff(mass),np.diff(imf)
    backwards=(dm<0)|(di<0)
    tp=(phase[:-1]==8)&(phase[1:]==8)
    fixed=np.maximum.accumulate(imf)
    correction=fixed-imf
    if (np.any(backwards&~tp) or np.any(dm < -5e-7) or
            np.any(di < -5e-9) or np.any(correction>5e-9)):
        raise ValueError("Nonmonotonic Mini/int_IMF beyond observed TP-AGB tolerance")
    faint=(g>50)|(r>50)
    # Do not interpret extremely faint TP-AGB values as verified stellar
    # photometry. Retain them in this diagnostic and audit their presence.
    if np.any((g < -50)|(r < -50)) or np.any(faint&(phase!=8)):
        raise ValueError("Unexpected extreme magnitude outside TP-AGB")
    if np.any(g>150) or np.any(r>150):
        raise ValueError("Extreme faint magnitude outside reviewed range")
    w=np.diff(fixed)
    marker=(phase[:-1]==9)|(phase[1:]==9)
    if w.sum()<=0:
        raise ValueError("No positive IMF interval")
    result={"Zini":z,"MH":mh,"logAge":age,"rows":len(a),
            "initial_mass_range_Msun":[float(mass[0]),float(mass[-1])],
            "number_represented_per_initial_Msun":float(w.sum()),
            "int_IMF_endpoints":[float(imf[0]),float(imf[-1])],
            "zero_weight_intervals":int(np.sum(w==0)),
            "tp_agb_rounding_policy":{"backwards_intervals":int(backwards.sum()),
                "max_imf_adjustment":float(correction.max()),
                "sum_imf_adjustment":float(correction.sum()),
                "extreme_faint_rows":int(faint.sum())},
            "label9_adjacent_interval_count":int(marker.sum()),
            "label9_adjacent_imf_weight":float(w[marker].sum())}
    lf={}
    for band,mag in (("g",g),("r",r)):
        l1=segment_moments(mag,w,1); l2=segment_moments(mag,w,2)
        one,two=float(l1.sum()),float(l2.sum())
        if min(one,two)<=0:
            raise ValueError("Nonpositive light moments")
        result[band]={"L1":one,"L2":two,"M_integrated":float(-2.5*np.log10(one)),
                      "Mbar":float(-2.5*np.log10(two/one)),
                      "endpoint_trapezoid_Mbar":float(-2.5*np.log10(
                          (w*(10**(-.8*mag[:-1])+10**(-.8*mag[1:]))/2).sum()/
                          (w*(10**(-.4*mag[:-1])+10**(-.4*mag[1:]))/2).sum())),
                      "lf_convergence":{}}
        # Deliberately omit all label-9-adjacent light as a sensitivity
        # variant, not a replacement prescription for official CMD LFs.
        v1,v2=float(l1[~marker].sum()),float(l2[~marker].sum())
        result[band]["label9_omission_sensitivity"]={
            "L1":v1,"L2":v2,
            "Mbar":float(-2.5*np.log10(v2/v1)) if min(v1,v2)>0 else None}
        for step in (.05,.025):
            centers,c=luminosity_function(mag,w,step)
            b1=float(c@10**(-.4*centers)); b2=float(c@10**(-.8*centers))
            result[band]["lf_convergence"][str(step)]=dict(
                represented_count=float(c.sum()), omitted_count=float(w.sum()-c.sum()),
                L1=b1,L2=b2,Mbar=float(-2.5*np.log10(b2/b1)) if min(b1,b2)>0 else None,
                relative_L1_error=b1/one-1,relative_L2_error=b2/two-1)
            if step==.05:
                lf[band]=c
        # Intervals crossing phase boundaries are not assigned to either phase.
        result[band]["L2_fraction_by_phase"]={
            str(int(p)):float(l2[(phase[:-1]==p)&(phase[1:]==p)].sum()/two)
            for p in np.unique(phase) if p==int(p)}
        result[band]["L2_fraction_cross_phase"]=float(l2[phase[:-1]!=phase[1:]].sum()/two)
    result["gr"]=float(-2.5*np.log10(result["g"]["L1"]/result["r"]["L1"]))
    a1=result["g"]["label9_omission_sensitivity"]["L1"]
    b1=result["r"]["label9_omission_sensitivity"]["L1"]
    result["gr_label9_omission_sensitivity"]=float(-2.5*np.log10(a1/b1)) if min(a1,b1)>0 else None
    return result,lf


def prepare_forecast(b,p,c,e):
    bands=b["stages"]["E_new_annuli"]["bands"]
    flux=np.array([np.sum(bands[k]["record_flux_nMgy"][:5]) for k in ("g","r")])
    C=np.asarray(b["stages"]["F_new_covariance"]["covariance_nMgy2"],float)
    if C.shape!=(20,20):
        raise ValueError("Unexpected covariance order/shape")
    J=np.zeros(20); J[:5]=-2.5/np.log(10)/flux[0]; J[10:15]=2.5/np.log(10)/flux[1]
    color=float(-2.5*np.log10(flux[0]/flux[1])-AG+AR)
    sig=float(np.sqrt(J@C@J))
    area=(e["nominal_scale_arcsec"]/.262)**2
    mean=float(np.sum(bands["r"]["record_flux_nMgy"][1:5])/
               np.sum(bands["r"]["valid_pixel_count"][1:5])*area)
    n=p["stages"]["M_r_sbf_pilot"]["apertures"]["5_25_compact_veto"]["pixels"]/area
    sigma=c["circular_coverage"]["25"]["formal_sigma_nMgy"]["q"][3]
    noise=sigma**2/mean
    k=np.asarray(e["psf_models"]["target"]["normalized_signed_kernel"],float)
    if k.shape!=(31,31) or not np.isclose(k.sum(),1) or np.any(k<0):
        raise ValueError("Unexpected frozen PSF")
    E=abs(np.fft.fft2(k,s=(512,512)))**2
    f=np.fft.fftfreq(512); rad=np.hypot(f[:,None],f[None,:])
    templates={name:E[(rad>0)&(rad>=lo*np.sqrt(area))&(rad<hi*np.sqrt(area))]
               for name,(lo,hi) in FREQ_BANDS.items()}
    return dict(gr=color,sigma_gr=sig,mean_ccd_nMgy=mean,effective_pixels=n,
                sigma_ccd_nMgy=sigma,P1_nMgy=noise,area_ratio=area,
                fft_factor=n/(2*E.size)),templates


def snr(p,noise,factor,E):
    w=1/(noise+p*E)**2
    # Joint unknown constant white-noise amplitude, Schur complement.
    mu=np.sum(w*E)/np.sum(w)
    return float(p*np.sqrt(factor*np.sum(w*(E-mu)**2)))


def amplitude(mbar,d):
    return 10**(.4*(22.5-mbar-5*np.log10(d)-25-AR))


def forecast(mbar,obs,templates):
    return {str(d):{"P0_nMgy":float(amplitude(mbar,d)),
                   "snr":{k:snr(amplitude(mbar,d),obs["P1_nMgy"],obs["fft_factor"],E)
                          for k,E in templates.items()}}
            for d in DISTANCES}


def threshold_table(obs,templates):
    out={}
    for name,E in templates.items():
        out[name]={}
        for target in (2,3,5):
            fun=lambda p:snr(p,obs["P1_nMgy"],obs["fft_factor"],E)-target
            if fun(10.)<=0:
                out[name][str(target)]=None
                continue
            p=brentq(fun,0.,10.)
            out[name][str(target)]={"P0_nMgy":p,"Mbar_max":{str(d):
                float(22.5-2.5*np.log10(p)-5*np.log10(d)-25-AR) for d in DISTANCES}}
    return out


def mixture_scan(rows,obs,templates,thresholds):
    young=[r for r in rows if r["logAge"]<9.]
    old=[r for r in rows if r["logAge"]>=9.]
    if not young or not old:
        return {"status":"NO_YOUNG_OLD_PAIRS"}
    def vector(rs):
        return np.array([[r["g"]["L1"],r["r"]["L1"],r["r"]["L2"]] for r in rs])
    Y,O=vector(young),vector(old)
    out=[]
    for f in MASS_FRACTIONS:
        M=f*Y[:,None,:]+(1-f)*O[None,:,:]
        color=-2.5*np.log10(M[:,:,0]/M[:,:,1])
        mbar=-2.5*np.log10(M[:,:,2]/M[:,:,1])
        sel=abs(color-obs["gr"])<=2*obs["sigma_gr"]
        ya=np.array([r["logAge"] for r in young])[:,None]
        ym=np.array([r["MH"] for r in young])[:,None]
        om=np.array([r["MH"] for r in old])[None,:]
        entry={"young_initial_mass_fraction":f,"pairs_tested":int(sel.size),
               "proxy_color_compatible":int(sel.sum())}
        if sel.any():
            mb=mbar[sel]
            entry["Mbar_r_min_median_max"]=np.percentile(mb,[0,50,100]).tolist()
            for label,func in (("brightest",np.argmin),("faintest",np.argmax)):
                ij=np.argwhere(sel)[func(mb)]
                i,j=map(int,ij)
                entry[label]={"young":[young[i]["logAge"],young[i]["MH"]],
                    "old":[old[j]["logAge"],old[j]["MH"]],"gr":float(color[i,j]),
                    "Mbar_r":float(mbar[i,j]),
                    "young_r_light_fraction":float(f*Y[i,1]/M[i,j,1]),
                    "forecast":forecast(mbar[i,j],obs,templates)}
            entry["forecast_threshold_counts"]={band:{n:{str(d):
                int(np.sum(mb<=q["Mbar_max"][str(d)])) for d in DISTANCES}
                for n,q in ts.items() if q is not None}
                for band,ts in thresholds.items()}
        entry["conditional_subsets"]={}
        for name,mask in (("young_at_least_100Myr",sel&(ya>=8)),
                          ("equal_metallicity",sel&(ym==om)),
                          ("young_at_least_100Myr_equal_metallicity",sel&(ya>=8)&(ym==om)),
                          ("young_r_light_at_most_10percent",sel&(f*Y[:,None,1]/M[:,:,1]<=.1))):
            sub={"count":int(mask.sum())}
            if mask.any():
                sub["brightest_Mbar_r"]=float(mbar[mask].min())
                q=thresholds["fixed"]["3"]
                if q is not None:
                    sub["fixed_snr_ge_3_counts"]={str(d):int(np.sum(mask&(mbar<=q["Mbar_max"][str(d)]))) for d in DISTANCES}
            entry["conditional_subsets"][name]=sub
        out.append(entry)
    return {"status":"COLOR_PROXY_ONLY","rows":out}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--isochrones",required=True,type=Path)
    p.add_argument("--reports",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--lf-output",required=True,type=Path)
    args=p.parse_args()
    if args.output==args.lf_output or any(x.exists() or not x.parent.is_dir()
                                         for x in (args.output,args.lf_output)):
        p.error("Use two new output paths in an existing directory")
    names={"baseline":"pixel-replay-distributed.json","pilot":"pixel-r-sbf-pilot.json",
           "ccd_review":"ccd-r-review.json","ccd_evaluation":"ccd-r-calibration-evaluation.json"}
    b,pilot,c,e=(load_frozen(args.reports/names[key],key) for key in names)
    obs,templates=prepare_forecast(b,pilot,c,e)
    thresholds=threshold_table(obs,templates)
    groups,provenance=read_isochrones(args.isochrones)
    rows=[]; failures=[]; lfs=[]; grid=set()
    for key,values in sorted(groups.items()):
        try:
            row,lf=ssp(key,values)
            ia=int(np.argmin(abs(AGES-key[2]))); im=int(np.argmin(abs(METALS-key[1])))
            if abs(AGES[ia]-key[2])>.025 or abs(METALS[im]-key[1])>.025 or (ia,im) in grid:
                raise ValueError("Unexpected or duplicate requested grid point")
            grid.add((ia,im))
            row["color_offset_sigma"]=(row["gr"]-obs["gr"])/obs["sigma_gr"]
            row["color_proxy_compatible_2sigma"]=abs(row["color_offset_sigma"])<=2
            row["forecast"]=forecast(row["r"]["Mbar"],obs,templates)
            rows.append(row); lfs.append([lf["g"],lf["r"]])
        except ValueError as exc:
            failures.append({"key":key,"error":str(exc)})
    compatible=[r for r in rows if r["color_proxy_compatible_2sigma"]]
    out=dict(schema="desidera.ngc2146sat-padova-ssp/2",
        status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,distance_measured=False,
        covariance_calibrated=False,photometric_system="SDSS_AB_PROXY_NOT_BASS",
        spectroscopic_population_constraint_applied=False,
        provenance=provenance,frozen_report_sha256=HASHES,
        observed_and_forecast_inputs=obs,forecast_frequency_bands_coadd_equivalent=FREQ_BANDS,
        forecast_thresholds=thresholds,expected_grid_points=384,successful_grid_points=len(rows),
        grid_complete=len(grid)==384 and not failures,
        failed_groups=failures,missing_grid=[[float(AGES[i]),float(METALS[j])]
            for i in range(len(AGES)) for j in range(len(METALS)) if (i,j) not in grid],
        ssps=rows,proxy_color_compatible_ssps=len(compatible),
        mixtures=mixture_scan(rows,obs,templates,thresholds),
        limitations=["CMD submission settings not independently verified from header tokens.",
            "LF derived from isochrones; separate official CMD LF not compared yet.",
            "Only represented adjacent IMF intervals; no invented endpoint stars/remnants.",
            "Linear magnitude interpolation; label-9-adjacent omission is sensitivity only; no stochastic rare-phase sampling.",
            "Small TP-AGB IMF reversals corrected by cumulative maximum; extreme faint values retained conditionally, not independently validated.",
            "Color screen is not a likelihood or age/metallicity measurement.",
            "No filter transformation or internal extinction fit; no quantitative spectroscopy constraints.",
            "Forecast homogeneous Gaussian and approximate mask area; not a sensitivity limit."])
    with args.lf_output.open("xb") as f:
        np.savez_compressed(f,edges=np.linspace(-15,20,701),
            bands=np.array(["g","r"]),keys=np.asarray([[r["Zini"],r["MH"],r["logAge"]] for r in rows]),
            counts=np.asarray(lfs))
    out["derived_lf_sha256"]=digest(args.lf_output.read_bytes())
    with args.output.open("x",encoding="utf-8") as f:
        json.dump(out,f,indent=2,allow_nan=False)
    print(f"SSP {len(rows)}/384; color proxy compatible {len(compatible)}; failed {len(failures)}")
    print(args.output)


if __name__=="__main__":
    main()
