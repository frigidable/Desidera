"""SBF17L: conditional compact source + diffuse galaxy test for KDG64.

Freeze the native mask, sky, PSFs, core-aware splits and training-derived
ellipse in each fold. No automatic membership or SBF-ready model.
"""
from __future__ import annotations
import argparse
import io
import json
from pathlib import Path
import subprocess
import time
import zipfile
import numpy as np
from scipy.ndimage import map_coordinates
from scipy.optimize import least_squares
from scipy.signal import fftconvolve

from sbf_benchmark import ROOT, BANDS, encode, digest, sha, locked, provenance
from sbf_benchmark_scene import receipt
from sbf_benchmark_psf import clean, select_case, verify_originals
from sbf_benchmark_geometry import (psf_receipt, read_catalogues, partition,
    load_brick, source_mask, model_flux)
from sbf_benchmark_mask_audit import read_previous, near_profile_bounds
from sbf_benchmark_block_resolution import (POLICY, checked_members, load_parent,
    ellipse_radius, free_models, block_means)
from sbf_benchmark_core_profile import load_blocks, tile_layout, evaluate
from lsbpipe.photometry.radial_models import sersic_intensity
from lsbpipe.photometry.residual_sky_diagnostic import predict
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

SOURCE_ID=3208
WIDTHS={"point":0.,"gauss07":.7,"gauss14":1.4}
FOLDS=("B16C","B8A","B8B")


def load_core(path, parents, reviewed, arrays, blocks):
    raw=checked_members(path,160*1024**2)
    rep=json.loads(raw["core-profile-report.json"])
    if (rep["schema"]!="desidera.sbf17.core-profile/1"
            or rep["status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or rep["parents"]!=parents or rep["mask_policy"]!=POLICY
            or any(rep[k] is not False for k in ("science_adopted","photometry_adopted","distance_measured"))
            or rep["originals_unchanged"] is not True or rep["tracked_checkout_clean"] is not True
            or rep["object"]!=reviewed["object"] or rep["brick"]!=reviewed["brick"]
            or rep["settings"]!=reviewed["settings"] or rep["window_xyxy"]!=reviewed["window_xyxy"]
            or rep["valid_sha256"]!=native_boolean_mask_sha256(arrays[POLICY])
            or rep["frozen_sky"]!=reviewed["frozen_sky"]
            or rep["radial_reference_midpoint"]!=blocks["radial_reference_midpoint"]
            or set(rep["trials"])!=set(FOLDS)):
        raise ValueError("Core receipt lineage mismatch")
    with np.load(io.BytesIO(raw["core-profile-scene.npz"]),allow_pickle=False) as z:
        for k in ("region","east_arcsec","north_arcsec","g_sky_subtracted_nMgy","r_sky_subtracted_nMgy","valid"):
            if not np.array_equal(arrays[POLICY if k=="valid" else k],z[k],equal_nan=True):
                raise ValueError("Core scene differs: "+k)
        ca={}
        for name in FOLDS:
            t=rep["trials"][name]
            if t["status"]!="EVALUATED_NOT_ADOPTED" or not t["sersic_fit"]["candidates"]["constant"]["conditional_fit_pass"]:
                raise ValueError("Core Sersic fit blocked")
            for part in ("train","holdout"):
                k=name+"_"+part
                if native_boolean_mask_sha256(z[k])!=t[{"train":"training","holdout":"holdout"}[part]+"_mask_sha256"]:
                    raise ValueError("Core split hash mismatch")
                ca[k]=z[k]
            for b in BANDS:
                k=name+"_sersic_"+b;ca[k]=z[k]
    return rep,ca


def source_template(shape,x,y,sigma_pix,kernel):
    """Unit-flux PSF-forward template; sigma=0 uses bilinear pixel deposition."""
    ny,nx=shape
    if not np.isfinite([x,y,sigma_pix]).all() or sigma_pix<0 or not (1<x<nx-2 and 1<y<ny-2):
        raise ValueError("Invalid source position or width")
    k=np.asarray(kernel,float)
    if k.ndim!=2 or any(s%2!=1 for s in k.shape) or np.any(k<0) or not np.isclose(k.sum(),1.,atol=1e-8,rtol=0):
        raise ValueError("Expected normalized finite PSF")
    delta=np.zeros(shape,float)
    if sigma_pix==0:
        ix,iy=int(np.floor(x)),int(np.floor(y));fx=x-ix;fy=y-iy
        delta[iy:iy+2,ix:ix+2]=np.outer([1-fy,fy],[1-fx,fx])
    else:
        yy,xx=np.ogrid[:ny,:nx]
        delta=np.exp(-.5*((xx-x)**2+(yy-y)**2)/sigma_pix**2)
        delta/=delta.sum()
    model=fftconvolve(delta,k,mode="same")
    # FFT round-off only; no renormalization for missing footprint.
    model=np.maximum(model,0.)
    if not np.isclose(model.sum(),1.,atol=1e-8,rtol=0):
        raise ValueError("Source template footprint truncated")
    return model


def fit_band(radius,im,k,template,valid,layout,initial,bounds,scale):
    tile,ids,counts,nt,tr,te,trmask,temask=layout
    obs=block_means(im,valid,tile,ids,counts,nt)
    col=block_means(template,valid,tile,ids,counts,nt)
    if np.max(col[tr])<=0 or np.sum(template[trmask])<.01:
        raise ValueError("Insufficient source template training support")
    lo,hi=np.log(np.asarray(bounds,float))
    # Fourth parameter is flux in units of 10 nMgy. A permissive finite
    # upper bound prevents an unconstrained singular core solution.
    lower=np.r_[lo,0.];upper=np.r_[hi,100.]
    x0=np.r_[np.clip(np.asarray(initial,float),lo+1e-10,hi-1e-10),.5]
    def predict(z):
        diffuse=fftconvolve(sersic_intensity(radius,*np.exp(z[:3])),k,mode="same")
        return block_means(diffuse,valid,tile,ids,counts,nt)+10*z[3]*col
    f=least_squares(lambda z:(predict(z)[tr]-obs[tr])/scale,x0,bounds=(lower,upper),
        loss="soft_l1",f_scale=3.,x_scale="jac",max_nfev=100,ftol=1e-8,xtol=1e-8,gtol=1e-8)
    profile=np.exp(f.x[:3]);flux=float(10*f.x[3])
    diffuse=fftconvolve(sersic_intensity(radius,*profile),k,mode="same")
    total=diffuse+flux*template
    # Report singular-value condition and bound proximity, not a significance.
    sv=np.linalg.svd(f.jac,compute_uv=False)
    relative=(f.x-lower)/(upper-lower)
    return total,diffuse,dict(success=bool(f.success),message=str(f.message),
        nfev=int(f.nfev),profile_parameters=profile,source_flux_nMgy=flux,
        source_ab_mag=float(22.5-2.5*np.log10(flux)) if flux>0 else None,
        training_template_fraction=float(template[trmask].sum()),
        holdout_template_fraction=float(template[temask].sum()),
        valid_template_fraction=float(template[valid].sum()),
        jacobian_rank=int(np.linalg.matrix_rank(f.jac)),
        jacobian_condition=float(sv[0]/sv[-1]) if sv[-1]>0 else None,
        profile_near_bound=bool(np.any((relative[:3]<.001)|(relative[:3]>.999))),
        source_upper_near_bound=bool(relative[3]>.999),
        source_zero_near_bound=bool(flux<.01),
        training_robust_objective=float(2*f.cost))


def local_metrics(im,model,rr,layout,valid):
    _,_,_,_,_,_,trmask,temask=layout
    out={}
    for name,m in (("all",valid),("train",trmask),("holdout",temask)):
        vals=[]
        for r in (1.,2.,3.,5.,7.,10.):
            sel=m&(rr<=r);res=im[sel]-model[sel]
            vals.append(dict(radius_arcsec=r,pixels=int(sel.sum()),
                signed_residual_nMgy=float(res.sum()),
                residual_mae_nMgy_pix=float(np.abs(res).mean()) if len(res) else None,
                fractional_residual=float(res.sum()/model[sel].sum()) if len(res) and model[sel].sum()>0 else None))
        out[name]=vals
    return out


def run(cache,case,hit,inv,psf,kernels,old,parent,arrays,core,ca):
    settings=old["settings"];outer=settings["target_radius_arcsec"]
    target=(case["object"]["ra_deg"],case["object"]["dec_deg"])
    if old["object"]["id"]!="DEV-KDG64" or hit["name"]!="1515p677":
        raise ValueError("KDG64 development experiment only")
    entries=case["manifest"]["products"]
    rows=read_catalogues(cache,entries)
    central,other,excluded=partition(rows,hit["name"],old["target_candidate"]["objid"])
    if central!=old["target_candidate"] or excluded!=old["excluded_catalogue_counterparts"]:
        raise ValueError("Catalogue counterpart changed")
    seeing=max(psf["bands"][b]["seeing_prior"]["psfsize_arcsec"] for b in BANDS)
    w,scale,box,e,n,rad,data=load_brick(cache,hit,entries,inv,target,outer+15.)
    region=rad<=outer;pad=15
    region[:pad]=region[-pad:]=False;region[:,:pad]=region[:,-pad:]=False
    common=np.logical_and.reduce([data[b]["valid"]&data[b]["primary"]&~data[b]["bright_veto"] for b in BANDS])
    baseline=common&~source_mask(w,box,other,seeing,scale,cap=30.)
    if (list(box)!=parent["window_xyxy"] or not np.isclose(scale,parent["pixel_scale_arcsec"],atol=1e-12,rtol=0)
            or any(not np.array_equal(a,arrays[k]) for k,a in
                   (("region",region),("common",common),("baseline",baseline),
                    ("east_arcsec",e.astype(np.float32)),("north_arcsec",n.astype(np.float32))))):
        raise ValueError("Native geometry or baseline not reproduced")
    valid=arrays[POLICY]
    if np.any(valid&~(common&region)):
        raise ValueError("Frozen mask includes invalid pixels")
    sky={b:old["sky"][b]["constant"] for b in BANDS}
    if sky!=parent["frozen_sky"] or any(v["status"]!="SKY1_CONDITIONAL_NOT_ADOPTED" for v in sky.values()):
        raise ValueError("Frozen sky changed")
    images=[data[b]["image"]-predict(sky[b]["fit"],e,n) for b in BANDS]
    for b,im in zip(BANDS,images):
        if not np.array_equal(im.astype(np.float32),arrays[b+"_sky_subtracted_nMgy"],equal_nan=True):
            raise ValueError("Native image replay differs")
    sources=[r for r in other if r["brick"]==hit["name"] and r["objid"]==SOURCE_ID]
    if len(sources)!=1 or sources[0]["type"]!="SER" or sources[0]["ref_cat"] or sources[0]["ref_id"]:
        raise ValueError("Unexpected compact source identity")
    src=sources[0]
    x,y=w.all_world2pix([[src["ra"],src["dec"]]],0)[0]-np.asarray(box[:2])
    pe,pn=[float(map_coordinates(k,[[y],[x]],order=1)[0]) for k in (e,n)]
    if not 3.5<np.hypot(pe,pn)<4.1:raise ValueError("Source location differs")
    rr=np.hypot(e-pe,n-pn);rho=ellipse_radius(e,n,core["radial_reference_midpoint"])
    templates={name:{b:source_template(valid.shape,x,y,sigma/scale,kernels[b]) for b in BANDS}
               for name,sigma in WIDTHS.items()}
    config=core["fit_config"];bounds=np.asarray(config["profile_bounds"])
    trials={}
    exported={"region":region,"valid":valid,"east_arcsec":e.astype(np.float32),"north_arcsec":n.astype(np.float32),
              **{b+"_sky_subtracted_nMgy":im.astype(np.float32) for b,im in zip(BANDS,images)}}
    for fold in FOLDS:
        fit=core["trials"][fold]["sersic_fit"];c=fit["candidates"]["constant"]
        layout=tile_layout(valid,fit)
        tile,ids,counts,nt,tr,te,trmask,temask=layout
        if not (np.array_equal(trmask,ca[fold+"_train"]) and np.array_equal(temask,ca[fold+"_holdout"])):
            raise ValueError("Frozen core split differs")
        scales=fit["block_scales"];radius=ellipse_radius(e,n,c["midpoint"])
        baseline_models=free_models(e,n,kernels,c)
        for i,b in enumerate(BANDS):
            obs=block_means(images[i],valid,tile,ids,counts,nt)
            pre=block_means(baseline_models[b],valid,tile,ids,counts,nt)
            if (not np.allclose(obs,fit["observed_block_means"][i],rtol=0,atol=1e-9)
                    or not np.allclose(pre,c["prediction"][i],rtol=0,atol=1e-8)
                    or not np.allclose(baseline_models[b],ca[fold+"_sersic_"+b],rtol=1e-6,atol=1e-9)):
                raise ValueError("Core baseline replay differs")
        row={"sersic_only":dict(status="PARENT_REPRODUCED",
            matched=evaluate(baseline_models,images,valid,region,rho,layout,scales),
            local={b:local_metrics(im,baseline_models[b],rr,layout,valid) for b,im in zip(BANDS,images)})}
        exported.update({fold+"_sersic_only_"+b:m.astype(np.float32) for b,m in baseline_models.items()})
        for name in WIDTHS:
            models={};parameters={};diffuse={}
            try:
                for i,b in enumerate(BANDS):
                    m,d,p=fit_band(radius,images[i],kernels[b],templates[name][b],valid,layout,
                        c["log_profile_parameters"][i],bounds[:,i,:],scales[i])
                    p["diffuse_model_flux"]=model_flux(*p["profile_parameters"],float(c["midpoint"][2]),scale,outer)
                    p["conditional_fit_pass"]=bool(p["success"] and p["jacobian_rank"]==4
                        and not p["profile_near_bound"] and not p["source_upper_near_bound"])
                    models[b]=m;diffuse[b]=d;parameters[b]=p
                row[name]=dict(status="EVALUATED_NOT_ADOPTED",parameters=parameters,
                    matched=evaluate(models,images,valid,region,rho,layout,scales),
                    local={b:local_metrics(im,models[b],rr,layout,valid) for b,im in zip(BANDS,images)})
                for b in BANDS:
                    exported[fold+"_"+name+"_"+b]=models[b].astype(np.float32)
                    # Only save the compact component in a small native cutout.
                    l,r=int(x)-64,int(x)+65;bot,top=int(y)-64,int(y)+65
                    exported[fold+"_"+name+"_"+b+"_source_cutout"]=(models[b]-diffuse[b])[bot:top,l:r].astype(np.float32)
            except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                row[name]=dict(status="FIT_BLOCKED",reason=str(exc))
            print(fold,name,row[name]["status"],flush=True)
        trials[fold]=row
    buf=io.BytesIO();np.savez_compressed(buf,**exported)
    return dict(trials=trials,source=src,source_xy_window=[float(x),float(y)],
        source_offset_arcsec=[pe,pn],intrinsic_gaussian_sigma_arcsec=WIDTHS,
        valid_pixels=int(valid.sum()),valid_sha256=native_boolean_mask_sha256(valid),
        window_xyxy=list(box),pixel_scale_arcsec=float(scale)),buf.getvalue()


def figures(result,raw):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    members={}
    pe,pn=result["source_offset_arcsec"]
    x,y=result["source_xy_window"];sl=np.s_[int(y)-48:int(y)+49,int(x)-48:int(x)+49]
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        e,n=a["east_arcsec"][sl],a["north_arcsec"][sl];v=a["valid"][sl]
        extent=[float(e[0,0]),float(e[0,-1]),float(n[0,0]),float(n[-1,0])]
        for fold,row in result["trials"].items():
            names=["sersic_only"]+[k for k in WIDTHS if row[k]["status"]=="EVALUATED_NOT_ADOPTED"]
            fig,axes=plt.subplots(2,len(names)+1,figsize=(3*(len(names)+1),6),
                                 squeeze=False,layout="constrained")
            try:
                for i,b in enumerate(BANDS):
                    im=a[b+"_sky_subtracted_nMgy"][sl];base=im-a[fold+"_sersic_only_"+b][sl]
                    lim=max(float(np.percentile(abs(base[v]),99)),1e-9)
                    lo,hi=np.percentile(im[v],[5,99.5])
                    panels=[("Observed",im,False)]+[(k+" residual",im-a[fold+"_"+k+"_"+b][sl],True) for k in names]
                    for j,(label,img,res) in enumerate(panels):
                        ax=axes[i,j]
                        ax.imshow(np.where(v,img,np.nan),origin="lower",extent=extent,
                            cmap="RdBu_r" if res else "gray",vmin=-lim if res else lo,vmax=lim if res else hi)
                        ax.plot(pe,pn,"+",color="orange");ax.set(title=b+" | "+label,
                            xlim=(pe+10,pe-10),ylim=(pn-10,pn+10),xlabel="East (arcsec)",ylabel="North (arcsec)")
                fig.suptitle("KDG 64 | "+fold+" | conditional compact-source residuals")
                f=io.BytesIO();fig.savefig(f,format="png",dpi=150);members["compact-"+fold+".png"]=f.getvalue()
            finally:plt.close(fig)
    return members


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","psf","geometry","reviewed","decision","blocks","core","cache","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args(argv);start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():p.error("Need unused output in existing parent")
    old=read_previous(a.geometry)
    if old["input_sha256"]!=sha(a.input) or old["psf_sha256"]!=sha(a.psf):
        raise ValueError("Geometry receipt lineage mismatch")
    parent,arrays=load_parent(a.reviewed,a.decision,a.geometry,old,a.input,a.psf)
    parents={k+"_sha256":sha(getattr(a,k)) for k in ("input","psf","geometry","reviewed","decision")}
    blocks=load_blocks(a.blocks,parents,parent,arrays)
    parents["blocks_sha256"]=sha(a.blocks)
    core,ca=load_core(a.core,parents,parent,arrays,blocks)
    plan,prior,_,inv=receipt(a.input);case,hit=select_case(plan,prior,old["object"]["id"],old["brick"])
    if case["object"]!=old["object"] or plan["settings"]!=old["settings"]:raise ValueError("Object/settings changed")
    psf,kernels=psf_receipt(a.psf,a.input,plan,inv,case,old["brick"])
    cache=a.cache.resolve(strict=True)
    def dirty():return bool(subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip())
    if dirty():p.error("Tracked checkout changes")
    before=provenance()
    with locked(cache):
        verify_originals(cache,case["manifest"]["products"],inv)
        result,raw=run(cache,case,hit,inv,psf,kernels,old,parent,arrays,core,ca)
        verify_originals(cache,case["manifest"]["products"],inv)
    after=provenance()
    if dirty() or before["git_commit"]!=after["git_commit"]:raise RuntimeError("Checkout changed")
    report=dict(schema="desidera.sbf17.compact-source/1",status="DIAGNOSTIC_NOT_ADOPTED",
        object=old["object"],brick=old["brick"],settings=old["settings"],mask_policy=POLICY,
        science_adopted=False,photometry_adopted=False,distance_measured=False,
        originals_unchanged=True,tracked_checkout_clean=True,provenance=after,
        parents=dict(parents,core_sha256=sha(a.core)),elapsed_seconds=time.perf_counter()-start,
        limitations=["Source chosen after exploratory residual inspection; heldouts are reused, not independent confirmation.",
        "Fixed training-derived ellipse, fixed catalogue source position, circular Gaussian or bilinear point templates.",
        "Finite native PSF cores only; no calibrated wings, noise covariance or injection recovery.",
        "No membership classification, adopted mask or source subtraction for SBF. Source flux not automatically galaxy light."],**result)
    try:visual=figures(result,raw);report["visual_status"]="PNG_WRITTEN"
    except ImportError:visual={};report["visual_status"]="MATPLOTLIB_UNAVAILABLE_NPZ_RETAINED"
    members={"compact-source-report.json":encode(clean(report)),"compact-source-scene.npz":raw,**visual}
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in members.items():z.writestr(k,v)
        z.writestr("manifest.json",encode(dict(files=[dict(path=k,size_bytes=len(v),sha256=digest(v)) for k,v in members.items()])))
    print(a.output,sha(a.output),flush=True)
    return 0 if all(t[k]["status"]=="EVALUATED_NOT_ADOPTED" for t in result["trials"].values() for k in WIDTHS) else 2


if __name__=="__main__":
    raise SystemExit(main())
