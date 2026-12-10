"""SBF17J: native block-resolution control on the frozen KDG64 radius_stress mask.

Keep the same original 64-pixel training and held-out parent tile footprints.
Refine within them only; compare all free models on identical parent holdouts.
No new mask, sky, PSF, adopted photometry or SBF estimate.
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
from scipy.signal import fftconvolve

from sbf_benchmark import ROOT, BANDS, encode, digest, sha, locked, provenance
from sbf_benchmark_scene import receipt
from sbf_benchmark_psf import clean, select_case, verify_originals
from sbf_benchmark_geometry import (psf_receipt, read_catalogues, partition,
    load_brick, source_mask, model_flux)
from sbf_benchmark_mask_audit import read_previous, near_profile_bounds
from benchmark_kdg61_geometry_stability import fit_experimental_constant_geometry
from lsbpipe.photometry.radial_models import EllipseNode, sersic_intensity
from lsbpipe.photometry.residual_sky_diagnostic import predict
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

POLICY="radius_stress"
SIZES=(32,16)
EDGES=(0.,5.,10.,20.,30.,50.,75.,100.,125.,140.)


def checked_members(path,limit):
    with zipfile.ZipFile(path) as z:
        names=z.namelist()
        if (len(names)!=len(set(names)) or sum(r.file_size for r in z.infolist())>limit
                or z.testzip() is not None):
            raise ValueError("Invalid archive")
        members=json.loads(z.read("manifest.json"))["files"]
        if len(members)!=len(names)-1 or {r["path"] for r in members}!=set(names)-{"manifest.json"}:
            raise ValueError("Invalid member list")
        raw={}
        for r in members:
            b=z.read(r["path"])
            if len(b)!=r["size_bytes"] or digest(b)!=r["sha256"]:
                raise ValueError("Member digest mismatch")
            raw[r["path"]]=b
    return raw


def load_parent(path,decision_path,geometry_path,old,input_path,psf_path):
    raw=checked_members(path,128*1024**2)
    rep=json.loads(raw["shred-protection-report.json"])
    if (rep["schema"]!="desidera.sbf17.reviewed-mask-fit/1" or rep["mask_mode"]!="reviewed"
            or any(rep[k] is not False for k in ("science_adopted","photometry_adopted","distance_measured"))
            or rep["originals_unchanged"] is not True or rep["tracked_checkout_clean"] is not True
            or rep["object"]!=old["object"] or rep["brick"]!=old["brick"]
            or rep["settings"]!=old["settings"] or rep["baseline_support"]!=old["fit_support"]
            or rep["window_xyxy"]!=old["native_window_xyxy"]
            or rep["geometry_sha256"]!=sha(geometry_path) or rep["input_sha256"]!=sha(input_path)
            or rep["psf_sha256"]!=sha(psf_path) or rep["decision_sha256"]!=sha(decision_path)):
        raise ValueError("Reviewed receipt lineage mismatch")
    d=checked_members(decision_path,64*1024**2)
    decision=json.loads(d["mask-decision-report.json"])
    if (decision["schema"]!="desidera.sbf17.mask-decisions/1"
            or decision["parents"]!=rep["decision_parents"]
            or any(decision[k] is not False for k in ("science_adopted","photometry_adopted","mask_adopted"))):
        raise ValueError("Decision receipt lineage mismatch")
    with np.load(io.BytesIO(raw["shred-scene.npz"]),allow_pickle=False) as z:
        arrays={k:z[k] for k in ("region","common","baseline",POLICY,
            "central_protected","compact_screen","g_sky_subtracted_nMgy","r_sky_subtracted_nMgy",
            "east_arcsec","north_arcsec",POLICY+"_g_model",POLICY+"_r_model")}
    with np.load(io.BytesIO(d["decision-masks.npz"]),allow_pickle=False) as z:
        if not (np.array_equal(z[POLICY],arrays[POLICY])
                and np.array_equal(z["region"],arrays["region"])
                and np.array_equal(z["common"],arrays["common"]&arrays["region"])
                and np.array_equal(z["original"],arrays["baseline"]&arrays["region"])):
            raise ValueError("Decision masks not exactly reproduced")
    if any(v.shape!=arrays["region"].shape for v in arrays.values()):
        raise ValueError("Inconsistent parent arrays")
    if any(arrays[k].dtype.kind!="b" for k in ("region","common","baseline",POLICY,"central_protected","compact_screen")):
        raise ValueError("Invalid parent masks")
    if not np.array_equal(arrays[POLICY],arrays["region"]&arrays["central_protected"]&arrays["compact_screen"]&arrays[POLICY]):
        raise ValueError("Unexpected common support")
    t=rep["trials"][POLICY]
    if t["status"]!="EVALUATED_NOT_ADOPTED" or not t["result"]["candidates"]["constant"]["conditional_fit_pass"]:
        raise ValueError("Parent free fit blocked")
    if (native_boolean_mask_sha256(arrays[POLICY])!=t["valid_sha256"]
            or int(arrays[POLICY].sum())!=t["retained_pixels"]):
        raise ValueError("Parent mask hash mismatch")
    return rep,arrays


def split_from_parent(result,shape):
    b=result["block_size"]
    ty,tx=result["tile_shape"]
    if b!=64 or shape!=(ty*b,tx*b):
        raise ValueError("Expected complete 64-pixel parent grid")
    ids=np.asarray(result["block_ids"])
    tr,te=(np.asarray(result[k],dtype=bool) for k in ("train","holdout"))
    if (ids.ndim!=1 or ids.dtype.kind not in "iu" or len(np.unique(ids))!=len(ids)
            or np.any(ids<0) or np.any(ids>=ty*tx) or tr.shape!=ids.shape or te.shape!=ids.shape
            or np.any(tr&te) or not np.all(tr|te) or not tr.any() or not te.any()):
        raise ValueError("Invalid parent split")
    train=np.zeros(ty*tx,dtype=bool); held=train.copy()
    train[ids[tr]]=True;held[ids[te]]=True
    return b,train.reshape(ty,tx),held.reshape(ty,tx)


def refine_split(train,held,parent_size,child_size):
    if (parent_size%child_size or child_size<2 or train.shape!=held.shape
            or train.dtype.kind!="b" or held.dtype.kind!="b" or np.any(train&held)):
        raise ValueError("Invalid nested split")
    f=parent_size//child_size
    return tuple(np.repeat(np.repeat(a,f,axis=0),f,axis=1) for a in (train,held))


def ellipse_radius(e,n,midpoint):
    x,y,q,pa=map(float,midpoint);p=np.deg2rad(pa)
    dx,dy=e-x,n-y
    return np.hypot(dx*np.sin(p)+dy*np.cos(p),(dx*np.cos(p)-dy*np.sin(p))/q)


def free_models(e,n,kernels,c):
    radius=ellipse_radius(e,n,c["midpoint"])
    params=np.exp(np.asarray(c["log_profile_parameters"],dtype=float))
    return {b:fftconvolve(sersic_intensity(radius,*v),kernels[b],mode="same")
            for b,v in zip(BANDS,params)}


def block_means(im,mask,tile,ids,counts,nt):
    return np.bincount(tile[mask],weights=im[mask],minlength=nt)[ids]/counts[ids]


def assess(models,images,valid,region,rho,tile,ids,counts,nt,scale):
    out={}
    for b,im in zip(BANDS,images):
        model=models[b];res=im-model
        means=block_means(res,valid,tile,ids,counts,nt)
        rings=[];growth=[]
        for lo,hi in zip(EDGES[:-1],EDGES[1:]):
            m=valid&(rho>=lo)&(rho<hi)
            if not m.any():raise ValueError("Empty common ring")
            rings.append(dict(lo_arcsec=lo,hi_arcsec=hi,pixels=int(m.sum()),
                mean_residual=float(res[m].mean()),median_residual=float(np.median(res[m])),
                fractional_mean_residual=float(res[m].sum()/model[m].sum())))
        for a in (30.,50.,75.,100.,120.,140.):
            dom=region&(rho<=a);v=valid&dom
            obs=float(im[v].sum());fill=float(model[dom&~valid].sum());f=obs+fill
            growth.append(dict(a_arcsec=a,observed_flux_nMgy=obs,model_fill_nMgy=fill,
                hybrid_flux_nMgy=f,hybrid_ab_mag=float(22.5-2.5*np.log10(f)) if f>0 else None,
                pixels=int(v.sum()),guarded_pixels=int(dom.sum())))
        out[b]=dict(matched_parent_holdout_mae=float(np.mean(abs(means))),
            matched_parent_holdout_rmse=float(np.sqrt(np.mean(means**2))),
            matched_parent_holdout_bias=float(np.mean(means)),
            matched_parent_holdout_residuals=means,rings=rings,growth=growth)
    return out


def run(cache,case,hit,inv,psf,kernels,old,parent,arrays):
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
    prior=parent["trials"][POLICY]["result"]
    config=prior["configuration"]
    b64,tr64,te64=split_from_parent(prior,valid.shape)
    ty,tx=tr64.shape;nt=ty*tx
    yy,xx=np.indices(valid.shape);tile=yy//b64*tx+xx//b64
    counts=np.bincount(tile[valid],minlength=nt);used=np.asarray(prior["block_ids"])
    if not np.array_equal(counts[used],prior["block_counts"]):
        raise ValueError("Parent block counts differ")
    heldids=np.flatnonzero(te64.ravel())
    rho=ellipse_radius(e,n,parent["trials"]["compact_screen"]["result"]["candidates"]["constant"]["midpoint"])
    models=free_models(e,n,kernels,prior["candidates"]["constant"])
    for j,(b,im) in enumerate(zip(BANDS,images)):
        obs=block_means(im,valid,tile,used,counts,nt)
        pre=block_means(models[b],valid,tile,used,counts,nt)
        if (not np.allclose(obs,prior["observed_block_means"][j],rtol=0,atol=1e-8)
                or not np.allclose(pre,prior["candidates"]["constant"]["prediction"][j],rtol=0,atol=1e-8)
                or not np.allclose(models[b],arrays[POLICY+"_"+b+"_model"],rtol=1e-6,atol=1e-9)):
            raise ValueError("Native parent model replay differs")
    trials={"B64":dict(status="PARENT_REPRODUCED",free_candidate=prior["candidates"]["constant"],
                       matched=assess(models,images,valid,region,rho,tile,heldids,counts,nt,scale))}
    exported={"region":region,"valid":valid,"east_arcsec":e.astype(np.float32),"north_arcsec":n.astype(np.float32),
              **{b+"_sky_subtracted_nMgy":im.astype(np.float32) for b,im in zip(BANDS,images)},
              **{"B64_"+b+"_model":v.astype(np.float32) for b,v in models.items()}}
    seed=EllipseNode(**config["seed"]);scales=prior["block_scales"]
    initial=config["profile_initial"]
    for size in SIZES:
        name="B"+str(size);train,held=refine_split(tr64,te64,b64,size)
        try:
            fit=fit_experimental_constant_geometry(e,n,images,[kernels[b] for b in BANDS],
                band_order=BANDS,valid=valid,region=region,train_tiles=train,holdout_tiles=held,
                block_size=size,min_block_fraction=config["min_block_fraction"],buffer_tiles=1,
                block_scales=scales,seed=seed,transition_start=config["transition_start"],
                transition_end=config["transition_end"],midpoint_bounds=config["midpoint_bounds"],
                delta_limits=config["delta_limits"],delta_scales=config["delta_scales"],
                profile_initial=initial,profile_bounds=config["profile_bounds"],
                max_nfev=config["max_nfev"],max_work_pixels=config["max_work_pixels"],loss="soft_l1")
            # Verify every accepted child is inside the corresponding frozen parent.
            i=np.asarray(fit["block_ids"]);cy,cx=np.divmod(i,fit["tile_shape"][1])
            factor=b64//size;ptr=tr64[cy//factor,cx//factor];pte=te64[cy//factor,cx//factor]
            if not (np.array_equal(ptr,fit["train"]) and np.array_equal(pte,fit["holdout"])):
                raise RuntimeError("Child split crossed frozen parent")
            for c in fit["candidates"].values():
                c["profile_parameters"]=np.exp(c["log_profile_parameters"])
                c["model_fluxes"]={b:model_flux(*v,float(c["midpoint"][2]),scale,outer)
                    for b,v in zip(BANDS,c["profile_parameters"])}
                c["near_profile_bounds"]=near_profile_bounds(c,config["profile_bounds"])
                c["conditional_fit_pass"]=bool(c["success"] and not c["boundary"] and not c["near_profile_bounds"])
            c=fit["candidates"]["constant"];models=free_models(e,n,kernels,c)
            trials[name]=dict(status="EVALUATED_NOT_ADOPTED",result=fit,
                matched=assess(models,images,valid,region,rho,tile,heldids,counts,nt,scale))
            exported.update({name+"_"+b+"_model":v.astype(np.float32) for b,v in models.items()})
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            trials[name]=dict(status="FIT_BLOCKED",reason=str(exc))
        print(name,trials[name]["status"],flush=True)
    buf=io.BytesIO();np.savez_compressed(buf,**exported)
    return dict(trials=trials,window_xyxy=list(box),pixel_scale_arcsec=float(scale),
        valid_pixels=int(valid.sum()),valid_sha256=native_boolean_mask_sha256(valid),
        matched_parent_holdout_ids=heldids,matched_parent_holdout_counts=counts[heldids],
        training_parent_ids=np.flatnonzero(tr64.ravel()),fit_config=config,
        radial_reference_midpoint=parent["trials"]["compact_screen"]["result"]["candidates"]["constant"]["midpoint"],
        frozen_sky=sky),buf.getvalue()


def figures(result,raw):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    members={}
    names=[k for k,t in result["trials"].items() if "matched" in t]
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        valid=a["valid"];e,n=a["east_arcsec"],a["north_arcsec"]
        extent=[float(e[e.shape[0]//2,0]),float(e[e.shape[0]//2,-1]),
                float(n[0,n.shape[1]//2]),float(n[-1,n.shape[1]//2])]
        fig,axes=plt.subplots(2,len(names)+1,figsize=(3.3*(len(names)+1),7),squeeze=False,layout="constrained")
        try:
            for i,b in enumerate(BANDS):
                im=a[b+"_sky_subtracted_nMgy"];lo,hi=np.percentile(im[valid],[10,99.5])
                axes[i,0].imshow(np.where(valid,im,np.nan),origin="lower",extent=extent,cmap="gray",vmin=lo,vmax=hi)
                axes[i,0].set_title(b+" | observed")
                res=[im-a[k+"_"+b+"_model"] for k in names]
                lim=max(float(np.percentile(np.abs(res[0][valid]),97)),1e-9)
                for j,(k,r) in enumerate(zip(names,res),1):
                    axes[i,j].imshow(np.where(valid,r,np.nan),origin="lower",extent=extent,cmap="RdBu_r",vmin=-lim,vmax=lim)
                    axes[i,j].set_title(b+" | "+k+" residual")
                for ax in axes[i,:]:ax.set(xlim=(50,-50),ylim=(-50,50),xlabel="East (arcsec)",ylabel="North (arcsec)")
            fig.suptitle("KDG 64 | Fixed support, different block sizes; common residual stretch per band")
            buf=io.BytesIO();fig.savefig(buf,format="png",dpi=150);members["block-resolution-residuals.png"]=buf.getvalue()
        finally:plt.close(fig)
        fig,axes=plt.subplots(1,2,figsize=(10,4.5),layout="constrained")
        try:
            for b,ax in zip(BANDS,axes):
                for k in names:
                    rings=result["trials"][k]["matched"][b]["rings"]
                    ax.plot([(r["lo_arcsec"]+r["hi_arcsec"])/2 for r in rings],
                            [100*r["fractional_mean_residual"] for r in rings],".-",label=k)
                ax.axhline(0,color="0.5",lw=.8);ax.set(title=b,xlabel="Semimajor axis (arcsec)",ylabel="Mean residual / model (%)");ax.legend()
            fig.suptitle("KDG 64 | Identical mask and radial reference")
            buf=io.BytesIO();fig.savefig(buf,format="png",dpi=150);members["block-resolution-profiles.png"]=buf.getvalue()
        finally:plt.close(fig)
    return members


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","psf","geometry","reviewed","decision","cache","output"):p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args(argv);start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():p.error("Need unused output in existing parent")
    old=read_previous(a.geometry)
    if old["input_sha256"]!=sha(a.input) or old["psf_sha256"]!=sha(a.psf):
        raise ValueError("Geometry receipt lineage mismatch")
    parent,arrays=load_parent(a.reviewed,a.decision,a.geometry,old,a.input,a.psf)
    plan,prior,_,inv=receipt(a.input);case,hit=select_case(plan,prior,old["object"]["id"],old["brick"])
    if case["object"]!=old["object"] or plan["settings"]!=old["settings"]:raise ValueError("Object/settings changed")
    psf,kernels=psf_receipt(a.psf,a.input,plan,inv,case,old["brick"])
    cache=a.cache.resolve(strict=True)
    def dirty():return bool(subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip())
    if dirty():p.error("Tracked checkout changes")
    before=provenance()
    with locked(cache):
        verify_originals(cache,case["manifest"]["products"],inv)
        result,raw=run(cache,case,hit,inv,psf,kernels,old,parent,arrays)
        verify_originals(cache,case["manifest"]["products"],inv)
    after=provenance()
    if dirty() or before["git_commit"]!=after["git_commit"]:raise RuntimeError("Checkout changed")
    report=dict(schema="desidera.sbf17.block-resolution/1",status="DIAGNOSTIC_NOT_ADOPTED",
        object=old["object"],brick=old["brick"],settings=old["settings"],mask_policy=POLICY,
        science_adopted=False,photometry_adopted=False,distance_measured=False,
        originals_unchanged=True,tracked_checkout_clean=True,provenance=after,
        parents={k+"_sha256":sha(getattr(a,k)) for k in ("input","psf","geometry","reviewed","decision")},
        elapsed_seconds=time.perf_counter()-start,limitations=[
        "Same physical training and holdout parent footprints, but fine-tile eligibility changes actual training pixels.",
        "Same parent holdout pixels for comparison; reused, sparse, not independent observations.",
        "Same conditional PSF core and sky, diagonal block scales and loss; no covariance calibration.",
        "The model-filled aperture growth is not asymptotic photometry; float32 model products visual only.",
        "No physical membership, adopted mask or SBF signal."],**result)
    try:visual=figures(result,raw);report["visual_status"]="PNG_WRITTEN"
    except ImportError:visual={};report["visual_status"]="MATPLOTLIB_UNAVAILABLE_NPZ_RETAINED"
    members={"block-resolution-report.json":encode(clean(report)),"block-resolution-scene.npz":raw,**visual}
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in members.items():z.writestr(k,v)
        z.writestr("manifest.json",encode(dict(files=[dict(path=k,size_bytes=len(v),sha256=digest(v)) for k,v in members.items()])))
    print(a.output,sha(a.output),flush=True)
    return 0 if all(t["status"]!="FIT_BLOCKED" for t in result["trials"].values()) else 2


if __name__=="__main__":
    raise SystemExit(main())
