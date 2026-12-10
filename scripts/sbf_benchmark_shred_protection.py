"""SBF17F/G: KDG64 conditional target-preserving mask experiments.

Reuse frozen SBF17D constant sky and native fitting kernel. Keep all
instrumental exclusions; alternative catalogue masks are diagnostic only.
No membership, photometry, or SBF adoption. No acquisition.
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
from scipy.ndimage import distance_transform_cdt
from scipy.signal import fftconvolve

from sbf_benchmark import ROOT, BANDS, encode, digest, sha, locked, provenance
from sbf_benchmark_scene import receipt
from sbf_benchmark_psf import clean, select_case, verify_originals
from sbf_benchmark_geometry import (psf_receipt, read_catalogues, partition,
    load_brick, source_mask, model_flux, BLOCK)
from sbf_benchmark_mask_audit import read_previous, support_table, near_profile_bounds
from benchmark_kdg61_geometry_stability import fit_experimental_constant_geometry
from lsbpipe.photometry.radial_models import EllipseNode, sersic_intensity
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.residual_sky_diagnostic import predict
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

EXPLICIT_IDS = frozenset((3177,3224,3128,3280,3201,3208,3244,3101))
EXTENDED = frozenset(("EXP","DEV","SER","REX"))


def eligible(row):
    return (row["primary"] and row["type"] in EXTENDED
            and not row["ref_cat"] and row["ref_id"] == 0)


def separation_arcsec(row, target):
    a,d = np.deg2rad([row["ra"],row["dec"]])
    a0,d0 = np.deg2rad(target)
    h = np.sin((d-d0)/2)**2 + np.cos(d)*np.cos(d0)*np.sin((a-a0)/2)**2
    return float(np.rad2deg(2*np.arcsin(np.sqrt(np.clip(h,0,1))))*3600)


def split_hypotheses(rows, brick, target):
    fixed = [s for s in rows if s["brick"] == brick and s["objid"] in EXPLICIT_IDS]
    if len(fixed)!=len(EXPLICIT_IDS) or {s["objid"] for s in fixed}!=EXPLICIT_IDS:
        raise ValueError("Explicit KDG64 candidates missing or nonunique")
    if not all(eligible(s) and separation_arcsec(s,target)<=30. for s in fixed):
        raise ValueError("Explicit candidates no longer meet frozen screen")
    broad = [s for s in rows if eligible(s) and separation_arcsec(s,target)<=30.]
    return {"eight_explicit":fixed,"central_extended_30arcsec":broad}


def target_preservation_hypotheses(rows, contributors):
    """Keep ambiguous extended light; compare PSF+reference and reference-only masks.

    Limit the changed source decisions to rows that actually overlap the
    audited common target region. No membership inference from Tractor type.
    The reference-only control also protects unreferenced PSF detections;
    it is intentionally permissive, not a recommended science mask.
    """
    lookup={(s["brick"],s["objid"]):s for s in rows}
    keys=[(s["brick"],s["objid"]) for s in contributors]
    if len(set(keys))!=len(keys):
        raise ValueError("Nonunique contributor identities")
    local=[]
    for c,key in zip(contributors,keys):
        if key not in lookup or any(lookup[key][k]!=c[k] for k in
                ("type","ref_cat","ref_id","primary","ra","dec","shape_r_arcsec")):
            raise ValueError("Contributor identity changed")
        local.append(lookup[key])
    ambiguous=[s for s in local if not s["ref_cat"] and s["ref_id"]==0]
    return {"psf_and_referenced_only":[s for s in ambiguous if s["type"] in EXTENDED],
            "referenced_only":[s for s in ambiguous if s["type"] in EXTENDED or s["type"]=="PSF"]}


def mask_figure(arrays):
    """Optional PNG for direct inspection, never a science measurement."""
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    with np.load(io.BytesIO(arrays),allow_pickle=False) as d:
        keys=("common","baseline","psf_and_referenced_only","referenced_only")
        labels=("Native validity","Original catalogue","PSF + references","References only")
        region=d["region"]; common=d["common"]&region
        e,n=d["east_arcsec"],d["north_arcsec"]
        extent=[float(e[e.shape[0]//2,0]),float(e[e.shape[0]//2,-1]),
                float(n[0,n.shape[1]//2]),float(n[-1,n.shape[1]//2])]
        fig,axes=plt.subplots(2,4,figsize=(14,7),layout="constrained")
        try:
            for i,b in enumerate(BANDS):
                image=d[b+"_sky_subtracted_nMgy"]
                lo,hi=np.percentile(image[common],[10,99])
                for j,(k,label) in enumerate(zip(keys,labels)):
                    mask=d[k]; ax=axes[i,j]
                    ax.imshow(image,origin="lower",extent=extent,cmap="gray",vmin=lo,vmax=hi,
                              interpolation="nearest")
                    overlay=np.zeros((*mask.shape,4),dtype=np.float32)
                    overlay[region&~mask]=[.79,.21,.23,.78]
                    overlay[~region]=[.14,.14,.14,.85]
                    ax.imshow(overlay,origin="lower",extent=extent,interpolation="nearest")
                    ax.set_xlim(150,-150);ax.set_ylim(-150,150)
                    if i==0:ax.set_title(f"{label}\\n{100*(region&mask).sum()/region.sum():.1f}% retained")
                    if j==0:ax.set_ylabel(b+" / North offset (arcsec)")
                    if i==1:ax.set_xlabel("East offset (arcsec)")
            fig.suptitle("KDG 64 | Conditional target-preserving controls; red = excluded")
            buf=io.BytesIO();fig.savefig(buf,format="png",dpi=150)
            return buf.getvalue()
        finally:
            plt.close(fig)


def load_audit(path, old, geometry_path):
    with zipfile.ZipFile(path) as z:
        names={"mask-audit-report.json","mask-audit.npz","manifest.json"}
        if (len(z.namelist())!=3 or set(z.namelist())!=names
                or sum(v.file_size for v in z.infolist())>16*1024**2
                or z.testzip() is not None):
            raise ValueError("Invalid mask audit archive")
        members=json.loads(z.read("manifest.json"))["files"]
        if len(members)!=2 or {v["path"] for v in members}!=names-{"manifest.json"}:
            raise ValueError("Invalid audit manifest")
        for r in members:
            raw=z.read(r["path"])
            if len(raw)!=r["size_bytes"] or digest(raw)!=r["sha256"]:
                raise ValueError("Audit member hash mismatch")
        a=json.loads(z.read("mask-audit-report.json"))
    if (a["schema"]!="desidera.sbf17.mask-audit/1"
            or a["geometry_sha256"]!=sha(geometry_path)
            or a["input_sha256"]!=old["input_sha256"]
            or a["psf_sha256"]!=old["psf_sha256"]
            or a["object"]!=old["object"] or a["brick"]!=old["brick"]
            or a["settings"]!=old["settings"]
            or a["reproduced_fit_support"]!=old["fit_support"]
            or a["mask_reproduction_exact"] is not True
            or a["counterfactual_masks_adopted"] is not False
            or a["science_adopted"] is not False
            or a["originals_unchanged"] is not True
            or a["tracked_checkout_clean"] is not True):
        raise ValueError("Audit lineage mismatch")
    return a


REVIEW_POLICIES=("central_protected","compact_screen","radius_stress")


def load_decision(path, audit_path, scene_path, metadata_path, audit):
    expected={"mask-decision-report.json","source-decisions.json","decision-masks.npz",
              "kdg64_mask_decisions.py","KDG64_13_mask_decisions.png",
              "KDG64_14_compact_candidates.png","KDG64_15_mask_radial_support.png",
              "manifest.json"}
    with zipfile.ZipFile(path) as z:
        if (len(z.namelist())!=len(expected) or set(z.namelist())!=expected
                or sum(x.file_size for x in z.infolist())>64*1024**2 or z.testzip() is not None):
            raise ValueError("Invalid decision archive")
        members=json.loads(z.read("manifest.json"))["files"]
        if len(members)!=len(expected)-1 or {m["path"] for m in members}!=expected-{"manifest.json"}:
            raise ValueError("Decision manifest mismatch")
        for m in members:
            b=z.read(m["path"])
            if len(b)!=m["size_bytes"] or digest(b)!=m["sha256"]:
                raise ValueError("Decision digest mismatch")
        rep=json.loads(z.read("mask-decision-report.json"))
        rows=json.loads(z.read("source-decisions.json"))
        with np.load(io.BytesIO(z.read("decision-masks.npz")),allow_pickle=False) as d:
            masks={k:d[k] for k in d.files}
    if (rep["schema"]!="desidera.sbf17.mask-decisions/1"
            or any(rep[k] is not False for k in ("science_adopted","photometry_adopted","mask_adopted"))
            or rep["object"]!=audit["object"] or rep["brick"]!=audit["brick"]
            or rep["parents"]!={"audit_sha256":sha(audit_path),"scene_sha256":sha(scene_path),
                                "metadata_sha256":sha(metadata_path)}):
        raise ValueError("Decision lineage mismatch")
    with zipfile.ZipFile(metadata_path) as z:
        m=json.loads(z.read("metadata-report.json"))
        if (m["schema"]!="desidera.sbf17.source-review-metadata/1"
                or m["science_adopted"] is not False
                or m["parents"]["audit_sha256"]!=sha(audit_path)
                or m["parents"]["scene_sha256"]!=sha(scene_path)):
            raise ValueError("Metadata lineage mismatch")
    return rep,rows,masks


def reviewed_masks(decision,audit,other,w,box,scale,seeing,common,region,baseline):
    rep,rows,masks=decision
    def key(r):return r["brick"],r["objid"]
    cat={key(r):r for r in other}
    ar={key(r):r for r in audit["contributors"]}
    rr={key(r):r for r in rows}
    if len(rr)!=len(rows) or set(rr)!=set(ar) or not set(ar)<=set(cat):
        raise ValueError("Decision source identities differ")
    if set(masks)!={"original","psf_reference",*REVIEW_POLICIES,"region","common"}:
        raise ValueError("Unexpected decision mask names")
    if any(v.shape!=region.shape or v.dtype.kind!="b" for v in masks.values()):
        raise ValueError("Invalid frozen masks")
    if not (np.array_equal(masks["region"],region)
            and np.array_equal(masks["common"],common&region)
            and np.array_equal(masks["original"],baseline&region)):
        raise ValueError("Decision native support mismatch")
    src=list(ar.values())
    x,y=w.all_world2pix([r["ra"] for r in src],[r["dec"] for r in src],0)
    xy=np.column_stack((x-box[0],y-box[1]))
    expect=np.array([[r["x_window_pix"],r["y_window_pix"]] for r in src])
    if not np.allclose(xy,expect,rtol=0,atol=1e-8):
        raise ValueError("Source projection differs")
    for a in src:
        c=cat[key(a)];d=rr[key(a)]
        if any(c[k]!=a[k] for k in ("type","primary","ref_cat","ref_id","ra","dec","shape_r_arcsec")):
            raise ValueError("Source identity changed")
        base=min(30.,max(3*seeing,3*(c["shape_r_arcsec"] or 0.)))
        if not np.isclose(base,d["base_radius_arcsec"],rtol=0,atol=1e-12):
            raise ValueError("Base radius mismatch")
        if d["type"]!=c["type"] or d["reference"]!=bool(c["ref_cat"] or c["ref_id"]):
            raise ValueError("Decision class mismatch")
        # No catalogue class gets physical membership from this screen.
        if d["central_psf_protected"] and (d["reference"] or c["type"]!="PSF"):
            raise ValueError("Invalid central protection")
        if d["compact_candidate"] and (d["reference"] or c["type"] not in EXTENDED or not c["primary"]):
            raise ValueError("Invalid compact candidate")
        applied=d["reference"] or c["type"] not in EXTENDED
        central=applied and not d["central_psf_protected"]
        screened=central or d["compact_candidate"]
        radii=[base if applied else 0.,base if central else 0.,base if screened else 0.,
               base*(1.5 if d["radius_stress"] else 1.) if screened else 0.]
        if any(not np.isclose(d[k+"_radius_arcsec"],v,rtol=0,atol=1e-12)
               for k,v in zip(("psf_reference",*REVIEW_POLICIES),radii)):
            raise ValueError("Decision radius mismatch")
    out={}
    for name in ("psf_reference",*REVIEW_POLICIES):
        radii=np.array([rr[key(a)][name+"_radius_arcsec"] for a in src])
        keep=radii>0
        valid=common&region&~circle_union(region.shape,xy[keep],radii[keep]/scale)
        if not np.array_equal(valid,masks[name]):
            raise ValueError("Decision mask does not replay exactly: "+name)
        if name in REVIEW_POLICIES:
            out[name]=(valid,[cat[key(a)] for a,r in zip(src,radii) if r==0])
    return out


def model_residual_figure(arrays):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    with np.load(io.BytesIO(arrays),allow_pickle=False) as d:
        modes=[k for k in REVIEW_POLICIES if k+"_g_model" in d.files]
        if not modes:return None
        e,n=d["east_arcsec"],d["north_arcsec"]
        extent=[float(e[e.shape[0]//2,0]),float(e[e.shape[0]//2,-1]),
                float(n[0,n.shape[1]//2]),float(n[-1,n.shape[1]//2])]
        fig,axes=plt.subplots(len(modes)*2,3,figsize=(10,3.2*len(modes)*2),
                             squeeze=False,layout="constrained")
        try:
            for j,name in enumerate(modes):
                valid=d[name]&d["region"]
                for i,b in enumerate(BANDS):
                    image=d[b+"_sky_subtracted_nMgy"];model=d[name+"_"+b+"_model"]
                    resid=image-model
                    lo,hi=np.percentile(image[valid],[10,99.5])
                    lim=max(float(np.percentile(np.abs(resid[valid]),97)),1e-9)
                    for k,(label,im) in enumerate((("Observed",image),("Model",model),("Residual",resid))):
                        a=axes[2*j+i,k]
                        im=np.where(valid,im,np.nan) if k!=1 else np.where(d["region"],im,np.nan)
                        a.imshow(im,origin="lower",extent=extent,
                                 cmap="RdBu_r" if k==2 else "gray",
                                 vmin=-lim if k==2 else lo,vmax=lim if k==2 else hi,
                                 interpolation="nearest")
                        a.set_xlim(150,-150);a.set_ylim(-150,150)
                        a.set_title(name+" / "+b+" / "+label,fontsize=9)
                        a.set_xlabel("East (arcsec)");a.set_ylabel("North (arcsec)")
            fig.suptitle("KDG 64 | Conditional native-grid free fits; not SBF residuals")
            b=io.BytesIO();fig.savefig(b,format="png",dpi=130);return b.getvalue()
        finally:plt.close(fig)


def run(cache,case,hit,inv,psf,kernels,old,audit,mode="central",decision=None):
    cfg=old["settings"]; outer=cfg["target_radius_arcsec"]
    target=(case["object"]["ra_deg"],case["object"]["dec_deg"])
    if old["object"]["id"]!="DEV-KDG64" or hit["name"]!="1515p677":
        raise ValueError("This is an object-specific development experiment")
    rows=read_catalogues(cache,case["manifest"]["products"])
    central,other,excluded=partition(rows,hit["name"],old["target_candidate"]["objid"])
    if central!=old["target_candidate"] or excluded!=old["excluded_catalogue_counterparts"]:
        raise ValueError("Target counterpart changed")
    seeing=max(psf["bands"][b]["seeing_prior"]["psfsize_arcsec"] for b in BANDS)
    w,scale,box,e,n,rad,data=load_brick(cache,hit,case["manifest"]["products"],inv,target,outer+15.)
    region=rad<=outer
    pad=15
    region[:pad]=region[-pad:]=False
    region[:,:pad]=region[:,-pad:]=False
    common=np.logical_and.reduce([data[b]["valid"]&data[b]["primary"]&~data[b]["bright_veto"] for b in BANDS])
    baseline=common&~source_mask(w,box,other,seeing,scale,cap=30.)
    support=dict(common_primary_flag_clear=int((common&region).sum()),
        retained_pixels=int((baseline&region).sum()),
        valid_sha256=native_boolean_mask_sha256(baseline),
        region_sha256=native_boolean_mask_sha256(region))
    if (support!=audit["reproduced_fit_support"] or list(box)!=old["native_window_xyxy"]
            or not np.isclose(scale,old["pixel_scale_arcsec"],atol=1e-12,rtol=0)):
        raise ValueError("Exact baseline mask replay failed")
    review=(reviewed_masks(decision,audit,other,w,box,scale,seeing,common,region,baseline)
            if mode=="reviewed" else None)
    hypotheses=({k:p[1] for k,p in review.items()} if review is not None else
                split_hypotheses(other,hit["name"],target) if mode=="central" else
                target_preservation_hypotheses(other,audit["contributors"]))
    sky={b:old["sky"][b]["constant"] for b in BANDS}
    if any(v["status"]!="SKY1_CONDITIONAL_NOT_ADOPTED" for v in sky.values()):
        raise ValueError("Frozen constant sky blocked")
    images=[data[b]["image"]-predict(sky[b]["fit"],e,n) for b in BANDS]
    scales=[float(np.median([v["rms_nMgy_pix"] for v in sky[b]["heldout_quadrants"]])) for b in BANDS]
    config=old["trials"]["constant"]["result"]["configuration"]
    ty,tx=baseline.shape[0]//BLOCK,baseline.shape[1]//BLOCK
    iy,ix=np.indices((ty,tx))
    held=(iy%4==1)&(ix%4==1)
    train=distance_transform_cdt(~held,metric="chessboard")>1
    seed=EllipseNode(0.,0.,config["seed"]["q"],config["seed"]["pa_deg"])
    masks={"region":region,"common":common,"baseline":baseline}
    trials={}; models={}
    for name,protect in hypotheses.items():
        ids={(s["brick"],s["objid"]) for s in protect}
        retained=[s for s in other if (s["brick"],s["objid"]) not in ids]
        valid=review[name][0] if review is not None else common&~source_mask(w,box,retained,seeing,scale,cap=30.)
        if review is None and np.any(baseline&~valid):
            raise RuntimeError("Protection cannot remove baseline support")
        masks[name]=valid
        table=support_table(rad,e,n,region,{"valid":valid},outer,scale)
        inner=region&(rad<30.)
        coverage=float((valid&inner).sum()/inner.sum())
        row=dict(protected_sources=[dict(s,separation_arcsec=separation_arcsec(s,target)) for s in protect],
            retained_pixels=int((valid&region).sum()),inner30_coverage=coverage,
            valid_sha256=native_boolean_mask_sha256(valid),ring_support=table)
        # Development guard against fitting a centrally hollow mask.
        # This is not a calibrated scientific acceptance threshold.
        if coverage<.30 or not np.any(valid&region&(rad<10.)):
            trials[name]=dict(row,status="SUPPORT_BLOCKED")
            continue
        initial=[[float(np.clip(np.median(im[valid&region&(rad<20.)]),1e-4,.2)),
                  config["profile_initial"][i][1],1.] for i,im in enumerate(images)]
        try:
            fit=fit_experimental_constant_geometry(e,n,images,[kernels[b] for b in BANDS],
                band_order=BANDS,valid=valid,region=region,train_tiles=train,holdout_tiles=held,
                block_size=BLOCK,min_block_fraction=config["min_block_fraction"],buffer_tiles=1,
                block_scales=scales,seed=seed,transition_start=config["transition_start"],
                transition_end=config["transition_end"],midpoint_bounds=config["midpoint_bounds"],
                delta_limits=config["delta_limits"],delta_scales=config["delta_scales"],
                profile_initial=initial,profile_bounds=config["profile_bounds"],
                max_nfev=config["max_nfev"],max_work_pixels=config["max_work_pixels"],loss="soft_l1")
            for c in fit["candidates"].values():
                c["profile_parameters"]=np.exp(c["log_profile_parameters"])
                c["model_fluxes"]={b:model_flux(*v,float(c["midpoint"][2]),scale,outer)
                    for b,v in zip(BANDS,c["profile_parameters"])}
                c["near_profile_bounds"]=near_profile_bounds(c,config["profile_bounds"])
                c["conditional_fit_pass"]=bool(c["success"] and not c["boundary"] and not c["near_profile_bounds"])
            trials[name]=dict(row,status="EVALUATED_NOT_ADOPTED",result=fit)
            if review is not None:
                c=fit["candidates"]["constant"]
                ee,nn,q,pa=c["midpoint"];p=np.deg2rad(pa)
                dx,dy=e-ee,n-nn
                radius=np.hypot(dx*np.sin(p)+dy*np.cos(p),(dx*np.cos(p)-dy*np.sin(p))/q)
                for b,v in zip(BANDS,c["profile_parameters"]):
                    models[name+"_"+b+"_model"]=fftconvolve(
                        sersic_intensity(radius,*v),kernels[b],mode="same").astype(np.float32)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            trials[name]=dict(row,status="FIT_BLOCKED",reason=str(exc))
        print(name,trials[name]["status"],flush=True)
    # Native sky-subtracted arrays and boolean masks permit visual inspection.
    # No interpolation, source subtraction, or residual/SBF-ready product.
    buf=io.BytesIO()
    np.savez_compressed(buf,**masks,**models,east_arcsec=e.astype(np.float32),north_arcsec=n.astype(np.float32),
        **{b+"_sky_subtracted_nMgy":im.astype(np.float32) for b,im in zip(BANDS,images)})
    return dict(baseline_support=support,window_xyxy=list(box),pixel_scale_arcsec=float(scale),
                frozen_sky=sky,fit_config=config,trials=trials),buf.getvalue()


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("input","psf","geometry","audit","cache","output"):
        p.add_argument("--"+key,type=Path,required=True)
    p.add_argument("--mode",choices=("central","target-preserving","reviewed"),default="central")
    for key in ("decision","scene","metadata"):
        p.add_argument("--"+key,type=Path)
    a=p.parse_args(argv);start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():
        p.error("Need unused output and existing parent")
    old=read_previous(a.geometry)
    if old["input_sha256"]!=sha(a.input) or old["psf_sha256"]!=sha(a.psf):
        raise ValueError("Parent receipt SHA256 mismatch")
    audit=load_audit(a.audit,old,a.geometry)
    if a.mode=="reviewed" and not all((a.decision,a.scene,a.metadata)):
        p.error("Reviewed mode requires --decision, --scene, --metadata")
    decision=load_decision(a.decision,a.audit,a.scene,a.metadata,audit) if a.mode=="reviewed" else None
    plan,prior,_,inv=receipt(a.input)
    case,hit=select_case(plan,prior,old["object"]["id"],old["brick"])
    if case["object"]!=old["object"] or plan["settings"]!=old["settings"]:
        raise ValueError("Parent object/settings mismatch")
    psf,kernels=psf_receipt(a.psf,a.input,plan,inv,case,old["brick"])
    cache=a.cache.resolve(strict=True);before=provenance()
    def dirty():
        return bool(subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip())
    if dirty():p.error("Tracked checkout changes")
    with locked(cache):
        verify_originals(cache,case["manifest"]["products"],inv)
        result,arrays=run(cache,case,hit,inv,psf,kernels,old,audit,mode=a.mode,decision=decision)
        verify_originals(cache,case["manifest"]["products"],inv)
    after=provenance()
    if before["git_commit"]!=after["git_commit"] or dirty():
        raise RuntimeError("Checkout changed during fit")
    report=dict(schema=("desidera.sbf17.shred-protection/1" if a.mode=="central"
                        else "desidera.sbf17.reviewed-mask-fit/1" if a.mode=="reviewed"
                        else "desidera.sbf17.target-preservation/1"),status="DIAGNOSTIC_NOT_ADOPTED",
        mask_mode=a.mode,
        object=old["object"],brick=old["brick"],settings=old["settings"],provenance=after,
        input_sha256=sha(a.input),psf_sha256=sha(a.psf),geometry_sha256=sha(a.geometry),
        audit_sha256=sha(a.audit),originals_unchanged=True,tracked_checkout_clean=True,
        elapsed_seconds=time.perf_counter()-start,science_adopted=False,photometry_adopted=False,
        distance_measured=False,limitations=[
        "Hypotheses do not establish membership. Protected sources may be background galaxies.",
        "Same frozen sky and split but different support; scores cannot be ranked across masks.",
        "30 percent inner support guard is provisional, not validated; no covariance or contamination calibration.",
        "Float32 image cutouts are visual evidence, not precision residuals or SBF data."],**result)
    visual={}
    if a.mode=="reviewed":
        report["decision_sha256"]=sha(a.decision)
        report["decision_parents"]=decision[0]["parents"]
        report["limitations"].append("Reviewed masks are provisional spatial/compact screens, not physical membership. Radius stress only for original contributors.")
        try:
            png=model_residual_figure(arrays)
            if png is not None:visual["native-model-residuals.png"]=png
            report["visual_status"]="PNG_WRITTEN" if png is not None else "NO_EVALUATED_FITS"
        except ImportError:
            report["visual_status"]="MATPLOTLIB_UNAVAILABLE_NPZ_RETAINED"
    if a.mode=="target-preserving":
        try:
            visual["target-preservation.png"]=mask_figure(arrays)
            report["visual_status"]="PNG_WRITTEN"
        except ImportError:
            report["visual_status"]="MATPLOTLIB_UNAVAILABLE_NPZ_RETAINED"
    members={"shred-protection-report.json":encode(clean(report)),"shred-scene.npz":arrays,**visual}
    manifest=dict(files=[dict(path=k,sha256=digest(v),size_bytes=len(v)) for k,v in members.items()])
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in members.items():z.writestr(k,v)
        z.writestr("manifest.json",encode(manifest))
    print(a.output,sha(a.output),flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
