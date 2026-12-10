"""SBF17K: core-aware blocked fitting and monotone PSF-forward radial profile.

Development-only KDG64 experiment. Same frozen native mask, sky and PSF.
Compare Sersic and a positive monotone piecewise-linear intrinsic profile
on identical held-out blocks within each geometry-only spatial split.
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
from scipy.optimize import least_squares, lsq_linear
from scipy.signal import fftconvolve

from sbf_benchmark import ROOT, BANDS, encode, digest, sha, locked, provenance
from sbf_benchmark_scene import receipt
from sbf_benchmark_psf import clean, select_case, verify_originals
from sbf_benchmark_geometry import (psf_receipt, read_catalogues, partition,
    load_brick, source_mask, model_flux)
from sbf_benchmark_mask_audit import read_previous, near_profile_bounds
from sbf_benchmark_block_resolution import (POLICY, EDGES, checked_members,
    load_parent, ellipse_radius, free_models, block_means)
from benchmark_kdg61_geometry_stability import fit_experimental_constant_geometry
from lsbpipe.photometry.radial_models import EllipseNode
from lsbpipe.photometry.residual_sky_diagnostic import predict
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

# Frozen using geometric coverage only, not intensity or residuals.
FOLDS=(("B16C",16,4,1,2,2),("B8A",8,6,2,5,4),("B8B",8,6,2,3,3))
KNOTS=np.array([0.,4.,8.,14.,22.,32.,48.,70.,100.,140.,200.,300.,450.])


def load_blocks(path,parents,reviewed,arrays):
    raw=checked_members(path,128*1024**2)
    rep=json.loads(raw["block-resolution-report.json"])
    if (rep["schema"]!="desidera.sbf17.block-resolution/1"
            or rep["status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or rep["parents"]!=parents or rep["mask_policy"]!=POLICY
            or any(rep[k] is not False for k in ("science_adopted","photometry_adopted","distance_measured"))
            or rep["tracked_checkout_clean"] is not True or rep["originals_unchanged"] is not True
            or rep["object"]!=reviewed["object"] or rep["brick"]!=reviewed["brick"]
            or rep["settings"]!=reviewed["settings"] or rep["window_xyxy"]!=reviewed["window_xyxy"]
            or rep["valid_sha256"]!=native_boolean_mask_sha256(arrays[POLICY])
            or rep["valid_pixels"]!=int(arrays[POLICY].sum())
            or rep["frozen_sky"]!=reviewed["frozen_sky"]
            or rep["radial_reference_midpoint"]!=reviewed["trials"]["compact_screen"]["result"]["candidates"]["constant"]["midpoint"]):
        raise ValueError("Block-resolution lineage mismatch")
    with np.load(io.BytesIO(raw["block-resolution-scene.npz"]),allow_pickle=False) as z:
        for k in ("region","east_arcsec","north_arcsec","g_sky_subtracted_nMgy","r_sky_subtracted_nMgy","valid"):
            a=arrays[POLICY if k=="valid" else k]
            if not np.array_equal(a,z[k],equal_nan=True):
                raise ValueError("Block-resolution array mismatch: "+k)
    for k in ("B32","B16"):
        t=rep["trials"][k]
        if t["status"]!="EVALUATED_NOT_ADOPTED" or not t["result"]["candidates"]["constant"]["conditional_fit_pass"]:
            raise ValueError("Previous resolution control blocked")
    return rep


def make_split(shape,b,period,buffer,oy,ox):
    if (b<2 or any(s%b for s in shape) or period<=2*buffer+1 or buffer<1
            or not 0<=oy<period or not 0<=ox<period):
        raise ValueError("Invalid spatial split")
    yy,xx=np.indices((shape[0]//b,shape[1]//b))
    held=(yy%period==oy)&(xx%period==ox)
    train=distance_transform_cdt(~held,metric="chessboard")>buffer
    return train,held


def tile_layout(valid,fit):
    b=fit["block_size"];ty,tx=fit["tile_shape"];nt=ty*tx
    if valid.shape!=(ty*b,tx*b):
        raise ValueError("Incomplete tile grid")
    yy,xx=np.indices(valid.shape);tile=yy//b*tx+xx//b
    ids=np.asarray(fit["block_ids"]);tr=np.asarray(fit["train"],bool);te=np.asarray(fit["holdout"],bool)
    if (ids.ndim!=1 or ids.dtype.kind not in "iu" or len(np.unique(ids))!=len(ids)
            or np.any(ids<0) or np.any(ids>=nt) or tr.shape!=ids.shape or te.shape!=ids.shape
            or np.any(tr&te) or not np.all(tr|te) or not tr.any() or not te.any()):
        raise ValueError("Invalid accepted tile split")
    counts=np.bincount(tile[valid],minlength=nt)
    if not np.array_equal(counts[ids],fit["block_counts"]):
        raise ValueError("Tile counts changed")
    trmask=valid&np.isin(tile,ids[tr]);temask=valid&np.isin(tile,ids[te])
    return tile,ids,counts,nt,tr,te,trmask,temask


def ramp(radius,lo,hi):
    if not 0<=lo<hi:
        raise ValueError("Invalid radial ramp")
    return np.clip((hi-radius)/(hi-lo),0.,1.)


def knot_values(drops):
    d=np.asarray(drops,float)
    if d.ndim!=1 or not np.isfinite(d).all() or np.any(d<0):
        raise ValueError("Invalid nonnegative intensity drops")
    return np.r_[np.cumsum(d[::-1])[::-1],0.]


def robust_nonnegative(design,observed,train,scale):
    A=np.asarray(design,float);y=np.asarray(observed,float)/scale
    if (A.ndim!=2 or A.shape[0]!=len(y) or len(train)!=len(y) or scale<=0
            or not np.isfinite(A).all() or not np.isfinite(y).all()):
        raise ValueError("Invalid radial block design")
    X=A[train];target=y[train]
    rank=int(np.linalg.matrix_rank(X))
    if rank!=A.shape[1]:
        raise ValueError("Radial basis not identifiable on training support")
    lin=lsq_linear(X,target,bounds=(0.,np.inf),method="bvls",tol=1e-10,max_iter=200)
    if not lin.success:raise RuntimeError("Nonnegative initialization failed")
    fit=least_squares(lambda x:X@x-target,np.maximum(lin.x,1e-9),
        jac=lambda _:X.copy(),bounds=(0.,np.inf),loss="soft_l1",f_scale=3.,
        x_scale="jac",max_nfev=200,ftol=1e-9,xtol=1e-9,gtol=1e-9)
    if not fit.success or not np.isfinite(fit.x).all():
        raise RuntimeError("Monotone robust radial optimization failed")
    return fit.x*scale,dict(rank=rank,condition=float(np.linalg.cond(X)),
        nfev=int(fit.nfev),message=str(fit.message),training_robust_objective=float(2*fit.cost))


def fit_radial(radius,images,kernels,valid,fit,layout):
    tile,ids,counts,nt,tr,te,trmask,temask=layout
    models={};parameters={}
    # A sum of nonnegative decreasing ramps is nonnegative and monotonic.
    # Convolution is linear, so the exact native block-mean design can be fitted.
    for i,(b,im) in enumerate(zip(BANDS,images)):
        cols=[]
        for lo,hi in zip(KNOTS[:-1],KNOTS[1:]):
            conv=fftconvolve(ramp(radius,lo,hi),kernels[b],mode="same")
            cols.append(block_means(conv,valid,tile,ids,counts,nt))
        design=np.column_stack(cols)
        observed=block_means(im,valid,tile,ids,counts,nt)
        if not np.allclose(observed,fit["observed_block_means"][i],rtol=0,atol=1e-9):
            raise ValueError("Block data replay differs")
        drops,diag=robust_nonnegative(design,observed,tr,fit["block_scales"][i])
        values=knot_values(drops)
        model=fftconvolve(np.interp(radius,KNOTS,values,right=0.),kernels[b],mode="same")
        predicted=block_means(model,valid,tile,ids,counts,nt)
        if not np.allclose(predicted,design@drops,rtol=1e-9,atol=1e-10):
            raise ValueError("Radial linear forward replay differs")
        models[b]=model
        parameters[b]=dict(diag,knots_arcsec=KNOTS,intensity_drops_nMgy_pix=drops,
            knot_intensities_nMgy_pix=values,conditional_fit_pass=True)
    return models,parameters


def ring_metrics(im,model,rho,mask):
    out=[]
    for lo,hi in zip(EDGES[:-1],EDGES[1:]):
        m=mask&(rho>=lo)&(rho<hi)
        row=dict(lo_arcsec=lo,hi_arcsec=hi,pixels=int(m.sum()))
        if m.any():
            obs=float(im[m].mean());pred=float(model[m].mean())
            row.update(observed_mean=obs,model_mean=pred,mean_residual=obs-pred,
                median_residual=float(np.median(im[m]-model[m])),
                fractional_mean_residual=(obs-pred)/pred if pred>0 else None)
        out.append(row)
    return out


def evaluate(models,images,valid,region,rho,layout,scales):
    tile,ids,counts,nt,tr,te,trmask,temask=layout
    out={}
    for j,(b,im) in enumerate(zip(BANDS,images)):
        model=models[b]
        diff=block_means(im-model,valid,tile,ids,counts,nt)
        residual=diff[te];d=residual/scales[j]
        growth=[]
        for radius in (30.,50.,75.,100.,120.,140.):
            dom=region&(rho<=radius);obs=float(im[dom&valid].sum())
            fill=float(model[dom&~valid].sum());f=obs+fill
            growth.append(dict(a_arcsec=radius,observed_flux_nMgy=obs,model_fill_nMgy=fill,
                hybrid_ab_mag=float(22.5-2.5*np.log10(f)) if f>0 else None))
        out[b]=dict(holdout_mae=float(np.mean(abs(residual))),
            holdout_rmse=float(np.sqrt(np.mean(residual**2))),holdout_bias=float(np.mean(residual)),
            holdout_soft_l1_score=float(np.sum(18*(np.sqrt(1+(d/3)**2)-1))),
            training_rings=ring_metrics(im,model,rho,trmask),
            holdout_rings=ring_metrics(im,model,rho,temask),
            all_valid_rings=ring_metrics(im,model,rho,valid),
            conditional_growth=growth)
    return out


def run(cache,case,hit,inv,psf,kernels,old,parent,arrays,blocks):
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
    config=prior["configuration"];seed=EllipseNode(**config["seed"]);scales=prior["block_scales"]
    rho=ellipse_radius(e,n,blocks["radial_reference_midpoint"])
    trials={}
    exported={"region":region,"valid":valid,"east_arcsec":e.astype(np.float32),"north_arcsec":n.astype(np.float32),
              **{b+"_sky_subtracted_nMgy":im.astype(np.float32) for b,im in zip(BANDS,images)}}
    for name,b,period,buffer,oy,ox in FOLDS:
        train,held=make_split(valid.shape,b,period,buffer,oy,ox)
        row=dict(block_size=b,period=period,buffer_tiles=buffer,holdout_phase=[oy,ox])
        try:
            fit=fit_experimental_constant_geometry(e,n,images,[kernels[k] for k in BANDS],
                band_order=BANDS,valid=valid,region=region,train_tiles=train,holdout_tiles=held,
                block_size=b,min_block_fraction=config["min_block_fraction"],buffer_tiles=buffer,
                block_scales=scales,seed=seed,transition_start=config["transition_start"],
                transition_end=config["transition_end"],midpoint_bounds=config["midpoint_bounds"],
                delta_limits=config["delta_limits"],delta_scales=config["delta_scales"],
                profile_initial=config["profile_initial"],profile_bounds=config["profile_bounds"],
                max_nfev=config["max_nfev"],max_work_pixels=config["max_work_pixels"],loss="soft_l1")
            layout=tile_layout(valid,fit)
            tile,ids,counts,nt,tr,te,trmask,temask=layout
            if (not np.array_equal(tr,train.ravel()[ids])
                    or not np.array_equal(te,held.ravel()[ids])):
                raise ValueError("Accepted tiles cross frozen split")
            support=[]
            for lo,hi in zip(EDGES[:-1],EDGES[1:]):
                m=(rho>=lo)&(rho<hi)
                support.append(dict(lo_arcsec=lo,hi_arcsec=hi,valid=int((valid&m).sum()),
                    train=int((trmask&m).sum()),holdout=int((temask&m).sum())))
            row.update(support=support,training_tiles=int(tr.sum()),holdout_tiles=int(te.sum()),
                training_mask_sha256=native_boolean_mask_sha256(trmask),holdout_mask_sha256=native_boolean_mask_sha256(temask))
            exported[name+"_train"]=trmask;exported[name+"_holdout"]=temask
            if any(not a["train"] or not a["holdout"] for a in support[:4]):
                raise ValueError("Core train or holdout ring empty")
            for c in fit["candidates"].values():
                c["profile_parameters"]=np.exp(c["log_profile_parameters"])
                c["model_fluxes"]={k:model_flux(*v,float(c["midpoint"][2]),scale,outer)
                    for k,v in zip(BANDS,c["profile_parameters"])}
                c["near_profile_bounds"]=near_profile_bounds(c,config["profile_bounds"])
                c["conditional_fit_pass"]=bool(c["success"] and not c["boundary"] and not c["near_profile_bounds"])
            row["sersic_fit"]=fit
            c=fit["candidates"]["constant"]
            if not c["conditional_fit_pass"]:raise ValueError("Free Sersic geometry blocked")
            sm=free_models(e,n,kernels,c)
            for i,k in enumerate(BANDS):
                if not np.allclose(block_means(sm[k],valid,tile,ids,counts,nt),c["prediction"][i],rtol=0,atol=1e-8):
                    raise ValueError("Sersic forward replay differs")
            row["sersic"]=evaluate(sm,images,valid,region,rho,layout,scales)
            exported.update({name+"_sersic_"+k:v.astype(np.float32) for k,v in sm.items()})
            # Same training-derived geometry in both profile families.
            fm,params=fit_radial(ellipse_radius(e,n,c["midpoint"]),images,kernels,valid,fit,layout)
            row["monotone_parameters"]=params
            row["monotone"]=evaluate(fm,images,valid,region,rho,layout,scales)
            exported.update({name+"_monotone_"+k:v.astype(np.float32) for k,v in fm.items()})
            row["status"]="EVALUATED_NOT_ADOPTED"
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            row.update(status="FIT_BLOCKED",reason=str(exc))
        trials[name]=row
        print(name,row["status"],row.get("reason",""),flush=True)
    buf=io.BytesIO();np.savez_compressed(buf,**exported)
    return dict(trials=trials,window_xyxy=list(box),pixel_scale_arcsec=float(scale),
        valid_pixels=int(valid.sum()),valid_sha256=native_boolean_mask_sha256(valid),
        radial_reference_midpoint=blocks["radial_reference_midpoint"],frozen_sky=sky,
        fit_config=config,knots_arcsec=KNOTS),buf.getvalue()


def figures(result,raw):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    members={}
    with np.load(io.BytesIO(raw),allow_pickle=False) as a:
        v=a["valid"];e,n=a["east_arcsec"],a["north_arcsec"]
        extent=[float(e[e.shape[0]//2,0]),float(e[e.shape[0]//2,-1]),
                float(n[0,n.shape[1]//2]),float(n[-1,n.shape[1]//2])]
        names=[k for k,t in result["trials"].items() if "monotone" in t]
        if not names:return members
        for name in names:
            fig,axes=plt.subplots(2,5,figsize=(15,6),layout="constrained")
            try:
                for i,b in enumerate(BANDS):
                    im=a[b+"_sky_subtracted_nMgy"];s=a[name+"_sersic_"+b];m=a[name+"_monotone_"+b]
                    lo,hi=np.percentile(im[v],[10,99.9])
                    inner=v&(np.hypot(e,n)<40.)
                    lim=max(float(np.percentile(np.abs((im-s)[inner]),97)),1e-9)
                    for j,(label,img,resid) in enumerate((("Observed",im,False),("Sersic",s,False),
                        ("Sersic residual",im-s,True),("Monotone",m,False),("Monotone residual",im-m,True))):
                        ax=axes[i,j]
                        ax.imshow(np.where(v,img,np.nan),origin="lower",extent=extent,
                            cmap="RdBu_r" if resid else "gray",vmin=-lim if resid else lo,
                            vmax=lim if resid else hi,interpolation="nearest")
                        ax.set(title=b+" | "+label,xlim=(45,-45),ylim=(-45,45),xlabel="East (arcsec)")
                        if j==0:ax.set_ylabel("North (arcsec)")
                fig.suptitle("KDG 64 | "+name+" | same support and geometry; conditional")
                b=io.BytesIO();fig.savefig(b,format="png",dpi=150)
                members["core-profile-"+name+".png"]=b.getvalue()
            finally:plt.close(fig)
        fig,axes=plt.subplots(2,2,figsize=(11,8),layout="constrained")
        try:
            for j,b in enumerate(BANDS):
                for i,subset in enumerate(("all_valid_rings","holdout_rings")):
                    ax=axes[i,j]
                    for name in names:
                        for family,ls in (("sersic","--"),("monotone","-")):
                            rings=result["trials"][name][family][b][subset]
                            rr=[x for x in rings if x.get("fractional_mean_residual") is not None]
                            ax.plot([(x["lo_arcsec"]+x["hi_arcsec"])/2 for x in rr],
                                [100*x["fractional_mean_residual"] for x in rr],ls,marker=".",label=name+" "+family)
                    ax.axhline(0,color="0.5",lw=.8)
                    ax.set(title=b+" | "+subset.replace("_"," "),xlabel="Semimajor axis (arcsec)",ylabel="Mean residual / model (%)")
                    ax.legend(fontsize=7)
            fig.suptitle("KDG 64 | Fixed radial reference; within-fold comparisons")
            b=io.BytesIO();fig.savefig(b,format="png",dpi=150)
            members["core-profile-radial.png"]=b.getvalue()
        finally:plt.close(fig)
    return members


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","psf","geometry","reviewed","decision","blocks","cache","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args(argv);start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():p.error("Need unused output in existing parent")
    old=read_previous(a.geometry)
    if old["input_sha256"]!=sha(a.input) or old["psf_sha256"]!=sha(a.psf):
        raise ValueError("Geometry receipt lineage mismatch")
    parent,arrays=load_parent(a.reviewed,a.decision,a.geometry,old,a.input,a.psf)
    parents={k+"_sha256":sha(getattr(a,k)) for k in ("input","psf","geometry","reviewed","decision")}
    blocks=load_blocks(a.blocks,parents,parent,arrays)
    plan,prior,_,inv=receipt(a.input);case,hit=select_case(plan,prior,old["object"]["id"],old["brick"])
    if case["object"]!=old["object"] or plan["settings"]!=old["settings"]:
        raise ValueError("Object/settings changed")
    psf,kernels=psf_receipt(a.psf,a.input,plan,inv,case,old["brick"])
    cache=a.cache.resolve(strict=True)
    def dirty():return bool(subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip())
    if dirty():p.error("Tracked checkout changes")
    before=provenance()
    with locked(cache):
        verify_originals(cache,case["manifest"]["products"],inv)
        result,raw=run(cache,case,hit,inv,psf,kernels,old,parent,arrays,blocks)
        verify_originals(cache,case["manifest"]["products"],inv)
    after=provenance()
    if dirty() or before["git_commit"]!=after["git_commit"]:raise RuntimeError("Checkout changed")
    report=dict(schema="desidera.sbf17.core-profile/1",status="DIAGNOSTIC_NOT_ADOPTED",
        object=old["object"],brick=old["brick"],settings=old["settings"],mask_policy=POLICY,
        science_adopted=False,photometry_adopted=False,distance_measured=False,
        originals_unchanged=True,tracked_checkout_clean=True,provenance=after,
        parents=dict(parents,blocks_sha256=sha(a.blocks)),elapsed_seconds=time.perf_counter()-start,
        limitations=["Geometry-only spatial splits frozen after exploratory previous runs; not independent observations.",
        "Same accepted pixels and geometry within each fold; different folds and scales not ranked by raw scores.",
        "Core holdout samples small. Buffer at least 16 native pixels; no covariance calibration.",
        "Monotone piecewise-linear intrinsic profile with fixed knots and zero at 450 arcsec, not a physical component decomposition or total-flux estimator.",
        "Small-scale residuals may include stars, blends, PSF wings, sky and SBF. No source membership or SBF-ready model."],**result)
    try:visual=figures(result,raw);report["visual_status"]="PNG_WRITTEN" if visual else "NO_COMPLETE_FOLDS"
    except ImportError:visual={};report["visual_status"]="MATPLOTLIB_UNAVAILABLE_NPZ_RETAINED"
    members={"core-profile-report.json":encode(clean(report)),"core-profile-scene.npz":raw,**visual}
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in members.items():z.writestr(k,v)
        z.writestr("manifest.json",encode(dict(files=[dict(path=k,size_bytes=len(v),sha256=digest(v)) for k,v in members.items()])))
    print(a.output,sha(a.output),flush=True)
    return 0 if all(t["status"]=="EVALUATED_NOT_ADOPTED" for t in result["trials"].values()) else 2


if __name__=="__main__":
    raise SystemExit(main())
