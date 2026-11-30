"""T07c: segmentation-based stratification sensitivity on BK5N.
No membership, source subtraction, or science adoption. Frozen P4 replay.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import gammainc, gammaincinv
from scipy.ndimage import label as connected_label, binary_dilation
from benchmark_bk5n_detection_controls import score, peaks
from benchmark_bk5n_weight_audit import conditional_sigma
from benchmark_bk5n_geometry import (read, AP_SHA, AP_COMMIT, SCENE_SHA,
    TARGET, BRICK, RELEASE, REGION, BANDS, FIT_BANDS, DOWNLOAD_SHA,
    MOFFAT_SHA, TARGET_ID, ident, offsets, sha, clean)
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from benchmark_kdg61_spatial_injection import (block_system, verify_partition,
    fit_blocks, self_test, ellipse, total, TILE, NS, annular_support, sersic_intensity)
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

P4_SHA="9f3751f4863490fd01714d30c721404c8bc7a4213517c386436c16cbdc0ba479"
CONTROL_SHA="e7e2767ba96d9689e76c780fd60b87bc15203c617a365bee867ede0806e02f8c"
GEO_SHA="abdfa73d6a968773bef69faf61e9f4d0465dc3962f13e984051ba7061518be22"
GEO_COMMIT="931b3b92ceb1d8f35b3386bd0a02a67fff05b27a"
FROZEN_BLOB="47ea0675aa2533349d66456f1205f369bab2a88f"
REFERENCE="constant_3fwhm_120:all:soft_l1"
STRESS="constant_3fwhm_120:complement_stress:soft_l1"
SKIES=("zero","constant_3fwhm_120","main_only_constant_stress")
THRESHOLDS=dict(ring_min=.8,cumulative_min=.9,sector_min=.5)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--target-report",type=Path,required=True)
    p.add_argument("--controls-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    paths={k:getattr(a,k+"_report") for k in ("download","scene","aperture","moffat","geometry")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA,"geometry":GEO_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    if sha(a.target_report)!=P4_SHA or sha(a.controls_report)!=CONTROL_SHA:
        raise ValueError("Frozen P4/T07b hash differs")
    p4=read(a.target_report,"spatial-target.json")
    ctl=read(a.controls_report,"detection-controls.json")
    if (p4["parent_sha256"]!=hashes or not ctl["baseline_replay_pass"] or ctl["replay_groups"]!=450
        or any(ctl["parent_sha256"][k]!=hashes[k] for k in ("download","scene","aperture"))
        or any(v["git_dirty"] or v["science_adopted"] or not v["originals_unchanged"] for v in (p4,ctl))):
        raise ValueError("Unexpected parent lineage")
    ct=next(v for v in ctl["sites"] if v["site"]["name"]=="target")
    ap=read(a.aperture_report,"aperture-report.json")
    sc=read(a.scene_report,"scene-sky-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    geo=read(a.geometry_report,"geometry-report.json")
    for parent in (ap,sc,ps,geo):
        if (tuple(parent["target"])!=TARGET or parent["science_adopted"] or parent["git_dirty"]
            or not parent["originals_unchanged"] or (parent["release"],parent["region"])!=(RELEASE,REGION)):
            raise ValueError("Unexpected parent identity")
    if (geo["git_commit"]!=GEO_COMMIT or geo["parent_sha256"]!={k:v for k,v in hashes.items() if k!="geometry"}
        or not geo["p21_replay_pass"] or geo["geometry_adopted"] or ap["git_commit"]!=AP_COMMIT
        or ap["brick"]!=BRICK or ps["brick"]!=BRICK or geo["brick"]!=BRICK):
        raise ValueError("Unexpected parent lineage")
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    if git("rev-parse","HEAD:scripts/benchmark_kdg61_spatial_injection.py")!=FROZEN_BLOB:
        raise ValueError("Frozen estimator changed")
    self_test()
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Input differs: "+rel)
    x0,y0,x1,y1=ap["window_xyxy"];sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    images={}; ivars={}; validity={}; kernels={}; primary=None
    for b in BANDS:
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b)
        if frame.native_grid_fingerprint!=ap["native_grid"]: raise ValueError("Grid mismatch")
        for k,digest in frame.source_evidence["local_hashes"].items():
            rel=Path(frame.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest: raise ValueError("Quartet hash mismatch")
        own=~frame.mask_reasons["NPRIMARY"][sl]
        if primary is None: primary=own.copy()
        elif not np.array_equal(primary,own): raise ValueError("Ownership mismatch between bands")
        if b=="g":
            w=frame.wcs; area=float(frame.local_pixel_area_arcsec2);scale=np.sqrt(area)
            ra,dec=w.all_pix2world(xx,yy,0);east,north=offsets(ra,dec)
        validity[b]=frame.valid[sl].copy()
        images[b]=frame.image_nMgy[sl].copy();ivars[b]=frame.invvar_nMgy2[sl].copy()
        if b in FIT_BANDS:
            with zipfile.ZipFile(a.moffat_report) as z: raw=z.read(b+"-kernel.npy")
            if ps["bands"][b]["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(raw).hexdigest()!=ps["bands"][b]["kernel_sha256"]:
                raise ValueError("Frozen core mismatch")
            kernels[b]=np.load(io.BytesIO(raw),allow_pickle=False)
        del frame
    common=np.logical_and.reduce([validity[b] for b in BANDS])
    if native_boolean_mask_sha256(common)!=ap["common_valid_sha256"]: raise ValueError("Common support replay")
    rows=sc["bands"]["g"]["near_or_large_sources"]
    px,py=w.all_world2pix(np.array([s["ra_deg"] for s in rows]),np.array([s["dec_deg"] for s in rows]),0)
    pos=np.column_stack((px-x0,py-y0))
    if not np.isfinite(pos).all(): raise ValueError("Nonfinite catalogue positions")
    sig=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in rows],bool)
    ordinary=np.array([s["brick_primary"] and ident(s)!=TARGET_ID for s in rows],bool)
    if sum(ident(s)==TARGET_ID for s in rows)!=1: raise ValueError("Target candidate identity")
    sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in rows])
    width=ap["reference_common_core_fwhm_arcsec"]
    union=circle_union(common.shape,pos[ordinary],np.minimum(30.,np.maximum(3*width,3*sizes[ordinary]))/scale)
    valid=common&~circle_union(common.shape,pos[sig],np.full(int(sig.sum()),3*width/scale))
    prior=next(t for t in ap["trials"] if t["center"]=="anchor" and t["mask"]=="gaia_significant")
    if native_boolean_mask_sha256(union)!=ap["partition_mask_sha256"] or native_boolean_mask_sha256(valid)!=prior["support_sha256"]:
        raise ValueError("P2.1 masks did not replay")
    rad0=np.hypot(east,north)
    for ring in prior["sky_trials"]["zero"]["rings"]:
        mask=valid&(rad0>=ring["lo_arcsec"])&(rad0<ring["hi_arcsec"])
        for b in FIT_BANDS:
            for name,m in (("all",mask),("disk_union",mask&union),("complement",mask&~union)):
                v=ring["bands"][b][name]
                if int(m.sum())!=v["n"] or not np.isclose(images[b][m].sum(),v["raw_flux_nMgy"],rtol=1e-10,atol=1e-9):
                    raise ValueError("P2.1 ring replay")
    if ct["window_xyxy"]!=ap["window_xyxy"] or ct["valid_sha256"]!=native_boolean_mask_sha256(common):
        raise ValueError("T07b target support differs")
    cx,cy=ct["center_xy_pix"]; rr=np.hypot(xx-cx,yy-cy)*scale
    ann=common&(rr>=95)&(rr<=105)
    maps={};masks=[]
    for b in BANDS:
        bg=float(np.median(images[b][ann]))
        np.testing.assert_allclose(bg,ct["backgrounds_nMgy_pix"][b],rtol=1e-10,atol=1e-12)
        v,ok=score(images[b],ivars[b],common,bg,4.)
        maps[b]=v;masks.append(ok)
    ok=np.logical_and.reduce(masks)&(rr<=90)
    gr=(maps["g"]+maps["r"])/np.sqrt(2.)
    grz=(maps["g"]+maps["r"]+maps["z"])/np.sqrt(3.)
    oldgroup=ct["scales"]["4"]["thresholds"]["5"]
    partitions={"P5.2":None,"P5.3":union}
    segmentation={}
    for name,v in (("gr",gr),("grz",grz)):
        pp,values=peaks(v,ok,4.,5.)
        np.testing.assert_array_equal(pp+[x0,y0],np.asarray(oldgroup[name]["peaks_xy_pix"],int).reshape(-1,2))
        np.testing.assert_allclose(values,oldgroup[name]["score"],rtol=1e-8,atol=1e-9)
        lab,nlab=connected_label(ok&(v>=5.),structure=np.ones((3,3),int))
        seedids=np.unique(lab[pp[:,1],pp[:,0]])
        seedids=seedids[seedids>0]
        seg=np.isin(lab,seedids)
        # One fixed dilation of radius 3 pixels; no removal of target component.
        yk,xk=np.mgrid[-3:4,-3:4]
        expanded=binary_dilation(seg,structure=xk*xk+yk*yk<=9)&common
        partitions[name+"_islands"]=seg
        partitions[name+"_dilated"]=expanded
        segmentation[name]=dict(n_components=int(nlab),n_seeded_components=len(seedids),
            n_island_pixels=int(seg.sum()),n_dilated_pixels=int(expanded.sum()),
            island_sha256=native_boolean_mask_sha256(seg),dilated_sha256=native_boolean_mask_sha256(expanded),
            original_anchor_inside=bool(seg[int(round(cy))-y0,int(round(cx))-x0]))
    skies={k:np.array([ap["bands"][b]["sky_coefficients_nMgy_pix"][k][0] for b in FIT_BANDS]) for k in SKIES}
    noise=np.array(geo["trials"][REFERENCE]["result"]["block_scales"],float)
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,band_order=FIT_BANDS,
        git_commit=git("rev-parse","HEAD"),git_dirty=False,parent_sha256=dict(hashes,target=P4_SHA,controls=CONTROL_SHA),segmentation=segmentation,
        frozen_estimator_blob=FROZEN_BLOB,synthetic_self_test_pass=True,p21_replay_pass=True,
        z_status=geo["z_status"],window_xyxy=[x0,y0,x1,y1],native_grid=ap["native_grid"],
        pixel_area_arcsec2=area,partition_sha256=ap["partition_mask_sha256"],
        primary_sha256=native_boolean_mask_sha256(primary),coverage_thresholds=THRESHOLDS,
        skies_nMgy_pix=skies,coherent_scale_hypothesis=noise,
        scale_policy="Frozen area-scaled diagonal hypothesis versus white-only formal mean variance. Both conditional, robust threshold also changes; no calibrated covariance.",
        fit_policy="Unchanged DB01 P5.2/P5.3 estimator with original numerical starts and bounds, not a physical prior; same observed support and joint soft-L1 c=2.",
        geometry_policy="P3 reference only, fixed a75 native support; no geometry refit.",
        segment_policy="8-connected score >=5 islands with peak seeds at sigma4; plus radius3px dilation. No membership or pixel removal; target light may be inside islands. Not a calibrated segmentation.",
        support_policy="Exact P4 reference a=75 native support; common grz validity and significant Gaia mask; 5arcsec rings, eight sectors. No additional removed pixels.",
        covariance_calibrated=False,masked_flux_reconstructed=False,profiles={})
    backgrounds=[images[b] for b in FIT_BANDS]
    for label,key in (("reference",REFERENCE),):
        c=geo["trials"][key]["result"]["candidates"]["constant"]
        if not c["success"] or c["boundary"] or c["jacobian_rank_with_penalty"]!=10:
            raise ValueError("Ineligible geometry hypothesis")
        node=np.asarray(c["midpoint"],float); pars=np.exp(c["log_profile_parameters"])
        rad,sector=ellipse(east,north,node)
        nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
        # Match the sampled radial interpolation exactly in the closure control.
        synthetic=[fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*p)),kernels[b],mode="same")
                   for b,p in zip(FIT_BANDS,pars)]
        rec=out["profiles"][label]=dict(node=node,profile_reference=pars,domains={})
        for limit in (75.,):
            edges=np.arange(0,limit+5.,5.);nr=len(edges)-1
            rings=np.searchsorted(edges,rad,side="right")-1
            rings[(rings<0)|(rings>=nr)]=-1
            domain=rings>=0
            hy=max(k.shape[0]//2 for k in kernels.values())
            hx=max(k.shape[1]//2 for k in kernels.values())
            iy,ix=np.nonzero(domain)
            if not len(ix) or min(iy)<hy or max(iy)>=rad.shape[0]-hy or min(ix)<hx or max(ix)>=rad.shape[1]-hx:
                raise ValueError("Ellipse or finite PSF footprint outside crop")
            for ownership,mask in (("native",valid),):
                use=domain&mask; n=int(use.sum())
                cov=annular_support(rings,sector,mask,n_rings=nr,n_sectors=NS,**THRESHOLDS)
                name=f"{int(limit)}:{ownership}"
                mr=rec["domains"][name]=dict(status="NOT_EVALUATED",limit_arcsec=limit,coverage=cov,
                    support_sha256=native_boolean_mask_sha256(use),observed_pixels=n,
                    partition_pixels=int((use&union).sum()),partition_fraction=float((use&union).sum()/n) if n else None,
                    rings=[],estimators={})
                for j in range(nr):
                    m=use&(rings==j)
                    mr["rings"].append(dict(lo_arcsec=edges[j],hi_arcsec=edges[j+1],n=int(m.sum()),
                        partition_pixels=int((m&union).sum()),raw_signed_flux_nMgy=[float(v[m].sum()) for v in backgrounds],
                        raw_complement_flux_nMgy=[float(v[m&~union].sum()) for v in backgrounds]))
                observed=np.array([v[use].sum() for v in backgrounds])
                mr["observed_signed_flux_nMgy"]={k:observed-off*n for k,off in skies.items()}
                if not np.all(cov["eligible"]):
                    mr["status"]="BLOCKED_COVERAGE";continue
                old=p4["profiles"]["reference"]["domains"]["75:native"]
                if mr["support_sha256"]!=old["support_sha256"] or n!=old["observed_pixels"]:
                    raise ValueError("P4 support replay differs")
                mr["partition_pair_counts"]={a+":"+b:dict(intersection=int((use&pa&pb).sum()),union=int((use&(pa|pb)).sum())) for a,pa in partitions.items() if pa is not None for b,pb in partitions.items() if pb is not None and a<b}
                comparator=None
                for estimator,part in partitions.items():
                    blocks=block_system(rad,nodes,use,backgrounds,synthetic,[ivars[b] for b in FIT_BANDS],
                        kernels,(x0,y0),partition=part)
                    response=blocks["response"];counts=blocks["counts"]
                    check=np.column_stack([response[j]@sersic_intensity(nodes,*p) for j,p in enumerate(pars)])
                    if not np.allclose(check,blocks["signal"],rtol=1e-10,atol=1e-12):
                        raise RuntimeError("Finite PSF response closure")
                    if counts.sum()!=n or not np.allclose((blocks["blank"]*counts[:,None]).sum(axis=0),observed,rtol=1e-10,atol=1e-9):
                        raise RuntimeError("Observed flux closure")
                    er=mr["estimators"][estimator]=dict(tile_id=blocks["keys"],counts=counts,
                        block_blank_mean_nMgy_pix=blocks["blank"],block_injected_mean_nMgy_pix=blocks["signal"],
                        formal_mean_variance=blocks["formal"],partition_pixels=int((use&part).sum()) if part is not None else 0,fits={})
                    if part is None: comparator=er
                    else: verify_partition(blocks,comparator)
                    if estimator in ("P5.2","P5.3"):
                        prev=old["estimators"][estimator]
                        np.testing.assert_array_equal(counts,prev["counts"])
                        np.testing.assert_array_equal(blocks["keys"],prev["tile_id"])
                        np.testing.assert_allclose(blocks["blank"],prev["block_blank_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
                    for policy,sky in ((p,k) for p in ("frozen","white_only") for k in skies):
                        off=skies[sky]
                        sigma=conditional_sigma(counts,blocks["formal"],noise,TILE,policy)
                        fitkey=policy+":"+sky
                        data=blocks["blank"]-off
                        try:
                            fit=fit_blocks(data,sigma,response,nodes,"joint_soft_l1")
                        except (ValueError,np.linalg.LinAlgError) as exc:
                            er["fits"][fitkey]=dict(recovery_status="BLOCKED_NUMERICAL",reason=str(exc));continue
                        if fit["recovery_status"]=="INTERIOR_FULL_RANK":
                            p=fit["recovered_parameters"]
                            flux=np.array([total(*v,node[2],area) for v in p])
                            mag=22.5-2.5*np.log10(flux)
                            tail=np.array([1-gammainc(2*v[2],gammaincinv(2*v[2],.5)*(limit/v[1])**(1/v[2])) for v in p])
                            pred=np.column_stack([response[j]@sersic_intensity(nodes,*v) for j,v in enumerate(p)])
                            fit.update(model_total_nMgy=flux,model_total_AB=mag,model_color_gr=float(mag[0]-mag[1]),
                                model_fraction_outside_aperture=tail,
                                model_observed_support_flux_nMgy=(pred*counts[:,None]).sum(axis=0),
                                observed_minus_model_support_flux_nMgy=((data-pred)*counts[:,None]).sum(axis=0))
                        if estimator in ("P5.2","P5.3") and policy=="frozen":
                            prevfit=old["estimators"][estimator]["fits"][sky]
                            if fit["recovery_status"]!=prevfit["recovery_status"]:raise ValueError("P4 fit status differs")
                            np.testing.assert_allclose(fit["recovered_parameters"],prevfit["recovered_parameters"],rtol=1e-8,atol=1e-12)
                        er["fits"][fitkey]=fit
                        print(label,name,estimator,sky,fit["recovery_status"],flush=True)
                mr["status"]="EVALUATED_NOT_ADOPTED"
    if sum(len(e["fits"]) for e in mr["estimators"].values())!=36:
        raise RuntimeError("Fit census differs")
    for e in ("P5.2","P5.3"):
        for sky in skies:
            if mr["estimators"][e]["fits"]["frozen:"+sky]["recovery_status"]!="INTERIOR_FULL_RANK":
                raise RuntimeError("P4 replay failed")
    out["p4_replay_pass"]=True
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-segment-photometry-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("segment-photometry.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0

if __name__=="__main__":
    raise SystemExit(main())
