"""T07b: separate gr score dilution from signed z contribution.
Exact T07a replay plus negative-map and fixed-location controls; not FPR calibration.
"""
from __future__ import annotations
import argparse, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import maximum_filter
from scipy.spatial import cKDTree
from benchmark_bk5n_aperture import TARGET, BRICK, RELEASE, REGION, BANDS, DOWNLOAD_SHA, SCENE_SHA, ident, sha, clean
from benchmark_bk5n_scene_sky import BRICKS, offsets
from benchmark_bk5n_spatial_target import AP_SHA, read
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

DIRECTIONAL_SHA="36c4a5cc71b7cba746adc62d164690174f9f13d137172fbd4f4c5526a7013f57"
ABLATION_SHA="d530476211dfd6802e3a448f55be12321ff3c8e8120c38c58693ccecef765c19"
SCALES=(2.,4.,8.)
THRESHOLDS=(4.,5.,6.)
MATCH_ARCSEC=1.
def gaussian_kernel(sigma):
    n=int(np.ceil(4*sigma))
    y,x=np.mgrid[-n:n+1,-n:n+1]
    k=np.exp(-(x*x+y*y)/(2*sigma*sigma))
    return k/k.sum()
def score(data,ivar,valid,background,sigma):
    k=gaussian_kernel(sigma)
    w=np.where(valid,ivar,0.).astype(float)
    flux=np.where(valid,data-background,0.).astype(float)
    numerator=fftconvolve(w*flux,k,mode="same")
    den2=fftconvolve(w,k*k,mode="same")
    coverage=fftconvolve(valid.astype(float),k,mode="same")
    ok=valid&(coverage>=.95)&(den2>0)
    result=np.zeros(data.shape,float)
    result[ok]=numerator[ok]/np.sqrt(den2[ok])
    return result,ok
def peaks(v,ok,sigma,threshold):
    size=2*int(np.ceil(sigma))+1
    work=np.where(ok,v,-np.inf)
    y,x=np.nonzero(ok&(v>=threshold)&(v==maximum_filter(work,size=size,mode="constant",cval=-np.inf)))
    return np.column_stack((x,y)),v[y,x]
def matches(a,b,r):
    if not len(a) or not len(b):return []
    dist,idx=cKDTree(b).query(a,distance_upper_bound=r)
    return [[int(i),int(j),float(d)] for i,(j,d) in enumerate(zip(idx,dist)) if np.isfinite(d)]
def self_test():
    y,x=np.indices((91,91))
    v=3.+10*np.exp(-((x-45)**2+(y-45)**2)/8.)
    iv=np.full(v.shape,4.);m=np.ones(v.shape,bool);m[:4,:]=False
    a,ok=score(v,iv,m,3.,2.)
    p,_=peaks(a,ok,2.,5.)
    np.testing.assert_array_equal(p,[[45,45]])
    k=gaussian_kernel(2.)
    np.testing.assert_allclose(a[45,45],2*np.sum((v[37:54,37:54]-3)*k)/np.sqrt((k*k).sum()),rtol=1e-12)
    z,_=score(np.full(v.shape,3.),iv,m,3.,2.)
    np.testing.assert_allclose(z,0.,atol=1e-12)
    assert matches(p,p,1.)==[[0,0,0.]]
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","directional-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--ablation-report",type=Path,required=True)
    a=p.parse_args();root=a.directory.resolve(strict=True)
    hashes={k:sha(getattr(a,k+"_report")) for k in ("download","scene","aperture","directional")}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"directional":DIRECTIONAL_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    if sha(a.ablation_report)!=ABLATION_SHA:raise ValueError("Frozen T07a receipt differs")
    prior=read(a.ablation_report,"detection-ablation.json")
    if (prior["parent_sha256"]!=hashes or prior["git_commit"]!="4b2654e0bc5542c1ca933538bc48f184ddcdc327"
        or prior["git_dirty"] or prior["science_adopted"] or not prior["originals_unchanged"]):
        raise ValueError("Unexpected T07a lineage")
    ap=read(a.aperture_report,"aperture-report.json")
    sc=read(a.scene_report,"scene-sky-report.json")
    di=read(a.directional_report,"z-directional.json")
    if (di["git_commit"]!="374f6eace55f6e6936be5a0055106d678c0d7db7"
        or any(di["parent_sha256"][k]!=hashes[k] for k in ("download","scene","aperture"))
        or any(v["git_dirty"] or v["science_adopted"] or not v["originals_unchanged"]
               or tuple(v["target"])!=TARGET or (v["release"],v["region"])!=(RELEASE,REGION) for v in (ap,sc,di))):
        raise ValueError("Unexpected parent lineage")
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_detection_ablation.py")!="b5b1b631419d5835a3bd17956cb8c44ce1c2b5b2":raise ValueError("Frozen driver changed")
    self_test()
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22:raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]:raise ValueError("Original differs: "+rel)
    def frame_for(brick,b):
        f=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b)
        for k,digest in f.source_evidence["local_hashes"].items():
            rel=Path(f.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest:raise ValueError("Quartet differs")
        return f
    catalog=[]
    for brick in BRICKS:
        f=frame_for(brick,"g")
        m=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=f,include_nonprimary=True)
        rel=Path(m.source_path).relative_to(root).as_posix()
        if m.source_sha256!=entries[rel]["sha256"]:raise ValueError("Tractor differs")
        catalog.extend(dict(s,source_brick=brick) for s in m.rows if s["brick_primary"])
        del m,f
    if not catalog:raise ValueError("No comparison catalogue")
    cra=np.array([s["ra_deg"] for s in catalog]);cdec=np.array([s["dec_deg"] for s in catalog])
    sites=[dict(brick=BRICK,name="target",center_xy_pix=None)]
    sites.extend(dict(brick=s["brick"],name="control",center_xy_pix=s["center_xy_pix"],native_grid=s["native_grid"]) for s in di["sites"])
    if len(sites)!=10:raise ValueError("Unexpected site census")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,selection_calibrated=False,
        transfer_calibrated=False,covariance_calibrated=False,git_commit=git("rev-parse","HEAD"),git_dirty=False,
        parent_sha256=dict(hashes,ablation=ABLATION_SHA),target=TARGET,release=RELEASE,region=REGION,synthetic_self_test_pass=True,
        scales_sigma_pix=SCALES,formal_thresholds=THRESHOLDS,match_radius_arcsec=MATCH_ARCSEC,
        score_policy="Gaussian weighted score sum(k*IVAR*(IMAGE-b0))/sqrt(sum(k^2*IVAR)) on fixed common grz hard-valid pixels. Support >=.95 kernel mass. Single band scores then signed equal Stouffer sums gr/sqrt(2), grz/sqrt(3). No PSF homogenization, no calibrated sigma or independence assumption for science.",
        background_policy="Per-band median in common-valid 95-105 arcsec annulus; no catalogue masks, no fitted detection-dependent sky. Conditional local reference only.",
        detection_policy="Positive local maxima, fixed per-scale neighborhood, no cross-scale deduplication. No segmentation or catalogue used to detect. Tractor used only for positional comparison. Not exact LegacyPipe detection order or causal proof. Reciprocal nearest associations only in post-analysis if appropriate.",
        support_policy="Target frozen P2 crop and full native support; control crops on frozen site centers, primary ownership. No source masks. Restrict peaks to r<=90 arcsec; compare identical eligible centers across bands.",
        control_policy="gr_diluted=sqrt(2/3)*gr; grz=gr_diluted+z/sqrt(3). Negative-map local maxima are sign-asymmetry diagnostics, not false-positive estimates. Fixed-location threshold crossings distinct from moving maxima.",
        replay_groups=0,sites=[])
    for brick in BRICKS:
        frames={b:frame_for(brick,b) for b in BANDS}
        g=frames["g"];w=g.wcs;ny,nx=g.shape
        if any(f.native_grid_fingerprint!=g.native_grid_fingerprint for f in frames.values()):
            raise ValueError("Grid mismatch")
        scale=float(np.sqrt(g.local_pixel_area_arcsec2))
        px,py=w.all_world2pix(cra,cdec,0);catpos=np.column_stack((px,py))
        if not np.isfinite(catpos).all():raise ValueError("Catalogue WCS failed")
        for t in sites:
            if t["brick"]!=brick:continue
            if t["name"]=="target":
                cx,cy=map(float,w.all_world2pix(*TARGET,0));x0,y0,x1,y1=ap["window_xyxy"]
                if g.native_grid_fingerprint!=ap["native_grid"]:raise ValueError("P2 grid differs")
            else:
                cx,cy=t["center_xy_pix"];pad=int(np.ceil(108/scale))+5
                x0,x1=int(cx)-pad,int(cx)+pad+1;y0,y1=int(cy)-pad,int(cy)+pad+1
                if g.native_grid_fingerprint!=t["native_grid"]:raise ValueError("Control grid differs")
            if min(x0,y0)<0 or x1>nx or y1>ny:raise ValueError("Crop outside native grid")
            sl=np.s_[y0:y1,x0:x1]; yy,xx=np.mgrid[y0:y1,x0:x1]
            rr=np.hypot(xx-cx,yy-cy)*scale
            valid=np.logical_and.reduce([frames[b].valid[sl] for b in BANDS])
            if t["name"]=="target":
                if native_boolean_mask_sha256(valid)!=ap["common_valid_sha256"]:raise ValueError("P2 common support differs")
            else:valid &= ~g.mask_reasons["NPRIMARY"][sl]
            ann=valid&(rr>=95)&(rr<=105)
            rec=dict(site=t,center_xy_pix=[cx,cy],window_xyxy=[x0,y0,x1,y1],native_grid=g.native_grid_fingerprint,
                n_valid=int(valid.sum()),valid_sha256=native_boolean_mask_sha256(valid),n_background=int(ann.sum()),scales={})
            prev=prior["sites"][len(out["sites"])]
            for k in ("site","center_xy_pix","window_xyxy","native_grid","n_valid","valid_sha256","n_background"):
                if rec[k]!=prev[k]:raise ValueError("T07a site replay differs: "+k)
            out["sites"].append(rec)
            if ann.sum()<1000:
                rec["status"]="BLOCKED_BACKGROUND_SUPPORT";continue
            backgrounds={b:float(np.median(frames[b].image_nMgy[sl][ann])) for b in BANDS}
            rec.update(status="DIAGNOSTIC_NOT_ADOPTED",backgrounds_nMgy_pix=backgrounds)
            for b in BANDS:
                np.testing.assert_allclose(backgrounds[b],prev["backgrounds_nMgy_pix"][b],rtol=1e-10,atol=1e-12)
            for sigma in SCALES:
                maps={};masks=[]
                for b in BANDS:
                    v,ok=score(frames[b].image_nMgy[sl],frames[b].invvar_nMgy2[sl],valid,backgrounds[b],sigma)
                    maps[b]=v;masks.append(ok)
                ok=np.logical_and.reduce(masks)&(rr<=90)
                maps["gr"]=(maps["g"]+maps["r"])/np.sqrt(2.)
                maps["grz"]=(maps["g"]+maps["r"]+maps["z"])/np.sqrt(3.)
                sr=rec["scales"][str(int(sigma))]=dict(n_eligible_centers=int(ok.sum()),thresholds={})
                orig=prev["scales"][str(int(sigma))]
                if sr["n_eligible_centers"]!=orig["n_eligible_centers"]:raise ValueError("T07a center support differs")
                maps["gr_diluted"]=maps["gr"]*np.sqrt(2./3.)
                np.testing.assert_allclose(maps["grz"][ok],(maps["gr_diluted"]+maps["z"]/np.sqrt(3.))[ok],rtol=1e-12,atol=1e-10)
                for threshold in THRESHOLDS:
                    group={};points={}
                    for key,v in maps.items():
                        pp,values=peaks(v,ok,sigma,threshold)
                        pp=pp+[x0,y0];points[key]=pp
                        nearest=matches(pp,catpos,MATCH_ARCSEC/scale)
                        group[key]=dict(n=len(pp),peaks_xy_pix=pp,score=values,
                            primary_catalog_matches=[dict(peak_index=i,catalog_id=list(ident(catalog[j])),distance_arcsec=d*scale) for i,j,d in nearest])
                    oldgroup=orig["thresholds"][str(int(threshold))]
                    for key in ("g","r","z","gr","grz"):
                        old=oldgroup[key];new=group[key]
                        if new["n"]!=old["n"]:raise ValueError("T07a count differs")
                        np.testing.assert_array_equal(new["peaks_xy_pix"],np.asarray(old["peaks_xy_pix"],dtype=int).reshape(-1,2))
                        np.testing.assert_allclose(new["score"],old["score"],rtol=1e-8,atol=1e-9)
                        if new["primary_catalog_matches"]!=old["primary_catalog_matches"]:raise ValueError("T07a catalogue match differs")
                        out["replay_groups"]+=1
                    # At fixed positions, classify threshold crossings separately from peak relocation.
                    # Every gr peak survives the counterfactual local-max operation if its rescaled score survives.
                    for key in ("gr","grz","gr_diluted"):
                        pp=points[key]-[x0,y0]
                        group[key]["fixed_location_scores"]={k:maps[k][pp[:,1],pp[:,0]] for k in ("gr","gr_diluted","z","grz")}
                        neg,negscore=peaks(-maps[key],ok,sigma,threshold)
                        group[key]["negative_peaks"]=dict(n=len(neg),xy_pix=neg+[x0,y0],score=negscore)
                    group["gr_to_diluted"]=matches(points["gr"],points["gr_diluted"],MATCH_ARCSEC/scale)
                    group["diluted_to_grz"]=matches(points["gr_diluted"],points["grz"],MATCH_ARCSEC/scale)
                    group["grz_to_diluted"]=matches(points["grz"],points["gr_diluted"],MATCH_ARCSEC/scale)
                    group["gr_to_grz"]=matches(points["gr"],points["grz"],MATCH_ARCSEC/scale)
                    group["grz_to_gr"]=matches(points["grz"],points["gr"],MATCH_ARCSEC/scale)
                    if group["gr_to_grz"]!=oldgroup["gr_to_grz"] or group["grz_to_gr"]!=oldgroup["grz_to_gr"]:raise ValueError("T07a match replay differs")
                    sr["thresholds"][str(int(threshold))]=group
            print(brick,t["name"],cx,cy,flush=True)
        del frames,g
    if len(out["sites"])!=10 or out["replay_groups"]!=450:raise RuntimeError("T07a replay census differs")
    out["baseline_replay_pass"]=True
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]:raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]:raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-detection-controls-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("detection-controls.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
