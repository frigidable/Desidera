"""DB02 P3.0: conditional joint gr constant geometry and robustness.
Exact P2.1 support replay; finite Moffat response; no adopted geometry/flux.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.ndimage import distance_transform_cdt
from benchmark_bk5n_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, sha, clean, DOWNLOAD_SHA
from benchmark_bk5n_scene_sky import offsets, MOFFAT_SHA
from benchmark_bk5n_aperture import SCENE_SHA, ident, TARGET_ID
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from benchmark_kdg61_geometry_stability import fit_experimental_constant_geometry
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.radial_models import EllipseNode
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

AP_SHA="0419ec784f524573e2715f7406c27ea8b6b32333ce6fc3bddb0332191a970679"
AP_COMMIT="5bcdcdc44729a9df327878945720eb0459f91942"
FIT_BANDS=("g","r")
BLOCK=32
FIT_RADIUS=60.
CROP_RADIUS=70.
FROZEN_GEOMETRY_BLOB="a8750a95ceb6a65e8af479700c723499bc6e9eb2"

def read(path,member):
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None: raise ValueError("Corrupt archive: "+str(path))
        return json.loads(z.read(member))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    paths={"download":a.download_report,"scene":a.scene_report,"aperture":a.aperture_report,"moffat":a.moffat_report}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA}:
        raise ValueError("Frozen parent receipt hashes differ")
    ap=read(a.aperture_report,"aperture-report.json")
    sc=read(a.scene_report,"scene-sky-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    for parent in (ap,sc,ps):
        if (tuple(parent["target"])!=TARGET or parent["science_adopted"] or parent["git_dirty"]
            or not parent["originals_unchanged"] or (parent["release"],parent["region"])!=(RELEASE,REGION)):
            raise ValueError("Unexpected parent identity")
    if ap["git_commit"]!=AP_COMMIT or ap["brick"]!=BRICK or ps["brick"]!=BRICK or ap["scene_report_sha256"]!=SCENE_SHA or ap["download_report_sha256"]!=DOWNLOAD_SHA or sc["moffat_report_sha256"]!=MOFFAT_SHA:
        raise ValueError("Unexpected parent lineage")
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Input differs: "+rel)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    if git("rev-parse","HEAD:scripts/benchmark_kdg61_geometry_stability.py")!=FROZEN_GEOMETRY_BLOB:
        raise ValueError("DB01 geometry comparator changed")
    x0,y0,x1,y1=ap["window_xyxy"]; sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    images={}; validity={}; kernels={}
    scale=ap["pixel_scale_arcsec"]
    for b in BANDS:
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b)
        if frame.native_grid_fingerprint!=ap["native_grid"]: raise ValueError("Grid mismatch")
        for k,digest in frame.source_evidence["local_hashes"].items():
            rel=Path(frame.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest: raise ValueError("Quartet hash mismatch")
        if b=="g":
            w=frame.wcs
            cx,cy=map(float,w.all_world2pix(*TARGET,0))
            ra,dec=w.all_pix2world(xx,yy,0); east,north=offsets(ra,dec)
        validity[b]=frame.valid[sl].copy()
        if b in FIT_BANDS:
            images[b]=frame.image_nMgy[sl].copy()
            with zipfile.ZipFile(a.moffat_report) as z: raw=z.read(b+"-kernel.npy")
            if ps["bands"][b]["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(raw).hexdigest()!=ps["bands"][b]["kernel_sha256"]:
                raise ValueError("Frozen core mismatch")
            kernels[b]=np.load(io.BytesIO(raw),allow_pickle=False)
        del frame
    common=np.logical_and.reduce([validity[b] for b in BANDS])
    if native_boolean_mask_sha256(common)!=ap["common_valid_sha256"]: raise ValueError("P2.1 common support replay failed")
    rows=sc["bands"]["g"]["near_or_large_sources"]
    target=[s for s in rows if ident(s)==TARGET_ID]
    if len(target)!=1: raise ValueError("Target candidate identity not unique")
    target=target[0]
    px,py=w.all_world2pix(np.array([s["ra_deg"] for s in rows]),np.array([s["dec_deg"] for s in rows]),0)
    pos=np.column_stack((px-x0,py-y0))
    if not np.isfinite(pos).all(): raise ValueError("Nonfinite catalogue geometry")
    sig=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in rows],dtype=bool)
    ordinary=np.array([s["brick_primary"] and ident(s)!=TARGET_ID for s in rows],dtype=bool)
    sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in rows])
    width=ap["reference_common_core_fwhm_arcsec"]
    union=circle_union(common.shape,pos[ordinary],np.minimum(30.,np.maximum(3*width,3*sizes[ordinary]))/scale)
    valid=common&~circle_union(common.shape,pos[sig],np.full(int(sig.sum()),3*width/scale))
    if native_boolean_mask_sha256(union)!=ap["partition_mask_sha256"]: raise ValueError("Partition replay failed")
    prior=next(t for t in ap["trials"] if t["center"]=="anchor" and t["mask"]=="gaia_significant")
    if native_boolean_mask_sha256(valid)!=prior["support_sha256"]: raise ValueError("Gaia support replay failed")
    rad=np.hypot(east,north)
    # Check all reference signed raw ring sums/counts before changing geometry.
    for ring in prior["sky_trials"]["zero"]["rings"]:
        mask=valid&(rad>=ring["lo_arcsec"])&(rad<ring["hi_arcsec"])
        for b in FIT_BANDS:
            for name,m in (("all",mask),("disk_union",mask&union),("complement",mask&~union)):
                v=ring["bands"][b][name]
                if int(m.sum())!=v["n"] or not np.isclose(images[b][m].sum(),v["raw_flux_nMgy"],rtol=1e-10,atol=1e-9):
                    raise ValueError("Native signed ring replay failed")
    pad=int(np.ceil(CROP_RADIUS/scale))
    lx,hx=int(np.floor(cx))-pad-x0,int(np.floor(cx))+pad+1-x0
    ly,hy=int(np.floor(cy))-pad-y0,int(np.floor(cy))+pad+1-y0
    if min(lx,ly)<0 or hx>valid.shape[1] or hy>valid.shape[0]: raise ValueError("Incomplete geometry crop")
    crop=np.s_[ly:hy,lx:hx]
    east,north,rad=east[crop],north[crop],rad[crop]
    valid,union=valid[crop],union[crop]
    images={b:v[crop] for b,v in images.items()}
    region=rad<=FIT_RADIUS
    ty,tx=valid.shape[0]//BLOCK,valid.shape[1]//BLOCK
    iy,ix=np.indices((ty,tx))
    held=(iy%4==1)&(ix%4==1)
    train=distance_transform_cdt(~held,metric="chessboard")>1
    ce,cn=offsets(target["ra_deg"],target["dec_deg"])
    ell=np.hypot(target["shape_e1"],target["shape_e2"])
    seed=EllipseNode(ce,cn,(1.-ell)/(1.+ell),45.)
    weights=[]
    for b in FIT_BANDS:
        t=next(t for t in sc["bands"][b]["pooled_trials"] if t["mask_fwhm"]==3 and t["guard_arcsec"]==120.)
        c=next(c for c in t["candidates"] if c["method"]=="constant")
        if c["status"]!="SKY1_CONDITIONAL_NOT_ADOPTED" or len(c["heldout_quadrants"])!=4:
            raise ValueError("Missing conditional sky support")
        weights.append(float(np.median([q["rms_nMgy_pix"] for q in c["heldout_quadrants"]])))
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,band_order=FIT_BANDS,
        git_commit=git("rev-parse","HEAD"),git_dirty=False,parent_sha256=hashes,
        z_status="HOLD_NATIVE_DIFFUSE_PROFILE_ANOMALY",native_grid=ap["native_grid"],
        p21_replay_pass=True,geometry_comparator_blob=FROZEN_GEOMETRY_BLOB,
        window_xyxy=[x0+lx,y0+ly,x0+hx,y0+hy],fit_radius_arcsec=FIT_RADIUS,crop_radius_arcsec=CROP_RADIUS,
        common_valid_sha256=native_boolean_mask_sha256(valid),region_sha256=native_boolean_mask_sha256(region),
        partition_sha256=native_boolean_mask_sha256(union),train_tiles_sha256=native_boolean_mask_sha256(train),
        holdout_tiles_sha256=native_boolean_mask_sha256(held),
        mask_policy="P2.1 common grz hard-valid and significant Gaia PSF exclusion. Complement stress changes observed support, not comparable predictive score.",
        weight_policy="Median held-out quadrant RMS of P2 64px blocks; descriptive scales, not calibrated for 32px blocks.",
        psf_policy="Finite main Moffat core; no wings or spatial transfer validated.",
        seed_note="L4 candidate centroid and reduced ellipticity magnitude; PA 45 degrees provisional initialization only.",
        profile_note="Sersic central intensity/scale/index seeds based on P2.1 profile scale, not fitted literature prior.",
        covariance_calibrated=False,trials={})
    for label in ("zero","constant_3fwhm_120","main_only_constant_stress"):
        bg=[]
        for b in FIT_BANDS:
            coeff=ap["bands"][b]["sky_coefficients_nMgy_pix"][label]
            if len(coeff)!=1: raise ValueError("Expected constant sky")
            bg.append(float(coeff[0]))
        scenarios=[("all",valid,"linear"),("all",valid,"soft_l1")]
        if label=="constant_3fwhm_120": scenarios.append(("complement_stress",valid&~union,"soft_l1"))
        for support,mask,loss in scenarios:
            name=f"{label}:{support}:{loss}"
            print(name,flush=True)
            tr=dict(sky_offsets=bg,support=support,loss=loss,support_sha256=native_boolean_mask_sha256(mask))
            out["trials"][name]=tr
            try:
                result=fit_experimental_constant_geometry(east,north,[images[b]-v for b,v in zip(FIT_BANDS,bg)],
                    [kernels[b] for b in FIT_BANDS],band_order=FIT_BANDS,valid=mask,region=region,
                    train_tiles=train,holdout_tiles=held,block_size=BLOCK,min_block_fraction=.65,
                    buffer_tiles=1,block_scales=weights,seed=seed,transition_start=10.,transition_end=50.,
                    midpoint_bounds=([-18.,-18.,.35,-45.],[18.,18.,.96,135.]),
                    delta_limits=[1.,1.,.04,4.],delta_scales=[1.,1.,.04,4.],
                    profile_initial=[[.006,25.,1.],[.010,25.,1.]],
                    profile_bounds=([[.00001,5.,.35],[.00001,5.,.35]],[[1.,100.,4.],[1.,100.,4.]]),
                    max_nfev=80,max_work_pixels=500000,loss=loss)
                tr.update(status="EVALUATED_NOT_ADOPTED",result=result)
                for mode,c in result["candidates"].items():
                    print(mode,c["success"],c["boundary"],c["holdout_soft_l1_score"],flush=True)
            except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                tr.update(status="BLOCKED",reason=str(exc))
                print("BLOCKED:",exc,flush=True)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-geometry-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("geometry-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0 if all(t["status"]=="EVALUATED_NOT_ADOPTED" for t in out["trials"].values()) else 2

if __name__=="__main__":
    raise SystemExit(main())
