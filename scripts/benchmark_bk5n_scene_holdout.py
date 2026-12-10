"""P7c: buffered quadrant predictions on exact P7a hybrid groups.
Conditional spatial prediction, not independent validation or model significance.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.special import gammainc, gammaincinv
from scipy.optimize import least_squares
from benchmark_kdg61_spatial_injection import joint_transform
from benchmark_bk5n_geometry import (read, AP_SHA, AP_COMMIT, SCENE_SHA,
    TARGET, BRICK, RELEASE, REGION, BANDS, FIT_BANDS, DOWNLOAD_SHA,
    MOFFAT_SHA, TARGET_ID, ident, offsets, sha, clean)
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from benchmark_kdg61_spatial_injection import (block_system, verify_partition,
    fit_blocks, self_test, ellipse, total, TILE, NS, annular_support, sersic_intensity)
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

P6_SHA="b618eace2f96d3f75427cba967638ad779152cd7663a4be5e9e49815139bcd12"
P4_SHA="9f3751f4863490fd01714d30c721404c8bc7a4213517c386436c16cbdc0ba479"
P5_SHA="f602309e5f62f7695981bf2de97cd3cdafe3370bc0f14f4d7e6f2a8548b27e75"
SOURCE_ID=("1508p682",3541,"",0)
GEO_SHA="abdfa73d6a968773bef69faf61e9f4d0465dc3962f13e984051ba7061518be22"
GEO_COMMIT="931b3b92ceb1d8f35b3386bd0a02a67fff05b27a"
FROZEN_BLOB="47ea0675aa2533349d66456f1205f369bab2a88f"
REFERENCE="constant_3fwhm_120:all:soft_l1"
STRESS="constant_3fwhm_120:complement_stress:soft_l1"
SKIES=("zero","constant_3fwhm_120","main_only_constant_stress")
THRESHOLDS=dict(ring_min=.8,cumulative_min=.9,sector_min=.5)


from benchmark_bk5n_joint_scene import (compact_templates, make_groups, group_mean,
    response_matrix, fit_scene, group_self_test)
JOINT_SHA="009d2f28865b4b0a6ec24ffb665cf972c2fb039624388c9cb0be8a50239deca3"
RECOVERY_SHA="370d815891bc53bf7dd46894fa0d1750050dce29d75c62bd75ea7fc7cde88576"
BUFFER_ARCSEC=2.

def splits(x,y,groups,counts,scale):
    result={}
    for q,(sx,sy) in enumerate(((1,1),(-1,1),(-1,-1),(1,-1))):
        testpix=(sx*x>=0)&(sy*y>=0)
        trainpix=(sx*x*scale < -BUFFER_ARCSEC)|(sy*y*scale < -BUFFER_ARCSEC)
        test=group_mean(testpix,groups,counts)==1.
        train=group_mean(trainpix,groups,counts)==1.
        if np.any(train&test):raise RuntimeError("Fold overlap")
        result[str(q)]=(train,test)
    return result

def prediction(q,response,nodes,template):
    p=np.asarray(q["parameters"])
    gal=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
    return gal+(0. if template is None else template*np.asarray(q["compact_flux_nMgy"]))

def evaluate(data,pred,sigma,counts,core,test):
    out={}
    for label,m in (("all",test),("core",test&core),("outer",test&~core)):
        n=int(m.sum())
        if not n:
            out[label]=dict(n_groups=0,n_pixels=0);continue
        res=data[m]-pred[m];z=res/sigma[m];t=(z*z).sum(axis=1)/4.
        out[label]=dict(n_groups=n,n_pixels=int(counts[m].sum()),
            signed_flux_residual_nMgy=(res*counts[m,None]).sum(axis=0),
            abs_group_flux_residual_nMgy=(abs(res)*counts[m,None]).sum(axis=0),
            mean_joint_objective=float(np.mean(8*t/(np.sqrt(1+t)+1))),
            standardized_rms=np.sqrt(np.mean(z*z,axis=0)))
    return out

def split_self_test():
    y,x=np.indices((45,47));use=np.ones(x.shape,bool);fine=use.copy()
    _,g,n=make_groups(use,fine,np.zeros_like(use),(0,0))
    folds=splits(x-23.3,y-22.7,g,n,.262)
    seen=np.zeros(len(n),int)
    for train,test in folds.values():
        assert train.any() and test.any() and not np.any(train&test)
        seen+=test
    assert seen.max()==1

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--target-report",type=Path,required=True)
    p.add_argument("--injection-report",type=Path,required=True)
    p.add_argument("--central-report",type=Path,required=True)
    p.add_argument("--joint-report",type=Path,required=True)
    p.add_argument("--recovery-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    paths={k:getattr(a,k+"_report") for k in ("download","scene","aperture","moffat","geometry")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA,"geometry":GEO_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    if sha(a.target_report)!=P4_SHA or sha(a.injection_report)!=P5_SHA:
        raise ValueError("Frozen P4/P5 receipts differ")
    p4=read(a.target_report,"spatial-target.json")
    p5=read(a.injection_report,"spatial-injection.json")
    if (p4["parent_sha256"]!=hashes or p5["parent_sha256"]!=dict(hashes,target=P4_SHA)
        or p4["science_adopted"] or p5["science_adopted"]
        or p4["git_dirty"] or p5["git_dirty"]
        or not p4["originals_unchanged"] or not p5["originals_unchanged"]
        or p4["frozen_estimator_blob"]!=FROZEN_BLOB or p5["frozen_estimator_blob"]!=FROZEN_BLOB):
        raise ValueError("P4/P5 lineage mismatch")
    if sha(a.central_report)!=P6_SHA:raise ValueError("Frozen P6 hash differs")
    p6=read(a.central_report,"central-source.json")
    if (p6["parent_sha256"]!=dict(hashes,target=P4_SHA,injection=P5_SHA)
        or p6["git_commit"]!="cfe9397a6c7f4af856f5ada5441c539328f60ac6"
        or p6["git_dirty"] or p6["science_adopted"] or not p6["originals_unchanged"]):
        raise ValueError("P6 lineage differs")
    if sha(a.joint_report)!=JOINT_SHA or sha(a.recovery_report)!=RECOVERY_SHA:
        raise ValueError("Frozen P7a/P7b hash differs")
    joint=read(a.joint_report,"joint-scene.json")
    recovery=read(a.recovery_report,"joint-recovery.json")
    parents=dict(hashes,target=P4_SHA,injection=P5_SHA,central=P6_SHA)
    if (joint["parent_sha256"]!=parents or recovery["parent_sha256"]!=dict(parents,joint=JOINT_SHA)
        or joint["git_commit"]!="ce554a5f7f85f46b6fbc83c4d9fb70a87a9da261"
        or recovery["git_commit"]!="783d8144d7b546748c41095d9a7e18d57988b6f9"
        or not joint["synthetic_self_test_pass"] or not recovery["support_replay_pass"] or recovery["n_fits"]!=540
        or any(v["git_dirty"] or v["science_adopted"] or not v["originals_unchanged"] for v in (joint,recovery))):
        raise ValueError("Unexpected P7 lineage")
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
    group_self_test()
    split_self_test()
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!="54de1480f80a60ab5a1653da2aafeb4b47d6b7c5":raise ValueError("Frozen P7a source differs")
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
        if b in FIT_BANDS:
            images[b]=frame.image_nMgy[sl].copy();ivars[b]=frame.invvar_nMgy2[sl].copy()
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
    selected=np.array([ident(s)==SOURCE_ID for s in rows],bool)
    if selected.sum()!=1: raise ValueError("Central candidate identity not unique")
    source=next(s for s in rows if ident(s)==SOURCE_ID)
    if source["type"]!="DEV" or not source["brick_primary"]: raise ValueError("Unexpected candidate type")
    if source!=p6["candidate_source"]:raise ValueError("P6 candidate differs")
    old=p4["profiles"]["reference"]["domains"]["75:native"]
    node=np.asarray(p4["profiles"]["reference"]["node"],float)
    rad,sector=ellipse(east,north,node);use=(rad<75.)&valid
    if native_boolean_mask_sha256(use)!=old["support_sha256"] or int(use.sum())!=old["observed_pixels"]:
        raise ValueError("P4 support differs")
    cx,cy=pos[selected][0]
    fine=np.hypot(xx-x0-cx,yy-y0-cy)*scale<12.
    keys,groups,counts=make_groups(use,fine,union,(x0,y0))
    core=keys[:,0]==0
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    response=[response_matrix(rad,nodes,groups,counts,kernels[b]) for b in FIT_BANDS]
    data=np.column_stack([group_mean(images[b],groups,counts) for b in FIT_BANDS])
    formal=np.column_stack([group_mean(np.divide(1.,ivars[b],out=np.zeros_like(ivars[b],dtype=float),where=ivars[b]>0),groups,counts)/counts for b in FIT_BANDS])
    if not np.isfinite(formal).all() or np.any(formal<=0):raise ValueError("Invalid group formal variance")
    np.testing.assert_allclose((data*counts[:,None]).sum(axis=0),old["observed_signed_flux_nMgy"]["zero"],rtol=1e-10,atol=1e-9)
    templates=compact_templates(use.shape,cx,cy,scale,float(source["shape_r_arcsec"]),kernels)
    block_templates={k:np.column_stack([group_mean(v,groups,counts) for v in vs]) for k,vs in templates.items()}
    models={"galaxy_only":None,**block_templates}
    start=np.asarray(old["estimators"]["P5.3"]["fits"]["constant_3fwhm_120"]["recovered_parameters"],float)
    for j,b in enumerate(FIT_BANDS):
        direct=fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*start[j])),kernels[b],mode="same")
        np.testing.assert_allclose(response[j]@sersic_intensity(nodes,*start[j]),group_mean(direct,groups,counts),rtol=1e-10,atol=1e-12)
    noise=np.asarray(p4["coherent_scale_hypothesis"],float)
    scales={"white_only":np.sqrt(formal),"coherent_floor":np.sqrt(formal+noise[None,:]**2)}
    skies={k:np.asarray(p4["skies_nMgy_pix"][k],float) for k in SKIES}
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        covariance_calibrated=False,masked_flux_reconstructed=False,z_status=p4["z_status"],
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,git_commit=git("rev-parse","HEAD"),git_dirty=False,
        parent_sha256=dict(parents,joint=JOINT_SHA,recovery=RECOVERY_SHA),
        support_sha256=native_boolean_mask_sha256(use),observed_pixels=int(use.sum()),candidate_source=source,candidate_match_confirmed=False,
        policy="Exact P4 native a75 support and fixed geometry/PSF. 4x4 native groups within candidate radius 12 arcsec; outer 64x64 catalogue strata. Each pixel once. Compact point uses bilinear impulse; extended circular Gaussian with catalogue radius as half-light radius hypothesis, not DEV profile. Fixed source position, independent nonnegative fluxes gr. Three fixed skies, white-only and coherent-floor conditional variance (no calibrated covariance). Robust joint soft-L1. No physical membership or production adoption.",
        group_keys=keys,counts=counts,formal_mean_variance=formal,raw_mean_nMgy_pix=data,compact_response=block_templates,
        n_core_groups=int(core.sum()),n_outer_groups=int((~core).sum()),n_core_pixels=int(counts[core].sum()),
        scales=scales,skies=skies,full_replay={},folds={},buffer_arcsec=BUFFER_ARCSEC,
        holdout_policy="Four quadrants in native pixel coordinates about fixed candidate. Test groups entirely inside quadrant; training groups entirely outside quadrant by 2 arcsec buffer. Crossing groups not used for that fold. No re-estimation of geometry, sky or PSF. Group membership and buffer defined independently of scores; conditional on P4 full-data geometry and starts; spatial correlation persists.")
    for k,new in (("group_keys",keys),("counts",counts)):
        np.testing.assert_array_equal(new,joint[k])
    for k,new in (("formal_mean_variance",formal),("raw_mean_nMgy_pix",data)):
        np.testing.assert_allclose(new,joint[k],rtol=1e-10,atol=1e-12)
    for k,v in block_templates.items():
        np.testing.assert_allclose(v,joint["compact_response"][k],rtol=1e-10,atol=1e-12)
    if joint["support_sha256"]!=out["support_sha256"]:raise ValueError("P7a support differs")
    for name,template in models.items():
        for policy,fit_sigma in scales.items():
            for sky,off in skies.items():
                k=name+":"+policy+":"+sky
                q=fit_scene(data-off,fit_sigma,response,nodes,template,start,counts,core,node,area)
                oldfit=joint["target_fits"][k]
                if q["status"]!=oldfit["status"]:raise RuntimeError("Full fit status differs")
                for field in ("parameters","compact_flux_nMgy","objective"):
                    np.testing.assert_allclose(q[field],oldfit[field],rtol=1e-6,atol=1e-8)
                out["full_replay"][k]=q
    out["full_replay_pass"]=True
    folds=splits(xx-x0-cx,yy-y0-cy,groups,counts,scale)
    seen=np.zeros(len(counts),int)
    for fold,(train,test) in folds.items():
        seen+=test
        entry=out["folds"][fold]=dict(train_indices=np.flatnonzero(train),test_indices=np.flatnonzero(test),
            excluded_indices=np.flatnonzero(~(train|test)),fits={})
        if min(int((train&core).sum()),int((test&core).sum()),int((train&~core).sum()),int((test&~core).sum()))<8:
            entry["status"]="BLOCKED_SPATIAL_SUPPORT";continue
        entry["status"]="EVALUATED_NOT_ADOPTED"
        for name,template in models.items():
            for policy,fit_sigma in scales.items():
                for sky,off in skies.items():
                    k=name+":"+policy+":"+sky
                    try:
                        q=fit_scene((data-off)[train],fit_sigma[train],[v[train] for v in response],
                            nodes,None if template is None else template[train],start,counts[train],core[train],node,area)
                        pred=prediction(q,response,nodes,template)
                        entry["fits"][k]=dict(fit=q,holdout=evaluate(data-off,pred,fit_sigma,counts,core,test))
                    except (ValueError,np.linalg.LinAlgError) as exc:
                        entry["fits"][k]=dict(status="BLOCKED_NUMERICAL",reason=str(exc))
        print("fold",fold,entry["status"],flush=True)
    if seen.max()>1:raise RuntimeError("Test group appears in multiple quadrants")
    out["n_tested_groups"]=int((seen>0).sum())
    out["n_tested_pixels"]=int(counts[seen>0].sum())
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]:raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]:raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-scene-holdout-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("scene-holdout.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
