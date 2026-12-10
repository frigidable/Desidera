"""P7b: hybrid joint-scene recovery on frozen P5 real-background fields.
Two diffuse truths, null/point/Gaussian/exponential compact truths.
All results conditional, no calibrated accuracy or membership.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from benchmark_bk5n_joint_scene import (make_groups, group_mean, response_matrix, compact_templates, fit_scene, group_self_test, P6_SHA)
from benchmark_bk5n_spatial_target import (
    read, TARGET, BRICK, RELEASE, REGION, BANDS, FIT_BANDS, DOWNLOAD_SHA,
    SCENE_SHA, AP_SHA, MOFFAT_SHA, GEO_SHA, FROZEN_BLOB, THRESHOLDS,
    TARGET_ID, ident, sha, clean)
from benchmark_bk5n_scene_sky import BRICKS, offsets
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from benchmark_kdg61_spatial_injection import (
    block_system, verify_partition, fit_blocks, self_test, ellipse, total,
    TILE, NS, annular_support, sersic_intensity, tile_sky)
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.survey import named_bit

P4_SHA="9f3751f4863490fd01714d30c721404c8bc7a4213517c386436c16cbdc0ba479"
P4_COMMIT="f64880cf95a5d8f64ddbc51b43e76481d708e490"
CENTERS=(600,1800,3000)
CROP=125.
TARGET_GUARD=120.
SKY_INNER=95.
SKY_OUTER=120.
EDGES=np.arange(0.,80.,5.)
TRUTHS=(("compact",20.,.7,17.),("reference",26.,.7,17.),
        ("extended",35.,1.,17.),("faint",26.,.7,18.))
COLOR=.65
P5_SHA="f602309e5f62f7695981bf2de97cd3cdafe3370bc0f14f4d7e6f2a8548b27e75"
JOINT_SHA="009d2f28865b4b0a6ec24ffb665cf972c2fb039624388c9cb0be8a50239deca3"
COMPACT_FLUX=np.array([2.,5.])
def exponential_template(shape,cx,cy,scale,re,kernels):
    # Independent shape hypothesis, not one of the inversion templates.
    y,x=np.indices(shape,dtype=float);im=np.zeros(shape)
    for dy in (np.arange(12)+.5)/12-.5:
        for dx in (np.arange(12)+.5)/12-.5:
            im+=np.exp(-1.67834699001666*np.hypot(x+dx-cx,y+dy-cy)*scale/re)
    im/=im.sum()
    result=[fftconvolve(im,kernels[b],mode="same") for b in FIT_BANDS]
    for v in result:np.testing.assert_allclose(v.sum(),1.,rtol=1e-10,atol=1e-12)
    return result
def recovery(q,pars,truthflux,compact):
    p=np.asarray(q["parameters"]);dm=-2.5*np.log10(np.asarray(q["galaxy_total_nMgy"])/truthflux)
    dc=float(dm[0]-dm[1]);dre=p[:,1]/pars[:,1]-1;dn=p[:,2]-pars[:,2]
    cf=np.asarray(q["compact_flux_nMgy"])
    q.update(delta_magnitude=dm,delta_color_gr=dc,relative_re_error=dre,delta_n=dn,
        compact_error_nMgy=cf-compact,
        joint_engineering_pass=bool(q["status"]=="DIAGNOSTIC_NOT_ADOPTED" and np.all(abs(dm)<=.10)
          and abs(dc)<=.05 and np.all(abs(dre)<=.10) and np.all(abs(dn)<=.15)))
    np.testing.assert_allclose(np.asarray(q["galaxy_support_nMgy"])+q["compact_support_nMgy"]+q["residual_signed_nMgy"],
        q["observed_support_nMgy"],rtol=1e-10,atol=1e-9)
    return q

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report","target-report"):
        p.add_argument("--"+name,type=Path,required=True)
    for name in ("injection-report","central-report","joint-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    paths={k:getattr(a,k+"_report") for k in ("download","scene","aperture","moffat","geometry","target")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA,"geometry":GEO_SHA,"target":P4_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    if sha(a.injection_report)!=P5_SHA or sha(a.central_report)!=P6_SHA or sha(a.joint_report)!=JOINT_SHA:
        raise ValueError("Frozen P5/P6/P7a receipt differs")
    previous=read(a.injection_report,"spatial-injection.json")
    joint=read(a.joint_report,"joint-scene.json")
    central=read(a.central_report,"central-source.json")
    if (previous["parent_sha256"]!=hashes or joint["parent_sha256"]!=dict(hashes,injection=P5_SHA,central=P6_SHA)
        or central["parent_sha256"]!=dict(hashes,injection=P5_SHA)
        or joint["git_commit"]!="ce554a5f7f85f46b6fbc83c4d9fb70a87a9da261"
        or joint["candidate_source"]!=central["candidate_source"] or not joint["synthetic_self_test_pass"]
        or previous["position_counts"]!={"BLOCKED_COVERAGE":7,"BLOCKED_TARGET_PROXIMITY":2,"EVALUATED_NOT_ADOPTED":9}
        or any(v["git_dirty"] or v["science_adopted"] or not v["originals_unchanged"] for v in (previous,joint,central))):
        raise ValueError("Unexpected parent lineage")
    oldsites={(v["brick"],*v["center_xy_pix"]):v for v in previous["positions"]}
    if len(oldsites)!=18:raise ValueError("Unexpected P5 sites")
    ap=read(a.aperture_report,"aperture-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    prior=read(a.target_report,"spatial-target.json")
    for parent in (ap,ps,prior):
        if (tuple(parent["target"])!=TARGET or parent["brick"]!=BRICK or parent["science_adopted"]
            or parent["git_dirty"] or not parent["originals_unchanged"]
            or (parent["release"],parent["region"])!=(RELEASE,REGION)):
            raise ValueError("Unexpected parent identity")
    if (prior["git_commit"]!=P4_COMMIT or prior["parent_sha256"]!={k:v for k,v in hashes.items() if k!="target"}
        or prior["frozen_estimator_blob"]!=FROZEN_BLOB or not prior["synthetic_self_test_pass"]
        or not prior["p21_replay_pass"] or prior["covariance_calibrated"]):
        raise ValueError("Unexpected P4 lineage")
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    if git("rev-parse","HEAD:scripts/benchmark_kdg61_spatial_injection.py")!=FROZEN_BLOB:
        raise ValueError("Frozen estimator changed")
    for path,blob in (("scripts/benchmark_bk5n_joint_scene.py","54de1480f80a60ab5a1653da2aafeb4b47d6b7c5"),
                      ("scripts/benchmark_bk5n_spatial_injection.py","bd92ca8dcb85c76b04b90f2558408fac312e1a78")):
        if git("rev-parse","HEAD:"+path)!=blob:raise ValueError("Frozen source differs: "+path)
    self_test()
    group_self_test()
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Input differs: "+rel)
    def frame_for(brick,b):
        f=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b)
        for k,digest in f.source_evidence["local_hashes"].items():
            rel=Path(f.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest: raise ValueError("Quartet hash mismatch")
        return f
    catalog=[]
    for brick in BRICKS:
        f=frame_for(brick,"g")
        m=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=f,include_nonprimary=True)
        rel=Path(m.source_path).relative_to(root).as_posix()
        if m.source_sha256!=entries[rel]["sha256"]: raise ValueError("Tractor mismatch")
        catalog.extend(dict(s,source_brick=brick) for s in m.rows)
        del f,m
    if sum(ident(s)==TARGET_ID for s in catalog)!=1: raise ValueError("Target candidate identity")
    cra=np.array([s["ra_deg"] for s in catalog]);cdec=np.array([s["dec_deg"] for s in catalog])
    sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in catalog])
    gaia_mask=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in catalog],bool)
    ordinary=np.array([s["brick_primary"] and ident(s)!=TARGET_ID for s in catalog],bool)
    width=float(ap["reference_common_core_fwhm_arcsec"])
    kernels={}
    with zipfile.ZipFile(a.moffat_report) as z:
        for b in FIT_BANDS:
            raw=z.read(b+"-kernel.npy")
            if ps["bands"][b]["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(raw).hexdigest()!=ps["bands"][b]["kernel_sha256"]:
                raise ValueError("Frozen core mismatch")
            kernels[b]=np.load(io.BytesIO(raw),allow_pickle=False)
    node=np.array(prior["profiles"]["reference"]["node"],float);node[:2]=0.
    noise=np.array(prior["coherent_scale_hypothesis"],float)
    source=joint["candidate_source"];re_c=float(source["shape_r_arcsec"])
    refnode=np.array(prior["profiles"]["reference"]["node"],float)
    ce,cn=offsets(np.array([source["ra_deg"]]),np.array([source["dec_deg"]]))
    shift=np.array([float(ce[0]),float(cn[0])])-refnode[:2]
    start=np.array(prior["profiles"]["reference"]["domains"]["75:native"]["estimators"]["P5.3"]["fits"]["constant_3fwhm_120"]["recovered_parameters"],float)
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        target=TARGET,release=RELEASE,region=REGION,band_order=FIT_BANDS,
        git_commit=git("rev-parse","HEAD"),git_dirty=False,parent_sha256=dict(hashes,injection=P5_SHA,central=P6_SHA,joint=JOINT_SHA),
        frozen_estimator_blob=FROZEN_BLOB,synthetic_self_test_pass=True,
        covariance_calibrated=False,masked_flux_reconstructed=False,
        design="18 fixed native grid positions in two existing bricks, no replacements, guard on entire crop against target anchor; shared field/exposures not independent. No residual-based site selection.",
        truth_policy="Known P4 q/PA, reference and faint diffuse truths from P5, finite main-brick Moffat response in generation and inversion. Compact null, point, Gaussian and exponential at fixed P7a relative centroid and catalogue radius hypothesis, flux 2/5 nMgy. Exponential absent from inversion. Fixed IVAR and catalogues; no photon noise, upstream transfer or independent PSF.",
        mask_policy="P4 common grz hard validity + native primary + significant Gaia PSF disks; partition ordinary primary rows from both catalogues excluding explicit BK5N ID; capped 30arcsec.",
        sky_policy="Zero sky only for first pilot; P5 sky support hash replayed, no fitted sky correction.",
        scale_policy="P7a white-only and coherent-floor conditional weights, not calibrated; both robust joint loss.",coherent_scale_hypothesis=noise,
        truth_cases=[v for v in TRUTHS if v[0] in ("reference","faint")],truth_color_gr=COLOR,node=node,edges_arcsec=EDGES,
        coverage_thresholds=THRESHOLDS,centers_pix=CENTERS,crop_arcsec=CROP,
        sky_annulus_arcsec=[SKY_INNER,SKY_OUTER],target_guard_arcsec=TARGET_GUARD,
        modes=["signal_only_matched","zero"],compact_truths=["galaxy_only","point","gaussian","exponential"],
        compact_flux_nMgy=COMPACT_FLUX,compact_offset_east_north_arcsec=shift,compact_re_arcsec=re_c,
        positions=[])
    for brick in BRICKS:
        print(brick,flush=True)
        # Keep full frames for one brick only, then copy no full-frame stacks.
        frames={b:frame_for(brick,b) for b in BANDS}
        g=frames["g"];w=g.wcs
        if any(f.native_grid_fingerprint!=g.native_grid_fingerprint for f in frames.values()):
            raise ValueError("Common grz grid mismatch")
        area=float(g.local_pixel_area_arcsec2);scale=np.sqrt(area);ny,nx=g.shape
        pad=int(np.ceil(CROP/scale))
        if 2*pad+1>=min(np.diff(CENTERS)): raise ValueError("Overlapping within-brick crops")
        px,py=w.all_world2pix(cra,cdec,0);pos=np.column_stack((px,py))
        if not np.isfinite(pos).all(): raise ValueError("Nonfinite catalogue geometry")
        tx,ty=map(float,w.all_world2pix(*TARGET,0))
        for cy in CENTERS:
            for cx in CENTERS:
                t=dict(brick=brick,center_xy_pix=[cx,cy],status="NOT_EVALUATED",cases={})
                out["positions"].append(t)
                x0,x1=cx-pad,cx+pad+1;y0,y1=cy-pad,cy+pad+1
                if min(x0,y0)<0 or x1>nx or y1>ny:
                    t["status"]="BLOCKED_EDGE";continue
                if np.hypot(max(x0-tx,tx-(x1-1),0.),max(y0-ty,ty-(y1-1),0.))*scale<TARGET_GUARD:
                    t["status"]="BLOCKED_TARGET_PROXIMITY";continue
                sl=np.s_[y0:y1,x0:x1]; yy,xx=np.mgrid[y0:y1,x0:x1]
                ra0,dec0=map(float,w.all_pix2world(cx,cy,0))
                ra,dec=w.all_pix2world(xx,yy,0)
                e=(ra-ra0)*np.cos(np.deg2rad(dec0))*3600.;n=(dec-dec0)*3600.
                sep=np.hypot(e,n)
                t.update(center_icrs_deg=[ra0,dec0],window_xyxy=[x0,y0,x1,y1])
                hard=np.logical_and.reduce([f.valid[sl] for f in frames.values()])
                own=~g.mask_reasons["NPRIMARY"][sl]
                if any(not np.array_equal(own,~f.mask_reasons["NPRIMARY"][sl]) for f in frames.values()):
                    raise ValueError("Common ownership mismatch")
                hard &= own
                lp=pos-[x0,y0]
                if gaia_mask.dtype!=np.bool_ or gaia_mask.shape!=(len(lp),):
                    raise RuntimeError("Frozen Gaia mask identity differs")
                base=hard&~circle_union(hard.shape,lp[gaia_mask],np.full(int(gaia_mask.sum()),3*width/scale))
                partition=circle_union(hard.shape,lp[ordinary],np.minimum(30.,np.maximum(3*width,3*sizes[ordinary]))/scale)
                sky=hard.copy()
                for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                    sky &= ~named_bit(g.maskbits[sl],flag)
                sky &= ~circle_union(hard.shape,lp,np.maximum(3*width,3*sizes)/scale)
                sky &= (sep>=SKY_INNER)&(sep<=SKY_OUTER)
                rad,sector=ellipse(e,n,node)
                nr=len(EDGES)-1; rings=np.searchsorted(EDGES,rad,side="right")-1
                rings[(rings<0)|(rings>=nr)]=-1
                domain=rings>=0; use=domain&base
                coverage=annular_support(rings,sector,base,n_rings=nr,n_sectors=NS,**THRESHOLDS)
                count=int(use.sum())
                t.update(coverage=coverage,support_sha256=native_boolean_mask_sha256(use),
                    partition_sha256=native_boolean_mask_sha256(partition),sky_sha256=native_boolean_mask_sha256(sky),
                    observed_pixels=count,partition_pixels=int((use&partition).sum()),
                    partition_fraction=float((use&partition).sum()/count) if count else None,
                    sky_pixels=int(sky.sum()),native_grid=g.native_grid_fingerprint)
                if not np.all(coverage["eligible"]):
                    t["status"]="BLOCKED_COVERAGE";continue
                hy=max(k.shape[0]//2 for k in kernels.values());hx=max(k.shape[1]//2 for k in kernels.values())
                iy,ix=np.nonzero(domain)
                if min(iy)<hy or max(iy)>=rad.shape[0]-hy or min(ix)<hx or max(ix)>=rad.shape[1]-hx:
                    raise ValueError("Finite PSF domain incomplete")
                backgrounds=[frames[b].image_nMgy[sl] for b in FIT_BANDS]
                ivars=[frames[b].invvar_nMgy2[sl] for b in FIT_BANDS]
                nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
                old=oldsites[(brick,cx,cy)]
                if old["status"]!="EVALUATED_NOT_ADOPTED":raise ValueError("P5 site status differs")
                for key in ("support_sha256","partition_sha256","sky_sha256","observed_pixels","partition_pixels","native_grid"):
                    if t[key]!=old[key]:raise ValueError("P5 site replay differs: "+key)
                sx,sy=map(float,w.all_world2pix(ra0+shift[0]/(3600*np.cos(np.deg2rad(dec0))),dec0+shift[1]/3600,0))
                sx-=x0;sy-=y0
                fine=np.hypot(xx-x0-sx,yy-y0-sy)*scale<12.
                keys,groups,counts=make_groups(use,fine,partition,(x0,y0))
                core=keys[:,0]==0
                t.update(compact_center_xy_pix=[sx+x0,sy+y0],n_core_groups=int(core.sum()),n_outer_groups=int((~core).sum()),
                    n_core_pixels=int(counts[core].sum()))
                resp=[response_matrix(rad,nodes,groups,counts,kernels[b]) for b in FIT_BANDS]
                blank=np.column_stack([group_mean(v,groups,counts) for v in backgrounds])
                np.testing.assert_allclose((blank*counts[:,None]).sum(0),[v[use].sum(dtype=float) for v in backgrounds],rtol=1e-10,atol=1e-9)
                formal=np.column_stack([group_mean(np.divide(1.,v,out=np.zeros_like(v,dtype=float),where=v>0),groups,counts)/counts for v in ivars])
                if not np.isfinite(formal).all() or np.any(formal<=0):raise ValueError("Invalid group variance")
                scales={"white_only":np.sqrt(formal),"coherent_floor":np.sqrt(formal+noise[None,:]**2)}
                images=compact_templates(use.shape,sx,sy,scale,re_c,kernels)
                images["exponential"]=exponential_template(use.shape,sx,sy,scale,re_c,kernels)
                tm={name:np.column_stack([group_mean(v,groups,counts) for v in ims]) for name,ims in images.items()}
                models={"galaxy_only":None,"point":tm["point"],"gaussian":tm["gaussian"]}
                t["compact_support_fraction"]={name:(v*counts[:,None]).sum(0) for name,v in tm.items()}
                for label,re,idx,mag_g in TRUTHS:
                    if label not in ("reference","faint"):continue
                    mags=np.array([mag_g,mag_g-COLOR]);truthflux=10**((22.5-mags)/2.5)
                    pars=np.array([[v/total(1.,re,idx,node[2],area),re,idx] for v in truthflux])
                    np.testing.assert_allclose(pars,old["cases"][label]["truth_parameters"],rtol=1e-10,atol=1e-12)
                    injected=[fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*p)),kernels[b],mode="same") for b,p in zip(FIT_BANDS,pars)]
                    gal=np.column_stack([group_mean(v,groups,counts) for v in injected])
                    np.testing.assert_allclose(gal,np.column_stack([resp[j]@sersic_intensity(nodes,*p) for j,p in enumerate(pars)]),rtol=1e-10,atol=1e-12)
                    # Verify the original unpartitioned injected and real total on exact support.
                    older=old["cases"][label]["estimators"]["P5.2"]
                    oldcounts=np.asarray(older["counts"])
                    for vals,field in ((gal,"block_injected_mean_nMgy_pix"),(blank,"block_blank_mean_nMgy_pix")):
                        np.testing.assert_allclose((vals*counts[:,None]).sum(0),(np.asarray(older[field])*oldcounts[:,None]).sum(0),rtol=1e-10,atol=1e-9)
                    c=t["cases"][label]=dict(truth_parameters=pars,truth_total_nMgy=truthflux,truths={})
                    for truth in ("galaxy_only","point","gaussian","exponential"):
                        cf=np.zeros(2) if truth=="galaxy_only" else COMPACT_FLUX
                        signal=gal+(0. if truth=="galaxy_only" else tm[truth]*cf)
                        entry=c["truths"][truth]=dict(compact_truth_nMgy=cf,fits={})
                        for policy,fit_sigma in scales.items():
                            if truth in models:
                                q=recovery(fit_scene(signal,fit_sigma,resp,nodes,models[truth],start,counts,core,node,area),pars,truthflux,cf)
                                entry["fits"]["signal_only:"+truth+":"+policy]=q
                                if q["status"]!="DIAGNOSTIC_NOT_ADOPTED":raise RuntimeError("Matched pure signal fit blocked")
                                np.testing.assert_allclose(q["parameters"],pars,rtol=1e-5,atol=1e-8)
                                np.testing.assert_allclose(q["compact_flux_nMgy"],cf,rtol=1e-5,atol=1e-7)
                            for name,template in models.items():
                                try:
                                    q=recovery(fit_scene(signal+blank,fit_sigma,resp,nodes,template,start,counts,core,node,area),pars,truthflux,cf)
                                except (ValueError,np.linalg.LinAlgError) as exc:
                                    q=dict(status="BLOCKED_NUMERICAL",reason=str(exc),joint_engineering_pass=False)
                                entry["fits"]["zero:"+name+":"+policy]=q
                        print(brick,cx,cy,label,truth,flush=True)
                t["status"]="EVALUATED_NOT_ADOPTED"
        del frames,g
    out["position_counts"]={k:sum(t["status"]==k for t in out["positions"]) for k in sorted({t["status"] for t in out["positions"]})}
    if out["position_counts"]!=previous["position_counts"]:raise RuntimeError("P5 census differs")
    for t in out["positions"]:
        if t["status"]!=oldsites[(t["brick"],*t["center_xy_pix"])]["status"]:raise RuntimeError("P5 site status differs")
    nfits=sum(len(v["fits"]) for t in out["positions"] for c in t["cases"].values() for v in c["truths"].values())
    if nfits!=540:raise RuntimeError("Fit census differs")
    out.update(synthetic_self_test_pass=True,support_replay_pass=True,n_fits=nfits)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-joint-recovery-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("joint-recovery.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0 if out["position_counts"].get("EVALUATED_NOT_ADOPTED",0)>0 else 2

if __name__=="__main__":
    raise SystemExit(main())
