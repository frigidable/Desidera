"""T02c: separate precision scales from bandwise robust transition scales.
Fixed P5 support and geometry, T02a joint-loss replay; no covariance adoption.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
from scipy.optimize import least_squares
from benchmark_bk5n_weight_audit import conditional_sigma, assert_same, replay_fit, POLICIES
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
MODES=("signal_only","zero","local_constant")
P5_SHA="f602309e5f62f7695981bf2de97cd3cdafe3370bc0f14f4d7e6f2a8548b27e75"
WEIGHT_SHA="fe4e97e2cfc6569b6c4d734dd194c1545da01855caf1691ebfba4da11e532362"
HOLDOUT_SHA="a7d060d05f558c22e048d75ccb4b3d3df707e06f09bad74608af1118015634df"

def transformed(r,precision_sigma,transition):
    # Squared residual equals 2*(transition/precision_sigma)^2*
    # (sqrt(1+(r/transition)^2)-1). Stable at small residual.
    return (r/precision_sigma)*np.sqrt(2./(np.hypot(1.,r/transition)+1.))

def fit_separable(data,precision_sigma,transition,response,nodes):
    if any(not np.isfinite(v).all() or np.any(v<=0) or v.shape!=data.shape
           for v in (precision_sigma,transition)):
        raise ValueError("Invalid scale arrays")
    def raw(z):
        p=np.exp(z.reshape(2,3))
        return np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])-data
    def objective(z):return transformed(raw(z),precision_sigma,transition).ravel()
    lower=np.log([.0001,5.,.35]*2);upper=np.log([2.,120.,4.]*2)
    f=least_squares(objective,np.log([[.015,45.,1.],[.028,45.,1.]]).ravel(),
        bounds=(lower,upper),max_nfev=250,ftol=1e-8,xtol=1e-8,gtol=1e-8)
    rank=int(np.linalg.matrix_rank(f.jac))
    boundary=bool(np.any(f.active_mask) or np.any(np.minimum(f.x-lower,upper-f.x)<1e-5))
    r=raw(f.x);influence=1/np.hypot(1.,r/transition)
    return dict(recovery_status="INTERIOR_FULL_RANK" if f.success and rank==6 and not boundary else "BLOCKED_FIT",
        success=bool(f.success),boundary=boundary,jacobian_rank=rank,nfev=f.nfev,
        message=str(f.message),recovered_parameters=np.exp(f.x.reshape(2,3)),
        conditional_objective=float(2*f.cost),raw_residuals_nMgy_pix=r,
        bandwise_influence=influence,conditional_covariance=None)

def scale_self_test():
    r=np.array([[-.8,0.],[.3,1.4],[2.,-3.]])
    s=np.array([[.4,.8],[.9,.7],[1.,2.]])
    t=2*s
    q=transformed(r,s,t)
    np.testing.assert_allclose(q*q,8*(np.hypot(1.,r/t)-1.),atol=1e-14)
    np.testing.assert_allclose(transformed(r,3*s,t),q/3.,rtol=1e-14,atol=1e-14)
    # Influence is fixed at given physical residual and transition, irrespective of precision.
    h=1e-6
    numerical=(transformed(r+h,s,t)**2-transformed(r-h,s,t)**2)/(4*h)
    np.testing.assert_allclose(numerical,r/s**2/np.hypot(1.,r/t),rtol=1e-7,atol=1e-9)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report","target-report"):
        p.add_argument("--"+name,type=Path,required=True)
    for name in ("injection-report","weight-report","holdout-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    paths={k:getattr(a,k+"_report") for k in ("download","scene","aperture","moffat","geometry","target")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA,"geometry":GEO_SHA,"target":P4_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    if sha(a.injection_report)!=P5_SHA or sha(a.weight_report)!=WEIGHT_SHA or sha(a.holdout_report)!=HOLDOUT_SHA:
        raise ValueError("Frozen experiment receipt differs")
    previous=read(a.injection_report,"spatial-injection.json")
    weights=read(a.weight_report,"weight-audit.json")
    holdout=read(a.holdout_report,"scene-holdout.json")
    if (previous["parent_sha256"]!=hashes or weights["parent_sha256"]!=dict(hashes,injection=P5_SHA)
        or any(holdout["parent_sha256"][k]!=v for k,v in dict(hashes,injection=P5_SHA).items())
        or holdout["git_commit"]!="95e12e5485eacbef13993a8f5a35bc6f5090a16d"
        or not holdout["full_replay_pass"] or not weights["baseline_replay_pass"]
        or previous["position_counts"]!={"BLOCKED_COVERAGE":7,"BLOCKED_TARGET_PROXIMITY":2,"EVALUATED_NOT_ADOPTED":9}
        or weights["position_counts"]!=previous["position_counts"]
        or any(v["git_dirty"] or v["science_adopted"] or not v["originals_unchanged"] for v in (previous,weights,holdout))):
        raise ValueError("Unexpected parent lineage")
    oldsites={(v["brick"],*v["center_xy_pix"]):v for v in weights["positions"]}
    if len(oldsites)!=18:raise ValueError("Unexpected site census")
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
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_weight_audit.py")!="7083d1da17c8713860c0ecbb0ccce5acbbc7da2c":raise ValueError("Frozen T02a source differs")
    self_test()
    scale_self_test()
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
    sig=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in catalog],bool)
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
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        target=TARGET,release=RELEASE,region=REGION,band_order=FIT_BANDS,
        git_commit=git("rev-parse","HEAD"),git_dirty=False,parent_sha256=dict(hashes,injection=P5_SHA,weight=WEIGHT_SHA,holdout=HOLDOUT_SHA),baseline_replay_fits=0,
        frozen_estimator_blob=FROZEN_BLOB,synthetic_self_test_pass=True,
        covariance_calibrated=False,masked_flux_reconstructed=False,
        design="18 fixed native grid positions in two existing bricks, no replacements, guard on entire crop against target anchor; shared field/exposures not independent. No residual-based site selection.",
        truth_policy="Known P4 q/PA, same finite main-brick Moffat PSF for generation and inversion; exact sampled radial interpolation; fixed catalogues and IVAR. No detection, deblending, source photon noise or upstream CCD recovery. Neighbor PSF transfer hypothetical.",
        mask_policy="P4 common grz hard validity + native primary + significant Gaia PSF disks; partition ordinary primary rows from both catalogues excluding explicit BK5N ID; capped 30arcsec.",
        sky_policy="Local paired tile median on injected image, 95–120 arcsec circle, same native hard and ownership, sky-only semantic bits and uncapped inclusive source veto. Retain zero and local constant controls.",
        scale_policy=prior["scale_policy"],coherent_scale_hypothesis=noise,
        truth_cases=TRUTHS,truth_color_gr=COLOR,node=node,edges_arcsec=EDGES,
        coverage_thresholds=THRESHOLDS,centers_pix=CENTERS,crop_arcsec=CROP,
        sky_annulus_arcsec=[SKY_INNER,SKY_OUTER],target_guard_arcsec=TARGET_GUARD,
        modes=MODES,positions=[],precision_policies=POLICIES,transition_policies=POLICIES,
        robust_policy="Bandwise separable soft-L1: sum 2*(tau/sigma)^2*(sqrt(1+(r/tau)^2)-1), tau=2*conditional_sigma of independently selected transition policy. Near zero precision=1/sigma^2; influence=1/sqrt(1+(r/tau)^2). Coupled joint soft-L1 replays retained as bridge; not equivalent to separable diagonal cells. Conditional loss, no likelihood or covariance calibration.")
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
                base=hard&~circle_union(hard.shape,lp[sig],np.full(int(sig.sum()),3*width/scale))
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
                oldsite=oldsites[(brick,cx,cy)]
                if oldsite["status"]!="EVALUATED_NOT_ADOPTED":raise ValueError("T02a site differs")
                for key in ("support_sha256","partition_sha256","sky_sha256","observed_pixels","partition_pixels","native_grid"):
                    if t[key]!=oldsite[key]:raise ValueError("T02a site replay differs: "+key)
                print(cx,cy,"occupancy",t["partition_fraction"],flush=True)
                for label,re,idx,mag_g in TRUTHS:
                    mags=np.array([mag_g,mag_g-COLOR]);truthflux=10**((22.5-mags)/2.5)
                    pars=np.array([[v/total(1.,re,idx,node[2],area),re,idx] for v in truthflux])
                    injected=[fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*p)),kernels[b],mode="same")
                              for b,p in zip(FIT_BANDS,pars)]
                    local=[tile_sky(v+im,sky,xx,yy,e,n) for v,im in zip(backgrounds,injected)]
                    c=t["cases"][label]=dict(truth_parameters=pars,truth_total_nMgy=truthflux,
                        truth_mags=mags,local_sky=local,estimators={})
                    oldcase=oldsite["cases"][label]
                    assert_same(pars,oldcase["truth_parameters"])
                    for val,old in zip(local,oldcase["local_sky"]):
                        if (val is None)!=(old is None):raise ValueError("Sky availability differs")
                        if val is not None:
                            assert_same(val["offset"],old["offset"])
                            assert_same(val["tile_ids"],old["tile_ids"],exact=True)
                    comparator=None
                    for estimator,part in (("P5.2",None),("P5.3",partition)):
                        blocks=block_system(rad,nodes,use,backgrounds,injected,ivars,kernels,(x0,y0),partition=part)
                        response=blocks["response"];counts=blocks["counts"]
                        check=np.column_stack([response[j]@sersic_intensity(nodes,*p) for j,p in enumerate(pars)])
                        if not np.allclose(check,blocks["signal"],rtol=1e-10,atol=1e-12):
                            raise RuntimeError("Finite PSF response closure")
                        if counts.sum()!=count or not np.allclose((blocks["blank"]*counts[:,None]).sum(axis=0),
                                [v[use].sum() for v in backgrounds],rtol=1e-10,atol=1e-9):
                            raise RuntimeError("Observed flux closure")
                        er=c["estimators"][estimator]=dict(tile_id=blocks["keys"],counts=counts,
                            block_blank_mean_nMgy_pix=blocks["blank"],block_injected_mean_nMgy_pix=blocks["signal"],
                            formal_mean_variance=blocks["formal"],max_forward_error=float(np.max(abs(check-blocks["signal"]))),fits={})
                        if part is None: comparator=er
                        else: verify_partition(blocks,comparator)
                        older=oldcase["estimators"][estimator]
                        for field in ("tile_id","counts"):assert_same(er[field],older[field],exact=True)
                        for field in ("block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):assert_same(er[field],older[field])
                        scales={k:conditional_sigma(counts,blocks["formal"],noise,TILE,k) for k in POLICIES}
                        config=[("separable","frozen","frozen","signal_only")]
                        config += [("separable",p,t,m) for p in POLICIES for t in POLICIES for m in ("zero","local_constant")]
                        config += [("joint",p,p,m) for p in POLICIES for m in ("zero","local_constant")]
                        for loss,precision,transition_policy,mode in config:
                            fitkey=":".join((loss,precision,transition_policy,mode))
                            sigma=scales[precision]
                            tau=2*scales[transition_policy]
                            if mode=="local_constant" and any(v is None for v in local):
                                er["fits"][fitkey]=dict(recovery_status="BLOCKED_LOCAL_SKY");continue
                            off=np.array([v["offset"] for v in local]) if mode=="local_constant" else np.zeros(2)
                            data=blocks["signal"]+(0. if mode=="signal_only" else blocks["blank"])-off
                            try:
                                fit=fit_blocks(data,sigma,response,nodes,"joint_soft_l1") if loss=="joint" else fit_separable(data,sigma,tau,response,nodes)
                            except (ValueError,np.linalg.LinAlgError) as exc:
                                er["fits"][fitkey]=dict(recovery_status="BLOCKED_NUMERICAL",reason=str(exc))
                                if loss=="joint" or mode=="signal_only":raise
                                continue
                            if fit["recovery_status"]=="INTERIOR_FULL_RANK":
                                p=fit["recovered_parameters"]
                                recovered=np.array([total(*v,node[2],area) for v in p])
                                dm=-2.5*np.log10(recovered/truthflux);dc=float(dm[0]-dm[1])
                                dre=p[:,1]/re-1;dn=p[:,2]-idx
                                fit.update(delta_magnitude=dm,delta_color_gr=dc,relative_re_error=dre,delta_n=dn,
                                    joint_engineering_pass=bool(np.all(abs(dm)<=.10) and abs(dc)<=.05
                                        and np.all(abs(dre)<=.10) and np.all(abs(dn)<=.15)))
                            if loss=="joint":
                                replay_fit(fit,older["fits"][precision+":joint_soft_l1:"+mode])
                                out["baseline_replay_fits"]+=1
                            if mode=="signal_only" and (fit["recovery_status"]!="INTERIOR_FULL_RANK" or not fit["joint_engineering_pass"] or np.max(abs(fit["delta_magnitude"]))>1e-6):
                                raise RuntimeError("Signal-only closure failed")
                            er["fits"][fitkey]=fit
                        del blocks,response,sigma
                t["status"]="EVALUATED_NOT_ADOPTED"
        del frames,g
    out["position_counts"]={k:sum(t["status"]==k for t in out["positions"]) for k in sorted({t["status"] for t in out["positions"]})}
    if out["position_counts"]!=previous["position_counts"] or out["baseline_replay_fits"]!=432:
        raise RuntimeError("T02a replay census differs")
    for t in out["positions"]:
        if t["status"]!=oldsites[(t["brick"],*t["center_xy_pix"])]["status"]:raise RuntimeError("T02a site status differs")
    nfits=sum(len(e["fits"]) for t in out["positions"] for c in t["cases"].values() for e in c["estimators"].values())
    if nfits!=1800:raise RuntimeError("Fit census differs")
    out.update(baseline_replay_pass=True,n_fits=nfits)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-robust-scale-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("robust-scale.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0 if out["position_counts"].get("EVALUATED_NOT_ADOPTED",0)>0 else 2

if __name__=="__main__":
    raise SystemExit(main())
