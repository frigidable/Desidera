"""T02a BK5N development pilot: frozen P5 replay and factorial weight audit.
All results diagnostic; same fixed-catalogue coadd scope as original P5.
Derived from frozen DB02 driver bd92ca8dcb85c76b04b90f2558408fac312e1a78.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile, platform
import scipy
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from scipy.signal import fftconvolve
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
P5_DRIVER="bd92ca8dcb85c76b04b90f2558408fac312e1a78"
POLICIES=("frozen","separate_formal","white_only")
LOSSES=("joint_soft_l1","linear")
SEEDS=(1701,1702)

def conditional_sigma(counts, formal, scales, tile, policy):
    counts, formal, scales = map(lambda x: np.asarray(x, dtype=float), (counts, formal, scales))
    if counts.ndim != 1 or formal.shape != (len(counts), len(scales)) or scales.ndim != 1:
        raise ValueError('Invalid block dimensions')
    if not all(np.isfinite(x).all() for x in (counts, formal, scales)) or np.any(counts <= 0) or np.any(counts > tile**2) or np.any(formal <= 0) or np.any(scales <= 0):
        raise ValueError('Invalid conditional scales')
    f = counts[:, None] / tile**2
    if policy == 'frozen':
        return np.sqrt(scales[None, :]**2 + formal) / np.sqrt(f)
    if policy == 'separate_formal':
        return np.sqrt(scales[None, :]**2/f + formal)
    if policy == 'white_only':
        return np.sqrt(formal)
    raise ValueError('Unknown scale policy')


def random_partition(support, source, origin, tile, seed):
    if support.shape != source.shape or support.ndim != 2 or support.dtype != bool or source.dtype != bool:
        raise ValueError('Expected same-grid Boolean masks')
    rng = np.random.default_rng(seed)
    x0, y0 = origin
    ny, nx = support.shape
    out = np.zeros_like(support)
    for y in range((-y0)%tile-tile, ny, tile):
        for x in range((-x0)%tile-tile, nx, tile):
            xa, xb = max(x, 0), min(x+tile, nx)
            ya, yb = max(y, 0), min(y+tile, ny)
            if xa >= xb or ya >= yb:
                continue
            sl = np.s_[ya:yb, xa:xb]
            yy, xx = np.nonzero(support[sl])
            n = int((support[sl] & source[sl]).sum())
            if n:
                i = rng.choice(len(yy), size=n, replace=False)
                out[ya+yy[i], xa+xx[i]] = True
    return out


def weight_self_test():
    n = np.array([16, 32, 64]); v = (4/n)[:, None]; s = np.array([1e-12])
    old = conditional_sigma(n, v, s, 8, 'frozen')[:,0]**2
    new = conditional_sigma(n, v, s, 8, 'separate_formal')[:,0]**2
    white = conditional_sigma(n, v, s, 8, 'white_only')[:,0]**2
    np.testing.assert_allclose(old, 4*64/n**2, rtol=1e-12)
    np.testing.assert_allclose(new, 4/n, rtol=1e-12)
    np.testing.assert_allclose(white, 4/n, rtol=1e-12)
    w = np.array([[.5,.5,0,0,0,0],[0,0,.25,.25,.25,.25]])
    a = np.array([1/3,2/3]); whole = np.full(6,1/6)
    covs = {'white':np.eye(6)*4, 'coherent':np.ones((6,6))*3,
            'mixed':np.diag(np.arange(1.,7.))+2*np.exp(-abs(np.arange(6)[:,None]-np.arange(6)[None,:])/2)}
    result={}
    rng=np.random.default_rng(20261130)
    for name,k in covs.items():
        c=w@k@w.T; full=float(whole@k@whole); recombined=float(a@c@a)
        np.testing.assert_allclose(recombined,full,rtol=1e-12)
        draws=rng.multivariate_normal(np.zeros(6),k,size=40000)
        measured=float(np.var(draws@whole,ddof=1))
        np.testing.assert_allclose(measured,full,rtol=.05)
        result[name]=dict(full_variance=full,diagonal_only=float(a@np.diag(np.diag(c))@a),monte_carlo=measured)
    support=np.ones((19,21),bool); support[::3,::4]=False
    yy,xx=np.indices(support.shape); src=(xx+2*yy)%7<3
    p=random_partition(support,src,(3,5),8,17)
    np.testing.assert_array_equal(p,random_partition(support,src,(3,5),8,17))
    assert not np.any(p&~support)
    ids=np.stack(((xx+3)//8,(yy+5)//8),axis=-1)
    for k in np.unique(ids.reshape(-1,2),axis=0):
        m=np.all(ids==k,axis=-1)&support
        assert np.count_nonzero(m&p)==np.count_nonzero(m&src)
    return result

def assert_same(a,b,*,exact=False):
    if exact:
        np.testing.assert_array_equal(a,b)
    else:
        np.testing.assert_allclose(a,b,rtol=1e-8,atol=1e-12)

def replay_fit(new,old):
    if new["recovery_status"]!=old["recovery_status"]:
        raise RuntimeError("Frozen recovery status changed")
    if new["recovery_status"]=="INTERIOR_FULL_RANK":
        assert_same(new["recovered_parameters"],old["recovered_parameters"])
        assert_same(new["delta_magnitude"],old["delta_magnitude"])
        if new["joint_engineering_pass"]!=old["joint_engineering_pass"]:
            raise RuntimeError("Frozen engineering result changed")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report","target-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--injection-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    paths={k:getattr(a,k+"_report") for k in ("download","scene","aperture","moffat","geometry","target")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA,"geometry":GEO_SHA,"target":P4_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    if sha(a.injection_report)!=P5_SHA:
        raise ValueError("Frozen P5 receipt differs")
    previous=read(a.injection_report,"spatial-injection.json")
    if (previous["parent_sha256"]!=hashes or previous["science_adopted"]
        or previous["git_dirty"] or not previous["originals_unchanged"]
        or previous["frozen_estimator_blob"]!=FROZEN_BLOB
        or previous["position_counts"]!={"BLOCKED_COVERAGE":7,"BLOCKED_TARGET_PROXIMITY":2,"EVALUATED_NOT_ADOPTED":9}):
        raise ValueError("Frozen P5 receipt lineage/census differs")
    oldsites={(v["brick"],*v["center_xy_pix"]):v for v in previous["positions"]}
    if len(oldsites)!=18: raise ValueError("Unexpected P5 sites")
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
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_spatial_injection.py")!=P5_DRIVER:
        raise ValueError("Frozen P5 driver changed")
    self_test()
    analytic=weight_self_test()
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
        git_commit=git("rev-parse","HEAD"),git_dirty=False,parent_sha256=dict(hashes,injection=P5_SHA),
        frozen_estimator_blob=FROZEN_BLOB,synthetic_self_test_pass=True,
        covariance_calibrated=False,masked_flux_reconstructed=False,
        analytic_self_test=analytic,versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
        weighting_policies=POLICIES,losses=LOSSES,random_seeds=SEEDS,
        random_policy="Per-native-tile uniform random subset of same eligible pixel count as catalogue disks; topology and IVAR not matched. Fixed across truths and skies.",
        covariance_policy="All fits use diagonal conditional hypotheses. Separate-formal is not calibrated; white-only is a negative/limiting control. No covariance adoption.",
        baseline_replay_fits=0,
        design="18 fixed native grid positions in two existing bricks, no replacements, guard on entire crop against target anchor; shared field/exposures not independent. No residual-based site selection.",
        truth_policy="Known P4 q/PA, same finite main-brick Moffat PSF for generation and inversion; exact sampled radial interpolation; fixed catalogues and IVAR. No detection, deblending, source photon noise or upstream CCD recovery. Neighbor PSF transfer hypothetical.",
        mask_policy="P4 common grz hard validity + native primary + significant Gaia PSF disks; partition ordinary primary rows from both catalogues excluding explicit BK5N ID; capped 30arcsec.",
        sky_policy="Local paired tile median on injected image, 95–120 arcsec circle, same native hard and ownership, sky-only semantic bits and uncapped inclusive source veto. Retain zero and local constant controls.",
        scale_policy=prior["scale_policy"],coherent_scale_hypothesis=noise,
        truth_cases=TRUTHS,truth_color_gr=COLOR,node=node,edges_arcsec=EDGES,
        coverage_thresholds=THRESHOLDS,centers_pix=CENTERS,crop_arcsec=CROP,
        sky_annulus_arcsec=[SKY_INNER,SKY_OUTER],target_guard_arcsec=TARGET_GUARD,
        modes=MODES,positions=[])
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
                if oldsite["status"]!="EVALUATED_NOT_ADOPTED":
                    raise RuntimeError("Previously blocked position became eligible")
                for key in ("support_sha256","partition_sha256","sky_sha256","observed_pixels","partition_pixels","native_grid"):
                    if t[key]!=oldsite[key]: raise RuntimeError("P5 site replay differs: "+key)
                controls=[("P5.2",None),("P5.3",partition)]
                for seed in SEEDS:
                    rp=random_partition(use,partition,(x0,y0),TILE,[seed,list(BRICKS).index(brick),cx,cy])
                    controls.append((f"random_{seed}",rp))
                t["random_partition_sha256"]={name:native_boolean_mask_sha256(part) for name,part in controls[2:]}
                print(brick,cx,cy,"occupancy",t["partition_fraction"],flush=True)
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
                        if (val is None)!=(old is None): raise RuntimeError("Sky availability changed")
                        if val is not None:
                            assert_same(val["offset"],old["offset"])
                            assert_same(val["tile_ids"],old["tile_ids"],exact=True)
                    comparator=None
                    source_counts=None
                    for estimator,part in controls:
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
                        if estimator in ("P5.2","P5.3"):
                            older=oldcase["estimators"][estimator]
                            for field in ("tile_id","counts"):
                                assert_same(er[field],older[field],exact=True)
                            for field in ("block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"):
                                assert_same(er[field],older[field])
                        if estimator=="P5.3":
                            source_counts=dict(zip(map(tuple,blocks["keys"]),counts))
                        elif estimator.startswith("random_"):
                            if dict(zip(map(tuple,blocks["keys"]),counts))!=source_counts:
                                raise RuntimeError("Random partition stratum sizes differ")
                        configurations=[("frozen","joint_soft_l1","signal_only")]
                        configurations.extend((policy,loss,mode) for policy in POLICIES for loss in LOSSES for mode in ("zero","local_constant"))
                        for policy,loss,mode in configurations:
                            fitkey=f"{policy}:{loss}:{mode}"
                            sigma=conditional_sigma(counts,blocks["formal"],noise,TILE,policy)
                            if mode=="local_constant" and any(v is None for v in local):
                                er["fits"][fitkey]=dict(recovery_status="BLOCKED_LOCAL_SKY");continue
                            off=np.array([v["offset"] for v in local]) if mode=="local_constant" else np.zeros(2)
                            data=blocks["signal"]+(0. if mode=="signal_only" else blocks["blank"])-off
                            try:
                                fit=fit_blocks(data,sigma,response,nodes,loss)
                            except (ValueError,np.linalg.LinAlgError) as exc:
                                er["fits"][fitkey]=dict(recovery_status="BLOCKED_NUMERICAL",reason=str(exc))
                                if estimator in ("P5.2","P5.3") and policy=="frozen" and loss=="joint_soft_l1": raise
                                continue
                            if fit["recovery_status"]=="INTERIOR_FULL_RANK":
                                p=fit["recovered_parameters"]
                                recovered=np.array([total(*v,node[2],area) for v in p])
                                dm=-2.5*np.log10(recovered/truthflux);dc=float(dm[0]-dm[1])
                                dre=p[:,1]/re-1;dn=p[:,2]-idx
                                fit.update(delta_magnitude=dm,delta_color_gr=dc,relative_re_error=dre,delta_n=dn,
                                    joint_engineering_pass=bool(np.all(abs(dm)<=.10) and abs(dc)<=.05
                                        and np.all(abs(dre)<=.10) and np.all(abs(dn)<=.15)))
                            if estimator in ("P5.2","P5.3") and policy=="frozen" and loss=="joint_soft_l1":
                                replay_fit(fit,older["fits"][mode])
                                out["baseline_replay_fits"]+=1
                            er["fits"][fitkey]=fit
                        print(label,estimator,"completed",len(er["fits"]),flush=True)
                        del blocks,response,sigma
                t["status"]="EVALUATED_NOT_ADOPTED"
        del frames,g
    out["position_counts"]={k:sum(t["status"]==k for t in out["positions"]) for k in sorted({t["status"] for t in out["positions"]})}
    if out["position_counts"]!=previous["position_counts"] or out["baseline_replay_fits"]!=216:
        raise RuntimeError("Frozen P5 census or replay count differs")
    for t in out["positions"]:
        oldsite=oldsites[(t["brick"],*t["center_xy_pix"])]
        if t["status"]!=oldsite["status"]: raise RuntimeError("P5 position status differs")
    out["baseline_replay_pass"]=True
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-weight-audit-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("weight-audit.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0 if out["position_counts"].get("EVALUATED_NOT_ADOPTED",0)>0 else 2

if __name__=="__main__":
    raise SystemExit(main())
