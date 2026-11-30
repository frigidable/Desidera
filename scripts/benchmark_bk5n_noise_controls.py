"""T10a: native real-background multiscale aperture support inventory.
Derived input checks from frozen DB02 P5. No covariance or photometry adoption.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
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

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report","target-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--weight-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    paths={k:getattr(a,k+"_report") for k in ("download","scene","aperture","moffat","geometry","target")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"scene":SCENE_SHA,"aperture":AP_SHA,"moffat":MOFFAT_SHA,"geometry":GEO_SHA,"target":P4_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    weight_sha="fe4e97e2cfc6569b6c4d734dd194c1545da01855caf1691ebfba4da11e532362"
    if sha(a.weight_report)!=weight_sha: raise ValueError("Frozen T02a receipt differs")
    weight=read(a.weight_report,"weight-audit.json")
    if (weight["parent_sha256"]!=dict(hashes,injection="f602309e5f62f7695981bf2de97cd3cdafe3370bc0f14f4d7e6f2a8548b27e75")
        or weight["science_adopted"] or weight["git_dirty"] or not weight["originals_unchanged"]
        or not weight["baseline_replay_pass"] or weight["baseline_replay_fits"]!=216
        or weight["git_commit"]!="f9acbb6b06292b5658902d56a97eea39c1a86504"):
        raise ValueError("Unexpected T02a lineage")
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
    self_test()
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
    # Retain exactly the previously evaluated sites; no selection on sky residual.
    sites=[t for t in weight["positions"] if t["status"]=="EVALUATED_NOT_ADOPTED"]
    if len(sites)!=9: raise ValueError("Unexpected site census")
    radii=(5.,10.,20.,40.,60.,75.)
    guard=90.
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        covariance_calibrated=False,depth_calibrated=False,git_commit=git("rev-parse","HEAD"),
        git_dirty=False,parent_sha256=dict(hashes,weight=weight_sha),
        target=TARGET,release=RELEASE,region=REGION,
        policy="Same nine T02a positions, no new selection. Native gr common and z separate. No injection. Blank candidate masks are not proof of blank sky.",
        geometry="Native pixel circles using local scalar pixel scale; no fractional pixels. Disjoint at each radius within each site; overlapping across scales, masks and bands. Same site not independent.",
        mask_policy="Native valid, primary ownership, BRIGHT/MEDIUM/GALAXY/CLUSTER veto, all catalogue rows veto max(k*common core FWHM,3*shape_r); k=3 and 6.",
        sky_policy="Uninjected annulus 95-120 arcsec, frozen tile_sky gate. Test disks within 90 arcsec; no fitted sky using test pixels.",
        depth_policy="Signed sums and formal diagonal variance only. Fully safe and >=80% safe cohorts separately; no extrapolation to full area. No calibrated covariance or upper limits.",
        radii_arcsec=radii, sites=[], skipped_positions=[dict(brick=t["brick"],center_xy_pix=t["center_xy_pix"],status=t["status"]) for t in weight["positions"] if t["status"]!="EVALUATED_NOT_ADOPTED"])
    for brick in BRICKS:
        frames={b:frame_for(brick,b) for b in BANDS}
        g=frames["g"];w=g.wcs
        if any(f.native_grid_fingerprint!=g.native_grid_fingerprint for f in frames.values()):
            raise ValueError("Native grz grid mismatch")
        area=float(g.local_pixel_area_arcsec2);scale=np.sqrt(area);ny,nx=g.shape
        px,py=w.all_world2pix(cra,cdec,0);pos=np.column_stack((px,py))
        if not np.isfinite(pos).all(): raise ValueError("Nonfinite catalogue geometry")
        for t in sites:
            if t["brick"]!=brick: continue
            cx,cy=t["center_xy_pix"];x0,y0,x1,y1=t["window_xyxy"]
            if min(x0,y0)<0 or x1>nx or y1>ny or g.native_grid_fingerprint!=t["native_grid"]:
                raise ValueError("Frozen site geometry mismatch")
            sl=np.s_[y0:y1,x0:x1]; yy,xx=np.mgrid[y0:y1,x0:x1]
            ra0,dec0=map(float,w.all_pix2world(cx,cy,0))
            ra,dec=w.all_pix2world(xx,yy,0)
            east=(ra-ra0)*np.cos(np.deg2rad(dec0))*3600.;north=(dec-dec0)*3600.
            sep=np.hypot(east,north)
            own=~g.mask_reasons["NPRIMARY"][sl]
            if any(not np.array_equal(own,~f.mask_reasons["NPRIMARY"][sl]) for f in frames.values()):
                raise ValueError("Ownership mismatch")
            # Verify P5 support identity before switching to quantity-specific masks.
            hard=np.logical_and.reduce([f.valid[sl] for f in frames.values()])&own
            lp=pos-[x0,y0]
            base=hard&~circle_union(hard.shape,lp[sig],np.full(int(sig.sum()),3*width/scale))
            rad,sector=ellipse(east,north,np.asarray(weight["node"],float))
            use=(rad<75.)&base
            if native_boolean_mask_sha256(use)!=t["support_sha256"]:
                raise ValueError("Frozen P5 support mismatch")
            semantic=own.copy()
            for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                semantic &= ~named_bit(g.maskbits[sl],flag)
            images={b:frames[b].image_nMgy[sl] for b in BANDS}
            ivars={b:frames[b].invvar_nMgy2[sl] for b in BANDS}
            rec=dict(brick=brick,center_xy_pix=[cx,cy],native_grid=g.native_grid_fingerprint,
                pixel_area_arcsec2=area,scenarios={})
            out["sites"].append(rec)
            for k in (3.,6.):
                veto=circle_union(hard.shape,lp,np.maximum(k*width,3*sizes)/scale)
                for group,bands in (("gr",("g","r")),("z",("z",))):
                    safe=semantic&~veto&np.logical_and.reduce([frames[b].valid[sl] for b in bands])
                    sky=safe&(sep>=95.)&(sep<=120.)
                    skyfit={b:tile_sky(images[b],sky,xx,yy,east,north) for b in bands}
                    entry=dict(bands=bands,safe_sha256=native_boolean_mask_sha256(safe),
                        sky_sha256=native_boolean_mask_sha256(sky),sky=skyfit,scales={})
                    rec["scenarios"][f"{group}:{int(k)}"]=entry
                    for radius in radii:
                        rp=radius/scale;pad=int(np.ceil(rp));step=2*pad+1
                        dy,dx=np.mgrid[-pad:pad+1,-pad:pad+1]
                        disk=dx*dx+dy*dy<=rp*rp
                        nfull=int(disk.sum()); rows=[]
                        # Anchored at site centre; fixed disjoint footprints per radius.
                        span=int(np.floor((guard-radius)/scale/step))
                        for iy in range(-span,span+1):
                            for ix in range(-span,span+1):
                                if np.hypot(ix*step,iy*step)*scale+radius>guard: continue
                                x=cx+ix*step-x0;y=cy+iy*step-y0
                                a,b=y-pad,y+pad+1;c,e=x-pad,x+pad+1
                                if min(a,c)<0 or b>safe.shape[0] or e>safe.shape[1]:
                                    raise ValueError("Test aperture outside frozen crop")
                                cut=np.s_[a:b,c:e]
                                if np.any((sep[cut][disk]>=95.)): raise ValueError("Test overlaps sky annulus")
                                m=disk&safe[cut];n=int(m.sum())
                                row=dict(center_xy_pix=[x+x0,y+y0],n=n,n_geometric=nfull,
                                    eligible_80=bool(n>=.8*nfull),fully_safe=bool(n==nfull),flux={})
                                for band in bands:
                                    if n:
                                        raw=float(np.sum(images[band][cut][m],dtype=np.float64))
                                        var=float(np.sum(1./ivars[band][cut][m],dtype=np.float64))
                                        offset=None if skyfit[band] is None else skyfit[band]["offset"]
                                        row["flux"][band]=dict(raw_nMgy=raw,formal_variance_nMgy2=var,
                                            local_corrected_nMgy=None if offset is None else raw-n*offset)
                                rows.append(row)
                        entry["scales"][str(int(radius))]=rows
                    print(brick,cx,cy,group,k,"sky",int(sky.sum()),flush=True)
        del frames,g,images,ivars
    if len(out["sites"])!=9: raise RuntimeError("Site census differs")
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-noise-controls-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("noise-controls.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0

if __name__=="__main__":
    raise SystemExit(main())
