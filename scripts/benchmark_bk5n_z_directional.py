"""T05a: matched-pixel directional native background diagnostics.
Reuse T10a site and mask lineage. No upstream transfer or calibrated covariance.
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

LAGS=(1,2,4,8,16,32,64,128)
DIRECTIONS={"x":(1,0),"y":(0,1),"diag_plus":(1,1),"diag_minus":(1,-1)}
def pair_slices(shape,dx,dy):
    h,w=shape
    if abs(dx)>=w or abs(dy)>=h: raise ValueError("Lag outside crop")
    return (np.s_[max(0,-dy):min(h,h-dy),max(0,-dx):min(w,w-dx)],
            np.s_[max(0,dy):min(h,h+dy),max(0,dx):min(w,w+dx)])
def stats(v,iv,m,dx,dy):
    a,b=pair_slices(m.shape,dx,dy);good=m[a]&m[b];n=int(good.sum())
    if not n:return dict(n_pairs=0)
    x=v[a][good].astype(float);y=v[b][good].astype(float)
    expected=1./iv[a][good].astype(float)+1./iv[b][good].astype(float)
    delta=y-x
    norm=delta/np.sqrt(expected)
    xc=x-x.mean();yc=y-y.mean()
    cov=float(np.mean(xc*yc));denom=float(np.sqrt(np.mean(xc**2)*np.mean(yc**2)))
    return dict(n_pairs=n,mean_delta_nMgy=float(delta.mean()),semivariance_nMgy2=float(.5*np.mean(delta**2)),
        centered_semivariance_nMgy2=float(.5*np.var(delta)),formal_semivariance_nMgy2=float(.5*expected.mean()),
        standardized_difference_rms=float(np.sqrt(np.mean(norm**2))),
        median_abs_standardized_difference=float(np.median(abs(norm))),
        pair_centered_covariance_nMgy2=cov,pair_centered_correlation=cov/denom if denom>0 else None)
def directional_self_test():
    yy,xx=np.indices((17,19));m=np.ones(xx.shape,bool);m[3:7,4:9]=False
    v=2.*xx+3.*yy;iv=np.ones(xx.shape)*4
    for dx,dy in ((1,0),(0,1),(3,-3),(-2,4)):
        q=stats(v,iv,m,dx,dy)
        a,b=pair_slices(m.shape,dx,dy)
        assert q["n_pairs"]==int((m[a]&m[b]).sum())
        delta=2*dx+3*dy
        np.testing.assert_allclose(q["mean_delta_nMgy"],delta)
        np.testing.assert_allclose(q["semivariance_nMgy2"],.5*delta**2)
        np.testing.assert_allclose(q["formal_semivariance_nMgy2"],.25)
        np.testing.assert_allclose(q["centered_semivariance_nMgy2"],0.)
    return True
def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","scene-report","aperture-report","moffat-report","geometry-report","target-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--weight-report",type=Path,required=True)
    p.add_argument("--noise-report",type=Path,required=True)
    p.add_argument("--wings-report",type=Path,required=True)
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
    noise_sha="cc9d976fe84f4ac90e2f6a22422a29de50fa8eec1c1a024a11a0ecae98c8fe76"
    wings_sha="f01d7a4f1b00caf5661a4fe440f206e0083748e0c0990fb7f91625a6e4243036"
    if sha(a.noise_report)!=noise_sha or sha(a.wings_report)!=wings_sha:
        raise ValueError("Frozen T10a/T04a receipt differs")
    noise=read(a.noise_report,"noise-controls.json")
    wings=read(a.wings_report,"psf-wings.json")
    if (noise["parent_sha256"]!=dict(hashes,weight=weight_sha)
        or wings["parent_sha256"]["noise"]!=noise_sha
        or wings["parent_sha256"]["moffat"]!=MOFFAT_SHA
        or wings["git_commit"]!="8c9d1381755510d10b105a7847c78d825a83bc28"
        or any(v["git_dirty"] or v["science_adopted"] or not v["originals_unchanged"]
               or tuple(v["target"])!=TARGET or (v["release"],v["region"])!=(RELEASE,REGION) for v in (noise,wings))):
        raise ValueError("Unexpected noise/wings lineage")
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
    sites=[t for t in weight["positions"] if t["status"]=="EVALUATED_NOT_ADOPTED"]
    controls={(t["brick"],*t["center_xy_pix"]):t for t in noise["sites"]}
    if len(sites)!=9 or len(controls)!=9: raise ValueError("Unexpected site census")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,transfer_calibrated=False,
        covariance_calibrated=False,git_commit=git("rev-parse","HEAD"),git_dirty=False,
        parent_sha256=dict(hashes,weight=weight_sha,noise=noise_sha,wings=wings_sha),
        target=TARGET,release=RELEASE,region=REGION,synthetic_self_test_pass=directional_self_test(),
        policy="Exact nine T10a sites, native primary ownership and matching grz safe pixels after T10a mask replay. Test disk r<=90 arcsec. Same pair support by band. No sky model fitted, no clipping of signed values.",
        interpretation="Native coadd pixel axes, not detector amplifier axes. Differences cancel constant sky, not gradients. Pair samples overlap; ratios to formal independent noise not calibrated error factors. No inference of upstream transfer without earlier images or independent reference.",
        lags_native_pix=LAGS,directions=DIRECTIONS,sites=[])
    for brick in BRICKS:
        frames={b:frame_for(brick,b) for b in BANDS}
        g=frames["g"];w=g.wcs
        if any(f.native_grid_fingerprint!=g.native_grid_fingerprint for f in frames.values()):
            raise ValueError("Native grz grid mismatch")
        area=float(g.local_pixel_area_arcsec2);scale=np.sqrt(area);ny,nx=g.shape
        px,py=w.all_world2pix(cra,cdec,0);pos=np.column_stack((px,py))
        if not np.isfinite(pos).all():raise ValueError("Nonfinite catalogue geometry")
        for t in sites:
            if t["brick"]!=brick:continue
            cx,cy=t["center_xy_pix"];x0,y0,x1,y1=t["window_xyxy"]
            if min(x0,y0)<0 or x1>nx or y1>ny or g.native_grid_fingerprint!=t["native_grid"]:
                raise ValueError("Frozen site geometry mismatch")
            old=controls[(brick,cx,cy)]
            if old["native_grid"]!=g.native_grid_fingerprint:raise ValueError("T10a grid mismatch")
            sl=np.s_[y0:y1,x0:x1]; yy,xx=np.mgrid[y0:y1,x0:x1]
            ra0,dec0=map(float,w.all_pix2world(cx,cy,0))
            ra,dec=w.all_pix2world(xx,yy,0)
            east=(ra-ra0)*np.cos(np.deg2rad(dec0))*3600.;north=(dec-dec0)*3600.
            sep=np.hypot(east,north)
            own=~g.mask_reasons["NPRIMARY"][sl]
            if any(not np.array_equal(own,~f.mask_reasons["NPRIMARY"][sl]) for f in frames.values()):
                raise ValueError("Ownership mismatch")
            semantic=own.copy()
            for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                semantic &= ~named_bit(g.maskbits[sl],flag)
            images={b:frames[b].image_nMgy[sl] for b in BANDS}
            ivars={b:frames[b].invvar_nMgy2[sl] for b in BANDS}
            lp=pos-[x0,y0]
            rec=dict(brick=brick,center_xy_pix=[cx,cy],pixel_area_arcsec2=area,native_grid=g.native_grid_fingerprint,scenarios={})
            out["sites"].append(rec)
            for k in (3.,6.):
                veto=circle_union(own.shape,lp,np.maximum(k*width,3*sizes)/scale)
                masks=[]
                for group,bands in (("gr",("g","r")),("z",("z",))):
                    safe=semantic&~veto&np.logical_and.reduce([frames[b].valid[sl] for b in bands])
                    oldmask=old["scenarios"][f"{group}:{int(k)}"]
                    if native_boolean_mask_sha256(safe)!=oldmask["safe_sha256"] or native_boolean_mask_sha256(safe&(sep>=95.)&(sep<=120.))!=oldmask["sky_sha256"]:
                        raise ValueError("T10a mask replay differs")
                    masks.append(safe)
                m=masks[0]&masks[1]&(sep<=90.)
                row=dict(n_pixels=int(m.sum()),mask_sha256=native_boolean_mask_sha256(m),bands={})
                rec["scenarios"][str(int(k))]=row
                for b in BANDS:
                    v=images[b];iv=ivars[b]
                    br=dict(pixel_median=float(np.median(v[m])) if m.any() else None,lag_rows=[])
                    row["bands"][b]=br
                    for name,(ux,uy) in DIRECTIONS.items():
                        for lag in LAGS:
                            dx,dy=ux*lag,uy*lag
                            q=stats(v,iv,m,dx,dy)
                            br["lag_rows"].append(dict(direction=name,dx=dx,dy=dy,
                                separation_arcsec=float(np.hypot(dx,dy)*scale),**q))
                for i in range(len(row["bands"]["g"]["lag_rows"])):
                    if len({row["bands"][b]["lag_rows"][i]["n_pairs"] for b in BANDS})!=1:
                        raise RuntimeError("Cross-band pair count mismatch")
                print(brick,cx,cy,k,row["n_pixels"],flush=True)
        del frames,g,images,ivars
    if len(out["sites"])!=9:raise RuntimeError("Site census differs")
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]:raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]:raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-z-directional-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("z-directional.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
