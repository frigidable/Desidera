"""DB02 P2.1: signed common-support circular photometry and diffuse-signal QA.
Not geometry fitting, PSF correction, total photometry or science adoption.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from benchmark_bk5n_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, sha, clean, DOWNLOAD_SHA, P0_SHA
from benchmark_bk5n_scene_sky import offsets, MOFFAT_SHA
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.photometry.residual_sky_diagnostic import fit_blocks

SCENE_SHA = "425c258cb6ffb25b4260d56678d3e65260f274269bb36acf91b09a4bf6df5396"
SCENE_COMMIT = "715fa9a05501ff8eb55ad21059b75a63417fcd84"
EDGES = np.arange(0., 95., 5.)
TARGET_ID = ("1508p682", 3540, "L4", 5053914)

def ident(s):
    return s["source_brick"], s["objid"], s["ref_cat"], s["ref_id"]

def magnitude(f):
    return float(22.5-2.5*np.log10(f)) if f>0 else None

def measure(data, ivar, m, sky):
    n=int(m.sum())
    if not n:
        return dict(n=0,raw_flux_nMgy=0.,sky_sum_nMgy=0.,signed_flux_nMgy=0.,diagonal_variance_nMgy2=0.,mean_nMgy_pix=None)
    raw=float(data[m].sum(dtype=np.float64))
    back=float(sky[m].sum(dtype=np.float64))
    flux=raw-back
    return dict(n=n,raw_flux_nMgy=raw,sky_sum_nMgy=back,signed_flux_nMgy=flux,
        diagonal_variance_nMgy2=float(np.sum(1./ivar[m],dtype=np.float64)),mean_nMgy_pix=flux/n)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--download-report",type=Path,required=True)
    p.add_argument("--scene-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    if sha(a.download_report)!=DOWNLOAD_SHA or sha(a.scene_report)!=SCENE_SHA:
        raise ValueError("Frozen evidence hashes differ")
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    with zipfile.ZipFile(a.scene_report) as z:
        if z.testzip() is not None: raise ValueError("Corrupt scene receipt")
        sc=json.loads(z.read("scene-sky-report.json"))
    if (tuple(sc["target"])!=TARGET or sc["git_commit"]!=SCENE_COMMIT or sc["git_dirty"]
        or sc["science_adopted"] or not sc["originals_unchanged"]
        or sc["download_report_sha256"]!=DOWNLOAD_SHA or sc["preflight_sha256"]!=P0_SHA
        or sc["moffat_report_sha256"]!=MOFFAT_SHA
        or (sc["release"],sc["region"])!=(RELEASE,REGION)):
        raise ValueError("Unexpected scene lineage")
    entries={x["relative_path"]:x for x in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected input census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Input differs: "+rel)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=git("rev-parse","HEAD"),
        git_dirty=False,target=TARGET,brick=BRICK,release=RELEASE,region=REGION,
        scene_report_sha256=SCENE_SHA,download_report_sha256=DOWNLOAD_SHA,
        target_membership_unresolved=True,psf_adopted=False,sky_adopted=False,
        psf_corrected=False,masked_flux_reconstructed=False,covariance_calibrated=False,
        scope="One native brick, common grz hard-valid pixels; circular observed flux only, no primary-only truncation.",
        radius_edges_arcsec=EDGES.tolist(),target_candidate_id=TARGET_ID,
        sky_policy="zero plus all eight pooled P2 models; main-brick-only constant stress, no separate hull validation for that stress.",
        mask_policy="none / significant Gaia PSF astrometry / all Gaia G3 PSF. Shared max 3 FWHM circular disks; no blanket GALAXY rejection.",
        partition_policy="primary catalogue rows, explicit target ID excluded, common max(3*max core FWHM,3*positive shape_r) capped 30 arcsec. Exact union and complement, not membership or subtraction.",
        bands={},trials=[])
    rows=sc["bands"]["g"]["near_or_large_sources"]
    target=[s for s in rows if ident(s)==TARGET_ID]
    if len(target)!=1: raise ValueError("Target candidate identity not unique")
    centers={"anchor":TARGET,"tractor_candidate":(target[0]["ra_deg"],target[0]["dec_deg"])}
    width=max(sc["bands"][b]["reference_fwhm_arcsec"] for b in BANDS)
    out.update(centers=centers,reference_common_core_fwhm_arcsec=width)
    data={}; ivar={}; masks={}; skies={}; grid=None
    for b in BANDS:
        sb=sc["bands"][b]
        if sb["status"]!="SCREENING_COMPLETE_NOT_ADOPTED": raise ValueError("Scene blocked in "+b)
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b)
        for k,digest in frame.source_evidence["local_hashes"].items():
            rel=Path(frame.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest: raise ValueError("Quartet hash mismatch")
        if frame.native_grid_fingerprint!=sb["bricks"][BRICK]["native_grid"]: raise ValueError("Scene grid mismatch")
        if grid is None:
            grid=frame.native_grid_fingerprint
            scale=float(np.sqrt(frame.local_pixel_area_arcsec2)); w=frame.wcs
            cx,cy=w.all_world2pix(*TARGET,0)
            pad=int(np.ceil(105./scale))+5
            ny,nx=frame.shape
            x0,x1=max(0,int(np.floor(cx))-pad),min(nx,int(np.ceil(cx))+pad+1)
            y0,y1=max(0,int(np.floor(cy))-pad),min(ny,int(np.ceil(cy))+pad+1)
            sl=np.s_[y0:y1,x0:x1]
            yy,xx=np.mgrid[y0:y1,x0:x1]; ra,dec=w.all_pix2world(xx,yy,0)
            east,north=offsets(ra,dec)
            rads={}
            for name,(cr,cd) in centers.items():
                ce,cn=offsets(cr,cd); rads[name]=np.hypot(east-ce,north-cn)
                # Full circular geometry required, with margin for pixel centres.
                if min(rads[name][0,:].min(),rads[name][-1,:].min(),rads[name][:,0].min(),rads[name][:,-1].min())<=EDGES[-1]+scale:
                    raise ValueError("Circular aperture reaches crop/native edge: "+name)
            out.update(native_grid=grid,window_xyxy=[x0,y0,x1,y1],pixel_scale_arcsec=scale)
        elif frame.native_grid_fingerprint!=grid:
            raise ValueError("No approximate common grid allowed")
        data[b]=frame.image_nMgy[sl].copy(); ivar[b]=frame.invvar_nMgy2[sl].copy(); masks[b]=frame.valid[sl].copy()
        del frame
        coeff={"zero":[0.]}
        for t in sb["pooled_trials"]:
            for c in t["candidates"]:
                if c["status"]!="SKY1_CONDITIONAL_NOT_ADOPTED": raise ValueError("Unusable pooled sky candidate")
                name=f"{c['method']}_{t['mask_fwhm']}fwhm_{int(t['guard_arcsec'])}"
                coeff[name]=c["fit"]["coefficients_nMgy_pix"]
        ref=next(t for t in sb["pooled_trials"] if t["mask_fwhm"]==3 and t["guard_arcsec"]==120.)
        mfit=fit_blocks([x for x in ref["blocks"] if x["brick"]==BRICK],"constant")
        if mfit is None: raise ValueError("Main-only constant stress could not fit")
        coeff["main_only_constant_stress"]=mfit["coefficients_nMgy_pix"]
        skies[b]={name:np.broadcast_to(c[0]+(c[1]*east/100.+c[2]*north/100. if len(c)==3 else 0.),data[b].shape)
            for name,c in coeff.items()}
        out["bands"][b]=dict(sky_coefficients_nMgy_pix=coeff,valid_pixels_crop=int(masks[b].sum()))
    common=np.logical_and.reduce([masks[b] for b in BANDS])
    out["common_valid_sha256"]=native_boolean_mask_sha256(common)
    cra=np.array([s["ra_deg"] for s in rows]); cdec=np.array([s["dec_deg"] for s in rows])
    px,py=w.all_world2pix(cra,cdec,0); pos=np.column_stack((px-x0,py-y0))
    if not np.isfinite(pos).all(): raise ValueError("Bad catalogue geometry")
    gaia=np.array([s["ref_cat"]=="G3" and s["type"]=="PSF" for s in rows],dtype=bool)
    sig=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in rows],dtype=bool)
    ordinary=np.array([s["brick_primary"] and ident(s)!=TARGET_ID for s in rows],dtype=bool)
    sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in rows])
    radii=np.minimum(30.,np.maximum(3*width,3*sizes))/scale
    union=circle_union(common.shape,pos[ordinary],radii[ordinary])
    out["partition_mask_sha256"]=native_boolean_mask_sha256(union)
    supports={"native_only":common}
    for name,sel in (("gaia_significant",sig),("gaia_all_psf",gaia)):
        supports[name]=common&~circle_union(common.shape,pos[sel],np.full(int(sel.sum()),3*width/scale))
    out["mask_source_counts"]={"gaia_significant":int(sig.sum()),"gaia_all_psf":int(gaia.sum()),"ordinary_primary":int(ordinary.sum())}
    for center,rad in rads.items():
        for mask,support in supports.items():
            t=dict(center=center,mask=mask,support_sha256=native_boolean_mask_sha256(support),sky_trials={})
            for sky_name in skies["g"]:
                rings=[]
                for lo,hi in zip(EDGES[:-1],EDGES[1:]):
                    geom=(rad>=lo)&(rad<hi); m=geom&support
                    regions={"all":m,"disk_union":m&union,"complement":m&~union}
                    ring=dict(lo_arcsec=float(lo),hi_arcsec=float(hi),geometric_pixels=int(geom.sum()),
                        n=int(m.sum()),bands={})
                    for b in BANDS:
                        vals={name:measure(data[b],ivar[b],mm,skies[b][sky_name]) for name,mm in regions.items()}
                        for key in ("n","raw_flux_nMgy","sky_sum_nMgy","signed_flux_nMgy","diagonal_variance_nMgy2"):
                            if not np.isclose(vals["all"][key],vals["disk_union"][key]+vals["complement"][key],rtol=1e-10,atol=1e-9):
                                raise RuntimeError("Partition closure failed: "+key)
                        ring["bands"][b]=vals
                    rings.append(ring)
                growth=[]
                for i,ring in enumerate(rings):
                    sums={b:float(sum(x["bands"][b]["all"]["signed_flux_nMgy"] for x in rings[:i+1])) for b in BANDS}
                    mags={b:magnitude(sums[b]) for b in BANDS}
                    growth.append(dict(radius_arcsec=ring["hi_arcsec"],flux_nMgy=sums,observed_ab_mag=mags,
                        observed_g_minus_r=mags["g"]-mags["r"] if mags["g"] is not None and mags["r"] is not None else None))
                t["sky_trials"][sky_name]=dict(rings=rings,growth=growth)
            out["trials"].append(t)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,3,figsize=(13,7),constrained_layout=True)
    t=next(t for t in out["trials"] if t["center"]=="anchor" and t["mask"]=="gaia_significant")
    for j,b in enumerate(BANDS):
        for name,trial in t["sky_trials"].items():
            bold=name in ("zero","constant_3fwhm_120","main_only_constant_stress")
            ax[0,j].plot([x["radius_arcsec"] for x in trial["growth"]],[x["flux_nMgy"][b] for x in trial["growth"]],
                lw=1.5 if bold else .7,alpha=1 if bold else .35,label=name if bold else None)
            ax[1,j].plot([(x["lo_arcsec"]+x["hi_arcsec"])/2 for x in trial["rings"]],
                [x["bands"][b]["all"]["mean_nMgy_pix"] for x in trial["rings"]],
                lw=1.5 if bold else .7,alpha=1 if bold else .35)
        ax[0,j].set_title(b);ax[0,j].legend(fontsize=7);ax[0,j].set_ylabel("Observed signed flux (nMgy)")
        ax[1,j].axhline(0,color="gray",lw=.6);ax[1,j].set_ylabel("Annulus mean (nMgy/pixel)")
        for a1 in ax[:,j]: a1.set_xlabel("Radius (arcsec)")
    fig.suptitle("BK5N | circular native common support; conditional sky trials")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=130);plt.close(fig)
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-aperture-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("aperture-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("signed-profiles.png",buf.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0

if __name__=="__main__":
    raise SystemExit(main())
