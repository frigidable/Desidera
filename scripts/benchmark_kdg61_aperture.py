"""DB01 conditional circular aperture screening on common native grz support.

Not final photometry: no masked-flux reconstruction, PSF correction, sky
adoption, calibrated covariance, or target membership assignment.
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
from scipy.spatial import ConvexHull
from benchmark_kdg61_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, sha, clean
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

RMAX = 120.
EDGES = np.arange(0., RMAX+5., 5.)


def significant_astrometry(s):
    if s["ref_cat"] != "G3" or s["gaia_duplicated_source"]:
        return False
    for val, iv, positive in (("parallax_mas","parallax_ivar",True),
                              ("pmra_masyr","pmra_ivar",False),
                              ("pmdec_masyr","pmdec_ivar",False)):
        v,w=s.get(val),s.get(iv)
        if v is not None and w is not None and np.isfinite([v,w]).all() and w>0:
            if (v if positive else abs(v))*np.sqrt(w)>=5:
                return True
    return False


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--sky-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    with zipfile.ZipFile(a.sky_report) as z:
        sky=json.loads(z.read("sky-report.json"))
    if (tuple(sky["target"])!=TARGET or sky["brick"]!=BRICK or
        sky["release"]!=RELEASE or sky["region"]!=REGION or
        sky["science_adopted"] or sky["git_dirty"]):
        raise ValueError("Unexpected sky receipt lineage")
    expected=sky["original_hashes_verified"]
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,
        git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        sky_report_sha256=sha(a.sky_report),original_hashes_verified=expected,
        radius_limit_arcsec=RMAX,radii_arcsec=EDGES.tolist(),
        mask_policy="Native hard validity plus alternative Gaia PSF disks: significant astrometry or all G3; no automatic mask of non-Gaia or SGA target.",
        sky_policy="Zero and all four constant candidates; radius-specific hull check, never adoption.",
        geometry="Native circular pixel-centre screening using local pixel scale, not fitted isophotes",
        psf_corrected=False,masked_flux_reconstructed=False,covariance_calibrated=False,
        bands={},trials=[])
    images={}; validity={}; sky_values={}; grid=None; width=None; sources=None
    for b in BANDS:
        print(f"{b}: checking native inputs",flush=True)
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,
            brick=BRICK,band=b,hash_inputs=True,require_explicit_bunit=True)
        hashes={k:expected[f"{k}:{None if k=='maskbits' else b}"]
                for k in ("image","invvar","nexp","maskbits")}
        if dict(frame.source_evidence["local_hashes"])!=hashes:
            raise ValueError("Native quartet hash mismatch")
        if grid is None:
            grid=frame.native_grid_fingerprint
            scale=float(np.sqrt(frame.local_pixel_area_arcsec2))
            tx,ty=map(float,frame.wcs.all_world2pix(*TARGET,0))
            ny,nx=frame.shape
            pad=int(np.ceil(RMAX/scale))+2
            x0,x1=int(np.floor(tx))-pad,int(np.floor(tx))+pad+1
            y0,y1=int(np.floor(ty))-pad,int(np.floor(ty))+pad+1
            if min(x0,y0)<0 or x1>nx or y1>ny:
                raise ValueError("Requested circular aperture crop exceeds native footprint")
            sl=np.s_[y0:y1,x0:x1]
            cx,cy=tx-x0,ty-y0
            yy,xx=np.ogrid[:y1-y0,:x1-x0]
            rad=np.hypot(xx-cx,yy-cy)*scale
            matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,
                brick=BRICK,frame=frame,include_nonprimary=True)
            if matcher.source_sha256!=expected["tractor:None"]:
                raise ValueError("Native Tractor hash mismatch")
            sources=list(matcher.rows)
            positions=np.asarray(matcher.pixel_positions)-[x0,y0]
            del matcher
        elif grid!=frame.native_grid_fingerprint:
            raise ValueError("Native grids differ; no approximate common support")
        images[b]=frame.image_nMgy[sl].copy()
        validity[b]=frame.valid[sl].copy()
        s=sky["bands"][b]
        if s["status"]!="SCREENING_COMPLETE_NOT_ADOPTED":
            raise ValueError("Missing complete sky screening")
        values={"zero":0.}
        hulls={}
        for t in s["trials"]:
            name=f"constant_{t['mask_fwhm']}fwhm_{t['guard_arcsec']}arcsec"
            pts=np.array([[(v["x_pix"]-(tx-s["window_xyxy"][0]))*scale,
                           (v["y_pix"]-(ty-s["window_xyxy"][1]))*scale]
                          for v in t["blocks"]])
            h=ConvexHull(pts)
            limit=float(np.min(-h.equations[:,2]/np.linalg.norm(h.equations[:,:2],axis=1)))
            c=next(x for x in t["candidates"] if x["method"]=="constant")
            if limit<RMAX/np.cos(np.pi/32) or len(c.get("heldout_quadrants",[]))!=4:
                raise ValueError(f"{b} {name}: radius-specific sky support failed")
            values[name]=float(c["fit"]["coefficients_nMgy_pix"][0])
            hulls[name]=limit
        sky_values[b]=values
        out["bands"][b]=dict(sky_constants_nMgy_pix=values,sky_hull_radii_arcsec=hulls,
            core_fwhm_pix=s["core_fwhm_pix"])
        del frame
    width=max(out["bands"][b]["core_fwhm_pix"] for b in BANDS)
    gaia=np.array([s["ref_cat"]=="G3" and s["type"]=="PSF" for s in sources])
    significant=np.array([significant_astrometry(s) and s["type"]=="PSF" for s in sources])
    common=np.logical_and.reduce([validity[b] for b in BANDS])
    out.update(window_xyxy=[x0,y0,x1,y1],center_xy_full_pix=[tx,ty],
               pixel_scale_arcsec=scale,native_grid_id=grid,
               common_hard_valid_sha256=native_boolean_mask_sha256(common),
               mask_fwhm_reference_pix=width)
    nominal=np.histogram(rad[rad<RMAX],bins=EDGES)[0]
    masks={}
    for mode,selection in (("hard_only",np.zeros(len(sources),bool)),
                           ("gaia_astrometric",significant),("all_gaia_psf",gaia)):
        for factor in ((0,) if mode=="hard_only" else (2,3)):
            name=f"{mode}_{factor}fwhm"
            veto=circle_union(common.shape,positions[selection],
                np.full(int(selection.sum()),factor*width))
            support=common & ~veto & (rad<RMAX)
            masks[name]=support
            count=np.histogram(rad[support],bins=EDGES)[0]
            t=dict(mask=name,common_support_sha256=native_boolean_mask_sha256(support),
                   observed_ring_pixels=count.tolist(),geometric_ring_pixels=nominal.tolist(),
                   observed_ring_fraction=np.divide(count,nominal).tolist(),bands={})
            for b in BANDS:
                raw=np.histogram(rad[support],bins=EDGES,weights=images[b][support])[0]
                t["bands"][b]={}
                for label,offset in sky_values[b].items():
                    flux=raw-count*offset
                    mean=np.divide(flux,count,out=np.full(len(count),np.nan),where=count>0)
                    t["bands"][b][label]=dict(signed_ring_flux_nMgy=flux.tolist(),
                        signed_ring_mean_nMgy_arcsec2=(mean/scale**2).tolist(),
                        signed_cumulative_observed_flux_nMgy=np.cumsum(flux).tolist())
            out["trials"].append(t)
    close=np.hypot(positions[:,0]-cx,positions[:,1]-cy)*scale<=RMAX
    out["sources_in_aperture"]=[dict(s,x_full_pix=float(x+x0),y_full_pix=float(y+y0),
        significant_astrometry=bool(f),gaia_psf=bool(g))
        for s,(x,y),f,g,keep in zip(sources,positions,significant,gaia,close) if keep]
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,3,figsize=(14,9),constrained_layout=True)
    for j,b in enumerate(BANDS):
        im=images[b]; good=common&(rad>90)&(rad<RMAX)
        med=np.median(im[good]); sigma=1.4826*np.median(np.abs(im[good]-med))
        ax[0,j].imshow(np.where(common,im,np.nan),origin="lower",cmap="gray",
            vmin=med-2*sigma,vmax=med+7*sigma,interpolation="nearest")
        ax[0,j].scatter(positions[close&gaia,0],positions[close&gaia,1],
            facecolors="none",edgecolors="cyan",s=30,label="Gaia PSF")
        ax[0,j].scatter(positions[close&significant,0],positions[close&significant,1],
            facecolors="none",edgecolors="orange",s=50,label="Astrometric candidate")
        ax[0,j].contour(rad,levels=[35,70,100,120],colors="white",linewidths=.5)
        ax[0,j].set_title(b+" native scene")
        for t in out["trials"]:
            if t["mask"] not in ("hard_only_0fwhm","gaia_astrometric_3fwhm","all_gaia_psf_3fwhm"):
                continue
            for label,ls in (("zero","-"),("constant_3fwhm_140arcsec","--")):
                ax[1,j].plot(EDGES[1:],t["bands"][b][label]["signed_cumulative_observed_flux_nMgy"],
                    ls,label=t["mask"]+" "+label)
        ax[1,j].set_xlabel("Circular radius (arcsec)")
        ax[1,j].set_ylabel("Observed signed flux (nMgy)")
    ax[0,0].legend(fontsize=7)
    ax[1,0].legend(fontsize=6)
    fig.suptitle("KDG 61 — conditional aperture screening; not total flux")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    # Recheck all original files used, not only the cached digest.
    from lsbpipe.surveys.legacy import BrickHit,product_for
    hit=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in BANDS})
    for key,digest in expected.items():
        kind,band=key.split(":")
        if sha(root/product_for(hit,kind,None if band=="None" else band).relative_path)!=digest:
            raise RuntimeError("Original input changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-aperture-{stamp}.zip"
    tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("aperture-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("aperture-diagnostic.png",buf.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
