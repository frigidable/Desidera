"""DB01 native grz diffuse-signal and stellar-flux consistency diagnostic.

No data download, background adoption, source subtraction, or flux recovery.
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
from astropy.io import fits
from benchmark_kdg61_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, sha, clean
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia


def read_report(path, member):
    with zipfile.ZipFile(path) as z:
        return json.loads(z.read(member))


def stats(v):
    v=np.asarray(v,dtype=float)
    return dict(n=int(v.size), mean=float(v.mean()) if v.size else None,
                median=float(np.median(v)) if v.size else None,
                mad_sigma=float(1.4826*np.median(abs(v-np.median(v)))) if v.size else None)


def star_check(frame, matcher, stars, radius):
    by_id={}
    for s,xy in zip(matcher.rows,matcher.pixel_positions):
        if s["ref_cat"]=="G3":
            by_id.setdefault(s["ref_id"],[]).append((s,xy))
    rows=[]
    ny,nx=frame.shape
    for s in stars:
        gid=s["gaia_source_id"]
        row=dict(gaia_source_id=gid,status="NOT_EVALUATED")
        rows.append(row)
        candidates=by_id.get(gid,[])
        if len(candidates)!=1:
            row["status"]="AMBIGUOUS_CATALOG_ID"
            continue
        cat,(x,y)=candidates[0]
        x,y=float(x),float(y)
        pad=int(np.ceil(5*radius))+2
        ix,iy=int(round(x)),int(round(y))
        if min(ix-pad,iy-pad)<0 or ix+pad>=nx or iy+pad>=ny:
            row["status"]="EDGE"
            continue
        sl=np.s_[iy-pad:iy+pad+1,ix-pad:ix+pad+1]
        yy,xx=np.ogrid[iy-pad:iy+pad+1,ix-pad:ix+pad+1]
        d=np.hypot(xx-x,yy-y)
        aperture=d<=3*radius
        ann=(d>=4*radius)&(d<=5*radius)
        valid=frame.valid[sl]
        if not valid[aperture].all() or np.sum(valid&ann)<.8*np.sum(ann):
            row["status"]="INVALID_SUPPORT"
            continue
        other=np.hypot(matcher.pixel_positions[:,0]-x,matcher.pixel_positions[:,1]-y)
        # One catalogue row at the target, no other catalogue centre in sky stamp.
        if np.count_nonzero(other<=5*radius)!=1:
            row["status"]="CATALOG_NEIGHBOUR"
            continue
        data=frame.image_nMgy[sl]
        bg=float(np.median(data[ann&valid]))
        flux=float(np.sum(data[aperture]-bg))
        model=cat["flux"]
        row.update(status="MEASURED_CONDITIONAL",observed_nMgy=flux,
                   local_sky_nMgy_pix=bg,tractor_flux_nMgy=model,
                   ratio=flux/model if model is not None and model>0 else None)
    return rows


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    p.add_argument("--moffat-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    ap=read_report(a.aperture_report,"aperture-report.json")
    ps=read_report(a.moffat_report,"psf0-report.json")
    for x in (ap,ps):
        if (tuple(x["target"])!=TARGET or x["brick"]!=BRICK or
            x["release"]!=RELEASE or x["region"]!=REGION or
            x["science_adopted"] or x["git_dirty"] or not x["originals_unchanged"]):
            raise ValueError("Unexpected parent report")
    expected=ap["original_hashes_verified"]
    if ps["original_hashes_verified"]!=expected:
        raise ValueError("Parent source mismatch")
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
             target=TARGET,brick=BRICK,release=RELEASE,region=REGION,
             git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
             git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
             original_hashes_verified=expected,
             parent_sha256={"aperture":sha(a.aperture_report),"psf":sha(a.moffat_report)},
             profile_note="Signed medians and means are descriptive, not missing-flux reconstruction or independent errors.",
             stellar_note="Same-band historical PSF holdouts, measured against same-image Tractor model fluxes; not independent zeropoint calibration.",
             bands={},profiles={})
    x0,y0,x1,y1=ap["window_xyxy"]
    tx,ty=ap["center_xy_full_pix"]
    scale=ap["pixel_scale_arcsec"]
    sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.ogrid[y0:y1,x0:x1]
    rad=np.hypot(xx-tx,yy-ty)*scale
    sector=np.floor((np.arctan2(yy-ty,xx-tx)+np.pi)/(np.pi/4)).astype(int)%8
    images={};validity={}; galaxy_bits={};width=max(ap["bands"][b]["core_fwhm_pix"] for b in BANDS)
    for b in BANDS:
        print(f"{b}: native scene and stellar consistency",flush=True)
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,
            brick=BRICK,band=b,hash_inputs=True,require_explicit_bunit=True)
        hashes={k:expected[f"{k}:{None if k=='maskbits' else b}"]
                for k in ("image","invvar","nexp","maskbits")}
        if dict(frame.source_evidence["local_hashes"])!=hashes or frame.native_grid_fingerprint!=ap["native_grid_id"]:
            raise ValueError("Native frame lineage mismatch")
        matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,
            brick=BRICK,frame=frame,include_nonprimary=True)
        if matcher.source_sha256!=expected["tractor:None"]:
            raise ValueError("Native Tractor lineage mismatch")
        row=out["bands"][b]={}
        row["stellar_holdout_checks"]=star_check(frame,matcher,
            ps["bands"][b]["report"]["holdout"],width)
        rat=[v["ratio"] for v in row["stellar_holdout_checks"] if v.get("ratio") is not None]
        row["stellar_flux_ratio_summary"]=stats(rat)
        row["image_header"]={}
        path=frame.source_evidence["files"]["image"]
        with fits.open(path,memmap=True) as hdus:
            for i,hdu in enumerate(hdus):
                row["image_header"][str(i)]={k:str(v) for k,v in hdu.header.items()
                    if k not in ("","COMMENT","HISTORY")}
                row["image_header"][str(i)]["HISTORY"]=[str(v) for v in hdu.header.get("HISTORY",[])]
        images[b]=frame.image_nMgy[sl].copy()
        validity[b]=frame.valid[sl].copy()
        galaxy_bits[b]=frame.mask_reasons["GALAXY"][sl].copy()
        if b=="g":
            pos=np.asarray(matcher.pixel_positions)-[x0,y0]
            gaia=np.array([s["ref_cat"]=="G3" and s["type"]=="PSF" for s in matcher.rows])
            gaia_veto=circle_union(rad.shape,pos[gaia],np.full(int(gaia.sum()),3*width))
            # Aggressive source veto is only a diffuse-pixel diagnostic.
            # Do not mask the target SGA source or claim membership for any row.
            sga=np.array([s["objid"]==2309 for s in matcher.rows])
            if sga.sum()!=1:
                raise ValueError("Expected one KDG61 SGA catalogue row")
            sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale for s in matcher.rows])
            all_veto=circle_union(rad.shape,pos[~sga],np.maximum(3*width,3*sizes[~sga]))
        del frame,matcher
    common=np.logical_and.reduce(list(validity.values()))
    for label,valid in (("hard",common),("gaia",common&~gaia_veto),("diffuse_screen",common&~all_veto)):
        out["profiles"][label]=[]
        for lo in range(0,120,10):
            ring=(rad>=lo)&(rad<lo+10)
            eligible=valid&ring
            rr=dict(inner_arcsec=lo,outer_arcsec=lo+10,
                geometric_pixels=int(ring.sum()),observed_pixels=int(eligible.sum()),
                bands={})
            for b in BANDS:
                vals=images[b]
                rr["bands"][b]=dict(raw=stats(vals[eligible]),
                    sectors=[stats(vals[eligible&(sector==k)]) for k in range(8)],
                    sga_bit_inside=stats(vals[eligible&galaxy_bits[b]]),
                    sga_bit_outside=stats(vals[eligible&~galaxy_bits[b]]))
            out["profiles"][label].append(rr)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,3,figsize=(14,9),constrained_layout=True)
    for j,b in enumerate(BANDS):
        data=images[b]
        # Native 16x16 block medians on explicitly observed diffuse-screen support.
        block=16
        ny,nx=data.shape
        medmap=np.full((ny//block,nx//block),np.nan)
        diffuse_valid=common&~all_veto
        for iy in range(medmap.shape[0]):
            for ix in range(medmap.shape[1]):
                ss=np.s_[iy*block:(iy+1)*block,ix*block:(ix+1)*block]
                keep=diffuse_valid[ss]
                if keep.sum()>=.5*block**2:
                    medmap[iy,ix]=np.median(data[ss][keep])
        finite=medmap[np.isfinite(medmap)]
        if len(finite):
            ax[0,j].imshow(medmap,origin="lower",cmap="gray",
                vmin=np.percentile(finite,5),vmax=np.percentile(finite,98))
        ax[0,j].set_title(b+" diffuse block medians")
        for label in out["profiles"]:
            rows=out["profiles"][label]
            ax[1,j].plot([x["inner_arcsec"]+5 for x in rows],
                [x["bands"][b]["raw"]["median"] for x in rows],label=label)
        ax[1,j].axhline(0,color="gray",lw=.8)
        ax[1,j].set_xlabel("Radius (arcsec)")
        ax[1,j].set_ylabel("Raw signed median nMgy/pixel")
    ax[1,0].legend(fontsize=8)
    fig.suptitle("KDG 61 native diffuse signal audit — not adopted")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    from lsbpipe.surveys.legacy import BrickHit,product_for
    hit=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in BANDS})
    for key,digest in expected.items():
        kind,band=key.split(":")
        if sha(root/product_for(hit,kind,None if band=="None" else band).relative_path)!=digest:
            raise RuntimeError("Original input changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-band-audit-{stamp}.zip"
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("band-audit.json",json.dumps(clean(out),indent=2,allow_nan=False))
        z.writestr("diffuse-signal.png",buf.getvalue())
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
