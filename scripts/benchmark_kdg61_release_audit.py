"""DB01 DR9/DR11 North paired native-pixel comparison. No scientific adoption.

DR9 and DR11 are related reductions, not independent observations.
No reprojection, PSF matching, sky fitting, flux replacement or network.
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
from benchmark_kdg61_psf0 import TARGET, BRICK, REGION, BANDS, sha, clean
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.surveys.legacy import BrickHit, product_for


def summary(v):
    return dict(n=int(v.size), mean=float(v.mean()) if v.size else None,
                median=float(np.median(v)) if v.size else None,
                mad_sigma=float(1.4826*np.median(abs(v-np.median(v)))) if v.size else None)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--band-audit",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    p.add_argument("--dr9-preflight",type=Path,required=True)
    p.add_argument("--allow-dr9-missing-bunit",action="store_true",
        help="Explicit DR9 documented nanomaggies/pixel assumption only if header absent")
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    with zipfile.ZipFile(a.band_audit) as z:
        parent=json.loads(z.read("band-audit.json"))
    with zipfile.ZipFile(a.aperture_report) as z:
        ap=json.loads(z.read("aperture-report.json"))
    if parent["parent_sha256"]["aperture"]!=sha(a.aperture_report):
        raise ValueError("Aperture lineage mismatch")
    for x in (parent,ap):
        if (tuple(x["target"])!=TARGET or x["brick"]!=BRICK or x["release"]!="dr11"
                or x["region"]!=REGION or x["science_adopted"] or x["git_dirty"]
                or not x["originals_unchanged"]):
            raise ValueError("Unexpected DR11 parent")
    expected=parent["original_hashes_verified"]
    if ap["original_hashes_verified"]!=expected:
        raise ValueError("DR11 original hash receipts differ")
    d9=json.loads(a.dr9_preflight.read_text(encoding="utf-8"))
    field=d9["field"]
    if (d9["release"]!="dr9" or d9["region"]!=REGION or
        (field["ra_deg"],field["dec_deg"])!=TARGET or
        not d9["download"]["complete"] or d9["science_adopted"]):
        raise ValueError("Invalid DR9 preflight")
    if any(not any(c["brick"]==BRICK and c["band"]==b and "regions" in c
                   for c in d9["coverage"]) for b in BANDS):
        raise ValueError("DR9 main-brick coverage not evaluated")
    receipts={x["relative_path"]:x for x in d9["download"]["results"]}
    hit=BrickHit("dr9",REGION,BRICK,0.,0.,0.,0.,{b:1 for b in BANDS})
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        target=TARGET,brick=BRICK,region=REGION,
        git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        parent_sha256={k:sha(v) for k,v in (("band_audit",a.band_audit),
                 ("aperture",a.aperture_report),("dr9_preflight",a.dr9_preflight))},
        original_hashes={},related_reductions_not_independent=True,
        unit_assumption_dr9_if_missing=a.allow_dr9_missing_bunit,
        unit_reference="https://www.legacysurvey.org/dr9/files/",
        mask_note="Common six-frame hard support, optional fixed DR11 Gaia PSF 3 FWHM disks",
        sky_note="Raw profiles; outer 100-120 arcsec contrast is descriptive and not a sky estimate",
        wcs_tolerance_pix=0.0001, wcs_checks={},profiles={})
    x0,y0,x1,y1=ap["window_xyxy"]
    tx,ty=ap["center_xy_full_pix"]
    scale=float(ap["pixel_scale_arcsec"])
    sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    rad=np.hypot(xx-tx,yy-ty)*scale
    images={};validity={}; refworld=None; refshape=None
    for release in ("dr11","dr9"):
        for b in BANDS:
            key=release+"_"+b
            print(f"{key}: validating quartet and native WCS",flush=True)
            frame=load_native_legacy_quartet(root,release=release,region=REGION,
                brick=BRICK,band=b,hash_inputs=True,require_explicit_bunit=
                not (release=="dr9" and a.allow_dr9_missing_bunit))
            got=dict(frame.source_evidence["local_hashes"])
            if release=="dr11":
                if got!={k:expected[f"{k}:{None if k=='maskbits' else b}"] for k in got}:
                    raise ValueError("DR11 quartet changed")
            else:
                for k,v in got.items():
                    path=product_for(hit,k,None if k=="maskbits" else b).relative_path
                    if receipts[path]["sha256"]!=v:
                        raise ValueError("DR9 quartet differs from download receipt")
            out["original_hashes"][key]=got
            if refworld is None:
                if frame.native_grid_fingerprint!=ap["native_grid_id"]:
                    raise ValueError("DR11 aperture grid mismatch")
                refshape=frame.shape
                refworld=frame.wcs.all_pix2world(xx,yy,0)
                matcher=read_native_tractor_gaia(root,release=release,region=REGION,
                    brick=BRICK,frame=frame,include_nonprimary=True)
                if matcher.source_sha256!=expected["tractor:None"]:
                    raise ValueError("DR11 Tractor changed")
                select=np.array([s["ref_cat"]=="G3" and s["type"]=="PSF" for s in matcher.rows])
                pos=np.asarray(matcher.pixel_positions)-[x0,y0]
                width=float(ap["mask_fwhm_reference_pix"])
                veto=circle_union(rad.shape,pos[select],np.full(int(select.sum()),3*width))
                del matcher
            if frame.shape!=refshape:
                raise ValueError("Native shape mismatch; comparison blocked, no resampling")
            xp,yp=frame.wcs.all_world2pix(*refworld,0)
            err=float(np.max(np.hypot(xp-xx,yp-yy)))
            if not np.isfinite(err) or err>out["wcs_tolerance_pix"]:
                raise ValueError(f"{key}: native WCS mismatch {err} pixels")
            out["wcs_checks"][key]=dict(max_offset_pix=err,
                units=dict(frame.source_evidence["observed_header_units"]),
                image_unit_evidence=frame.source_evidence["image_unit_evidence"])
            images[key]=frame.image_nMgy[sl].copy()
            validity[key]=frame.valid[sl].copy()
            del frame,xp,yp
    common=np.logical_and.reduce(list(validity.values()))
    for label,valid in (("hard",common),("gaia",common&~veto)):
        result=out["profiles"][label]=dict(mask_sha256=native_boolean_mask_sha256(valid),rings=[])
        outer=valid&(rad>=100)&(rad<120)
        offsets={k:float(np.median(v[outer])) for k,v in images.items()}
        result["outer_medians_nMgy_pix"]=offsets
        for lo in range(0,120,10):
            ring=(rad>=lo)&(rad<lo+10)
            keep=valid&ring
            rr=dict(inner_arcsec=lo,outer_arcsec=lo+10,geometric_pixels=int(ring.sum()),
                    common_pixels=int(keep.sum()),bands={})
            for b in BANDS:
                v9=images["dr9_"+b][keep];v11=images["dr11_"+b][keep]
                rr["bands"][b]=dict(dr9=summary(v9),dr11=summary(v11),
                    paired_dr11_minus_dr9=summary(v11-v9),
                    dr9_outer_contrast=summary(v9-offsets["dr9_"+b]),
                    dr11_outer_contrast=summary(v11-offsets["dr11_"+b]))
            result["rings"].append(rr)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,3,figsize=(14,9),constrained_layout=True)
    rows=out["profiles"]["gaia"]["rings"]
    r=[v["inner_arcsec"]+5 for v in rows]
    for j,b in enumerate(BANDS):
        for release in ("dr9","dr11"):
            ax[0,j].plot(r,[v["bands"][b][release]["median"] for v in rows],label=release)
            ax[1,j].plot(r,[v["bands"][b][release+"_outer_contrast"]["median"] for v in rows],label=release)
        ax[0,j].set_title(b+" native medians")
        ax[1,j].set_title(b+" contrast to 100–120 arcsec")
        for a1 in ax[:,j]:
            a1.axhline(0,color="gray",lw=.7)
            a1.set_xlabel("Radius (arcsec)")
            a1.set_ylabel("nMgy / pixel")
            a1.legend()
    fig.suptitle("KDG 61 DR9 vs DR11 — matched native grz support, not adopted")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    # Recheck source files before publication of diagnostic receipts.
    for release in ("dr9","dr11"):
        h=BrickHit(release,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in BANDS})
        for b in BANDS:
            for k,v in out["original_hashes"][release+"_"+b].items():
                if sha(root/product_for(h,k,None if k=="maskbits" else b).relative_path)!=v:
                    raise RuntimeError("Original quartet changed during comparison")
        if release=="dr11" and sha(root/product_for(h,"tractor").relative_path)!=expected["tractor:None"]:
            raise RuntimeError("DR11 Tractor changed during comparison")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-release-audit-{stamp}.zip"
    tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("release-audit.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("release-comparison.png",buf.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
