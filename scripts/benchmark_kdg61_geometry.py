"""DB01 conditional gr geometry; no adoption or science total flux.

Reuses the native-grid finite-PSF block geometry engine on an explicitly
cropped, hashed native domain. All fit/holdout pixels and masks are frozen.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from scipy.ndimage import distance_transform_cdt
from benchmark_kdg61_psf0 import TARGET, BRICK, RELEASE, REGION, sha, clean
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.geometry_inference import fit_block_geometry
from lsbpipe.photometry.radial_models import EllipseNode
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.surveys.legacy import BrickHit, product_for

BANDS=("g","r")
BLOCK=32
FIT_RADIUS=75.
CROP_RADIUS=85.


def report(path, member):
    with zipfile.ZipFile(path) as z:
        return json.loads(z.read(member))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    p.add_argument("--sky-report",type=Path,required=True)
    p.add_argument("--moffat-report",type=Path,required=True)
    p.add_argument("--release-audit",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    ap=report(a.aperture_report,"aperture-report.json")
    sky=report(a.sky_report,"sky-report.json")
    ps=report(a.moffat_report,"psf0-report.json")
    rel=report(a.release_audit,"release-audit.json")
    expected=ap["original_hashes_verified"]
    for r in (ap,sky,ps,rel):
        if (tuple(r["target"])!=TARGET or r["brick"]!=BRICK or r["region"]!=REGION
                or r["science_adopted"] or r["git_dirty"]):
            raise ValueError("Unexpected parent identity")
    for r in (ap,sky,ps):
        if r["release"]!=RELEASE or r["original_hashes_verified"]!=expected:
            raise ValueError("DR11 parent original hash mismatch")
    if (not ap["originals_unchanged"] or not ps["originals_unchanged"]
            or not rel["originals_unchanged"]
            or ap["sky_report_sha256"]!=sha(a.sky_report)
            or rel["parent_sha256"]["aperture"]!=sha(a.aperture_report)
            or ps["experiment_recipe"]!="moffat-baseline"):
        raise ValueError("Parent receipt lineage mismatch")
    for b in BANDS:
        if rel["original_hashes"]["dr11_"+b]!={k:expected[f"{k}:{None if k=='maskbits' else b}"]
                            for k in ("image","invvar","nexp","maskbits")}:
            raise ValueError("Release audit DR11 quartet mismatch")
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        geometry_adopted=False,target=TARGET,brick=BRICK,release=RELEASE,region=REGION,
        git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        parent_sha256={k:sha(v) for k,v in (("aperture",a.aperture_report),
            ("sky",a.sky_report),("psf",a.moffat_report),("release_audit",a.release_audit))},
        original_hashes_verified=expected,
        band_order=BANDS,z_status="HOLD_NATIVE_DIFFUSE_PROFILE_ANOMALY",
        mask_policy="Native gr hard support; same significant-astrometry Gaia PSF disks as aperture diagnostic; no automatic member removal",
        psf_policy="Frozen finite Moffat cores in both bands; wings and spatial transfer unvalidated",
        sky_policy="Zero and constant 3 FWHM / guard 140 arcsec; not adopted",
        weight_policy="Descriptive scales from earlier 64-pixel constant-sky quadrant CV RMS, not calibrated for 32-pixel geometry blocks",
        fit_radius_arcsec=FIT_RADIUS,crop_radius_arcsec=CROP_RADIUS,trials={})
    if out["git_dirty"]:
        raise ValueError("Clean checkout required")
    images=[];validity=[];kernels=[];weights=[]
    for b in BANDS:
        print(f"{b}: validate native quartet and frozen core",flush=True)
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,
            brick=BRICK,band=b,hash_inputs=True,require_explicit_bunit=True)
        got=dict(frame.source_evidence["local_hashes"])
        if got!={k:expected[f"{k}:{None if k=='maskbits' else b}"] for k in got}:
            raise ValueError("Native quartet hash mismatch")
        if frame.native_grid_fingerprint!=ap["native_grid_id"]:
            raise ValueError("Native grid mismatch")
        if b=="g":
            scale=float(ap["pixel_scale_arcsec"])
            tx,ty=map(float,frame.wcs.all_world2pix(*TARGET,0))
            if not np.allclose([tx,ty],ap["center_xy_full_pix"],atol=1e-6,rtol=0):
                raise ValueError("Aperture center mismatch")
            pad=int(np.ceil(CROP_RADIUS/scale))
            x0,x1=int(np.floor(tx))-pad,int(np.floor(tx))+pad+1
            y0,y1=int(np.floor(ty))-pad,int(np.floor(ty))+pad+1
            ny,nx=frame.shape
            if min(x0,y0)<0 or x1>nx or y1>ny:
                raise ValueError("Incomplete native geometry crop")
            sl=np.s_[y0:y1,x0:x1]
            yy,xx=np.mgrid[y0:y1,x0:x1]
            anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
            coord=frame.wcs.pixel_to_world(xx,yy).icrs
            sep=anchor.separation(coord).arcsec
            angle=anchor.position_angle(coord).rad
            east,north=sep*np.sin(angle),sep*np.cos(angle)
            region=sep<=FIT_RADIUS
            matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,
                brick=BRICK,frame=frame,include_nonprimary=True)
            if matcher.source_sha256!=expected["tractor:None"]:
                raise ValueError("Tractor hash mismatch")
            # Use frozen prior catalogue decisions, not residual-based source selection.
            selected=[s for s in ap["sources_in_aperture"]
                      if s["gaia_psf"] and s["significant_astrometry"]]
            pos=np.array([[s["x_full_pix"]-x0,s["y_full_pix"]-y0] for s in selected]).reshape(-1,2)
            veto=circle_union(region.shape,pos,np.full(len(pos),3*ap["mask_fwhm_reference_pix"]))
            out["masked_catalog_ids"]=[s["objid"] for s in selected]
            del matcher
        images.append(frame.image_nMgy[sl].copy())
        validity.append(frame.valid[sl].copy())
        del frame
        br=ps["bands"][b]
        if br["status"]!="EXPERIMENTAL_CORE_ONLY":
            raise ValueError("Missing frozen finite core")
        with zipfile.ZipFile(a.moffat_report) as z:
            data=z.read(b+"-kernel.npy")
        if hashlib.sha256(data).hexdigest()!=br["kernel_sha256"]:
            raise ValueError("PSF receipt mismatch")
        kernels.append(np.load(io.BytesIO(data),allow_pickle=False))
        tr=next(t for t in sky["bands"][b]["trials"] if t["mask_fwhm"]==3 and t["guard_arcsec"]==140)
        c=next(c for c in tr["candidates"] if c["method"]=="constant")
        if len(c["heldout_quadrants"])!=4:
            raise ValueError("Missing sky quadrant diagnostics")
        weights.append(float(np.median([q["rms_nMgy_pix"] for q in c["heldout_quadrants"]])))
    valid=np.logical_and.reduce(validity)&~veto
    ty,tx=valid.shape[0]//BLOCK,valid.shape[1]//BLOCK
    iy,ix=np.indices((ty,tx))
    # Deterministic spatial split and one-tile buffer, independent of pixel values.
    held=(iy%4==1)&(ix%4==1)
    train=distance_transform_cdt(~held,metric="chessboard")>1
    out.update(window_xyxy=[x0,y0,x1,y1],native_grid_id=ap["native_grid_id"],
        common_valid_sha256=native_boolean_mask_sha256(valid),
        region_sha256=native_boolean_mask_sha256(region),
        train_tiles_sha256=native_boolean_mask_sha256(train),
        holdout_tiles_sha256=native_boolean_mask_sha256(held))
    sga=next(s for s in ap["sources_in_aperture"] if s["objid"]==2309)
    anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
    other=SkyCoord(sga["ra_deg"],sga["dec_deg"],unit=u.deg,frame="icrs")
    sep=anchor.separation(other).arcsec
    pa=anchor.position_angle(other).rad
    # SGA centroid and reduced-ellipticity magnitude initialize the optimizer.
    # PA=45 degrees is an explicit approximate initialization, not catalogue PA.
    ell=np.hypot(sga["shape_e1"],sga["shape_e2"])
    seed=EllipseNode(sep*np.sin(pa),sep*np.cos(pa),(1-ell)/(1+ell),45.)
    out["seed_note"]="SGA centroid and axis ratio from reduced ellipticity; PA=45 deg provisional, fixed mode is a seed control only."
    out["variable_geometry_note"]="Restricted nested-ellipse perturbations; failure at a bound is not evidence of constant geometry."
    for label in ("zero","constant_3fwhm_140arcsec"):
        print(f"Joint gr geometry: {label}",flush=True)
        offsets=[ap["bands"][b]["sky_constants_nMgy_pix"][label] for b in BANDS]
        for b in BANDS:
            if label!="zero" and ap["bands"][b]["sky_hull_radii_arcsec"][label]<FIT_RADIUS:
                raise ValueError("Fit radius outside sky hull")
        result=fit_block_geometry(east,north,[im-bg for im,bg in zip(images,offsets)],kernels,
            band_order=BANDS,valid=valid,region=region,train_tiles=train,holdout_tiles=held,
            block_size=BLOCK,min_block_fraction=.65,buffer_tiles=1,block_scales=weights,
            seed=seed,transition_start=12.,transition_end=65.,
            midpoint_bounds=([-12.,-12.,.35,-45.],[12.,12.,.93,135.]),
            delta_limits=[1.,1.,.04,4.],delta_scales=[1.,1.,.04,4.],
            profile_initial=[[.015,40.,1.],[.028,40.,1.]],
            profile_bounds=([[.0001,5.,.35],[.0001,5.,.35]],[[2.,120.,4.],[2.,120.,4.]]),
            max_nfev=80,max_work_pixels=500000)
        out["trials"][label]=dict(sky_offsets=offsets,result=result)
        for mode,c in result["candidates"].items():
            print(f"{mode}: success={c['success']} boundary={c['boundary']} holdout={c['holdout_weighted_score']:.4g}",flush=True)
    h=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in ("g","r","z")})
    for key,digest in expected.items():
        kind,band=key.split(":")
        if sha(root/product_for(h,kind,None if band=="None" else band).relative_path)!=digest:
            raise RuntimeError("Original input changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-geometry-{stamp}.zip"
    tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("geometry-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
