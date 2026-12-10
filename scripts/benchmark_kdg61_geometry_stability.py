"""DB01 retrospective robustness check, fixed and constant geometry only.

Local experimental derivative of geometry_inference.fit_block_geometry.
No change to the shared numerical core. Linear replay gates parity with
002315c; soft_l1 is a descriptive loss, not an astrophysical source classifier.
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
from dataclasses import asdict
from scipy.optimize import least_squares
from scipy.signal import fftconvolve
from lsbpipe.photometry.geometry_inference import _node_vector, _radius, STATUS
from lsbpipe.photometry.radial_models import EllipseNode, NestedEllipse, sersic_intensity
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.surveys.legacy import BrickHit, product_for

BANDS=("g","r")
BLOCK=32
FIT_RADIUS=75.
CROP_RADIUS=85.


# Local derivative: db5fa8466464afe96708265e899ba726fad374e5
def fit_experimental_constant_geometry(east_arcsec, north_arcsec, images, kernels, *, band_order,
                       valid, region, train_tiles, holdout_tiles, block_size,
                       min_block_fraction, buffer_tiles, block_scales,
                       seed, transition_start, transition_end, midpoint_bounds,
                       delta_limits, delta_scales, profile_initial,
                       profile_bounds, max_nfev=100, max_work_pixels=500000, loss='linear'):
    """Compare fixed, constant and variable common ellipse hypotheses.

    Inputs are already prepared on one native pixel grid. The region,
    validity, block split and noise scales are frozen before optimization.
    Whole disjoint tiles are assigned to training or holdout. Model images
    include masked pixels before PSF convolution, but only observed usable
    pixels contribute to the block means. Data are never reconstructed.

    Geometry coordinates: east, north (arcsec), q, unwrapped PA (degrees).
    Midpoint bounds and maximum endpoint differences must guarantee nesting
    everywhere in the optimization box. Per-band profile parameters are
    positive (central nMgy/pixel, radial scale arcsec, Sersic index).
    """
    e,n=map(lambda x:np.asarray(x,dtype=float),(east_arcsec,north_arcsec))
    if (e.ndim!=2 or not e.size or e.shape!=n.shape
            or not np.isfinite(e).all() or not np.isfinite(n).all()):
        raise ValueError("Finite native tangent-plane coordinates required")
    if (not isinstance(max_work_pixels,int) or max_work_pixels<1
            or e.size>max_work_pixels or not isinstance(max_nfev,int) or max_nfev<1):
        raise ValueError("Explicit geometry work budget exceeded or invalid")
    bands=tuple(band_order)
    if not bands or len(set(bands))!=len(bands):
        raise ValueError("Unique explicit band order required")
    data=tuple(np.asarray(x,dtype=float) for x in images)
    psfs=tuple(np.asarray(x,dtype=float) for x in kernels)
    if (len(data)!=len(bands) or len(psfs)!=len(bands)
            or any(x.shape!=e.shape for x in data)):
        raise ValueError("One same-grid image and PSF per band required")
    for k in psfs:
        if (k.ndim!=2 or not k.size or any(v%2!=1 for v in k.shape)
                or not np.isfinite(k).all() or np.any(k<0)
                or not np.isclose(k.sum(),1.,rtol=1e-6,atol=1e-9)):
            raise ValueError("Odd normalized finite nonnegative PSF required")
    v,reg=np.asarray(valid),np.asarray(region)
    if any(x.shape!=e.shape or x.dtype.kind!="b" for x in (v,reg)):
        raise ValueError("Explicit native Boolean valid and fixed region masks required")
    if (not isinstance(block_size,int) or isinstance(block_size,bool) or block_size<2
            or not isinstance(buffer_tiles,int) or buffer_tiles<0
            or not 0<float(min_block_fraction)<=1):
        raise ValueError("Invalid block configuration")
    b=block_size
    ny,nx=e.shape
    ty,tx=ny//b,nx//b
    tr,te=np.asarray(train_tiles),np.asarray(holdout_tiles)
    if any(x.shape!=(ty,tx) or x.dtype.kind!="b" for x in (tr,te)):
        raise ValueError("Explicit Boolean masks on complete native tiles required")
    if not tr.any() or not te.any() or np.any(tr&te):
        raise ValueError("Nonempty disjoint training and holdout tiles required")
    if buffer_tiles and np.any(distance_transform_cdt(~te,metric="chessboard")[tr]<=buffer_tiles):
        raise ValueError("Training tiles intersect the holdout buffer")
    # Ignore incomplete edge tiles, but preserve the actual pixel support
    # within every retained complete tile.
    domain=v[:ty*b,:tx*b]&reg[:ty*b,:tx*b]
    y,x=np.indices(domain.shape)
    ids=y//b*tx+x//b
    counts=np.bincount(ids[domain],minlength=ty*tx)
    eligible=counts>=float(min_block_fraction)*b*b
    train=tr.ravel()&eligible
    test=te.ravel()&eligible
    used=np.flatnonzero(train|test)
    if not train.any() or not test.any():
        raise ValueError("No eligible training or holdout tiles")
    if int(train.sum())*len(bands)<=8+3*len(bands):
        raise ValueError("Insufficient training blocks for variable geometry")
    lut=np.full(ty*tx,-1,dtype=int)
    lut[used]=np.arange(len(used))
    pick=domain&(lut[ids]>=0)
    py,px=np.nonzero(pick)
    mapped=lut[ids[pick]]
    cnt=counts[used]
    # Exact finite convolution footprint, not an arbitrary data cutout.
    hy=max(k.shape[0]//2 for k in psfs)
    hx=max(k.shape[1]//2 for k in psfs)
    y0,y1=int(py.min())-hy,int(py.max())+hy+1
    x0,x1=int(px.min())-hx,int(px.max())+hx+1
    if min(y0,x0)<0 or y1>ny or x1>nx:
        raise ValueError("Selected blocks lack full finite PSF support at frame edge")
    sl=np.s_[y0:y1,x0:x1]
    ee,nn=e[sl],n[sl]
    iy,ix=py-y0,px-x0
    def mean(image):
        return np.bincount(mapped,weights=image[iy,ix],minlength=len(used))/cnt
    observed=[]
    for image in data:
        if not np.isfinite(image[py,px]).all():
            raise ValueError("Nonfinite observed intensity on frozen support")
        observed.append(mean(image[sl]))
    observed=np.asarray(observed)
    scales=np.asarray(block_scales,dtype=float)
    if scales.shape!=(len(bands),) or not np.isfinite(scales).all() or np.any(scales<=0):
        raise ValueError("Explicit positive block intensity scales required")
    if not isinstance(seed,EllipseNode):
        raise ValueError("Explicit constant geometry seed required")
    lo,hi=np.asarray(midpoint_bounds,dtype=float)
    limit=np.asarray(delta_limits,dtype=float)
    ds=np.asarray(delta_scales,dtype=float)
    base=_node_vector(seed)
    if (any(a.shape!=(4,) for a in (lo,hi,limit,ds))
            or not all(np.isfinite(a).all() for a in (lo,hi,limit,ds))
            or np.any(lo>=hi) or np.any(base<lo) or np.any(base>hi)
            or np.any(limit<=0) or np.any(ds<=0)):
        raise ValueError("Invalid midpoint or endpoint-difference bounds/scales")
    a0,a1=float(transition_start),float(transition_end)
    NestedEllipse(seed,seed,a0,a1)
    qmin=lo[2]-limit[2]/2
    qmax=hi[2]+limit[2]/2
    nesting=1.5/(a1-a0)*(np.hypot(*limit[:2])+a1*(limit[2]+np.deg2rad(limit[3])))
    if qmin<=nesting or qmax>1:
        raise ValueError("Entire variable-geometry box must certify nested ellipses")
    ini=np.asarray(profile_initial,dtype=float)
    pl,ph=np.asarray(profile_bounds,dtype=float)
    if (any(a.shape!=(len(bands),3) for a in (ini,pl,ph))
            or not all(np.isfinite(a).all() for a in (ini,pl,ph))
            or np.any(pl<=0) or np.any(pl>=ph) or np.any(ini<pl) or np.any(ini>ph)):
        raise ValueError("Positive bounded profile triples per band required")
    ini,pl,ph=(np.log(x.ravel()) for x in (ini,pl,ph))
    train,test=train[used],test[used]
    results={}
    for mode,ng in (("fixed",0),("constant",4)):
        mid0=base
        prof0=ini
        if mode!="fixed" and results["fixed"]["success"]:
            prof0=results["fixed"]["log_profile_parameters"].ravel()
        if mode=="variable" and results["constant"]["success"]:
            mid0=np.asarray(results["constant"]["midpoint"])
            prof0=results["constant"]["log_profile_parameters"].ravel()
        start=np.r_[mid0[:ng] if ng else [], np.zeros(4) if ng==8 else [],prof0]
        # For variable mode mid0 has four entries, then four deltas.
        lower=np.r_[lo if ng else [],-limit if ng==8 else [],pl]
        upper=np.r_[hi if ng else [],limit if ng==8 else [],ph]
        cache=[None,None]
        def geometry(z):
            mid=base if ng==0 else z[:4]
            delta=z[4:8] if ng==8 else np.zeros(4)
            return NestedEllipse(EllipseNode(*(mid-delta/2)),
                                 EllipseNode(*(mid+delta/2)),a0,a1)
        def predict(z):
            geo=geometry(z)
            key=z[:ng].copy()
            if cache[0] is None or not np.array_equal(cache[0],key):
                cache[:]=[key,_radius(geo,ee,nn)]
            radius=cache[1]
            return np.array([mean(fftconvolve(sersic_intensity(radius,*np.exp(
                z[ng+3*i:ng+3*i+3])),k,mode="same")) for i,k in enumerate(psfs)])
        def residual(z):
            pred=predict(z)
            r=((pred[:,train]-observed[:,train])/scales[:,None]).ravel()
            return np.r_[r,z[4:8]/ds] if ng==8 else r
        f=least_squares(residual,start,bounds=(lower,upper),x_scale="jac",
                        max_nfev=max_nfev,ftol=1e-8,xtol=1e-8,gtol=1e-8,
                        loss=loss,f_scale=3.0)
        pred=predict(f.x)
        diff=pred-observed
        weighted=(diff/scales[:,None])**2
        penalty=float(np.sum((f.x[4:8]/ds)**2)) if ng==8 else 0.
        results[mode]={"status":STATUS,"success":bool(f.success),
            "message":str(f.message),"boundary":bool(np.any(f.active_mask)),
            "jacobian_rank_with_penalty":int(np.linalg.matrix_rank(f.jac)),
            "geometry":asdict(geometry(f.x)),
            "midpoint":(base if ng==0 else f.x[:4]).copy(),
            "log_profile_parameters":f.x[ng:].reshape(len(bands),3).copy(),
            "training_weighted_score":float(weighted[:,train].sum()),
            "holdout_weighted_score":float(weighted[:,test].sum()),
            "training_mae_by_band":np.abs(diff[:,train]).mean(axis=1),
            "holdout_mae_by_band":np.abs(diff[:,test]).mean(axis=1),
            "regularization_penalty":penalty,"prediction":pred,"nfev":int(f.nfev),
            "training_robust_objective":float(2*f.cost),
            "holdout_soft_l1_score":float(np.sum(18*(np.sqrt(1+weighted[:,test]/9)-1)))}
    return {"status":STATUS,"band_order":bands,"candidates":results,
            "observed_block_means":observed,"block_ids":used,
            "block_counts":cnt,"train":train,"holdout":test,"block_scales":scales.copy(),
            "block_size":b,"tile_shape":(ty,tx),"buffer_tiles":buffer_tiles,
            "configuration":{"seed":asdict(seed),"transition_start":a0,"transition_end":a1,
                "midpoint_bounds":[lo.tolist(),hi.tolist()],
                "delta_limits":limit.tolist(),"delta_scales":ds.tolist(),
                "profile_initial":np.exp(ini).reshape(len(bands),3).tolist(),
                "profile_bounds":[np.exp(pl).reshape(len(bands),3).tolist(),
                                  np.exp(ph).reshape(len(bands),3).tolist()],
                "min_block_fraction":float(min_block_fraction),"max_nfev":max_nfev,
                "max_work_pixels":max_work_pixels},
            "score_kind":"CONDITIONAL_DIAGONAL_BLOCK_SCORE_NOT_CALIBRATED_CHI2",
            "selected_geometry":None,"covariance_calibrated":False,
            "training_loss":loss,"f_scale":3.0}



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
    p.add_argument("--geometry-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    ap=report(a.aperture_report,"aperture-report.json")
    sky=report(a.sky_report,"sky-report.json")
    ps=report(a.moffat_report,"psf0-report.json")
    rel=report(a.release_audit,"release-audit.json")
    previous=report(a.geometry_report,"geometry-report.json")
    expected=ap["original_hashes_verified"]
    if (previous["git_commit"]!="002315c5ae309b6698e03c2c338b3ac480ebb366" or
        previous["git_dirty"] or previous["science_adopted"] or not previous["originals_unchanged"] or
        previous["original_hashes_verified"]!=expected or
        previous["parent_sha256"]!={k:sha(v) for k,v in (("aperture",a.aperture_report),("sky",a.sky_report),("psf",a.moffat_report),("release_audit",a.release_audit))}):
        raise ValueError("Unexpected baseline geometry receipt")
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
    for k in ("window_xyxy","native_grid_id","common_valid_sha256","region_sha256",
              "train_tiles_sha256","holdout_tiles_sha256"):
        if out[k]!=previous[k]:
            raise ValueError("Baseline support mismatch: "+k)
    out.update(previous_geometry_sha256=sha(a.geometry_report),
        experiment="Four prespecified checkerboard offsets, linear and soft_l1; zero sky only",
        loss_scale_note="3 times previous descriptive band-specific block scale, not a significance threshold",
        validation_note="Retrospective spatial sensitivity; folds overlap in training and are not independent; no source removed from photometry",
        sky_policy="Zero residual only for this check; earlier constant comparison retained separately",
        prior_geometry_core_blob="db5fa8466464afe96708265e899ba726fad374e5")
    for label in ("zero",):
        print(f"Joint gr geometry: {label}",flush=True)
        offsets=[ap["bands"][b]["sky_constants_nMgy_pix"][label] for b in BANDS]
        for b in BANDS:
            if label!="zero" and ap["bands"][b]["sky_hull_radii_arcsec"][label]<FIT_RADIUS:
                raise ValueError("Fit radius outside sky hull")
        for py,px in ((1,1),(1,3),(3,1),(3,3)):
            held=(iy%4==py)&(ix%4==px)
            train=distance_transform_cdt(~held,metric="chessboard")>1
            for loss in ("linear","soft_l1"):
                key=f"phase_{py}_{px}_{loss}"
                print(key,flush=True)
                result=fit_experimental_constant_geometry(east,north,[im-bg for im,bg in zip(images,offsets)],kernels,
                    band_order=BANDS,valid=valid,region=region,train_tiles=train,holdout_tiles=held,
                    block_size=BLOCK,min_block_fraction=.65,buffer_tiles=1,block_scales=weights,
                    seed=seed,transition_start=12.,transition_end=65.,
                    midpoint_bounds=([-12.,-12.,.35,-45.],[12.,12.,.93,135.]),
                    delta_limits=[1.,1.,.04,4.],delta_scales=[1.,1.,.04,4.],
                    profile_initial=[[.015,40.,1.],[.028,40.,1.]],
                    profile_bounds=([[.0001,5.,.35],[.0001,5.,.35]],[[2.,120.,4.],[2.,120.,4.]]),
                    max_nfev=100,max_work_pixels=500000,loss=loss)
                if key=="phase_1_1_linear":
                    old=previous["trials"]["zero"]["result"]
                    if (result["block_ids"].tolist()!=old["block_ids"] or
                        not np.array_equal(result["train"],old["train"]) or
                        not np.array_equal(result["holdout"],old["holdout"]) or
                        not np.allclose(result["observed_block_means"],old["observed_block_means"],rtol=1e-10,atol=1e-13)):
                        raise ValueError("Baseline observed blocks not reproduced")
                    for mode in ("fixed","constant"):
                        c=result["candidates"][mode]; old_c=old["candidates"][mode]
                        for metric in ("training_weighted_score","holdout_weighted_score"):
                            if not np.isclose(c[metric],old_c[metric],rtol=1e-6,atol=1e-6):
                                raise ValueError("Baseline linear score not reproduced: "+mode+" "+metric)
                    out["linear_replay_pass"]=True
                out["trials"][key]=dict(sky_offsets=offsets,
                    train_tiles_sha256=native_boolean_mask_sha256(train),
                    holdout_tiles_sha256=native_boolean_mask_sha256(held),result=result)
                for mode,c in result["candidates"].items():
                    print(f"{mode}: success={c['success']} boundary={c['boundary']} holdout={c['holdout_weighted_score']:.4g}",flush=True)
    h=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in ("g","r","z")})
    for key,digest in expected.items():
        kind,band=key.split(":")
        if sha(root/product_for(h,kind,None if band=="None" else band).relative_path)!=digest:
            raise RuntimeError("Original input changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-geometry-stability-{stamp}.zip"
    tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("geometry-stability-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
