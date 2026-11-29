"""NGC2146sat real-FITS staged pixel replay; no downloads or science adoption.

Stage A: read original FITS and frozen historical pixel support/corrections;
recompute exact ring fluxes and PSF operators. Stage B: use the current
native WCS/geometry implementation with the same archived corrections.
Stage C: refit independent sky/halo and new conditional covariance, using
explicit diagnostic hypotheses. Never transplant the historical C onto
a different native support. A blocked stage preserves prior evidence.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import traceback
import zipfile

import numpy as np
from astropy.io import fits
from astropy.wcs import WCS

from replay_ngc2146sat_annular import original_preflight
from lsbpipe.scene import SceneState, MaskLayer, LayerKind
from lsbpipe.photometry.contracts import NativeBandFrame, PSFDescription
from lsbpipe.photometry.annular_inference import adjoint_annular_operator, fit_conditional_gls
from lsbpipe.photometry.radial_models import EllipseNode, NestedEllipse, sersic_intensity
from lsbpipe.photometry.native_annular_diagnostic import (
    NativeCorrection, common_native_validity, prepare_native_annuli,
    fit_native_covariance_sersic,
)
from lsbpipe.photometry.native_workflow import prepare_scene_candidates
from lsbpipe.photometry.block_covariance import native_scene_block_covariance

STATUS="DIAGNOSTIC_NOT_ADOPTED"
REFERENCE_SHA="e144206185160f66955836ba8995df9dcb24014a521258f6fa3e56d1e9f33226"


def load_reference(path):
    raw=Path(path).read_bytes()
    if hashlib.sha256(raw).hexdigest()!=REFERENCE_SHA:
        raise ValueError("Pixel reference archive SHA-256 mismatch")
    with zipfile.ZipFile(io.BytesIO(raw)) as z:
        m=json.loads(z.read("manifest.json"))
        data=z.read("arrays.npz")
    if (m["schema"]!="desidera.ngc2146sat-pixel-reference/1"
            or m["status"]!=STATUS or hashlib.sha256(data).hexdigest()!=m["arrays_sha256"]):
        raise ValueError("Reference manifest mismatch")
    with np.load(io.BytesIO(data),allow_pickle=False) as z:
        a={k:z[k] for k in z.files}
    if a["labels"].shape!=(1385,1192) or not np.array_equal(
            np.bincount(a["labels"].ravel(),minlength=11)[1:],
            [643,1913,3099,4448,5925,7533,9287,11143,12358,13578]):
        raise ValueError("Reference ring support mismatch")
    return m,a


def read_window(path,window,*,kind):
    """Use the same science-HDU contract as the native quartet reader.

    MASKBITS is optical HDU1; equally sized WISE masks are not candidates.
    The fixed historical window still requires the exact native dimensions.
    """
    from lsbpipe.surveys.dataset_integrity import _science_hdu_index
    if kind not in ("image","invvar","nexp","maskbits"):
        raise ValueError("Unknown native FITS product")
    x0,y0,x1,y1=window
    if not 0<=x0<x1<=3600 or not 0<=y0<y1<=3600:
        raise ValueError("Historical window lies outside the native brick")
    with fits.open(path,memmap=False) as hdus:
        index=_science_hdu_index(hdus,kind)
        h=hdus[index]
        h.verify("exception")
        if h.data is None or h.data.shape!=(3600,3600):
            raise ValueError(f"{kind}: selected science HDU {index} is not 3600 x 3600: {path}")
        if kind=="maskbits" and (h.data.dtype.kind not in "iu" or h.data.dtype.itemsize not in (2,4)):
            raise ValueError("Optical MASKBITS must be a 16/32-bit integer raster")
        data=np.array(h.data[y0:y1,x0:x1],copy=True)
        native=WCS(h.header).celestial
        if not native.has_celestial or native.pixel_n_dim!=2:
            raise ValueError(f"{kind}: science HDU lacks a two-dimensional celestial WCS")
        wcs=native.slice((slice(y0,y1),slice(x0,x1)))
        unit=h.header.get("BUNIT")
    return data,wcs,unit


def max_wcs_difference(a,b,shape):
    ny,nx=shape
    x=np.array([0,nx-1,0,nx-1,(nx-1)/2])
    y=np.array([0,0,ny-1,ny-1,(ny-1)/2])
    return float(np.max(a.pixel_to_world(x,y).icrs.separation(
        b.pixel_to_world(x,y).icrs).arcsec))


def ring_sums(image,labels):
    use=labels>0
    return np.bincount(labels[use],weights=image[use],minlength=11)[1:]


def profile_parameters(a):
    z,lo,hi=(a[k].copy() for k in ("initial","lower","upper"))
    for v in (z,lo,hi):
        v[[2,5]]=np.log(v[[2,5]])
    return z,(lo,hi)


def summarize_records(records,ref_labels):
    out={}
    for r in records:
        ring=r["ring_index"]+1
        out[r["dataset_id"].split("/")[-1]]={
            "record_flux_nMgy":r["observed_flux_nMgy"],
            "valid_pixel_count":r["valid_pixel_count"],
            "formal_variance_nMgy2":r["formal_diagonal_variance_nMgy2"],
            "coverage":r["coverage"],
            "pixels_removed_from_historical_support":int(np.count_nonzero((ref_labels>0)&(ring==0))),
            "pixels_added_to_historical_support":int(np.count_nonzero((ref_labels==0)&(ring>0))),
            "pixels_changed_ring_on_common_support":int(np.count_nonzero((ref_labels>0)&(ring>0)&(ring!=ref_labels))),
            "ring_index_sha256":r["ring_index_sha256"]}
    return out


def serialize(value):
    if isinstance(value,np.ndarray):
        return serialize(value.tolist())
    if isinstance(value,np.generic):
        return serialize(value.item())
    if isinstance(value,dict):
        return {str(k):serialize(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)):
        return [serialize(v) for v in value]
    if isinstance(value,float) and not np.isfinite(value):
        return None
    return value



DISTRIBUTED_REPORT_SHA="a27c94ab76f98d0409adb7c17f3c41a77ae22570e5db574f31bf611c0f21e68f"


def differential_ring_response(prior, current, signal):
    """Exact signed differential on identical measured native support."""
    for key in ("ring_index_sha256","valid_sha256","geometry"):
        if prior[key]!=current[key]:
            raise ValueError("Differential support/geometry changed: "+key)
    for key in ("ring_index","formal_diagonal_variance_nMgy2"):
        np.testing.assert_array_equal(prior[key],current[key])
    ring=prior["ring_index"]
    use=ring>=0
    if signal.shape!=ring.shape or not np.isfinite(signal).all():
        raise ValueError("Invalid injection truth raster")
    truth=np.bincount(ring[use],weights=signal[use],
                      minlength=len(prior["observed_flux_nMgy"]))
    recovered=current["observed_flux_nMgy"]-prior["observed_flux_nMgy"]
    bias=recovered-truth
    total=float(truth.sum())
    return dict(truth_ring_nMgy=truth,recovered_ring_change_nMgy=recovered,
        bias_ring_nMgy=bias,truth_support_nMgy=total,
        recovered_support_change_nMgy=float(recovered.sum()),
        bias_support_nMgy=float(bias.sum()),
        fractional_support_bias=float(bias.sum()/total) if total>0 else None)


def verify_distributed_baseline(path, report):
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=DISTRIBUTED_REPORT_SHA:
        raise ValueError("Distributed baseline JSON SHA-256 mismatch")
    old=json.loads(raw)
    if old["complete"] is not True or old["science_adopted"] is not False:
        raise ValueError("Invalid diagnostic baseline status")
    before,now=old["stages"],report["stages"]
    for b in "gr":
        p,q=(s["E_new_annuli"]["bands"][b] for s in (before,now))
        for key in ("ring_index_sha256","valid_pixel_count","formal_variance_nMgy2"):
            np.testing.assert_array_equal(p[key],q[key])
        np.testing.assert_allclose(p["record_flux_nMgy"],q["record_flux_nMgy"],rtol=1e-7,atol=1e-9)
        p,q=(s["D_new_sky_halo"]["bands"][b] for s in (before,now))
        for key in ("n_far","n_near","n_holdout","n_far_control","n_far_validation"):
            if p[key]!=q[key]:
                raise ValueError("Baseline role count mismatch: "+b+" "+key)
        np.testing.assert_allclose(p["halo_amplitude"],q["halo_amplitude"],rtol=1e-7,atol=1e-10)
    np.testing.assert_allclose(before["F_new_covariance"]["covariance_nMgy2"],
        now["F_new_covariance"]["covariance_nMgy2"],rtol=1e-6,atol=1e-8)
    for limit in ("45","50"):
        p,q=(s["G_new_gls"][limit] for s in (before,now))
        np.testing.assert_allclose(p["parameters"],q["parameters"],rtol=1e-6,atol=1e-7)
    return DISTRIBUTED_REPORT_SHA


def run_injection_suite(stage,frames,scenes,psfs,frozen,settings,geometry,
                        anchor,ann,records,baseline_prepared,baseline_cov,
                        baseline_fits,initial,bounds):
    """12 single-band injections; no extra noise and no independent trials."""
    from lsbpipe.photometry.pixel_injection import inject_native_sersic
    ids=[(f.native_input_sha256,f.native_grid_fingerprint) for f in frames]
    main=np.exp(baseline_fits["50"]["parameters"]).reshape(2,3)
    stage.update(protocol="SINGLE_BAND_DIFFERENTIAL_ON_REAL_COADD",
        noise_realizations=0,independent_trials=False,geometry_refitted=False,
        compact_sources_refitted=False,upstream_sky_loss_tested=False,
        covariance_calibrated=False,science_adopted=False,
        normalization="target fraction of baseline observed support via adjoint operator; actual pixel truth used",
        profiles={"main_body":main[:,1:],"extended":[35.,.8],"very_extended":[50.,1.]},
        fractions=[.15,.30],trials=[])
    for i,b in enumerate("gr"):
        for name,scale,n in (("main_body",*main[i,1:]),("extended",35.,.8),
                             ("very_extended",50.,1.)):
            for fraction in (.15,.30):
                trial=dict(band=b,shape=name,fraction=fraction,status="RUNNING")
                stage["trials"].append(trial)
                print("Injection",b,name,fraction,flush=True)
                try:
                    prior=records[i]
                    target=float(prior["observed_flux_nMgy"].sum())*fraction
                    unit=prior["operator"]@sersic_intensity(prior["radial_nodes_arcsec"],1.,scale,n)
                    amp=target/float(unit.sum())
                    if not np.isfinite(amp) or amp<=0:
                        raise ValueError("Nonpositive injection normalization")
                    inj=inject_native_sersic(frames[i],psfs[i],psf_identity=ids[i],
                        geometry=geometry,anchor_icrs=anchor,profile=(amp,scale,n),
                        max_work_pixels=2_000_000)
                    children=list(frames)
                    children[i]=inj.frame
                    child_ids=[(f.native_input_sha256,f.native_grid_fingerprint) for f in children]
                    compact=[c[0] for c in frozen]
                    c=compact[i]
                    compact[i]=NativeCorrection(c.kind,children[i].native_grid_fingerprint,
                        children[i].native_input_sha256,"Frozen parent correction "+c.sha256,c.values)
                    trial.update(injection=inj.metadata,target_support_nMgy=target)
                    prep=prepare_scene_candidates(children,scenes,halo_settings=settings,
                        compact_sources=compact,psfs=psfs,psf_identities=child_ids)
                    trial["sky_halo"]={}
                    for j,f in enumerate(children):
                        h,h0=prep.halo_fits[j],baseline_prepared.halo_fits[j]
                        for role in ("far","near","holdout","far_control","far_validation"):
                            np.testing.assert_array_equal(h[role],h0[role])
                        trial["sky_halo"][f.band]=dict(
                            sky_coefficients=h["sky_coefficients"],halo_amplitude=h["amplitude"],
                            sky_change=h["sky_coefficients"]-h0["sky_coefficients"],
                            halo_change=h["amplitude"]-h0["amplitude"],holdout_rmse=h["holdout_rmse"])
                    common=common_native_validity(children,prep.proposed_scenes)
                    rec=tuple(prepare_native_annuli(f,s,geometry,corrections=c,psf=p,
                        psf_input_sha256=f.native_input_sha256,psf_grid_id=f.native_grid_fingerprint,
                        common_valid=common,**ann) for f,s,c,p in
                        zip(children,prep.proposed_scenes,prep.corrections,psfs))
                    trial["bands"]={}
                    for j,f in enumerate(children):
                        signal=inj.signal_nMgy_per_pixel if j==i else np.zeros(f.shape)
                        trial["bands"][f.band]=differential_ring_response(records[j],rec[j],signal)
                    trial["actual_support_fraction"]=trial["bands"][b]["truth_support_nMgy"]/float(prior["observed_flux_nMgy"].sum())
                    cov=native_scene_block_covariance(children,rec,prep.halo_fits,
                        length_arcsec=15.,mix=.5,minimum_control_tiles=12,clip_sigma=3.)
                    if cov["noise_role_policy"]!=baseline_cov["noise_role_policy"]:
                        raise ValueError("Noise allocation policy changed")
                    np.testing.assert_array_equal(cov["matched_far_control_tiles"],
                                                  baseline_cov["matched_far_control_tiles"])
                    C=cov["covariance"]
                    trial["covariance"]=dict(matrix_nMgy2=C,
                        min_eigenvalue=float(np.linalg.eigvalsh(C)[0]),
                        condition=float(np.linalg.cond(C)),
                        control_statistics=cov["control_statistics"],noise_split=cov["noise_split"],
                        n_matched_far_controls=cov["n_matched_far_controls"],
                        external_validation=cov["external_validation"])
                    if trial["covariance"]["min_eigenvalue"]<=0:
                        raise ValueError("Conditional covariance not positive definite")
                    trial["fits"]={}
                    for limit in (45,50):
                        row={}
                        trial["fits"][str(limit)]=row
                        try:
                            tr=(np.arange(1,11)*5<=limit)&(np.arange(10)>0)
                            te=np.arange(1,11)*5>limit
                            fit=fit_native_covariance_sersic(rec,cov,train_rings=tr,test_rings=te,
                                initial=initial,bounds=bounds)
                            row.update({k:fit[k] for k in ("success","boundary","chi2","dof",
                                "parameters","conditional_parameter_covariance","model_extrapolations","holdout")})
                            if (not fit["success"] or fit["boundary"] or
                                    fit["conditional_parameter_covariance"] is None or
                                    (te.any() and fit["holdout"] is None)):
                                raise ValueError("GLS or predictive gate failed")
                            row["model_total_change_nMgy"]={
                                f.band:fit["model_extrapolations"][f.band]["model_total"]-
                                baseline_fits[str(limit)]["model_extrapolations"][f.band]["model_total"]
                                for f in children}
                            row["injected_band_model_total_differential_fractional_bias"]=(
                                row["model_total_change_nMgy"][b]/inj.metadata["intrinsic_model_total_nMgy"]-1.)
                            row["status"]="CONDITIONAL"
                        except Exception as exc:
                            row.update(status="BLOCKED",reason=str(exc),traceback=traceback.format_exc())
                    trial["status"]="CONDITIONAL" if all(
                        r["status"]=="CONDITIONAL" for r in trial["fits"].values()) else "BLOCKED"
                except Exception as exc:
                    trial.update(status="BLOCKED",reason=str(exc),traceback=traceback.format_exc())
    stage["n_trials"]=len(stage["trials"])
    stage["n_completed"]=sum(t["status"]=="CONDITIONAL" for t in stage["trials"])
    stage["status"]="CONDITIONAL" if stage["n_completed"]==12 else "BLOCKED"




def export_full_brick_mask_review(stage, reference_report, image_path, pre,
                                wref, t, geo, safe, valid, source_clean, ivars, records):
    """Render actual native FITS pixels for manual review; never approve a mask."""
    from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
    raw=reference_report.read_bytes()
    digest=hashlib.sha256(raw).hexdigest()
    if digest!="627f43f83c027c38c6d38ae0c10916ba5c563aca0f4c627f459d330dae5ab093":
        raise ValueError("Exhaustive reference report SHA-256 mismatch")
    original=json.loads(raw)
    old=dict(original["stages"]["J_full_brick_inventory"])
    fine=old.pop("integer_translation_inventory")
    if serialize(stage)!=old or not original["complete"]:
        raise ValueError("Coarse inventory or mask identity differs from exhaustive reference")
    if (fine["status"]!="MEASURED" or fine["full_scale_gate"]!="MASK_REVIEW_REQUIRED"
            or fine["review_origins_xy"]!=[[1463,1766]]
            or fine["best_position"]["origin_xy"]!=[1463,1766]):
        raise ValueError("Unexpected review shortlist")
    x,y=fine["review_origins_xy"][0]
    h,w=t.shape; sl=np.s_[y:y+h,x:x+w]
    support=(t>=0)&safe[sl]
    if not np.all(geo[sl][t>=0]):
        raise ValueError("Review geometry changed")
    n=np.bincount(t[t>=0],minlength=10)
    count=np.bincount(t[support],minlength=10)
    ref=fine["best_position"]
    np.testing.assert_array_equal(count,ref["ring_counts"])
    frac=count/n
    variance=np.array([np.bincount(t[support],weights=1/iv[sl][support].astype(float),
                                    minlength=10) for iv in ivars])
    ratio=variance/(np.array([r["formal_diagonal_variance_nMgy2"] for r in records])*frac**2)
    np.testing.assert_allclose(variance,ref["formal_variances_nMgy2"],rtol=1e-12,atol=1e-14)
    np.testing.assert_allclose(ratio,ref["normalized_formal_variance_ratio"],rtol=1e-12,atol=1e-14)
    if not (np.all(frac>=.9) and np.all((ratio>=.5)&(ratio<=2))):
        raise ValueError("Review placement no longer meets the original gate")
    pad=192
    x0=max(0,x-pad); y0=max(0,y-pad)
    x1=min(safe.shape[1],x+w+pad); y1=min(safe.shape[0],y+h+pad)
    crop=np.s_[y0:y1,x0:x1]
    labels=np.full((y1-y0,x1-x0),-1,dtype=t.dtype)
    cs=np.s_[y-y0:y-y0+h,x-x0:x-x0+w]
    labels[cs]=t
    measured=labels>=0
    kept=measured&safe[crop]
    footprint=measured
    center=wref.pixel_to_world(x+(w-1)/2,y+(h-1)/2).icrs
    review=stage["mask_review"]={"status":"RUNNING",
        "reference_exhaustive_sha256":digest,"origin_xy":[x,y],
        "window_xyxy":[x0,y0,x1,y1],"bbox_center_icrs":[float(center.ra.deg),float(center.dec.deg)],
        "ring_counts":count,"ring_retention":frac,
        "formal_variances_nMgy2":variance,"normalized_formal_variance_ratio":ratio,
        "support_sha256":native_boolean_mask_sha256(support),
        "source_mask_reviewed_outside_window":False,"flux_measured":False,
        "covariance_calibrated":False,"science_adopted":False,
        "display_only":True}
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        from matplotlib.colors import ListedColormap, BoundaryNorm
        from matplotlib.patches import Patch
        fig,ax=plt.subplots(2,3,figsize=(16,10),constrained_layout=True)
        extent=(x0-.5,x1-.5,y0-.5,y1-.5)
        def outline(a):
            a.contour(footprint.astype(float),levels=[.5],colors=["#ffb000"],
                      linewidths=.55,origin="lower",extent=extent)
        for i,band in enumerate("gr"):
            image,wcs,_=read_window(pre["files"][band+"_image"]["path"],(x0,y0,x1,y1),kind="image")
            if max_wcs_difference(wcs,wref.slice((slice(y0,y1),slice(x0,x1))),image.shape)>1e-5:
                raise ValueError("Review image WCS mismatch")
            v=image[safe[crop]]
            median=float(np.median(v)); mad=float(1.4826*np.median(np.abs(v-median)))
            if not np.isfinite(mad) or mad<=0:
                raise ValueError("Invalid display stretch")
            review[band+"_display_median_mad_nMgy_per_pixel"]=[median,mad]
            for a,lo,hi,label in ((ax[i,0],-2,20,"wide"),
                                  (ax[i,1],-2,3,"deep")):
                a.imshow(image,origin="lower",extent=extent,cmap="gray",
                         vmin=median+lo*mad,vmax=median+hi*mad,interpolation="nearest")
                outline(a)
                a.set_title(f"{band} raw FITS — {label} stretch ({lo}, {hi}) MAD")
        # Diagnostic classes are derived from the exact combined eligibility mask.
        codes=np.where(~geo[crop],1,np.where(~valid[crop],2,
                  np.where(~source_clean[crop],3,np.where(~safe[crop],4,0))))
        colors=["#f4f4f4","#808080","#6b53a3","#c25542","#e0a72f"]
        ax[0,2].imshow(codes,origin="lower",extent=extent,
                      cmap=ListedColormap(colors),norm=BoundaryNorm(np.arange(-.5,5.5),5),
                      interpolation="nearest")
        outline(ax[0,2])
        ax[0,2].set_title("Combined mask (same gate as inventory)")
        ax[0,2].legend(handles=[Patch(facecolor=c,label=l) for c,l in zip(colors,
                      ("eligible","geometry veto","native quality/NEXP","catalogue source","other veto"))],
                      loc="lower left",fontsize=7,framealpha=.9)
        # Plot kept rings and lost pixels, not measured flux.
        display=np.where(kept,labels+2,np.where(measured,1,0))
        ax[1,2].imshow(display,origin="lower",extent=extent,interpolation="nearest",
                       cmap=ListedColormap(["#eeeeee","#202020"]+list(plt.get_cmap("tab10").colors)),
                       norm=BoundaryNorm(np.arange(-.5,12.5),12))
        ax[1,2].set_title("Translated target support: retained rings / black lost")
        for a in ax.flat:
            a.set_xlabel("native x (0-based)"); a.set_ylabel("native y (0-based)")
            a.set_aspect("equal")
        fig.suptitle("NGC2146sat: full-brick control mask review — NOT APPROVED")
        try:
            with image_path.open("xb") as stream:
                fig.savefig(stream,format="png",dpi=170)
        finally:
            plt.close(fig)
        review.update(status="REVIEW_REQUIRED",image_path=str(image_path),
                      image_sha256=hashlib.sha256(image_path.read_bytes()).hexdigest())
    except Exception as exc:
        review.update(status="BLOCKED",reason=str(exc))
        raise


def run_full_brick_inventory(stage, pre, manifest, records, frames, scenes, *, inventory_report=None, review_exhaustive_report=None, review_image=None):
    """Read verified full original brick; enumerate preliminary mask-only controls."""
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from lsbpipe.survey import LEGACY_BITS, maskbits_to_uint
    from lsbpipe.photometry.aperture_transfer import (
        historical_source_clean, inventory_full_scale, HISTORICAL_SOURCE_SCRIPT_SHA)
    from lsbpipe.photometry.native_annular_diagnostic import numeric_sha256
    from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

    stage.update(status="RUNNING",scope="FULL_ORIGINAL_BRICK_CATALOGUE_SCREEN_ONLY",
                 source_script_sha256=HISTORICAL_SOURCE_SCRIPT_SHA,
                 source_mask_reviewed_outside_window=False,science_adopted=False,
                 covariance_calibrated=False,flux_measured=False,
                 stride_pixels=32,buffer_pixels=16,minimum_ring_retention=.9,
                 formal_variance_ratio_limits=[.5,2.],nexp_required=1,
                 galaxy_guard_arcsec=130.,star_guard_arcsec=130.,all_edge_guard_arcsec=25.)
    shape=(3600,3600); window=(0,0,3600,3600)
    ox,oy,x1,y1=manifest["window_xyxy"]
    sl=np.s_[oy:y1,ox:x1]
    bits,wref,_=read_window(pre["files"]["maskbits"]["path"],window,kind="maskbits")
    scale=manifest["pixel_scale_arcsec"]
    # All layers must agree with the verified original cutout and each other.
    if max_wcs_difference(wref.slice((slice(oy,y1),slice(ox,x1))),
                          frames[0].wcs,frames[0].shape)>1e-5:
        raise ValueError("Full brick WCS does not close to archived cutout")
    bitmask=sum(1<<LEGACY_BITS[k] for k in
                ("NPRIMARY","SATUR_G","SATUR_R","ALLMASK_G","ALLMASK_R"))
    native_bits=maskbits_to_uint(bits)
    for frame in frames:
        np.testing.assert_array_equal(native_bits[sl],frame.maskbits)
    valid=(native_bits&bitmask)==0
    del native_bits
    del bits
    ivars=[]
    ring=np.asarray(records[0]["ring_index"])
    np.testing.assert_array_equal(ring,records[1]["ring_index"])
    for b,f,rec in zip("gr",frames,records):
        arrays={}
        for kind in ("image","invvar","nexp"):
            arr,w,_=read_window(pre["files"][b+"_"+kind]["path"],window,kind=kind)
            if max_wcs_difference(w,wref,shape)>1e-5:
                raise ValueError("Full brick WCS mismatch: "+b+" "+kind)
            target={"image":f.image_nMgy,"invvar":f.invvar_nMgy2,"nexp":f.nexp}[kind]
            if not np.array_equal(arr[sl],target,equal_nan=True):
                raise ValueError("Full brick data does not close to verified cutout: "+b+" "+kind)
            arrays[kind]=arr
        valid &= np.isfinite(arrays["image"]) & np.isfinite(arrays["invvar"]) & (
            arrays["invvar"]>0) & (arrays["nexp"]==1)
        if not np.all(arrays["nexp"][sl][ring>=0]==1):
            raise ValueError("Target NEXP differs from fixed single-exposure-count policy")
        ivars.append(arrays["invvar"])
        yy,xx=np.nonzero(ring>=0)
        rv=np.bincount(ring[yy,xx],weights=1/arrays["invvar"][sl][yy,xx].astype(float),minlength=10)
        np.testing.assert_allclose(rv,rec["formal_diagonal_variance_nMgy2"],rtol=1e-10,atol=1e-12)
        del arrays
    with fits.open(pre["files"]["tractor"]["path"],memmap=False) as hd:
        if len(hd)<2 or not isinstance(hd[1],fits.BinTableHDU):
            raise ValueError("Expected verified Tractor binary table in HDU1")
        cat=np.array(hd[1].data)
    names={k.lower():k for k in cat.dtype.names}
    if not {"ra","dec","bx","by"}<=set(names):
        raise ValueError("Tractor coordinate columns missing")
    sky=SkyCoord(np.asarray(cat[names["ra"]],float)*u.deg,
                 np.asarray(cat[names["dec"]],float)*u.deg,frame="icrs")
    if not np.isfinite(sky.ra.deg).all() or not np.isfinite(sky.dec.deg).all():
        raise ValueError("Nonfinite Tractor sky coordinates")
    cx,cy=wref.world_to_pixel(sky)
    discrepancy=np.hypot(cx-np.asarray(cat[names["bx"]],float),cy-np.asarray(cat[names["by"]],float))
    if not np.isfinite(discrepancy).all() or np.max(discrepancy)>1.:
        raise ValueError("Tractor native position mismatch exceeds one pixel")
    source_clean,radii=historical_source_clean(cat,shape,pixel_scale=scale)
    stage.update(tractor_rows=len(cat),tractor_max_wcs_offset_pixels=float(discrepancy.max()),
                 source_radius_range_arcsec=[float(radii.min()),float(radii.max())],
                 source_clean_pixels=int(source_clean.sum()),
                 source_clean_sha256=native_boolean_mask_sha256(source_clean),
                 native_nexp_mask_pixels=int(valid.sum()))
    # Strict old 130 arcsec target guard, not a relaxation of the newer 90
    # arcsec fit guard; apply 25 arcsec to all four native brick edges.
    star=frames[0].wcs.pixel_to_world(*manifest["source_xy"]).icrs
    galaxy=SkyCoord(*manifest["anchor_icrs"],unit=u.deg,frame="icrs")
    geo=np.zeros(shape,dtype=bool)
    margin=int(np.ceil(25/scale))
    for y in range(0,shape[0],128):
        yy,xx=np.mgrid[y:min(y+128,shape[0]),:shape[1]]
        sky=wref.pixel_to_world(xx,yy).icrs
        geo[y:y+len(yy)]=(star.separation(sky).arcsec>=130)&(galaxy.separation(sky).arcsec>=130)&(
            xx>=margin)&(xx<shape[1]-margin)&(yy>=margin)&(yy<shape[0]-margin)
    safe=valid&source_clean&geo
    # Preserve the reviewed-window vetoes in addition to catalogue masking.
    inside=common_native_validity(frames,scenes).copy()
    for s in scenes:
        for layer in s.layers:
            if layer.kind in (LayerKind.TARGET_PROTECT,LayerKind.BACKGROUND_EXCLUDE):
                inside &= ~layer.data
    safe[sl]&=inside
    yy,xx=np.nonzero(ring>=0)
    t=ring[yy.min():yy.max()+1,xx.min():xx.max()+1]
    stage.update(template_sha256=numeric_sha256(t),
                 target_bbox_full_xyxy=[int(ox+xx.min()),int(oy+yy.min()),int(ox+xx.max()+1),int(oy+yy.max()+1)],
                 target_ring_counts=np.bincount(t[t>=0],minlength=10),
                 eligible_sky_pixel_count=int(safe.sum()),
                 eligible_sky_sha256=native_boolean_mask_sha256(safe),
                 geometry_sha256=native_boolean_mask_sha256(geo))
    print("Enumerating strict full-brick 50 arcsec control placements...",flush=True)
    result=inventory_full_scale(t,geo,safe,ivars,
                [r["formal_diagonal_variance_nMgy2"] for r in records])
    stage.update(result,status="MEASURED",
                 full_scale_gate=("MASK_REVIEW_REQUIRED" if result["n_coverage_and_ivar_eligible"]
                                  else "INSUFFICIENT_FULL_SCALE_CONTROLS"),
                 coverage_calibration_claimed=False)
    if review_exhaustive_report is not None:
        export_full_brick_mask_review(stage,review_exhaustive_report,review_image,pre,
                                     wref,t,geo,safe,valid,source_clean,ivars,records)
    if inventory_report is not None:
        from lsbpipe.photometry.aperture_transfer import exhaustive_full_scale
        raw=inventory_report.read_bytes()
        digest=hashlib.sha256(raw).hexdigest()
        if digest!="7af9b969678456331c303ccdb7c6a946a161d6d4dd58c35b78628f37148b5d06":
            raise ValueError("Full-brick inventory report SHA-256 mismatch")
        old=json.loads(raw)["stages"]["J_full_brick_inventory"]
        # Preserve the previous 32-pixel experiment; check masks, all direct
        # counts, IVAR values and provenance before refining only the grid.
        if serialize(stage)!=old:
            raise ValueError("Reconstructed coarse full-brick inventory differs from reference")
        fine={"status":"RUNNING","stride_pixels":1,
              "reference_inventory_sha256":digest,
              "same_masks_and_gate":True,"flux_measured":False,
              "covariance_calibrated":False,"science_adopted":False}
        stage["integer_translation_inventory"]=fine
        print("Searching all integer translations with FFT integer count closure...",flush=True)
        try:
            exact=exhaustive_full_scale(t,geo,safe,ivars,
                [r["formal_diagonal_variance_nMgy2"] for r in records],result)
            fine.update(exact,status="MEASURED",
                        full_scale_gate=("MASK_REVIEW_REQUIRED" if exact["n_coverage_and_ivar_eligible"]
                                         else "INSUFFICIENT_FULL_SCALE_CONTROLS"))
        except Exception as exc:
            fine.update(status="BLOCKED",reason=str(exc))
            raise


def run_structural_comparison(stage, records, cov, initial, bounds, baseline):
    """Predeclared model hypotheses on identical observed support and C."""
    stage.update(status="RUNNING",covariance_calibrated=False,science_adopted=False,
                 comparison="CONDITIONAL_GLS_SAME_SUPPORT",
                 outer_scale_convention="SERSIC_SCALE_RADIUS_NOT_EXPONENTIAL_EFOLDING",
                 outer_scales_arcsec=[35.,50.,70.],outer_index=1.,
                 calibrated_model_significance=False,models={})
    specs=[("sersic",{}),("gaussian",{"fixed_index":.5}),
           ("exponential",{"fixed_index":1.})]+[
           (f"sersic_plus_exp_{int(scale)}",{"outer_scale_arcsec":scale})
           for scale in (35.,50.,70.)]
    for limit in (45,50):
        rows=stage["models"][str(limit)]={}
        tr=(np.arange(1,11)*5<=limit)&(np.arange(10)>0)
        te=np.arange(1,11)*5>limit
        data=np.concatenate([r["observed_flux_nMgy"] for r in records])
        for name,kwargs in specs:
            try:
                fit=fit_native_covariance_sersic(records,cov,train_rings=tr,test_rings=te,
                         initial=initial,bounds=bounds,**kwargs)
                row={k:fit[k] for k in ("success","boundary","rank","chi2","dof","parameters",
                    "prediction","conditional_parameter_covariance","model_extrapolations","holdout",
                    "record_sha256","covariance_sha256")}
                row.update(hypothesis=kwargs,n_parameters=len(fit["parameters"]),
                           residual_nMgy=(data-fit["prediction"]).reshape(2,10),
                           raw_holdout_residual_nMgy=(data-fit["prediction"])[np.tile(te,2)])
                for key in ("parameter_order","outer_amplitude_unit_nMgy_per_pixel"):
                    if key in fit:
                        row[key]=fit[key]
                rows[name]=row
                if name=="sersic":
                    prior=baseline[str(limit)]
                    np.testing.assert_allclose(fit["parameters"],prior["parameters"],rtol=1e-10,atol=1e-12)
                    np.testing.assert_allclose(fit["chi2"],prior["chi2"],rtol=1e-10,atol=1e-12)
                if not fit["success"]:
                    row["fit_status"]="FAILED"
                elif fit["boundary"] or fit["conditional_parameter_covariance"] is None:
                    row["fit_status"]="BOUNDARY_OR_RANK_LIMIT"
                else:
                    row["fit_status"]="INTERIOR_CONDITIONAL"
            except Exception as exc:
                if name=="sersic":
                    raise
                rows[name]={"fit_status":"BLOCKED","reason":str(exc),"hypothesis":kwargs}
        for name,row in rows.items():
            if row.get("success"):
                row["delta_chi2_sersic_minus_model"]=rows["sersic"]["chi2"]-row["chi2"]
    stage["status"]="CONDITIONAL"
    stage["all_models_executed"]=all(r.get("success") for rows in stage["models"].values() for r in rows.values())


def run_z_feasibility(stage, root, manifest, pre, frames, records, archived, *, review_report=None, review_image=None, rescue_report=None):
    """Check new z data against the exact current g/r support, without flux adoption."""
    from lsbpipe.photometry.native_annular_diagnostic import numeric_sha256
    from lsbpipe.survey import LEGACY_BITS, maskbits_to_uint
    stage.update(status="RUNNING",scope="Z_COVERAGE_AND_FORMAL_IVAR_ONLY",
                 science_adopted=False,covariance_calibrated=False,
                 flux_measured=False,files={})
    ring=np.asarray(records[0]["ring_index"])
    np.testing.assert_array_equal(ring,records[1]["ring_index"])
    use=ring>=0
    n=np.bincount(ring[use],minlength=10)
    if n.sum()!=69928 or np.any(n<=0):
        raise ValueError("Unexpected current target support")
    base=root/"dr11/north/coadd/096/0965p780"
    arrays={}
    for kind in ("image","invvar","nexp"):
        path=base/f"legacysurvey-0965p780-{kind}-z.fits.fz"
        h=hashlib.sha256()
        with path.open("rb") as stream:
            for block in iter(lambda:stream.read(1024*1024),b""):
                h.update(block)
        img,wcs,unit=read_window(path,manifest["window_xyxy"],kind=kind)
        diff=max_wcs_difference(wcs,frames[0].wcs,ring.shape)
        if img.shape!=ring.shape or not np.isfinite(diff) or diff>1e-5:
            raise ValueError("z grid does not match verified g/r: "+kind)
        stage["files"][kind]=dict(path=str(path),sha256=h.hexdigest(),
            bytes=path.stat().st_size,BUNIT=unit,wcs_max_separation_arcsec=diff,
            identity="LOCALLY_HASHED_NOT_HISTORICALLY_VERIFIED")
        arrays[kind]=img
    frame=NativeBandFrame(arrays["image"],arrays["invvar"],arrays["nexp"],
        frames[0].maskbits,frames[0].wcs,release="dr11",region="north",
        brick="0965p780",band="z",source_evidence={
            "local_sha256":{k:r["sha256"] for k,r in stage["files"].items()}})
    bits=maskbits_to_uint(frame.maskbits)
    failures={"nonfinite_image":~np.isfinite(arrays["image"]),
              "bad_ivar":~np.isfinite(arrays["invvar"])|(arrays["invvar"]<=0),
              "no_exposure":~np.isfinite(arrays["nexp"])|(arrays["nexp"]<=0)}
    for name in ("NPRIMARY","SATUR_Z","ALLMASK_Z","BRIGHT","MEDIUM","BAILOUT"):
        failures[name]=(bits & (1<<LEGACY_BITS[name]))!=0
    valid=frame.valid & ~failures["no_exposure"] & ~failures["NPRIMARY"]
    matched=use & valid
    kept=np.bincount(ring[matched],minlength=10)
    frac=kept/n
    exp=arrays["nexp"]
    def census(mask):
        v,c=np.unique(exp[mask&np.isfinite(exp)],return_counts=True)
        return {str(float(i)):int(j) for i,j in zip(v,c)}
    common_sky=np.asarray(archived["g_sky_safe"],bool)&np.asarray(archived["r_sky_safe"],bool)
    # Existing g/r veto is a conservative preliminary screen, not a z sky fit.
    sky=frames[0].wcs.pixel_to_world(*manifest["source_xy"]).icrs
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    galaxy=SkyCoord(*manifest["anchor_icrs"],unit=u.deg,frame="icrs")
    y,x=np.indices(ring.shape)
    world=frame.wcs.pixel_to_world(x,y).icrs
    far=common_sky & valid & (sky.separation(world).arcsec>=130) & (
        galaxy.separation(world).arcsec>=90) & (
        x<ring.shape[1]-25/manifest["pixel_scale_arcsec"])
    stage.update(status="MEASURED",target_ring_counts=n,
        grz_candidate_ring_counts=kept,ring_retention=frac,
        total_retention=float(kept.sum()/n.sum()),
        candidate_support_sha256=numeric_sha256(np.where(matched,ring,-1)),
        gr_reference_support_sha256=numeric_sha256(ring),
        z_native_input_sha256=frame.native_input_sha256,
        target_nexp_census=census(use),matched_nexp_census=census(matched),
        per_ring_nexp_census=[census(use&(ring==i)) for i in range(10)],
        target_flag_counts={k:np.bincount(ring[use&v],minlength=10)
                            for k,v in failures.items()},
        z_formal_ring_variances_nMgy2=np.bincount(ring[matched],
            weights=1/arrays["invvar"][matched].astype(float),minlength=10),
        far_candidate_pixels=int(far.sum()),far_candidate_nexp_census=census(far),
        minimum_ring_gate=.9,
        coverage_gate="GEOMETRY_REVIEW_REQUIRED" if np.all(frac>=.9)
                      else "INSUFFICIENT_MATCHED_SUPPORT",
        z_psf_reviewed=False,z_compact_model_reviewed=False,
        z_sky_halo_reviewed=False,
        note="Existing g/r support only; no z correction, no model fill, no colors.")
    if review_report is not None:
        raw=review_report.read_bytes()
        if hashlib.sha256(raw).hexdigest()!="3faefd855ba113bcbe0e192bd89afca4a92d880e9042116915375da9a3d2a423":
            raise ValueError("z feasibility reference digest mismatch")
        old=json.loads(raw)
        if not old["complete"] or serialize(stage)!=old["stages"]["L_z_feasibility"]:
            raise ValueError("Reconstructed z feasibility differs from verified reference")
        run_z_review(stage,root,manifest,pre,frame,ring,matched,far,frames,review_image)

    if rescue_report is not None:
        raw=rescue_report.read_bytes()
        if hashlib.sha256(raw).hexdigest()!="4192d4ef878b52f989f83e9f8782cdf2dcb98f504890e279011e49dc81b46f2a":
            raise ValueError("z review reference digest mismatch")
        old=json.loads(raw)
        old_l=dict(old["stages"]["L_z_feasibility"])
        review=old_l.pop("z_review")
        if not old["complete"] or serialize(stage)!=old_l:
            raise ValueError("z coverage changed since reviewed experiment")
        run_z_psf_rescue(stage,root,manifest,pre,frame,review)


def run_z_psf_rescue(stage,root,manifest,pre,frame,review):
    """One alternative PSF model; full-brick candidate inventory, no flux fit."""
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
    from lsbpipe.photometry.psf_empirical import (
        PSF0Config,PSF0QualityError,build_empirical_coadd_psf)
    from lsbpipe.photometry.contracts import NativeBandFrame
    from lsbpipe.survey import LEGACY_BITS,maskbits_to_uint
    out=stage["z_psf_rescue"]={"status":"RUNNING",
        "reference_review_sha256":"4192d4ef878b52f989f83e9f8782cdf2dcb98f504890e279011e49dc81b46f2a",
        "science_adopted":False,"covariance_calibrated":False,
        "flux_measured":False,"psf_wings_validated":False,
        "spatial_transfer_validated":False,
        "model_selection_holdouts_previously_examined":True}
    anchor=tuple(manifest["anchor_icrs"])
    gal=SkyCoord(*anchor,unit=u.deg,frame="icrs")
    star=frame.wcs.pixel_to_world(*manifest["source_xy"]).icrs
    scale=manifest["pixel_scale_arcsec"]
    hashes={k:r["sha256"] for k,r in stage["files"].items()}
    hashes["maskbits"]=pre["files"]["maskbits"]["actual_sha256"]
    evidence={"local_hashes":hashes,
              "hash_provenance":"LOCAL_SHA256_NOT_REMOTE_AUTHENTICITY"}
    def matcher_for(f):
        m=read_native_tractor_gaia(root,release="dr11",region="north",
            brick="0965p780",frame=f,include_nonprimary=True)
        if m.source_sha256!=pre["files"]["tractor"]["actual_sha256"]:
            raise ValueError("Tractor reference changed")
        return m
    # Reproduce the previous NEXP=2 stellar training frame exactly.
    yy,xx=np.indices(frame.shape)
    world=frame.wcs.pixel_to_world(xx,yy).icrs
    geom=(star.separation(world).arcsec>=130)&(gal.separation(world).arcsec>=90)&(
        xx<frame.shape[1]-25/scale)
    del world,xx,yy
    child=NativeBandFrame(frame.image_nMgy,frame.invvar_nMgy2,frame.nexp,
        frame.maskbits,frame.wcs,release="dr11",region="north",brick="0965p780",
        band="z",extra_exclusion=~(geom&(frame.nexp==2)),source_evidence=evidence)
    prior=review["psf_attempts"]["2"]
    if child.native_input_sha256!=prior["training_frame_sha256"]:
        raise ValueError("NEXP=2 stellar input differs from prior experiment")
    cfg=PSF0Config(**dict(prior["diagnostics"]["psf_recipe"],
        excluded_training_star_ids=tuple(prior["diagnostics"]["psf_recipe"]["excluded_training_star_ids"]),
        reconstruction="moffat_m1"))
    entry=out["moffat_nexp2"]={"status":"RUNNING","recipe":"M1 only; no hyperparameter search"}
    def cohort(rows):
        return sorted((str(s["star_id"]),str(s["gaia_source_id"])) for s in rows)
    def compare(r):
        return all(cohort(r[k])==cohort(prior["diagnostics"][k])
                   for k in ("training","holdout"))
    print("Testing Moffat M1 on original NEXP=2 selection",flush=True)
    try:
        psf=build_empirical_coadd_psf(child,target_icrs_deg=anchor,
            target_protection_arcsec=90.,config=cfg,catalog_matcher=matcher_for(child),
            extended_research_qa=False)
        result=psf.report()
        same=compare(result)
        entry.update(status="EXPERIMENTAL_CORE_ONLY" if same else "UNMATCHED_COHORT",
            same_star_identities_and_roles=same,report=result,kernel=psf.kernel)
    except PSF0QualityError as exc:
        entry.update(status="QUALITY_BLOCKED",reason=str(exc),diagnostics=exc.diagnostics)
        if all(k in exc.diagnostics for k in ("training","holdout")):
            entry["same_star_identities_and_roles"]=compare(exc.diagnostics)
    except (ValueError,RuntimeError) as exc:
        entry.update(status="BLOCKED",reason=str(exc))
    del child,geom
    # Whole original brick inventory. Do not fit a global PSF or equate NEXP
    # with exposure identity. Check catalogue-centred cutout geometry only.
    print("Inventorying full native z brick (no PSF fit)",flush=True)
    arrays={};wref=None
    for kind in ("image","invvar","nexp","maskbits"):
        path=Path(stage["files"][kind]["path"] if kind!="maskbits"
                  else pre["files"]["maskbits"]["path"])
        arr,w,unit=read_window(path,(0,0,3600,3600),kind=kind)
        if wref is None:
            wref=w
        if max_wcs_difference(w,wref,arr.shape)>1e-5:
            raise ValueError("Full z brick WCS mismatch")
        x0,y0,x1,y1=manifest["window_xyxy"]
        original={"image":frame.image_nMgy,"invvar":frame.invvar_nMgy2,
                  "nexp":frame.nexp,"maskbits":frame.maskbits}[kind]
        if not np.array_equal(arr[y0:y1,x0:x1],original,equal_nan=True):
            raise ValueError("Full brick does not reproduce verified z window: "+kind)
        arrays[kind]=arr
    if max_wcs_difference(wref.slice((slice(y0,y1),slice(x0,x1))),frame.wcs,
                          frame.shape)>1e-5:
        raise ValueError("Full brick does not reproduce verified z WCS")
    full=NativeBandFrame(arrays["image"],arrays["invvar"],arrays["nexp"],
        arrays["maskbits"],wref,release="dr11",region="north",brick="0965p780",band="z",
        source_evidence=evidence)
    del arrays
    m=matcher_for(full)
    valid=full.valid & ((maskbits_to_uint(full.maskbits)&(1<<LEGACY_BITS["NPRIMARY"]))==0)
    exp=full.nexp
    h=cfg.cutout_size_pix//2
    margin=(h+1)*np.sqrt(2)*scale
    seeds=[]
    for i,row in enumerate(m.rows):
        if row["ref_cat"]!="G3" or row["type"]!="PSF":
            continue
        x,y=map(float,m.pixel_positions[i])
        ix,iy=int(np.rint(x)),int(np.rint(y))
        if not(h<=ix<3600-h and h<=iy<3600-h):
            continue
        n=float(exp[iy,ix])
        if n not in (1.,2.):
            continue
        c=SkyCoord(row["ra_deg"],row["dec_deg"],unit=u.deg,frame="icrs")
        dg=float(c.separation(gal).arcsec);ds=float(c.separation(star).arcsec)
        geometry=bool(dg>=90+margin and ds>=130+margin and
            min(ix-h,iy-h,3599-ix-h,3599-iy-h)>=25/scale)
        sl=np.s_[iy-h:iy+h+1,ix-h:ix+h+1]
        uniform=bool(np.all(valid[sl]&(exp[sl]==n)))
        identity,failure,trace=m.match(x,y,band="z",
            neighbor_search_radius_pix=32.,require_gaia=True,return_audit=True)
        seeds.append(dict(objid=row["objid"],gaia_source_id=row["ref_id"],
            native_xy=[x,y],nexp=int(n),galaxy_distance_arcsec=dg,
            star_distance_arcsec=ds,geometry_safe=geometry,
            uniform_valid_cutout=uniform,catalogue_accepted=identity is not None,
            failure=failure,diagonal_snr=trace["tractor_band_snr_diagonal_only"],
            inside_previous_window=bool(x0<=x<x1 and y0<=y<y1)))
    out["full_brick_inventory"]={"status":"INVENTORY_ONLY","seeds":seeds,
        "geometry_policy":"25 arcsec all native edges; 90 galaxy and 130 star guards plus cutout margin",
        "cutout_size_pix":cfg.cutout_size_pix,"per_nexp":{}}
    for n in (1,2):
        rows=[r for r in seeds if r["nexp"]==n]
        good=[r for r in rows if r["geometry_safe"] and r["uniform_valid_cutout"]
              and r["catalogue_accepted"]]
        out["full_brick_inventory"]["per_nexp"][str(n)]=dict(
            n_catalogue_seeds=len(rows),n_strict_uniform_candidates=len(good),
            n_outside_previous_window=sum(not r["inside_previous_window"] for r in good),
            nearest_candidate_arcsec=min((r["galaxy_distance_arcsec"] for r in good),default=None))
    out.update(status="REVIEW_REQUIRED",
        note="No science adoption. NEXP counts are not exposure identities; full-brick candidates need native image and local exposure review. M1 uses previously inspected holdouts, not a fresh validation.")


def run_z_review(stage,root,manifest,pre,frame,ring,matched,far,frames,image_path):
    """Visual evidence and conservative native core-PSF attempts by NEXP stratum."""
    from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
    from lsbpipe.photometry.psf_empirical import (
        PSF0Config, PSF0QualityError, build_empirical_coadd_psf)
    from lsbpipe.photometry.contracts import NativeBandFrame
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    from matplotlib.colors import ListedColormap, BoundaryNorm

    review=stage["z_review"]={"status":"RUNNING",
        "reference_feasibility_sha256":"3faefd855ba113bcbe0e192bd89afca4a92d880e9042116915375da9a3d2a423",
        "primary_aperture_arcsec":25,"sensitivity_aperture_arcsec":30,
        "flux_measured":False,"science_adopted":False,"covariance_calibrated":False,
        "psf_spatial_representativity_validated":False,"psf_wings_validated":False,
        "psf_attempts":{}}
    matcher=read_native_tractor_gaia(root,release="dr11",region="north",
        brick="0965p780",frame=frame,include_nonprimary=True)
    if matcher.source_sha256!=pre["files"]["tractor"]["actual_sha256"]:
        raise ValueError("Tractor evidence changed")
    ny,nx=frame.shape
    ox,oy,_,_=manifest["window_xyxy"]
    exp=frame.nexp
    cfg=PSF0Config(guessed_fwhm_pix=4.5,star_catalog_policy="gaia_strict")
    review["core_recipe_guess"]="4.5 native px heuristic from CCD metadata range; not measured"
    # The existing photometric far mask excludes catalogued stars themselves.
    # For PSF training use only geometric guards, not the sky-source veto.
    yy,xx=np.indices(frame.shape)
    world=frame.wcs.pixel_to_world(xx,yy).icrs
    star=frame.wcs.pixel_to_world(*manifest["source_xy"]).icrs
    gal=SkyCoord(*manifest["anchor_icrs"],unit=u.deg,frame="icrs")
    geom=(star.separation(world).arcsec>=130)&(gal.separation(world).arcsec>=90)&(
        xx<nx-25/manifest["pixel_scale_arcsec"])
    del world,xx,yy
    seeds=[]
    for i,row in enumerate(matcher.rows):
        x,y=map(float,matcher.pixel_positions[i])
        ix,iy=int(np.rint(x)),int(np.rint(y))
        h=cfg.cutout_size_pix//2
        if not(h<=ix<nx-h and h<=iy<ny-h):
            continue
        if row["ref_cat"]!="G3" or row["type"]!="PSF":
            continue
        identity,failure,trace=matcher.match(x,y,band="z",
            neighbor_search_radius_pix=min(50.,cfg.min_neighbor_separation_pix),
            require_gaia=True,return_audit=True)
        sl=np.s_[iy-h:iy+h+1,ix-h:ix+h+1]
        n=float(exp[iy,ix])
        if n not in (1.,2.):
            continue
        uniform=bool(np.all(geom[sl]&frame.valid[sl]&(exp[sl]==n)))
        seeds.append(dict(objid=row["objid"],x=x,y=y,nexp=int(n),
            catalogue_accepted=identity is not None,
            failure=failure,uniform_valid_cutout=uniform,
            diagonal_snr=trace["tractor_band_snr_diagonal_only"]))
    review["catalogue_seed_inventory"]=seeds
    # These are separate diagnostic fits, not interchangeable PSFs. NEXP
    # cannot establish the actual contributing exposure ID within a stratum.
    for n in (1,2):
        entry={"status":"RUNNING","nexp":n,
            "strict_catalogue_uniform_seed_count":sum(
                r["catalogue_accepted"] and r["uniform_valid_cutout"] and r["nexp"]==n
                for r in seeds)}
        review["psf_attempts"][str(n)]=entry
        extra=~(geom&(exp==n))
        hashes={k:r["sha256"] for k,r in stage["files"].items()}
        hashes["maskbits"]=pre["files"]["maskbits"]["actual_sha256"]
        child=NativeBandFrame(frame.image_nMgy,frame.invvar_nMgy2,exp,frame.maskbits,
            frame.wcs,release="dr11",region="north",brick="0965p780",band="z",
            extra_exclusion=extra,source_evidence={
                "local_hashes":hashes,"hash_provenance":"LOCAL_SHA256_NOT_REMOTE_AUTHENTICITY"})
        entry["training_frame_sha256"]=child.native_input_sha256
        print("Attempting z core PSF, NEXP=",n,flush=True)
        try:
            psf=build_empirical_coadd_psf(child,target_icrs_deg=tuple(manifest["anchor_icrs"]),
                target_protection_arcsec=90.,config=cfg,catalog_matcher=matcher,
                extended_research_qa=False)
            entry.update(status="EXPERIMENTAL_CORE_ONLY",report=psf.report(),kernel=psf.kernel)
        except PSF0QualityError as exc:
            entry.update(status="QUALITY_BLOCKED",reason=str(exc),diagnostics=exc.diagnostics)
        except (ValueError,RuntimeError) as exc:
            entry.update(status="BLOCKED",reason=str(exc))
    # Actual native FITS, with independently chosen display-only stretches.
    fig,ax=plt.subplots(2,3,figsize=(16,12),constrained_layout=True)
    extent=(ox-.5,ox+nx-.5,oy-.5,oy+ny-.5)
    def outline(a):
        for limit,c in ((25,"#ffb000"),(30,"#52c7e9"),(50,"#e16b5a")):
            a.contour(((ring>=0)&(ring<limit//5)).astype(float),
                levels=[.5],colors=[c],linewidths=.55,origin="lower",extent=extent)
    def raw(a,f,name,sample):
        v=f.image_nMgy[sample&f.valid]
        if len(v)<100:
            raise ValueError("Insufficient display stretch background")
        med=float(np.median(v)); mad=float(1.4826*np.median(np.abs(v-med)))
        if not np.isfinite(mad) or mad<=0:
            raise ValueError("Invalid display stretch")
        a.imshow(np.where(f.valid,f.image_nMgy,np.nan),origin="lower",extent=extent,
            cmap="gray",vmin=med-2*mad,vmax=med+4*mad,interpolation="nearest")
        outline(a);a.set_title(name+" (display only)")
    raw(ax[0,0],frames[0],"g raw",far)
    raw(ax[0,1],frames[1],"r raw",far)
    raw(ax[0,2],frame,"z raw",far)
    ax[1,0].imshow(np.where(frame.valid,exp,0),origin="lower",extent=extent,
        cmap=ListedColormap(["#333333","#a6bfcf","#426e95"]),
        norm=BoundaryNorm([-.5,.5,1.5,2.5],3),interpolation="nearest")
    outline(ax[1,0]);ax[1,0].set_title("Valid z NEXP (0/1/2)")
    sigma=np.full(frame.shape,np.nan)
    sigma[frame.valid]=1/np.sqrt(frame.invvar_nMgy2[frame.valid])
    v=sigma[frame.valid]
    im=ax[1,1].imshow(sigma,origin="lower",extent=extent,cmap="viridis",
        vmin=np.percentile(v,2),vmax=np.percentile(v,98),interpolation="nearest")
    fig.colorbar(im,ax=ax[1,1],label="formal sigma nMgy/pixel")
    outline(ax[1,1]);ax[1,1].set_title("z formal IVAR noise")
    codes=np.where(far,3,np.where((ring>=0)&~matched,1,np.where(matched,2,0)))
    ax[1,2].imshow(codes,origin="lower",extent=extent,
        cmap=ListedColormap(["#eeeeee","#ce765d","#6d94b7","#91b59b"]),
        norm=BoundaryNorm([-.5,.5,1.5,2.5,3.5],4),interpolation="nearest")
    for n,c in ((1,"#bb7a20"),(2,"#44378a")):
        rows=[r for r in seeds if r["nexp"]==n and r["catalogue_accepted"] and r["uniform_valid_cutout"]]
        ax[1,2].scatter([ox+r["x"] for r in rows],[oy+r["y"] for r in rows],
            s=12,facecolors="none",edgecolors=c,label=f"NEXP {n} seeds")
    ax[1,2].legend(loc="upper left",fontsize=7)
    outline(ax[1,2]);ax[1,2].set_title("Matched support blue / lost red / far sky green")
    for a in ax.flat:
        a.set_aspect("equal");a.set_xlabel("native x");a.set_ylabel("native y")
    fig.suptitle("NGC2146sat z review: 25 / 30 / 50 arcsec — NOT ADOPTED")
    try:
        with image_path.open("xb") as stream:
            fig.savefig(stream,format="png",dpi=160)
    finally:
        plt.close(fig)
    review.update(status="REVIEW_REQUIRED",image_path=str(image_path),
        image_sha256=hashlib.sha256(image_path.read_bytes()).hexdigest())


def run(args,report):
    stages=report["stages"]
    print("Checking original files and exact archived reference...",flush=True)
    report["original_preflight"]=pre=original_preflight(args.data_root)
    if not pre["all_original_bytes_match"]:
        raise ValueError("Original full-byte hashes failed")
    m,a=load_reference(args.reference)
    report["reference_sha256"]=REFERENCE_SHA
    report["reference_manifest"]=m
    ref=a["labels"]
    shape=ref.shape
    wref=WCS(fits.Header(m["wcs_header"])).celestial
    frames=[];psfs=[];frozen=[];band_checks={}
    stages["A_native_pixels"]={"status":"RUNNING","bands":band_checks}
    bits,bw,_=read_window(pre["files"]["maskbits"]["path"],m["window_xyxy"],kind="maskbits")
    for b in "gr":
        inputs={}
        checks={}
        for kind in ("image","invvar","nexp"):
            image,w,unit=read_window(pre["files"][b+"_"+kind]["path"],m["window_xyxy"],kind=kind)
            diff=max_wcs_difference(w,wref,shape)
            if image.shape!=shape or not np.isfinite(diff) or diff>1e-5:
                raise ValueError("Native WCS or shape mismatch: "+b+" "+kind)
            inputs[kind]=image
            checks[kind]={"wcs_max_separation_arcsec":diff,"BUNIT":unit}
            if kind=="image":
                iw=w
            if kind!="nexp":
                target=a[b+("_image" if kind=="image" else "_ivar")]
                checks[kind]["exact_archived_array_match"]=bool(np.array_equal(image,target,equal_nan=True))
                if not checks[kind]["exact_archived_array_match"]:
                    raise ValueError("Raw pixel array differs from archived cutout: "+b+" "+kind)
        if max_wcs_difference(bw,iw,shape)>1e-5:
            raise ValueError("MASKBITS WCS mismatch")
        f=NativeBandFrame(inputs["image"],inputs["invvar"],inputs["nexp"],bits,iw,
            release="dr11",region="north",brick="0965p780",band=b,
            source_evidence={"historical_reference_sha256":REFERENCE_SHA,
                "original_fits_sha256_local":{k:pre["files"][b+"_"+k]["actual_sha256"]
                    for k in ("image","invvar","nexp")}})
        p=PSFDescription("EMPIRICAL_KERNEL",a[b+"_psf"],{"source":"frozen historical PSF"})
        frames.append(f);psfs.append(p)
        cs=tuple(NativeCorrection(kind,f.native_grid_fingerprint,f.native_input_sha256,
            "frozen historical reference "+REFERENCE_SHA,a[b+"_"+key])
            for kind,key in (("compact_sources","compact"),("residual_sky","sky"),("stellar_halo","halo")))
        frozen.append(cs)
        checks["native_input_sha256"]=f.native_input_sha256
        checks["grid_id"]=f.native_grid_fingerprint
        checks["historical_ring_pixels_now_hard_invalid"]=int(np.count_nonzero((ref>0)&~f.valid))
        checks["historical_hard_mask_disagreement_pixels"]=int(np.count_nonzero(a[b+"_hard"]!=~f.valid))
        checks["nexp_on_historical_support"]={str(v):int(n) for v,n in
            zip(*np.unique(f.nexp[ref>0],return_counts=True))}
        band_checks[b]=checks
    stages["A_native_pixels"]["status"]="PASS"
    stages["A_native_pixels"]["original_fits_pixels_read"]=True

    print("Recomputing historical signed flux and PSF operator...",flush=True)
    stages["B_frozen_pixel_closure"]={"status":"RUNNING","bands":{}}
    # Historical footprint is exact. Crop only the computation of the
    # adjoint, padded by the largest finite kernel; no new measurement crop.
    yy,xx=np.nonzero(ref)
    pad=max(max(p.kernel.shape)//2 for p in psfs)
    sl=np.s_[yy.min()-pad:yy.max()+pad+1,xx.min()-pad:xx.max()+pad+1]
    masks=np.array([ref[sl]==j for j in range(1,11)])
    nodes=a["radial_nodes"]
    d=[];ops=[]
    for i,(f,p,cs) in enumerate(zip(frames,psfs,frozen)):
        b=f.band
        if np.any((ref>0)&~f.valid):
            raise ValueError("Historical support contains current hard-invalid pixels; no restoration")
        image=f.image_nMgy.copy()
        for c in cs:
            image-=c.values
        flux=ring_sums(image,ref)
        op=adjoint_annular_operator(a["radius"][sl],nodes,masks,p.kernel,
            grid_id=f.native_grid_fingerprint,mask_grid_id=f.native_grid_fingerprint)
        delta=flux-a["reference_flux"][10*i:10*(i+1)]
        opdiff=op-a["reference_ops_"+b]
        stages["B_frozen_pixel_closure"]["bands"][b]={
            "observed_flux_nMgy":flux,"flux_difference_nMgy":delta,
            "max_abs_flux_difference_nMgy":float(np.max(np.abs(delta))),
            "max_abs_operator_difference":float(np.max(np.abs(opdiff))),
            "raw_ring_flux_nMgy":ring_sums(f.image_nMgy,ref),
            "compact_ring_flux_nMgy":ring_sums(cs[0].values,ref),
            "sky_ring_flux_nMgy":ring_sums(cs[1].values,ref),
            "halo_ring_flux_nMgy":ring_sums(cs[2].values,ref)}
        np.testing.assert_allclose(flux,a["reference_flux"][10*i:10*(i+1)],atol=1e-8,rtol=0)
        np.testing.assert_allclose(op,a["reference_ops_"+b],atol=1e-7,rtol=0)
        d.append(flux);ops.append(op)
    initial,bounds=profile_parameters(a)
    pred=lambda z:np.concatenate([op@sersic_intensity(nodes,*v)
                 for op,v in zip(ops,np.exp(z).reshape(2,3))])
    fit=fit_conditional_gls(np.concatenate(d),a["reference_covariance"],pred,
        initial,bounds,train=np.tile(np.arange(10)>0,2))
    stages["B_frozen_pixel_closure"].update(status="PASS",chi2=fit["chi2"],dof=fit["dof"],
        physical_parameters=np.exp(fit["parameters"]),covariance="FROZEN_HISTORICAL_C")

    print("Measuring current WCS geometry with frozen corrections...",flush=True)
    stages["C_current_wcs_frozen_corrections"]={"status":"RUNNING"}
    g=np.array(m["geo"])
    g[[3,7]]=np.rad2deg(g[[3,7]])
    geometry=NestedEllipse(EllipseNode(*g[:4]),EllipseNode(*g[4:]),*m["transition_arcsec"])
    anchor=tuple(m["anchor_icrs"])
    y,x=np.indices(shape)
    sx,sy=m["source_xy"]
    core=np.hypot(x-sx,y-sy)*m["pixel_scale_arcsec"]<26.
    star=frames[0].wcs.pixel_to_world(sx,sy).icrs
    star_icrs=(float(star.ra.deg),float(star.dec.deg))
    # Same pre-core historical validity/ray exclusions and common sky-safe
    # veto, applied as explicit layers, not a fresh catalogue/source fit.
    scenes=[];frozen_scenes=[]
    for f in frames:
        grid=f.native_grid_fingerprint
        layer=MaskLayer("historical_precore_exclusions",LayerKind.MANUAL_EXCLUDE,
                        ~a["historical_fitok"],grid,f.band)
        veto=MaskLayer("historical_sky_veto",LayerKind.TARGET_PROTECT,
                       ~(a["g_sky_safe"]&a["r_sky_safe"]),grid,f.band)
        s=SceneState("NGC2146sat-pixel-replay",grid,f.band,shape,(layer,veto))
        scenes.append(s)
        frozen_scenes.append(s.with_layer(MaskLayer("historical_core26",LayerKind.STAR_CORE,
                                                       core,grid,f.band)))
    # 150 arcsec historical grid plus uniform extension over the full frame.
    # The added nodes do not affect the compact annular PSF footprint.
    radial_nodes=np.r_[nodes,np.arange(150.05,500.001,.05)]
    ann=dict(anchor_icrs=anchor,ring_edges=np.arange(0,51,5),radial_nodes=radial_nodes,
             n_sectors=8,ring_min=.7,cumulative_min=.7,sector_min=.5,retain_pixel_support=True)
    def measure(scenes,corrections):
        common=common_native_validity(frames,scenes)
        return tuple(prepare_native_annuli(f,s,geometry,corrections=c,psf=p,
            psf_input_sha256=f.native_input_sha256,psf_grid_id=f.native_grid_fingerprint,
            common_valid=common,**ann) for f,s,c,p in zip(frames,scenes,corrections,psfs))
    rec=measure(frozen_scenes,frozen)
    stages["C_current_wcs_frozen_corrections"].update(status="MEASURED",
        bands=summarize_records(rec,ref),historical_covariance_reused=False)

    print("Attempting new independent sky/halo and covariance...",flush=True)
    # One predeclared hypothesis: circular 90 arcsec galaxy guard (not the
    # historical elliptical guard), 130 arcsec far star guard, 60 degree
    # southern holdout and 10 degree buffer. No nominal galaxy subtraction.
    settings=[dict(star_icrs=star_icrs,galaxy_icrs=anchor,core_arcsec=26.,
        cutoff_arcsec=cut,power=0.,pivot_arcsec=30.,galaxy_guard_arcsec=90.,
        far_star_guard_arcsec=130.,rays=(),block_size=16,minimum_block_fraction=.7,
        holdout_pa_deg=180.,holdout_width_deg=60.,buffer_deg=10.,sky_degree=1)
        for cut in (70.,100.)]
    if args.calibration_macroblock_tiles is not None:
        if args.background_right_edge_arcsec != 25.:
            raise ValueError("This NGC2146sat distributed experiment requires the fixed 25 arcsec edge guard")
        for k in settings:
            k.update(calibration_macroblock_tiles=args.calibration_macroblock_tiles,
                     calibration_parity=args.calibration_parity)
    elif args.calibration_parity!=0:
        raise ValueError("Calibration parity requires macroblock allocation")
    stages["D_new_sky_halo"]={"status":"RUNNING","settings":settings,
        "nominal_galaxy_subtraction":False,"compact_source_model":"FROZEN_HISTORICAL"}
    # Enforce exact common support also in training: use shared hard
    # intersection without restoring any band-specific invalid pixel.
    common=common_native_validity(frames,scenes)
    scenes=[s.with_layer(MaskLayer("common_hard_intersection",LayerKind.MANUAL_EXCLUDE,
            ~common,f.native_grid_fingerprint,f.band)) for f,s in zip(frames,scenes)]
    # No default edge width. Only the explicitly requested, verified
    # right-brick boundary of this historical window is excluded.
    if args.background_right_edge_arcsec is not None:
        from lsbpipe.photometry.stellar_contamination import native_background_edge_layer
        width=args.background_right_edge_arcsec
        if not np.isfinite(width) or width<=0:
            raise ValueError("Explicit positive right-edge width required")
        margins=dict(left=0.,right=width/m["pixel_scale_arcsec"],bottom=0.,top=0.)
        before=common_native_validity(frames,scenes)
        scenes=[s.with_layer(native_background_edge_layer(f,full_shape=(3600,3600),
            window_xyxy=m["window_xyxy"],margins_pixels=margins,
            reason="NGC2146sat archived edge attribution; explicit diagnostic hypothesis"))
            for f,s in zip(frames,scenes)]
        np.testing.assert_array_equal(before,common_native_validity(frames,scenes))
        stages["D_new_sky_halo"]["background_right_edge_arcsec"]=width
        stages["D_new_sky_halo"]["background_margin_pixels"]=margins
        stages["D_new_sky_halo"]["photometric_support_unchanged_by_background_mask"]=True
    prepared=prepare_scene_candidates(frames,scenes,halo_settings=settings,
        compact_sources=[c[0] for c in frozen],psfs=psfs,
        psf_identities=[(f.native_input_sha256,f.native_grid_fingerprint) for f in frames])
    stages["D_new_sky_halo"].update(status="MEASURED",bands={
        f.band:{"sky_coefficients":h["sky_coefficients"],"halo_amplitude":h["amplitude"],
                "holdout_rmse":h["holdout_rmse"],"n_far":int(h["far"].sum()),
                "n_near":int(h["near"].sum()),"n_holdout":int(h["holdout"].sum()),
                "n_far_control":int(h["far_control"].sum()),
                "n_far_validation":int(h["far_validation"].sum()),
                "noise_role_policy":h["noise_role_policy"],
                "background_exclusions":h["background_exclusions"],
                "background_exclusion_policy":h["background_exclusion_policy"],
                "n_background_intersecting_complete_blocks":h["n_background_intersecting_complete_blocks"]}
        for f,h in zip(frames,prepared.halo_fits)})
    stages["E_new_annuli"]={"status":"RUNNING"}
    rec2=measure(prepared.proposed_scenes,prepared.corrections)
    if args.background_right_edge_arcsec is not None:
        for prior,current in zip(rec,rec2):
            np.testing.assert_array_equal(prior["ring_index"],current["ring_index"])
            np.testing.assert_array_equal(prior["formal_diagonal_variance_nMgy2"],current["formal_diagonal_variance_nMgy2"])
        stages["E_new_annuli"]["same_support_and_formal_variance_as_frozen_current_wcs"]=True
    stages["E_new_annuli"].update(status="MEASURED",bands=summarize_records(rec2,ref))
    stages["F_new_covariance"]={"status":"RUNNING","length_arcsec":15.,"mix":.5,
                                  "minimum_control_tiles":12,"clip_sigma":3.}
    cov=native_scene_block_covariance(frames,rec2,prepared.halo_fits,
        length_arcsec=15.,mix=.5,minimum_control_tiles=12,clip_sigma=3.)
    stages["F_new_covariance"].update(status="CONDITIONAL",covariance_nMgy2=cov["covariance"],
        n_matched_far_controls=cov["n_matched_far_controls"],
        control_statistics=cov["control_statistics"],noise_split=cov["noise_split"],
        noise_role_policy=cov["noise_role_policy"],external_validation=cov["external_validation"],
        historical_covariance_reused=False)
    stages["G_new_gls"]={"status":"RUNNING"}
    for limit in (45,50):
        tr=(np.arange(1,11)*5<=limit)&(np.arange(10)>0)
        te=(np.arange(1,11)*5>limit)
        fit=fit_native_covariance_sersic(rec2,cov,train_rings=tr,test_rings=te,
            initial=initial,bounds=bounds)
        stages["G_new_gls"][str(limit)]={k:fit[k] for k in
            ("success","boundary","chi2","dof","parameters","conditional_parameter_covariance",
             "model_extrapolations","holdout")}
        if not fit["success"] or fit["boundary"] or fit["conditional_parameter_covariance"] is None:
            raise ValueError("New fit not interior/full rank")
    stages["G_new_gls"]["status"]="CONDITIONAL"
    if args.sbf_pilot:
        from lsbpipe.photometry.sbf_diagnostic import run_pilot
        report["baseline_complete"]=True
        stage=stages["M_r_sbf_pilot"]={"status":"RUNNING"}
        stage["baseline_report_sha256"]=verify_distributed_baseline(args.baseline_report,report)
        run_pilot(stage,frames,rec2,prepared,geometry,anchor,stages["G_new_gls"],m)
        report["complete"]=stage["status"]=="CONDITIONAL"
    elif args.z_feasibility:
        report["baseline_complete"]=True
        stage=stages["L_z_feasibility"]={"status":"RUNNING"}
        stage["baseline_report_sha256"]=verify_distributed_baseline(args.baseline_report,report)
        run_z_feasibility(stage,args.data_root,m,pre,frames,rec2,a,
            review_report=args.z_feasibility_report,review_image=args.z_review_image,
            rescue_report=args.z_psf_rescue_report)
        report["complete"]=True
    elif args.structural_comparison:
        report["baseline_complete"]=True
        stage=stages["K_structural_comparison"]={"status":"RUNNING"}
        stage["baseline_report_sha256"]=verify_distributed_baseline(args.baseline_report,report)
        run_structural_comparison(stage,rec2,cov,initial,bounds,stages["G_new_gls"])
        report["complete"]=stage["all_models_executed"]
    elif args.full_brick_inventory:
        report["baseline_complete"]=True
        stage=stages["J_full_brick_inventory"]={"status":"RUNNING"}
        stage["baseline_report_sha256"]=verify_distributed_baseline(args.baseline_report,report)
        run_full_brick_inventory(stage,pre,m,rec2,frames,scenes,
                                 inventory_report=args.inventory_report,
                                 review_exhaustive_report=args.review_exhaustive_report,
                                 review_image=args.review_image)
        report["complete"]=True  # inventory completion, not scientific calibration
    elif args.aperture_transfer:
        from lsbpipe.photometry.aperture_transfer import run_transfer
        report["baseline_complete"]=True
        stage=stages["I_aperture_transfer"]={"status":"RUNNING"}
        stage["baseline_report_sha256"]=verify_distributed_baseline(args.baseline_report,report)
        run_transfer(stage,frames,scenes,psfs,frozen,settings,rec2)
        report["complete"]=stage["status"]=="CONDITIONAL"
    elif args.differential_injection:
        report["baseline_complete"]=True
        stage=stages["H_native_differential_injection"]={"status":"RUNNING"}
        stage["baseline_report_sha256"]=verify_distributed_baseline(args.baseline_report,report)
        run_injection_suite(stage,frames,scenes,psfs,frozen,settings,geometry,anchor,ann,
            rec2,prepared,cov,stages["G_new_gls"],initial,bounds)
        report["complete"]=stage["status"]=="CONDITIONAL"
    else:
        report["complete"]=True


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--reference",type=Path,required=True)
    p.add_argument("--data-root",type=Path,required=True)
    p.add_argument("--background-right-edge-arcsec",type=float,default=None,
        help="Explicit background-only right native brick exclusion; no default")
    p.add_argument("--calibration-macroblock-tiles",type=int,default=None,
        help="Opt-in distributed far calibration outside the validation sector; no default")
    p.add_argument("--calibration-parity",type=int,choices=(0,1),default=0)
    p.add_argument("--differential-injection",action="store_true",
        help="Run the fixed 12-trial native differential suite, retaining blocked trials")
    p.add_argument("--aperture-transfer",action="store_true",
        help="Evaluate translated control footprints within reviewed historical window")
    p.add_argument("--full-brick-inventory",action="store_true",
        help="Inventory strict catalogue-masked control positions; no new sky fits or flux")
    p.add_argument("--inventory-report",type=Path,
        help="Verified previous full-brick JSON; enables exhaustive integer translations")
    p.add_argument("--review-exhaustive-report",type=Path,
        help="Verified exhaustive inventory; render its frozen control placement")
    p.add_argument("--review-image",type=Path,
        help="New PNG path for native FITS mask review")
    p.add_argument("--z-psf-rescue-report",type=Path,
        help="Reviewed z JSON; test M1 and inventory full-brick stars without fitting flux")
    p.add_argument("--z-feasibility-report",type=Path)
    p.add_argument("--z-review-image",type=Path)
    p.add_argument("--sbf-pilot",action="store_true",
        help="Conditional r-band masked PSD and differential second-moment injections")
    p.add_argument("--z-feasibility",action="store_true",
        help="Check local z native support and IVAR against verified g/r; no new photometry")
    p.add_argument("--structural-comparison",action="store_true",
        help="Compare fixed-index and extended-template hypotheses under the frozen conditional C")
    p.add_argument("--baseline-report",type=Path,
        help="Verified distributed JSON; required for opt-in experiments")
    p.add_argument("--output",type=Path,required=True)
    args=p.parse_args()
    if args.z_psf_rescue_report is not None and (not args.z_feasibility or
            args.z_feasibility_report is not None or args.z_review_image is not None):
        p.error("z PSF rescue requires --z-feasibility and is separate from PNG review")
    if (args.z_feasibility_report is None)!=(args.z_review_image is None):
        p.error("z review requires both reference and new PNG path")
    if args.z_review_image is not None:
        if (not args.z_feasibility or args.z_review_image.exists() or
                args.z_review_image.suffix.lower()!=".png" or
                args.z_review_image.resolve()==args.output.resolve()):
            p.error("z review requires --z-feasibility and a distinct new PNG")
    if (args.review_exhaustive_report is None)!=(args.review_image is None):
        p.error("Review report and review image must be supplied together")
    if args.review_exhaustive_report is not None:
        if not args.full_brick_inventory or args.inventory_report is not None:
            p.error("Review requires full-brick inventory without rerunning exhaustive FFT")
        if args.review_image.suffix.lower()!=".png" or args.review_image.exists():
            p.error("Review image must be a new PNG path")
        if args.review_image.resolve()==args.output.resolve():
            p.error("Review PNG and JSON must use different paths")
    if args.inventory_report is not None and not args.full_brick_inventory:
        p.error("Inventory report requires --full-brick-inventory")
    if sum((args.differential_injection,args.aperture_transfer,args.full_brick_inventory,args.structural_comparison,args.z_feasibility,args.sbf_pilot))>1:
        p.error("Choose one experiment per report")
    if args.differential_injection or args.aperture_transfer or args.full_brick_inventory or args.structural_comparison or args.z_feasibility or args.sbf_pilot:
        if (args.baseline_report is None or args.background_right_edge_arcsec!=25.
                or args.calibration_macroblock_tiles!=8 or args.calibration_parity!=0):
            p.error("Experiment requires the verified baseline, edge25, macroblock8, parity0")
    elif args.baseline_report is not None:
        p.error("Baseline report is only used by the opt-in experiments")
    if args.output.exists():
        raise FileExistsError(args.output)
    report={"status":STATUS,"scope":("REAL_NATIVE_DIFFERENTIAL_INJECTION"
            if args.differential_injection else "REAL_NATIVE_APERTURE_TRANSFER" if args.aperture_transfer
            else "REAL_NATIVE_FULL_BRICK_INVENTORY" if args.full_brick_inventory
            else "REAL_NATIVE_R_SBF_PILOT" if args.sbf_pilot
            else "REAL_NATIVE_Z_FEASIBILITY" if args.z_feasibility
            else "REAL_NATIVE_STRUCTURAL_COMPARISON" if args.structural_comparison
            else "REAL_NATIVE_FITS_STAGED_COMPARISON"),
            "complete":False,"covariance_calibrated":False,"science_adopted":False,"stages":{}}
    try:
        run(args,report)
    except Exception as exc:
        report["blocked"]={"type":type(exc).__name__,"reason":str(exc),
            "traceback":traceback.format_exc()}
        for stage in report["stages"].values():
            if stage["status"]=="RUNNING":
                stage["status"]="BLOCKED"
    with args.output.open("x",encoding="utf-8") as f:
        json.dump(serialize(report),f,indent=2,allow_nan=False)
    print("WROTE",args.output,"complete:",report["complete"],flush=True)
    if "blocked" in report:
        print(report["blocked"]["reason"],flush=True)
    return 0 if report["complete"] else 2


if __name__=="__main__":
    raise SystemExit(main())
