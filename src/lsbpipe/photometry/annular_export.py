"""Portable, non-adopted annular diagnostics: signed CSV, JSON, NPZ and plots."""
from __future__ import annotations

import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np

from .native_annular_diagnostic import annular_record_sha256, numeric_sha256
from .uncertainty_budget import _covariance, STATUS


def _jsonable(obj):
    if isinstance(obj,np.ndarray):
        return _jsonable(obj.tolist())
    if isinstance(obj,np.generic):
        return _jsonable(obj.item())
    if isinstance(obj,dict):
        return {k:_jsonable(v) for k,v in obj.items()}
    if isinstance(obj,(list,tuple)):
        return [_jsonable(v) for v in obj]
    if isinstance(obj,float) and not np.isfinite(obj):
        return None
    return obj


def export_annular_diagnostic(path, records, covariance, fit, *, render=False,
                              publication_context=None):
    """Write a NEW archive for an exact joint fit and its measured support.

    No calibrated confidence intervals, reconstructed masked flux or physical
    outer component claims. Plots show signed valid-pixel flux; local pixel
    area is only an approximate projected area.
    """
    records=tuple(records)
    if any("synthetic_injection_parent_sha256" in r for r in records):
        raise ValueError("Synthetic injection records cannot be exported as observational diagnostics")
    if not records or fit.get("status")!=STATUS:
        raise ValueError("Expected a non-adopted diagnostic fit")
    if tuple(annular_record_sha256(r) for r in records)!=tuple(fit["record_sha256"]):
        raise ValueError("Fit and annular records do not match")
    if numeric_sha256(covariance)!=fit["covariance_sha256"]:
        raise ValueError("Fit and covariance do not match")
    bands=tuple(fit["band_order"])
    if len(bands)!=len(records):
        raise ValueError("Band order mismatch")
    n=len(records[0]["ring_edges_arcsec"])-1
    c=_covariance(covariance,len(bands)*n)
    prediction=np.asarray(fit["prediction"],dtype=float)
    if prediction.shape!=(len(c),) or not np.isfinite(prediction).all():
        raise ValueError("Invalid fit prediction")
    rows=[]
    arrays={"covariance_nMgy2":c,"prediction_nMgy":prediction,
            "train_rings":fit["train_rings"],"test_rings":fit["test_rings"]}
    for i,(b,r) in enumerate(zip(bands,records)):
        sl=slice(i*n,(i+1)*n)
        observed=r["observed_flux_nMgy"]
        counts=r["valid_pixel_count"]
        area=counts*r["pixel_area_arcsec2"]
        errors=np.sqrt(np.maximum(0,np.diag(c)[sl]))
        for j in range(n):
            rows.append({"band":b,"a_inner_arcsec":r["ring_edges_arcsec"][j],
                         "a_outer_arcsec":r["ring_edges_arcsec"][j+1],
                         "observed_nMgy":observed[j],"model_same_support_nMgy":prediction[sl][j],
                         "conditional_sigma_nMgy":errors[j],
                         "valid_pixels":counts[j],"local_valid_area_arcsec2":area[j],
                         "eligible":bool(r["coverage"]["eligible"][j]),
                         "ring_fraction_in_frame":r["coverage"]["ring_fraction"][j],
                         "worst_sector_fraction_in_frame":r["coverage"]["sector_fraction"][j].min(),
                         "train":bool(fit["train_rings"][j]),"test":bool(fit["test_rings"][j])})
        for name in ("operator","radial_nodes_arcsec","ring_edges_arcsec",
                     "observed_flux_nMgy","valid_pixel_count"):
            arrays[f"band{i}_{name}"]=r[name]
        if "full_aperture_operator" in r:
            arrays[f"band{i}_full_aperture_operator"]=r["full_aperture_operator"]
    csvbuf=io.StringIO()
    writer=csv.DictWriter(csvbuf,fieldnames=list(rows[0]))
    writer.writeheader()
    writer.writerows(rows)
    npbuf=io.BytesIO()
    np.savez_compressed(npbuf,**arrays)
    contents={"rings.csv":csvbuf.getvalue().encode("utf-8"),"arrays.npz":npbuf.getvalue()}
    fit_meta={k:v for k,v in fit.items() if k!="prediction"}
    contents["fit.json"]=json.dumps(_jsonable(fit_meta),indent=2,allow_nan=False).encode("utf-8")
    if "asymptotic_diagnostic" in fit:
        asym=fit["asymptotic_diagnostic"]
        if (asym.get("status")!=STATUS or tuple(asym["record_sha256"])!=tuple(fit["record_sha256"])
                or asym["covariance_sha256"]!=fit["covariance_sha256"]
                or asym.get("asymptotic_flux_adopted") is not False):
            raise ValueError("Asymptotic diagnostic provenance mismatch")
        contents["asymptotic.json"]=json.dumps(_jsonable(asym),indent=2,allow_nan=False).encode("utf-8")
    if render:
        # Optional matplotlib dependency, no GUI/backend or external inputs.
        from matplotlib.figure import Figure
        from matplotlib.backends.backend_agg import FigureCanvasAgg
        for kind in ("curve_of_growth","radial_intensity"):
            fig=Figure(figsize=(8,5),layout="constrained")
            FigureCanvasAgg(fig)
            ax=fig.add_subplot()
            for i,(b,r) in enumerate(zip(bands,records)):
                sl=slice(i*n,(i+1)*n)
                observed=r["observed_flux_nMgy"]
                model=prediction[sl]
                a=r["ring_edges_arcsec"][1:]
                block=c[sl,sl]
                if kind=="curve_of_growth":
                    l=np.tril(np.ones((n,n)))
                    observed=l@observed
                    model=l@model
                    sigma=np.sqrt(np.maximum(0,np.diag(l@block@l.T)))
                else:
                    area=r["valid_pixel_count"]*r["pixel_area_arcsec2"]
                    if np.any(area<=0):
                        raise ValueError("Missing measured area")
                    observed=observed/area
                    model=model/area
                    sigma=np.sqrt(np.maximum(0,np.diag(block)))/area
                good=r["coverage"]["eligible"]
                line=ax.errorbar(a[good],observed[good],yerr=sigma[good],
                                 fmt="o",label=f"{b}: observed eligible")
                color=line[0].get_color()
                ax.plot(a,model,color=color,linestyle="--",label=f"{b}: PSF model on same support")
                if np.any(~good):
                    ax.plot(a[~good],observed[~good],marker="x",linestyle="none",color=color,
                            label=f"{b}: outside coverage gate")
            ax.set_xlabel("Semimajor radius (arcsec)")
            ax.set_ylabel("Signed observed cumulative flux (nMgy)" if kind=="curve_of_growth"
                          else "Signed mean intensity (nMgy / arcsec²)")
            ax.set_title("Conditional diagnostic — not adopted")
            ax.legend(fontsize=8)
            for ext in ("png","svg"):
                buf=io.BytesIO()
                fig.savefig(buf,format=ext,dpi=160)
                contents[f"{kind}.{ext}"]=buf.getvalue()
            fig.clear()
    if publication_context is not None:
        from .publication_products import render_publication_products
        products=render_publication_products(records,covariance,fit,**dict(publication_context))
        if set(products)&set(contents):
            raise ValueError("Publication product name collision")
        contents.update(products)
    manifest={"status":STATUS,"schema":"desidera.annular-diagnostic/1",
              "six_figure_diagnostic":publication_context is not None,
              "band_order":bands,"record_sha256":fit["record_sha256"],
              "covariance_sha256":fit["covariance_sha256"],
              "covariance_source":fit["covariance_source"],
              "inputs":[{k:r[k] for k in ("dataset_id","grid_id","native_input_sha256",
                    "scene_revision","valid_sha256","psf_sha256","corrections",
                    "anchor_icrs","geometry","coverage_thresholds")} for r in records],
              "covariance_calibrated":False,"full_geometry_containment_verified":False,
              "model_total_kind":"UNTRUNCATED_MODEL_EXTRAPOLATION",
              "files_sha256":{name:hashlib.sha256(data).hexdigest() for name,data in contents.items()}}
    contents["manifest.json"]=json.dumps(_jsonable(manifest),indent=2,allow_nan=False).encode("utf-8")
    path=Path(path)
    with zipfile.ZipFile(path,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for name,data in contents.items():
            z.writestr(name,data)
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:
            raise IOError("Diagnostic archive failed CRC verification")
    return manifest


def _reviewed_scene_spatial_audit(inputs,result,array):
    """Signed native residual audit, not a new fit or independent validation.

    All target pixels are training pixels. Tiles are visualization sums
    on the native crop, with explicit counts (not interpolated images).
    Sector measurements use the fixed reviewed reference ellipse even
    for free geometry. No calibrated residual significance is claimed.
    """
    from scipy.signal import fftconvolve
    from scipy.spatial import ConvexHull,QhullError
    from .native_workflow import _joint_reference_coordinates,_joint_compact_template
    from .radial_models import sersic_intensity
    from .spatial_inference import native_hybrid_group_means
    if result["status"]!=STATUS:
        return dict(status="BLOCKED_SCENE_FIT",science_adopted=False,independent_validation=False)
    fit=result["fit"];recipe=result["recipe"];bands=inputs.band_order
    if recipe.get("joint_sky") is None or recipe["geometry_mode"]!="SHARED_FREE":
        raise ValueError("Spatial audit currently requires shared-free joint sky")
    if recipe["profile_outer"]:
        raise ValueError("Spatial audit requires unprofiled signed residuals")
    east,north,radius=_joint_reference_coordinates(inputs)
    support=inputs.common_support
    groups=result["grouping"];counts=groups["counts"]
    step=recipe["radial_step_arcsec"]
    node=np.asarray(fit["geometry_node"],float)
    x=east-node[0];y=north-node[1];pa=np.deg2rad(node[3])
    r=np.hypot(x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/node[2])
    nodes=np.arange(int(np.ceil(r.max()/step))+2)*step
    kernels={b:p.kernel for b,p in zip(bands,inputs.psfs)}
    compact_spec=recipe["compact_hypothesis"]
    compact=None if compact_spec["mode"]=="GALAXY_ONLY" else compact_spec
    templates,_,_=_joint_compact_template(inputs,compact,kernels)
    coeff=np.asarray(fit["sky_coefficients_nMgy_pix"])
    maps={key:{} for key in ("raw","galaxy","compact","sky","residual")}
    for j,b in enumerate(bands):
        maps["raw"][b]=inputs.frames[j].image_nMgy
        maps["galaxy"][b]=fftconvolve(np.interp(r,nodes,sersic_intensity(nodes,*fit["parameters"][j])),
                                      kernels[b],mode="same")
        maps["compact"][b]=np.zeros_like(r) if templates is None else templates[b]*fit["compact_flux_nMgy"][j]
        maps["sky"][b]=np.full_like(r,coeff[j,0])
        if coeff.shape[1]==3:
            maps["sky"][b]+=coeff[j,1]*east/100.+coeff[j,2]*north/100.
        maps["residual"][b]=maps["raw"][b]-maps["galaxy"][b]-maps["compact"][b]-maps["sky"][b]
    # Verify reconstructed pixel predictions against the actual fitted
    # group predictions; a visualization must not silently change the model.
    expected_means={
        "raw":result["raw_mean_nMgy_pix"],
        "galaxy":fit["target_galaxy_mean_nMgy_pix"],
        "compact":fit["target_compact_mean_nMgy_pix"],
        "sky":fit["target_sky_mean_nMgy_pix"],
        "residual":fit["target_residual_nMgy_pix"]}
    for key in maps:
        got=native_hybrid_group_means(groups,maps[key],band_order=bands,grid_id=inputs.grid_id)["mean"]
        expected=expected_means[key]
        np.testing.assert_allclose(got,expected,rtol=1e-10,atol=1e-12)
    g=inputs.reference_geometry;pa=np.deg2rad(g.pa_deg)
    x=east-g.east_arcsec;y=north-g.north_arcsec
    major=x*np.sin(pa)+y*np.cos(pa);minor=(x*np.cos(pa)-y*np.sin(pa))/g.q
    angle=np.mod(np.arctan2(minor,major),2*np.pi)
    sector=np.minimum((angle*8/(2*np.pi)).astype(int),7)
    edges=np.asarray(result["aperture_growth"]["edges_arcsec"])
    nr=len(edges)-1
    ring=np.searchsorted(edges,radius,side="right")-1
    keep=support&(radius<edges[-1])
    ix=8*ring[keep]+sector[keep]
    n=np.bincount(ix,minlength=8*nr).reshape(nr,8)
    array("spatial_sector_pixel_counts",n)
    sector_rows={}
    for key in maps:
        v=np.stack([np.bincount(ix,weights=maps[key][b][keep],minlength=8*nr).reshape(nr,8)
                    for b in bands],axis=-1)
        array("spatial_sector_"+key+"_nMgy",v)
        sector_rows[key]=v
    np.testing.assert_allclose(sector_rows["residual"],
        sector_rows["raw"]-sector_rows["galaxy"]-sector_rows["compact"]-sector_rows["sky"],
        rtol=1e-10,atol=1e-9)
    if result["aperture_total"] is not None and result["aperture_total"]["status"]==STATUS:
        t=result["aperture_total"]
        want=t["observed_diffuse_cumulative_nMgy"]-t["model_observed_support_cumulative_nMgy"]
        np.testing.assert_allclose(np.cumsum(sector_rows["residual"].sum(axis=1),axis=0),want,rtol=1e-10,atol=1e-9)
    # Native 8x8 tile maps, signed sums rather than smoothed residuals.
    # Zero-count cells carry zero flux and are explicitly invalid for means.
    tile=8;ny,nx=support.shape;ty=(ny+tile-1)//tile;tx=(nx+tile-1)//tile
    yy,xx=np.nonzero(support)
    idx=(yy//tile)*tx+xx//tile
    array("spatial_tile_pixel_counts",np.bincount(idx,minlength=ty*tx).reshape(ty,tx))
    for key in maps:
        v=np.stack([np.bincount(idx,weights=maps[key][b][support],minlength=ty*tx).reshape(ty,tx)
                    for b in bands],axis=-1)
        array("spatial_tile_"+key+"_nMgy",v)
        expected=(result["observed_raw_support_nMgy"] if key=="raw" else fit[
                    {"galaxy":"galaxy_support_nMgy","compact":"compact_support_nMgy",
                     "sky":"sky_support_nMgy","residual":"residual_signed_nMgy"}[key]])
        np.testing.assert_allclose(v.sum(axis=(0,1)),expected,rtol=1e-10,atol=1e-9)
    external=result["external_sky_operands"];qa={}
    target=np.column_stack((east[support],north[support]))
    omit=recipe["joint_sky"]["omit_quadrant"]
    for j,b in enumerate(bands):
        op=external[b];ext=fit["external"][b]
        data=np.asarray(op["data"]);quad=np.asarray(op["quadrant"]);E=np.asarray(op["design"])
        train=np.ones(len(data),bool) if omit is None else quad!=omit
        np.testing.assert_array_equal(ext["training_indices"],np.flatnonzero(train))
        np.testing.assert_array_equal(ext["test_indices"],np.flatnonzero(~train))
        residual=data-ext["galaxy_mean_nMgy_pix"]-ext["sky_mean_nMgy_pix"]
        np.testing.assert_allclose(residual,ext["residual_nMgy_pix"],rtol=1e-10,atol=1e-12)
        sig=np.sqrt(op["variance"]+recipe["coherent_floor_nMgy_pix"][j]**2)
        for key,value in (("observed",data),("galaxy",ext["galaxy_mean_nMgy_pix"]),
             ("sky",ext["sky_mean_nMgy_pix"]),("residual",residual),("formal_variance",op["variance"]),
             ("conditional_scale",sig),("quadrant",quad),("design",E),("training",train)):
            array("spatial_external_"+b+"_"+key,value)
        # Report fold hull separately. Do not change the frozen full-hull
        # fit gate, or pretend extrapolated folds are interpolation tests.
        try:
            hull=ConvexHull(E[train,1:]*100.)
            outside=np.zeros(len(target),bool)
            for eq in hull.equations:outside|=target@eq[:2]+eq[2]>1e-9
            outside_fraction=float(outside.mean())
        except QhullError:
            outside_fraction=None
        test=~train
        qa[b]=dict(n_train=int(train.sum()),n_test=int(test.sum()),
            train_hull_target_outside_fraction=outside_fraction,
            train_hull_contains_target=outside_fraction==0.,
            test_signed_mean_nMgy_pix=float(residual[test].mean()) if test.any() else None,
            test_mae_nMgy_pix=float(np.abs(residual[test]).mean()) if test.any() else None,
            test_conditional_standardized_rms=float(np.sqrt(np.mean((residual[test]/sig[test])**2))) if test.any() else None,
            test_formal_white_standardized_rms=float(np.sqrt(np.mean(residual[test]**2/op["variance"][test]))) if test.any() else None)
        score=result["score_response"];white=result["aperture_white_operands"]
        if score is not None and score["status"]=="CONDITIONAL_SCORE_RESPONSE":
            lo,hi=white["external_column_slices"][b]
            np.testing.assert_array_equal(white["training_eligible_rows"][lo:hi],train)
            np.testing.assert_array_equal(score["influence"][:,lo:hi][:,test],0.)
    return dict(status=STATUS,science_adopted=False,independent_validation=False,
                covariance_calibrated=False,all_target_pixels_training=True,
                sky_holdout_is_prediction_only=True,sky_omit_quadrant=omit,
                sky_fold_hull_is_diagnostic_not_fit_gate=True,external=qa,
                target_geometry="FIXED_REVIEWED_REFERENCE",
                ring_edges_arcsec=edges.tolist(),sector_edges_deg=list(range(0,361,45)),
                sector_angle_definition="atan2(minor/q,major) in fixed reference ellipse",
                tile_size_native_pixels=tile,tile_shape=[ty,tx],native_crop_shape=[ny,nx],
                tile_flux_kind="SIGNED_SUM_ON_OBSERVED_SUPPORT",zero_count_tiles_invalid_for_means=True,
                wcs_header=inputs.frames[0].wcs.to_header().tostring(sep="\n",endcard=False,padding=False),
                band_order=list(bands))


def build_reviewed_scene_diagnostic(inputs, result, *, expected_review_sha256,
                                    expected_recipe_sha256,spatial_audit=False):
    """Compact portable result of ONE reviewed native scene diagnostic.

    Input and recipe digests are caller-retained identities, not signed
    receipts. Validate selected result relationships before copying data.
    No rerun, science adoption, model selection or authenticated fit proof.
    Heavy native maps, adjoints and influence matrices are not exported.
    """
    from .native_workflow import ReviewedJointSceneInputs, _review_json_sha
    from .sky_masks import native_boolean_mask_sha256
    from .uncertainty_budget import _scaled_joint_covariance
    from collections.abc import Mapping
    if not isinstance(inputs,ReviewedJointSceneInputs) or not isinstance(result,Mapping):
        raise ValueError("Reviewed scene inputs and result required")
    inputs.require_review(expected_review_sha256)
    if type(spatial_audit) is not bool:
        raise ValueError("Explicit Boolean spatial audit flag required")
    evidence=inputs.evidence()
    recipe=result["recipe"]
    if (result["input_evidence"]!=evidence
            or recipe["input_review_sha256"]!=inputs.review_sha256
            or result["recipe_sha256"]!=expected_recipe_sha256
            or _review_json_sha(recipe)!=expected_recipe_sha256
            or recipe["schema"]!="desidera.reviewed-fixed-scene-recipe/1"):
        raise ValueError("Result input or recipe lineage differs")
    bands=inputs.band_order
    def diagnostic_only(obj):
        if any(obj.get(k,False) is not False for k in
                ("science_adopted","geometry_adopted","covariance_calibrated",
                 "independent_validation","masked_flux_reconstructed")):
            raise ValueError("Adopted or calibrated result cannot be exported here")
    diagnostic_only(result)
    fit=result["fit"];diagnostic_only(fit)
    if result["status"]!=fit["status"]:
        raise ValueError("Scene and fit status differ")
    accepted=fit["status"]==STATUS
    if (not accepted and any(result[k] is not None for k in
                 ("model_total_nMgy","compact_finite_flux_nMgy","fitted_geometry_node"))):
        raise ValueError("Blocked scene has exposed model values")
    grouping=result["grouping"];labels=np.asarray(grouping["groups"]);counts=np.asarray(grouping["counts"])
    support=inputs.common_support
    if (labels.shape!=support.shape or labels.dtype.kind!="i"
            or not np.array_equal(labels>=0,support)
            or np.any(labels[~support]!=-1)
            or np.any(labels[support]>=len(counts))
            or not np.array_equal(np.bincount(labels[support],minlength=len(counts)),counts)):
        raise ValueError("Result grouping differs from reviewed support")
    raw=np.asarray(result["observed_raw_support_nMgy"])
    measured=np.array([f.image_nMgy[support].sum(dtype=float) for f in inputs.frames])
    np.testing.assert_allclose(raw,measured,rtol=1e-10,atol=1e-9)
    stages={"scene":result["status"]}
    options={"aperture_growth":"aperture_growth","aperture_total":"model_correction",
             "aperture_white_operands":"white_operands_sha256",
             "score_response":"score_response_policy",
             "photometric_white_covariance":"photometric_covariance_policy"}
    aperture_recipe=recipe.get("aperture_growth",{})
    for key,flag in options.items():
        obj=result[key]
        requested=(key in recipe) if key=="aperture_growth" else flag in aperture_recipe
        if requested!=(obj is not None):
            raise ValueError("Requested result stage differs: "+key)
        if obj is not None:
            diagnostic_only(obj)
        stages[key]="NOT_REQUESTED" if obj is None else obj["status"]
    # A scene success is not a success of every requested downstream stage.
    complete=accepted and all(v in (STATUS,"NOT_REQUESTED","CONDITIONAL_SCORE_RESPONSE")
                              for v in stages.values())
    arrays={}
    def array(key,value):
        a=np.asarray(value)
        if a.dtype.kind not in "biuf" or not np.isfinite(a).all():
            raise ValueError("Nonfinite or nonnumeric diagnostic array: "+key)
        arrays[key]=a.copy()
    def select(obj,keys):
        return {k:obj[k] for k in keys if k in obj}
    summary=dict(schema="desidera.reviewed-scene-diagnostic/1",
                 status=STATUS if complete else "PARTIAL_DIAGNOSTIC_NOT_ADOPTED",
                 stage_status=stages,input_evidence=evidence,recipe=recipe,
                 recipe_sha256=expected_recipe_sha256,band_order=bands,
                 science_adopted=False,geometry_adopted=False,covariance_calibrated=False,
                 independent_validation=False,masked_flux_reconstructed=False,
                 original_fits_reverified=False,physical_psf_validated=False,
                 empirical_asymptote_verified=False,
                 uncertainty_kind="CONDITIONAL_WHITE_ONLY_NOT_CALIBRATED",
                 model_total_kind=result["model_total_kind"],
                 observed_raw_support_nMgy=raw,
                 sky_support_nMgy=result["sky_support_nMgy"],
                 observed_sky_corrected_support_nMgy=result["observed_sky_corrected_support_nMgy"],
                 group_count=len(counts),group_labels_sha256=numeric_sha256(labels),
                 fit=select(fit,("status","success","objective","nfev","scaled_condition",
                                 "scaled_raw_jacobian_rank","all_start_objectives",
                                 "active_or_near_bounds","compact_zero_boundary")))
    if accepted:
        np.testing.assert_allclose(result["model_total_nMgy"],fit["galaxy_total_nMgy"],rtol=0,atol=0)
        summary["fit"].update(select(fit,("parameters","galaxy_AB","galaxy_support_nMgy",
                        "compact_support_nMgy","residual_signed_nMgy","nuisance_support_nMgy",
                        "sky_coefficients_nMgy_pix")))
        summary.update(model_total_nMgy=result["model_total_nMgy"],
                       fitted_geometry_node=result["fitted_geometry_node"],
                       compact_finite_flux_nMgy=result["compact_finite_flux_nMgy"],
                       compact_observed_support_nMgy=result["compact_observed_support_nMgy"])
    else:
        summary.update(model_total_nMgy=None,fitted_geometry_node=None,
                       compact_finite_flux_nMgy=None,compact_observed_support_nMgy=None)
    ext=result["external_sky_qa"]
    if ext is not None:
        summary["external_sky_qa"]={b:select(ext[b],("requested_safe_sha256",
            "measured_support_sha256","n_requested_safe","n_measured","n_blocks",
            "full_target_hull","omitted_compact_abs_mass","response_entry_bound","piece_evidence")) for b in bands}
        if accepted:
            summary["external_sky_fit_qa"]={b:select(fit["external"][b],
                     ("n_train","n_test","train_mae","test_mae","train_rms","test_rms")) for b in bands}
    rows=[]
    g=result["aperture_growth"];t=result["aperture_total"];p=result["photometric_white_covariance"]
    white=result["aperture_white_operands"];score=result["score_response"]
    curve_values={}
    if g is not None:
        edges=np.asarray(g["edges_arcsec"])
        if (edges.tolist()!=aperture_recipe["edges_arcsec"]
                or g["support_sha256"]!=aperture_recipe["support_sha256"]):
            raise ValueError("Growth recipe lineage differs")
        # Verify the exact pixel-center support independently of result arrays.
        from .native_workflow import _joint_reference_coordinates
        _,_,radius=_joint_reference_coordinates(inputs)
        keep=support&(radius<edges[-1])
        if native_boolean_mask_sha256(keep)!=g["support_sha256"]:
            raise ValueError("Growth support digest differs")
        summary["aperture_growth"]=select(g,("kind","edges_arcsec","support_sha256","reference_geometry",
                    "ring_counts","geometric_ring_counts","ring_coverage","cumulative_coverage",
                    "fractional_pixel_weights","uncertainty_kind","nuisance_subtracted"))
        for key in ("raw_observed","sky_corrected_observed","conditional_diffuse_observed"):
            if g[key] is not None:
                curve_values[key]=np.asarray(g[key]["cumulative_flux_nMgy"])
                np.testing.assert_allclose(curve_values[key],np.cumsum(g[key]["ring_flux_nMgy"],axis=0))
        for j,b in enumerate(bands):
            array("raw_cumulative_covariance_"+b,g["formal_raw_cumulative_covariance_nMgy2"][b])
            for i,a in enumerate(edges[1:]):
                np.testing.assert_allclose(curve_values["raw_observed"][i,j],
                  inputs.frames[j].image_nMgy[keep&(radius<a)].sum(dtype=float),rtol=1e-10,atol=1e-9)
        if not accepted and "conditional_diffuse_observed" in curve_values:
            raise ValueError("Blocked scene has exposed diffuse aperture values")
        if t is not None:
            summary["aperture_total"]=select(t,("status","kind","total_kind","aperture_geometry",
                "analytic_enclosed_geometry","transfer_kind","model_geometry_node",
                "full_aperture_finite_psf_padding_verified"))
            if t["status"]==STATUS:
                if not accepted or t["aperture_support_sha256"]!=g["support_sha256"]:
                    raise ValueError("Total and aperture support differ")
                for key in ("conditional_hybrid_reference_aperture","conditional_hybrid_total","pure_model_total"):
                    curve_values[key]=np.asarray(t[key+"_nMgy"])
                for key in ("model_observed_support_cumulative_nMgy","model_full_reference_aperture_cumulative_nMgy",
                    "model_missing_cumulative_nMgy","intrinsic_enclosed_at_own_geometry_nMgy",
                    "intrinsic_outer_tail_at_own_geometry_nMgy","model_transfer_nMgy"):
                    array(key,t[key])
                np.testing.assert_allclose(curve_values["conditional_hybrid_total"],
                        curve_values["conditional_diffuse_observed"]+t["pure_model_total_nMgy"]-
                        t["model_observed_support_cumulative_nMgy"],rtol=1e-10,atol=1e-9)
    if white is not None:
        if white["operand_sha256"]!=aperture_recipe["white_operands_sha256"]:
            raise ValueError("White operand lineage differs")
        summary["white_operands"]=select(white,("status","operand_sha256","row_order","column_order",
                  "external_column_slices","joint_white_psd_verified","independent_pixels_and_bands_assumed"))
    if score is not None:
        summary["score_response"]=select(score,("status","kind","parameter_order","parameters_scaled",
              "geometry_reference_node","geometry_parameter_indices","sky_coefficient_units_nMgy_pix",
              "requested_steps","relative_hessian_step_change","max_scaled_newton_step","influence_sha256"))
        if score["status"]=="CONDITIONAL_SCORE_RESPONSE":
            if (white is None or score["white_operand_sha256"]!=white["operand_sha256"]
                    or numeric_sha256(score["influence"])!=score["influence_sha256"]):
                raise ValueError("Score influence lineage differs")
    sigma_by_curve={};mag_sigma={}
    if p is not None:
        summary["photometric_white_covariance"]=select(p,("status","kind","uncertainty_kind","upstream_status",
                "relative_derivative_step_change","flux_curve_slices","flux_order","parameter_order",
                "magnitude_color_order","correlated_noise_included","calibration_uncertainty_included",
                "model_family_uncertainty_included"))
        if p["status"]==STATUS:
            if (score is None or score["status"]!="CONDITIONAL_SCORE_RESPONSE"
                    or p["score_influence_sha256"]!=score["influence_sha256"]
                    or p["white_operand_sha256"]!=white["operand_sha256"]
                    or p["parameter_order"]!=score["parameter_order"]):
                raise ValueError("Photometric covariance lineage differs")
            if list(p["flux_curve_slices"])!=list(curve_values):
                raise ValueError("Photometric covariance curve order differs")
            n=0
            for key,v in curve_values.items():
                lo,hi=p["flux_curve_slices"][key]
                if (lo!=n or hi!=lo+v.size):
                    raise ValueError("Photometric covariance slice differs")
                np.testing.assert_array_equal(p["flux_nMgy"][lo:hi],v.ravel())
                n=hi
            C=_scaled_joint_covariance(p["joint_flux_parameter_covariance"])
            nf=len(p["flux_nMgy"]);np_=len(p["parameter_order"])
            if n!=nf or C.shape!=(nf+np_,nf+np_):
                raise ValueError("Joint covariance dimensions differ")
            np.testing.assert_array_equal(C[:nf,:nf],p["flux_covariance_nMgy2"])
            np.testing.assert_array_equal(C[nf:,nf:],p["parameter_covariance_scaled"])
            np.testing.assert_array_equal(C[:nf,nf:],p["flux_parameter_cross_covariance"])
            L=np.asarray(p["magnitude_color_jacobian"])
            mc=np.asarray(p["magnitude_color_covariance"])
            order=p["magnitude_color_order"]
            if L.shape!=(len(order),nf) or mc.shape!=(len(order),len(order)):
                raise ValueError("Magnitude/color covariance order differs")
            np.testing.assert_allclose(mc,L@C[:nf,:nf]@L.T,rtol=1e-10,atol=1e-12)
            np.testing.assert_allclose(p["magnitude_color_sigma"],np.sqrt(np.maximum(0.,np.diag(mc))))
            for key in ("flux_nMgy","flux_covariance_nMgy2","parameter_covariance_scaled",
                        "flux_parameter_cross_covariance","joint_flux_parameter_covariance",
                        "magnitude_color_values","magnitude_color_covariance","magnitude_color_sigma",
                        "magnitude_color_parameter_cross"):
                array(key,p[key])
            for key,(lo,hi) in p["flux_curve_slices"].items():
                sigma_by_curve[key]=np.sqrt(np.maximum(0.,np.diag(C)[lo:hi])).reshape(-1,2)
            for item,s in zip(order,p["magnitude_color_sigma"]):
                ix=(item["curve"],item["aperture_index"],item["quantity"])
                if ix in mag_sigma:raise ValueError("Duplicate magnitude/color index")
                mag_sigma[ix]=float(s)
    # Preserve signed flux even when no uncertainty or logarithm is defined.
    for key,value in curve_values.items():
        array("flux_"+key+"_nMgy",value)
        for i,row in enumerate(value.reshape(-1,2)):
            ix=None if key=="pure_model_total" else i
            entry=dict(curve=key,aperture_index=ix,
                semimajor_arcsec=None if ix is None else float(edges[i+1]),
                cumulative_coverage=None if ix is None else float(g["cumulative_coverage"][i]),
                g_nMgy=float(row[0]),r_nMgy=float(row[1]),
                g_AB=float(22.5-2.5*np.log10(row[0])) if row[0]>0 else None,
                r_AB=float(22.5-2.5*np.log10(row[1])) if row[1]>0 else None,
                gr=float(-2.5*np.log10(row[0]/row[1])) if np.all(row>0) else None,
                g_conditional_white_sigma_nMgy=None,r_conditional_white_sigma_nMgy=None,
                g_conditional_white_sigma_AB=mag_sigma.get((key,ix,"g_AB")),
                r_conditional_white_sigma_AB=mag_sigma.get((key,ix,"r_AB")),
                gr_conditional_white_sigma=mag_sigma.get((key,ix,"g-r")))
            if key in sigma_by_curve:
                entry.update(g_conditional_white_sigma_nMgy=float(sigma_by_curve[key][i,0]),
                             r_conditional_white_sigma_nMgy=float(sigma_by_curve[key][i,1]))
            rows.append(entry)
    if spatial_audit:
        if result["aperture_growth"] is None:
            raise ValueError("Spatial audit requires explicit aperture edges")
        summary["spatial_audit"]=_reviewed_scene_spatial_audit(inputs,result,array)
    # Canonical detached JSON snapshots; nonfinite optimizer diagnostics
    # become null, never invented zero. Numeric science arrays are finite.
    summary=_jsonable(summary)
    summary["array_sha256"]={k:numeric_sha256(v) for k,v in arrays.items()}
    summary["rows_sha256"]=_review_json_sha(rows)
    summary["product_sha256"]=_review_json_sha(summary)
    return dict(summary=summary,rows=rows,arrays=arrays)


def export_reviewed_scene_diagnostic(path,inputs,result,*,expected_review_sha256,
                                     expected_recipe_sha256,spatial_audit=False):
    """Write one NEW diagnostic ZIP; no replacement or extra directories."""
    product=build_reviewed_scene_diagnostic(inputs,result,
              expected_review_sha256=expected_review_sha256,
              expected_recipe_sha256=expected_recipe_sha256,spatial_audit=spatial_audit)
    summary=product["summary"]
    contents={"result.json":json.dumps(summary,indent=2,allow_nan=False).encode("utf-8")}
    rows=product["rows"]
    if rows:
        buf=io.StringIO()
        writer=csv.DictWriter(buf,fieldnames=list(rows[0]))
        writer.writeheader();writer.writerows(rows)
        contents["photometry.csv"]=buf.getvalue().encode("utf-8")
    if product["arrays"]:
        buf=io.BytesIO()
        np.savez_compressed(buf,**product["arrays"])
        contents["arrays.npz"]=buf.getvalue()
    manifest=dict(schema="desidera.reviewed-scene-archive/1",status=summary["status"],
        product_sha256=summary["product_sha256"],recipe_sha256=expected_recipe_sha256,
        input_review_sha256=expected_review_sha256,science_adopted=False,covariance_calibrated=False,
        files_sha256={k:hashlib.sha256(v).hexdigest() for k,v in contents.items()})
    contents["manifest.json"]=json.dumps(manifest,indent=2,allow_nan=False).encode("utf-8")
    with zipfile.ZipFile(Path(path),"x",compression=zipfile.ZIP_DEFLATED) as archive:
        for name,data in contents.items():archive.writestr(name,data)
    with zipfile.ZipFile(Path(path)) as archive:
        if archive.testzip() is not None:
            raise IOError("Scene diagnostic archive failed CRC")
        for name,digest in manifest["files_sha256"].items():
            if hashlib.sha256(archive.read(name)).hexdigest()!=digest:
                raise IOError("Scene diagnostic archive hash differs")
    return manifest
