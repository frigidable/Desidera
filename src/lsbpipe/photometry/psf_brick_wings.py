"""P20: same-native-brick stellar wings, blank-sky controls and spatial checks.

Read-only fit of a common *conditional* radial profile plus one local
sky nuisance offset per bright star. It is not a calibrated PSF tail,
a physical scattering kernel, or a science-adoption mechanism.
All pixel controls and both fixed identity splits stay within one brick.
"""
from __future__ import annotations

import math

import numpy as np
from scipy.optimize import least_squares

from lsbpipe.photometry.psf_wing_profile import (
    P16D_MIN_SKY_PIXELS, P16D_MIN_OCTANT_PIXELS,
    P16D_PROFILE_RINGS_FWHM, P18_SCHEMA,
    P17_SCHEMA, SKY_RING_A, SKY_RING_B,
    _p18_shape_mask, _p18_sky_to_pixel_matrix, _p16d_conditional_sky_plane,
)

SCHEMA = "desidera.psf0-same-brick-joint-wing-sky-spatial/2"
BRIGHT_TRAIN_RANKS = tuple(x for x in range(1, 17) if x % 4)
BRIGHT_RANK_HOLDOUT = (4, 8, 12, 16)
BLANK_SPACING_FACTOR = 2.
BLANK_MAX_PER_QUADRANT = 4
BLANK_MIN_CENTRAL_CATALOG_SEPARATION_FWHM = 3.
BLANK_MIN_BRIGHT_STAR_SEPARATION_FWHM = 40.
MIN_RADIAL_PIXELS = 100
MIN_RADIAL_OCTANTS = 4


def _med(values, *, absolute=False):
    clean = [abs(float(v)) if absolute else float(v)
             for v in values if v is not None and np.isfinite(v)]
    return float(np.median(clean)) if clean else None


def _quadrant(xy, shape):
    return int(xy[0] >= shape[1]/2.) + 2*int(xy[1] >= shape[0]/2.)



def _blank_pixel_lag_covariance(pixels, usable):
    """Robust local plane-detrended native coadd pixel-lag diagnostic.

    Estimates sample co-moments of neighboring original pixels after
    catalog masking and fixed 5-MAD clipping. Spatial sky structure,
    residual sources, resampling and pixel noise can all contribute:
    this is NOT yet a calibrated noise-only coadd covariance matrix.
    """
    arr=np.asarray(pixels,dtype=float)
    valid=np.asarray(usable,dtype=bool)&np.isfinite(arr)
    h,w=arr.shape
    if int(valid.sum())<500:
        return {"status":"INSUFFICIENT_MASKED_BLANK_PIXELS"}
    yy,xx=np.indices(arr.shape,dtype=float)
    dx=(xx-(w-1)/2.)/max(w,1)
    dy=(yy-(h-1)/2.)/max(h,1)
    center=float(np.median(arr[valid]))
    mad=float(np.median(np.abs(arr[valid]-center)))
    # Avoid declaring a perfectly flat deterministic synthetic image noisy.
    sigma=1.4826*mad
    if sigma>0:
        valid &= np.abs(arr-center) <= 5.*sigma
    if int(valid.sum())<500:
        return {"status":"INSUFFICIENT_CLIPPED_BLANK_PIXELS"}
    design=np.stack((np.ones(int(valid.sum())),dx[valid],
                     dy[valid]),axis=1)
    coeff=np.linalg.lstsq(design,arr[valid],rcond=None)[0]
    if not np.isfinite(coeff).all():
        return {"status":"DEGENERATE_BLANK_PLANE"}
    residual=arr-(coeff[0]+coeff[1]*dx+coeff[2]*dy)
    # Remove the clipped residual mean as usual for sample covariance;
    # include the zero-lag reference for a dimensionless correlation.
    residual=residual-float(np.mean(residual[valid]))
    v0=float(np.mean(residual[valid]**2))
    lags=[]
    for lx,ly in ((0,0),(1,0),(0,1),(2,0),(0,2),(1,1)):
        lhs=residual[:h-ly,:w-lx]
        rhs=residual[ly:,lx:]
        pairs=valid[:h-ly,:w-lx]&valid[ly:,lx:]
        n=int(pairs.sum())
        cov=float(np.mean(lhs[pairs]*rhs[pairs])) if n>=100 else None
        lags.append({
            "dx_native_pixels":lx,"dy_native_pixels":ly,
            "n_masked_native_pixel_pairs":n,
            "sample_lag_covariance_nMgy2_per_pixel2":cov,
            "lag_correlation_relative_to_zero":(
                float(cov/v0) if cov is not None and v0>0 else None),
        })
    return {
        "status":"PLANE_DETRENDED_NATIVE_LAG_SENSITIVITY_ONLY",
        "n_native_pixels_used":int(valid.sum()),
        "clip_fixed_mad_multiplier":5.,
        "zero_lag_sample_variance_nMgy2_per_pixel2":v0,
        "lag_samples":lags,
        "sky_structure_and_uncatalogued_sources_not_separated":True,
        "is_calibrated_noise_only_covariance":False,
    }


def _blank_annular_covariance(controls):
    """Paired six-bin false-wing scatter over fixed disjoint sky patches.

    Sample covariance of annular *median estimators* across locations,
    not per-native-pixel covariance and not an independent-exposure
    estimate. Require at least eight complete six-ring control patches.
    """
    profiles=[row["radial_residual_nMgy_per_pixel"]
              for row in controls if row.get("status") ==
              "BLANK_CONDITIONAL_PROFILE_ONLY" and all(
                  v is not None for v in row["radial_residual_nMgy_per_pixel"])]
    if len(profiles)<8:
        return {
            "status":"TOO_FEW_COMPLETE_BLANK_PATCHES_FOR_COVARIANCE",
            "n_complete_six_ring_controls":len(profiles),
            "matrix_nMgy2_per_pixel2":None,
            "not_calibrated_noise_only_covariance":True,
        }
    matrix=np.cov(np.asarray(profiles,dtype=float),rowvar=False,ddof=1)
    return {
        "status":"BLANK_ANNULAR_MEDIAN_SPATIAL_SAMPLE_COVARIANCE_ONLY",
        "n_complete_six_ring_controls":len(profiles),
        "matrix_nMgy2_per_pixel2":matrix.tolist(),
        "same_coadd_environment_residuals_included":True,
        "not_calibrated_noise_only_covariance":True,
    }


def _within_brick_blank_controls(frame, matcher, stars, fwhm,
                                 protected_mask):
    """Choose *only by catalog geometry* on a fixed, nonoverlap grid.

    Invalid sky/mask data is recorded without replacing that center.
    The grid, fixed quota and eligibility are independent of native
    image residuals. The same coadd couples controls and stars.
    """
    positions = np.asarray(matcher.pixel_positions, dtype=float)
    rows = matcher.rows
    bright = np.asarray([
        s["native_xy_pix"] for s in stars
        if s["catalog_rank"] <= 16], dtype=float)
    height, width = frame.shape
    half = int(math.ceil(SKY_RING_B[1]*fwhm))+1
    step = int(math.ceil(BLANK_SPACING_FACTOR*half))+3
    x_grid = range(half+1, width-half-1, step)
    y_grid = range(half+1, height-half-1, step)
    quotas = [0]*4
    controls = []
    candidates = 0
    eligible = 0
    # Fixed reference from the preselected bright *catalog* (not pixel flux).
    reference_flux = float(np.median([
        s["native_tractor_flux_nMgy"] for s in stars
        if s["catalog_rank"] <= 16]))
    image = np.asarray(frame.image_nMgy)
    ivar = np.asarray(frame.invvar_nMgy2)
    # The original row-first quota overfilled the first grid row
    # in each quadrant: 16 controls could sample only seven of the
    # brick's 16 spatial tiles. Select ONE predeclared catalog-clean
    # grid center per 4x4 tile, nearest its geometric center,
    # with deterministic coordinate tie-breaking. No pixel readout
    # or outcome-driven replacement enters this selection.
    best_by_tile = {}
    for y in y_grid:
        for x in x_grid:
            candidates += 1
            if np.any(np.sum((positions-(x,y))**2, axis=1) <
                      (BLANK_MIN_CENTRAL_CATALOG_SEPARATION_FWHM*fwhm)**2):
                continue
            if np.any(np.sum((bright-(x,y))**2, axis=1) <
                      (BLANK_MIN_BRIGHT_STAR_SEPARATION_FWHM*fwhm)**2):
                continue
            if protected_mask is not None and protected_mask[y,x]:
                continue
            eligible += 1
            tile_x = min(3, int(4*x/width))
            tile_y = min(3, int(4*y/height))
            center_x = (tile_x+.5)*width/4.
            center_y = (tile_y+.5)*height/4.
            key = (tile_y,tile_x)
            candidate = ((x-center_x)**2+(y-center_y)**2, y, x)
            if key not in best_by_tile or candidate < best_by_tile[key]:
                best_by_tile[key] = candidate
    chosen = [(key[1],key[0],item[2],item[1])
              for key,item in sorted(best_by_tile.items())]
    for tile_x,tile_y,x,y in chosen:
        q = int(tile_x>=2)+2*int(tile_y>=2)
        quotas[q] += 1
        entry = {
            "center_native_xy_pix": [int(x),int(y)],
            "brick_quadrant": q,
            "status": "NOT_MEASURABLE",
            "radial_residual_nMgy_per_pixel": [None]*6,
            "n_radial_unmasked_native_pixels": [0]*6,
            "radial_unmasked_fraction": [None]*6,
        }
        x0,y0 = x-half,y-half
        sx,sy = slice(x0,x+half+1), slice(y0,y+half+1)
        tangent = _p18_sky_to_pixel_matrix(frame, x, y)
        if tangent is None:
            entry["status"] = "WCS_INVALID"
            controls.append(entry)
            continue
        pixels = image[sy,sx]
        inverse = ivar[sy,sx]
        usable = (
            np.asarray(frame.valid[sy,sx],dtype=bool).copy()
            & np.isfinite(pixels) & np.isfinite(inverse)
            & (inverse>0))
        for key in (f"SATUR_{frame.band.upper()}",
                    f"ALLMASK_{frame.band.upper()}"):
            if key in frame.mask_reasons:
                usable &= ~np.asarray(frame.mask_reasons[key][sy,sx],
                                      dtype=bool)
        if protected_mask is not None:
            usable &= ~protected_mask[sy,sx]
        neighbor_mask, reasons, _n = _p18_shape_mask(
            pixels.shape, x0, y0, positions, rows, -1,
            reference_flux, fwhm, tangent)
        usable &= neighbor_mask
        yy,xx = np.indices(pixels.shape,dtype=float)
        radius = np.hypot(xx+x0-x,yy+y0-y)
        sky_a = usable & (radius>=SKY_RING_A[0]*fwhm) & (
            radius<SKY_RING_A[1]*fwhm)
        sky_b = usable & (radius>=SKY_RING_B[0]*fwhm) & (
            radius<SKY_RING_B[1]*fwhm)
        na,nb = int(sky_a.sum()),int(sky_b.sum())
        entry["sky_n_unmasked_native_pixels"] = [na,nb]
        entry["catalog_mask_reasons"] = reasons
        if na<P16D_MIN_SKY_PIXELS or nb<P16D_MIN_SKY_PIXELS:
            entry["status"] = "NO_BOTH_NATIVE_SKY_RINGS"
            controls.append(entry)
            continue
        sa,sb = float(np.median(pixels[sky_a])),float(np.median(pixels[sky_b]))
        entry["sky_a_minus_sky_b_nMgy_per_pixel"] = sa-sb
        # One blank control has no central star by definition.
        # Its false "wing" is the same radial-minus-outer-sky
        # measurement in physical image units as at bright stars.
        residuals,counts,fractions = [],[],[]
        for low,high in P16D_PROFILE_RINGS_FWHM:
            full = (radius>=low*fwhm)&(radius<high*fwhm)
            selected = full & usable
            n = int(selected.sum())
            counts.append(n)
            fractions.append(float(n/full.sum()) if full.any() else None)
            residuals.append(
                float(np.median(pixels[selected])-sb)
                if n>=MIN_RADIAL_PIXELS else None)
        entry["radial_residual_nMgy_per_pixel"] = residuals
        entry["n_radial_unmasked_native_pixels"] = counts
        entry["radial_unmasked_fraction"] = fractions
        entry["native_pixel_lag_diagnostic"] = _blank_pixel_lag_covariance(
            pixels, usable)
        entry["status"] = "BLANK_CONDITIONAL_PROFILE_ONLY"
        controls.append(entry)
    return {
        "grid_step_native_pix": step,
        "n_grid_centers_visited": candidates,
        "n_catalog_geometry_eligible_before_tile_selection": eligible,
        "n_selected_catalog_geometry_eligible": len(chosen),
        "catalog_only_stratified_selection": "NEAREST_GEOMETRIC_CENTER_OF_EACH_4X4_BRICK_TILE_V2",
        "n_16_spatial_tiles_with_eligible_controls": len(chosen),
        "selected_native_pixel_tiles": [
            {"tile_x":tx,"tile_y":ty,"center_native_xy_pix":[x,y]}
            for tx,ty,x,y in chosen
        ],
        "n_catalog_fixed_blank_controls": len(controls),
        "n_measured_blank_controls": sum(
            x["status"]=="BLANK_CONDITIONAL_PROFILE_ONLY" for x in controls),
        "annular_median_estimator_blank_sample_covariance": (
            _blank_annular_covariance(controls)
        ),
        "n_selected_by_quadrant": quotas,
        "reference_flux_nMgy_is_bright_catalog_median": reference_flux,
        "centers_chosen_before_any_pixel_or_residual_tests": True,
        "selection_geometry_revised_after_p20_pilot_review_not_blind": True,
        "blank_controls_retain_unknown_uncatalogued_objects": True,
        "controls_same_coadd_not_statistically_independent": True,
        "pixel_lag_diagnostics": {
            "method":"FIXED_MASKED_5MAD_PLANE_DETRENDED_NATIVE_PAIRS",
            "n_controls_with_lag_measurements":sum(
                x.get("native_pixel_lag_diagnostic",{}).get("status") ==
                "PLANE_DETRENDED_NATIVE_LAG_SENSITIVITY_ONLY"
                for x in controls),
            "per_lag": [
                {
                    "dx_native_pixels":lx,"dy_native_pixels":ly,
                    "n_controls":len(values),
                    "median_sample_lag_covariance_nMgy2_per_pixel2":
                        _med(values),
                    "median_sample_lag_correlation":
                        _med(corr),
                }
                for i,(lx,ly) in enumerate(
                    ((0,0),(1,0),(0,1),(2,0),(0,2),(1,1)))
                for values,corr in [(
                    [x["native_pixel_lag_diagnostic"]["lag_samples"][i][
                        "sample_lag_covariance_nMgy2_per_pixel2"]
                     for x in controls if x.get(
                         "native_pixel_lag_diagnostic",{}).get("status") ==
                         "PLANE_DETRENDED_NATIVE_LAG_SENSITIVITY_ONLY"],
                    [x["native_pixel_lag_diagnostic"]["lag_samples"][i][
                        "lag_correlation_relative_to_zero"]
                     for x in controls if x.get(
                         "native_pixel_lag_diagnostic",{}).get("status") ==
                         "PLANE_DETRENDED_NATIVE_LAG_SENSITIVITY_ONLY"],
                )]
            ],
            "not_noise_only_covariance_calibration":True,
        },
        "per_control": controls,
        "per_ring": [
            {
                "radii_in_measured_fwhm": list(ring),
                "n_available_controls": sum(
                    row["radial_residual_nMgy_per_pixel"][idx] is not None
                    for row in controls),
                "median_signed_false_wing_nMgy_per_pixel":
                    _med([row["radial_residual_nMgy_per_pixel"][idx]
                          for row in controls]),
                "median_abs_false_wing_nMgy_per_pixel":
                    _med([row["radial_residual_nMgy_per_pixel"][idx]
                          for row in controls],absolute=True),
                "max_abs_false_wing_nMgy_per_pixel":
                    max((abs(row["radial_residual_nMgy_per_pixel"][idx])
                         for row in controls
                         if row["radial_residual_nMgy_per_pixel"][idx] is not None),
                        default=None),
            }
            for idx,ring in enumerate(P16D_PROFILE_RINGS_FWHM)
        ],
    }


def _joint_nuisance_fit(stars, blank_ring_abs, hypothesis, *, prior_width_factor=1.):
    """Robust finite-bin common profile + constrained per-star sky offsets.

    Nuisance scales encode sensitivity across *pre-existing* background
    hypotheses and blank controls. They are not Gaussian 1-sigma errors.
    A unit penalty anchors otherwise unidentifiable additive degeneracy;
    the fitted absolute offset is accordingly prior-dependent.
    """
    if not np.isfinite(prior_width_factor) or prior_width_factor <= 0:
        raise ValueError("Invalid sky nuisance prior width factor")
    observations,scales,star_indices,ring_indices = [],[],[],[]
    star_scales=[]
    for i,star in enumerate(stars):
        peak=star.get("native_peak_nMgy_per_pixel")
        sky_a=star.get("sky_a_minus_sky_b_over_peak")
        sector=star.get("sky_b_max_abs_leave_one_octant_change_over_peak")
        floor=max(
            abs(float(sky_a)) if sky_a is not None else 0.,
            float(sector) if sector is not None else 0.,
            1.e-8)
        for k,entry in enumerate(star.get("radial_profile", [])):
            amount=entry.get(hypothesis)
            if amount is None or not np.isfinite(amount):
                continue
            if (entry.get("n_unmasked_native_pixels",0)<MIN_RADIAL_PIXELS
                    or entry.get("n_octants_with_at_least_25_pixels",0)
                    <MIN_RADIAL_OCTANTS):
                continue
            null=blank_ring_abs[k]
            scale=max(floor,float(null)/peak if null is not None else 0.)
            observations.append(float(amount))
            scales.append(scale)
            star_indices.append(i)
            ring_indices.append(k)
        star_scales.append(floor)
    nstar=len(stars)
    if len(set(star_indices))<3 or len(set(ring_indices))!=6:
        return {"status":"INSUFFICIENT_FIXED_BRIGHT_STAR_RADIAL_COVERAGE",
                "n_measured_points":len(observations),
                "n_active_stars":len(set(star_indices))}
    y=np.asarray(observations)
    w=np.asarray(scales)
    si=np.asarray(star_indices)
    ri=np.asarray(ring_indices)
    prior=np.asarray(star_scales)*prior_width_factor
    seed=np.array([np.median(y[ri==j]) for j in range(6)]+[0.]*nstar)
    def residuals(parameters):
        return np.concatenate([
            (y-parameters[ri]-parameters[6+si])/w,
            parameters[6:]/prior,
        ])
    fit=least_squares(residuals,seed,loss="soft_l1",f_scale=1.,
                      max_nfev=300,ftol=1.e-9,xtol=1.e-9,gtol=1.e-9)
    if not fit.success or not np.isfinite(fit.x).all():
        return {"status":"JOINT_NUMERICAL_SOLVER_DID_NOT_CONVERGE",
                "n_measured_points":len(y)}
    return {
        "status":"ROBUST_COMMON_PROFILE_PLUS_SKY_NUISANCE_DESCRIPTIVE_ONLY",
        "n_input_stars":nstar,
        "n_active_stars":len(set(star_indices)),
        "n_measured_points":len(y),
        "radial_common_wing_candidate_over_native_peak":
            [float(v) for v in fit.x[:6]],
        "per_star_additive_background_nuisance_over_native_peak":
            [float(v) for v in fit.x[6:]],
        "nuisance_penalty_anchors_nonidentifiable_absolute_level":True,
        "weight_scales_are_systematic_sensitivities_not_sigmas":True,
        "coadd_noise_covariance_not_calibrated":True,
    }


def _predictions_against_stars(model, stars):
    if model.get("status") != (
        "ROBUST_COMMON_PROFILE_PLUS_SKY_NUISANCE_DESCRIPTIVE_ONLY"):
        return {"status":"NO_FIXED_TRAINING_MODEL"}
    amplitudes=model["radial_common_wing_candidate_over_native_peak"]
    rows=[]
    for star in stars:
        differences=[]
        conditional_scales=[]
        for k,r in enumerate(star.get("radial_profile", [])):
            y=r.get("sky_b_subtracted_median_over_peak")
            if y is None or r.get("n_unmasked_native_pixels",0)<MIN_RADIAL_PIXELS:
                continue
            if r.get("n_octants_with_at_least_25_pixels",0)<MIN_RADIAL_OCTANTS:
                continue
            differences.append(float(y)-amplitudes[k])
            conditional_scales.append(max(
                abs(star.get("sky_a_minus_sky_b_over_peak") or 0.),
                star.get("sky_b_max_abs_leave_one_octant_change_over_peak") or 0.,
            ))
        rows.append({
            "catalog_rank":star["catalog_rank"],
            "gaia_source_id":star["gaia_source_id"],
            "n_comparable_rings":len(differences),
            "median_abs_prediction_residual_over_native_peak":
                _med(differences,absolute=True),
            "median_conditional_sky_sensitivity_over_native_peak":
                _med(conditional_scales),
            "no_prediction_based_sample_replacement":True,
        })
    return {
        "status":"PREDICTED_FIXED_WITHHELD_IDENTITIES_DESCRIPTIVE_ONLY",
        "n_withheld_stars":len(rows),
        "n_with_at_least_one_comparable_ring":sum(
            x["n_comparable_rings"]>0 for x in rows),
        "median_abs_prediction_residual_over_native_peak":_med([
            r["median_abs_prediction_residual_over_native_peak"] for r in rows]),
        "per_star":rows,
        "withheld_stars_share_same_coadd_and_historical_exploration":True,
    }


def audit_brick_joint_wings_sky_spatial(frame,catalog_matcher,
                                        core_geometry,p17_qa,p18_qa,*,
                                        protected_mask=None,
                                        allow_incomplete_catalog_census=False):
    """P20 within-brick controls; never mutates image, PSF or science gate."""
    out={
        "schema":SCHEMA,
        "status":"NOT_RUN",
        "science_adopted":False,
        "psf_wings_validated":False,
        "wide_angle_kernel_constructed":False,
        "dataset_id":getattr(frame,"dataset_id",None),
        "native_brick_only":True,
        "no_galaxy_or_star_injection_performed":True,
        "predeclared_legacy_training_ranks":list(BRIGHT_TRAIN_RANKS),
        "predeclared_legacy_identity_holdout_ranks":list(BRIGHT_RANK_HOLDOUT),
        "bright_identity_holdout_retrospective_not_blind":True,
        "blank_4x4_tile_selection_revision_after_p20_pilot":True,
        "no_mask_radius_or_sky_hypothesis_selected_by_residuals":True,
        "no_psf_tail_without_photometric_validation":True,
    }
    if (not isinstance(p17_qa,dict) or p17_qa.get("schema")!=P17_SCHEMA
            or p17_qa.get("status")!=
            "FIXED_EXPANDED_COHORT_MASK_FEASIBILITY_ONLY"
            or not isinstance(p18_qa,dict)
            or p18_qa.get("schema")!=P18_SCHEMA):
        return dict(out,status="P17_P18_FIXED_COHORT_UNAVAILABLE")
    partial = (allow_incomplete_catalog_census and p18_qa.get("status") ==
               "INCOMPLETE_P17_CENSUS_MORPHOLOGY_SKY_DIAGNOSTIC_ONLY")
    if not partial and p18_qa.get("status") != "FIXED_P17_COHORT_MORPHOLOGY_SKY_DIAGNOSTIC_ONLY":
        return dict(out,status="P17_P18_FIXED_COHORT_UNAVAILABLE")
    if (p17_qa.get("native_catalog_sha256")!=
            p18_qa.get("native_catalog_sha256") or
            catalog_matcher is None or
            getattr(catalog_matcher,"source_sha256",None)!=
            p17_qa.get("native_catalog_sha256")):
        return dict(out,status="NATIVE_CATALOG_LINEAGE_MISMATCH")
    old=p17_qa.get("per_star",[])
    new=p18_qa.get("per_star",[])
    n = len(old)
    if partial:
        roles = ["P16C_LEGACY_EXPLORATORY" if rank <= 16 else
                 "NEW_CATALOG_HOLDOUT" if rank % 4 == 0 else
                 "NEW_CATALOG_EXPLORATORY" for rank in range(1, n+1)]
        if (not 16 <= n < 48 or
                p17_qa.get("n_catalog_only_eligible_before_limit") != n or
                p17_qa.get("n_catalog_selected") != n or
                p17_qa.get("n_legacy_p16c_stars") != 16 or
                p17_qa.get("n_legacy_baseline_reproduced") != 16 or
                [s.get("catalog_rank") for s in old] != list(range(1,n+1)) or
                [s.get("cohort_role") for s in old] != roles or
                any(s.get("gaia_source_id") is None or s.get("source_id") is None
                    or s.get("predeclared_before_new_profile_reads") is not True for s in old) or
                len({s["gaia_source_id"] for s in old}) != n or
                len({s["source_id"] for s in old}) != n or
                p18_qa.get("original_48_star_gate_passed") is not False or
                p18_qa.get("incomplete_catalog_census_only") is not True or
                p18_qa.get("n_planned") != 48 or
                p18_qa.get("n_available") != n or p18_qa.get("n_missing") != 48-n or
                p18_qa.get("n_fixed_star_identities") != n or
                p18_qa.get("n_new_identity_holdout") != roles.count("NEW_CATALOG_HOLDOUT")):
            return dict(out,status="INVALID_INCOMPLETE_P17_P18_CENSUS")
        out.update(original_48_star_gate_passed=False,
                   incomplete_catalog_census_only=True, n_planned=48,
                   n_available=n, n_missing=48-n)
    expected_n = n if partial else 48
    if len(old)!=expected_n or len(new)!=expected_n or any(
        (a.get("catalog_rank"),a.get("gaia_source_id"),a.get("source_id"),
         a.get("cohort_role")) !=
        (b.get("catalog_rank"),b.get("gaia_source_id"),b.get("source_id"),
         b.get("cohort_role")) for a,b in zip(old,new)
    ):
        return dict(out,status=("FROZEN_PARTIAL_STAR_IDENTITY_MISMATCH" if partial
                               else "FROZEN_48_STAR_IDENTITY_MISMATCH"))
    if (not isinstance(core_geometry,dict) or core_geometry.get("status") !=
            "FINITE_NATIVE_CORE_GEOMETRY_MEASURED"):
        return dict(out,status="FROZEN_CORE_UNAVAILABLE")
    fwhm=core_geometry.get(
        "measured_core_fwhm_axis_geometric_mean_native_pix")
    if (not isinstance(fwhm,(int,float)) or
            not np.isfinite(fwhm) or fwhm<=0):
        return dict(out,status="FROZEN_FWHM_UNAVAILABLE")
    if protected_mask is not None:
        protected_mask=np.asarray(protected_mask,dtype=bool)
        if protected_mask.shape!=frame.shape:
            return dict(out,status="TARGET_MASK_SHAPE_MISMATCH")
    positions=np.asarray(catalog_matcher.pixel_positions,dtype=float)
    if positions.shape!=(len(catalog_matcher.rows),2) or not np.isfinite(
            positions).all():
        return dict(out,status="NATIVE_CATALOG_POSITIONS_INVALID")
    if not hasattr(frame,"wcs"):
        return dict(out,status="NATIVE_WCS_MISSING")
    if set(s["catalog_rank"] for s in old)!=set(range(1,expected_n+1)):
        return dict(out,status="NONCONTIGUOUS_OR_DUPLICATE_RANKS")
    by_rank={s["catalog_rank"]:s for s in new}
    if any(by_rank[r]["cohort_role"]!="P16C_LEGACY_EXPLORATORY"
           for r in range(1,17)):
        return dict(out,status="BRIGHT_COHORT_ROLE_MISMATCH")
    blanks=_within_brick_blank_controls(
        frame,catalog_matcher,old,fwhm,protected_mask)
    blank_abs=[r["median_abs_false_wing_nMgy_per_pixel"]
               for r in blanks["per_ring"]]
    training=[by_rank[r] for r in BRIGHT_TRAIN_RANKS]
    heldout=[by_rank[r] for r in BRIGHT_RANK_HOLDOUT]
    hypotheses=(
        "sky_b_subtracted_median_over_peak",
        "sky_a_subtracted_median_over_peak",
        "conditional_plane_subtracted_median_over_peak",
    )
    variants={key:_joint_nuisance_fit(training,blank_abs,key)
              for key in hypotheses}
    primary=variants[hypotheses[0]]
    heldout_results=_predictions_against_stars(primary,heldout)
    faint=[s for s in new if s["cohort_role"]=="NEW_CATALOG_HOLDOUT"]
    if partial:
        # Exploratory fixed width alternatives; no choice based on holdout.
        sensitivity={}
        for factor in (.25, 1., 4.):
            fits=(variants if factor==1. else
                  {key:_joint_nuisance_fit(training,blank_abs,key,prior_width_factor=factor)
                   for key in hypotheses})
            sensitivity[str(factor)]={}
            for key,fit in fits.items():
                profile=fit.get("radial_common_wing_candidate_over_native_peak")
                sensitivity[str(factor)][key]={
                    "fit":fit,
                    "relative_to_outermost_bin_over_peak":
                        [v-profile[-1] for v in profile] if profile is not None else None,
                }
        out.update(nuisance_prior_width_sensitivity=sensitivity,
                   nuisance_prior_width_factors=[.25,1.,4.],
                   new_faint_identity_holdout_prediction=
                       _predictions_against_stars(primary,faint),
                   no_prior_width_or_hypothesis_selected=True,
                   new_faint_holdout_retrospective_not_blind=True)
    # Spatial LOO on *the same fixed bright cohort*, with no posterior
    # exclusion of a poorly fit star.
    spatial=[]
    for q in range(4):
        train=[by_rank[r] for r in BRIGHT_TRAIN_RANKS
               if _quadrant(old[r-1]["native_xy_pix"],frame.shape)!=q]
        test=[by_rank[r] for r in range(1,17)
              if _quadrant(old[r-1]["native_xy_pix"],frame.shape)==q]
        fit=_joint_nuisance_fit(
            train,blank_abs,"sky_b_subtracted_median_over_peak")
        spatial.append({
            "quadrant":q,
            "n_bright_training_outside_quadrant":len(train),
            "n_bright_stars_inside_quadrant":len(test),
            "n_bright_identity_holdouts_inside_quadrant":
                sum(s["catalog_rank"] in BRIGHT_RANK_HOLDOUT for s in test),
            "fitted_conditional_profile":fit.get(
                "radial_common_wing_candidate_over_native_peak"),
            "prediction":_predictions_against_stars(fit,test),
            "spatial_holdout_retrospective_within_one_coadd":True,
        })
    by_ring=[]
    for idx,ring in enumerate(P16D_PROFILE_RINGS_FWHM):
        estimates=[
            variants[v].get(
                "radial_common_wing_candidate_over_native_peak")
            for v in hypotheses
        ]
        values=[v[idx] for v in estimates if v is not None]
        by_ring.append({
            "radius_in_measured_fwhm":list(ring),
            "joint_sky_b_candidate_over_peak":(
                values[0] if estimates[0] is not None else None),
            "joint_hypotheses_range_over_peak":(
                [min(values),max(values)] if values else None),
            "all_three_sky_hypotheses_measured":len(values)==3,
            "blank_median_abs_false_wing_nMgy_per_pixel":blank_abs[idx],
            "blank_max_abs_false_wing_nMgy_per_pixel":blanks[
                "per_ring"][idx]["max_abs_false_wing_nMgy_per_pixel"],
            "sky_and_blank_controls_are_not_calibrated_sigma":True,
        })
    return dict(
        out,
        status=("PARTIAL_CENSUS_WING_SKY_AND_SPATIAL_FEASIBILITY_ONLY"
                if partial else "SAME_BRICK_WING_SKY_AND_SPATIAL_FEASIBILITY_ONLY"),
        native_catalog_sha256=p17_qa["native_catalog_sha256"],
        n_frozen_stars=expected_n,
        n_bright_joint_fit_train=12,
        n_bright_fixed_identity_holdout=4,
        n_new_faint_identity_holdout_not_promoted=len(faint) if partial else 8,
        blank_sky_controls=blanks,
        joint_profile_hypotheses=variants,
        heldout_bright_star_prediction=heldout_results,
        leave_one_brick_quadrant_out=spatial,
        radial_nuisance_and_blank_comparison=by_ring,
        blank_sky_independent_of_frozen_star_profiles_not_exposures=True,
        absolute_outer_wing_level_unidentified_without_sky_prior=True,
        scientific_wing_model_not_adopted=True,
    )


# CORE-03c. Finite, signed bridge on the original P18 mask and sky
# hypotheses; neither annular medians nor F(2 FWHM) are a total PSF flux.
BRIDGE_RADII = (1., 2., 3., 4., 6., 8.)
BRIDGE_SKIES = ("sky_a", "sky_b", "conditional_plane")
BRIDGE_PROFILE_KEYS = (
    "sky_a_subtracted_median_over_peak",
    "sky_b_subtracted_median_over_peak",
    "conditional_plane_subtracted_median_over_peak",
)


def _bridge_apertures(pixels, usable, dx, dy, fwhm, skies):
    """Signed fractional aperture and disjoint shell sums; no restoration."""
    x, y = dx*fwhm, dy*fwhm
    rr = np.hypot(x, y)
    offsets = (np.arange(16)+.5)/16.-.5
    previous = np.zeros_like(rr)
    result = []
    def measure(w):
        area = float(w.sum())
        valid_area = float(w[usable].sum())
        full = bool(area > 0 and not np.any((w > 0) & ~usable))
        return dict(sampled_area_pix2=area, valid_area_pix2=valid_area,
                    full_support=full,
                    signed_flux_nMgy={
                        name:float(np.sum(w[usable]*(pixels[usable] -
                            np.broadcast_to(field,pixels.shape)[usable])))
                        for name,field in skies.items()})
    for r in BRIDGE_RADII:
        rad = r*fwhm
        w = (rr <= rad-np.sqrt(.5)).astype(float)
        edge = (rr > rad-np.sqrt(.5)) & (rr < rad+np.sqrt(.5))
        bx, by = x[edge], y[edge]
        counts = np.zeros(len(bx))
        for ox in offsets:
            for oy in offsets:
                counts += (bx+ox)**2+(by+oy)**2 < rad**2
        w[edge] = counts/256.
        if np.any(w < previous):
            raise RuntimeError("Non-nested fractional apertures")
        result.append(dict(radius_fwhm=r, aperture=measure(w),
                           shell_from_previous_radius=measure(w-previous)))
        previous=w
    return result


def audit_finite_core_wing_bridge(frame, matcher, geom, p17, p18, *,
                                  protected_mask=None):
    """Exact fixed bright IDs, catalog centroid, original P18 pixel policy."""
    if (p17.get("status") != "FIXED_EXPANDED_COHORT_MASK_FEASIBILITY_ONLY" or
            p18.get("status") != "INCOMPLETE_P17_CENSUS_MORPHOLOGY_SKY_DIAGNOSTIC_ONLY" or
            p18.get("original_48_star_gate_passed") is not False or
            p17.get("native_catalog_sha256") != p18.get("native_catalog_sha256") or
            p17.get("native_catalog_sha256") != getattr(matcher,"source_sha256",None)):
        raise ValueError("Bridge requires frozen partial P18 lineage")
    old, new = p17["per_star"], p18["per_star"]
    keys=("catalog_rank","gaia_source_id","source_id","cohort_role")
    if len(old)!=len(new) or any(tuple(a[k] for k in keys)!=tuple(b[k] for k in keys)
                                  for a,b in zip(old,new)):
        raise ValueError("Bridge identity mismatch")
    if [s["catalog_rank"] for s in old]!=list(range(1,len(old)+1)) or len(old)<16:
        raise ValueError("Bridge ranks invalid")
    fwhm=float(geom["measured_core_fwhm_axis_geometric_mean_native_pix"])
    if not np.isfinite(fwhm) or fwhm<=0:
        raise ValueError("Bridge FWHM invalid")
    positions=np.asarray(matcher.pixel_positions,dtype=float)
    rows=matcher.rows
    if positions.shape!=(len(rows),2) or not np.isfinite(positions).all():
        raise ValueError("Bridge catalog invalid")
    half=int(math.ceil(SKY_RING_B[1]*fwhm))+1
    original=np.asarray(frame.image_nMgy,dtype=float)
    inverse=np.asarray(frame.invvar_nMgy2,dtype=float)
    records=[]
    for a,b in zip(old[:16],new[:16]):
        rank=a["catalog_rank"]
        item=dict(catalog_rank=rank,gaia_source_id=a["gaia_source_id"],
                  role="train" if rank in BRIGHT_TRAIN_RANKS else "holdout",
                  status="BLOCKED_FROZEN_P18_SUPPORT")
        records.append(item)
        if b.get("status")!="MORPHOLOGY_MASK_AND_SKY_DESCRIPTIVE_ONLY":
            continue
        x,y=map(float,a["native_xy_pix"])
        ix,iy=int(np.rint(x)),int(np.rint(y))
        x0,y0=ix-half,iy-half
        if x0<0 or y0<0 or ix+half>=frame.shape[1] or iy+half>=frame.shape[0]:
            raise ValueError("Archived measurable star outside frame")
        matching=[j for j,row in enumerate(rows) if row.get("ref_cat")=="G3"
                  and row.get("ref_id")==a["gaia_source_id"] and
                  row.get("objid")==a["tractor_objid"]]
        tangent=_p18_sky_to_pixel_matrix(frame,x,y)
        if len(matching)!=1 or np.linalg.norm(positions[matching[0]]-[x,y])>1.e-6 or tangent is None:
            raise ValueError("Bridge frozen star or WCS mismatch")
        sy,sx=slice(y0,iy+half+1),slice(x0,ix+half+1)
        pixels,iv=original[sy,sx],inverse[sy,sx]
        usable=(np.asarray(frame.valid[sy,sx],dtype=bool).copy() &
                np.isfinite(pixels) & np.isfinite(iv) & (iv>0))
        for name in (f"SATUR_{frame.band.upper()}",f"ALLMASK_{frame.band.upper()}"):
            if name in frame.mask_reasons:
                usable &= ~np.asarray(frame.mask_reasons[name][sy,sx],dtype=bool)
        if protected_mask is not None:
            usable &= ~protected_mask[sy,sx]
        mask,_,_=_p18_shape_mask(pixels.shape,x0,y0,positions,rows,matching[0],
                                 float(a["native_tractor_flux_nMgy"]),fwhm,tangent)
        usable &= mask
        yy,xx=np.indices(pixels.shape,dtype=float)
        xx+=x0
        yy+=y0
        dx,dy=(xx-x)/fwhm,(yy-y)/fwhm
        radius=np.hypot(xx-x,yy-y)
        sky_masks=[usable & (radius>=lo*fwhm) & (radius<hi*fwhm)
                   for lo,hi in (SKY_RING_A,SKY_RING_B)]
        counts=[int(m.sum()) for m in sky_masks]
        if counts!=b["sky_ring_n_unmasked"] or min(counts)<P16D_MIN_SKY_PIXELS:
            raise ValueError("Bridge sky support differs from P18")
        med=[float(np.median(pixels[m])) for m in sky_masks]
        plane=_p16d_conditional_sky_plane(pixels,dx,dy,sky_masks[0]|sky_masks[1])
        if (plane is None or not np.allclose(med,b["sky_ring_medians_nMgy_per_pixel"],
                rtol=1e-10,atol=1e-12) or not np.allclose(plane,
                b["sky_plane_coefficients_nMgy_per_pixel"],rtol=1e-10,atol=1e-12)):
            raise ValueError("Bridge sky fit differs from P18")
        apertures=_bridge_apertures(pixels,usable,dx,dy,fwhm,
             dict(sky_a=med[0],sky_b=med[1],
                  conditional_plane=plane[0]+plane[1]*dx+plane[2]*dy))
        ref=apertures[1]["aperture"]
        peak=float(b["native_peak_nMgy_per_pixel"])
        factors={}
        profiles={}
        for name,key in zip(BRIDGE_SKIES,BRIDGE_PROFILE_KEYS):
            f=ref["signed_flux_nMgy"][name]
            factor=peak/f if ref["full_support"] and f>0 else None
            factors[name]=factor
            profiles[name]=[float(r[key])*factor if factor is not None and
                            r.get(key) is not None and
                            r.get("n_unmasked_native_pixels",0)>=MIN_RADIAL_PIXELS and
                            r.get("n_octants_with_at_least_25_pixels",0)>=MIN_RADIAL_OCTANTS
                            else None for r in b["radial_profile"]]
        item.update(status="MEASURED_FINITE_BRIDGE_DIAGNOSTIC",
                    center_native_xy_pix=[x,y],sky_replay_pass=True,
                    native_raw_peak_nMgy_per_pixel=peak,
                    finite_apertures=apertures,
                    raw_peak_over_f2_per_pixel=factors,
                    conditional_annular_median_over_f2_per_pixel=profiles)
    return dict(status="FINITE_CORE_WING_BRIDGE_DIAGNOSTIC_ONLY",
                science_adopted=False, wings_validated=False,
                wide_angle_kernel_constructed=False,
                reference_radius_fwhm=2., radii_fwhm=list(BRIDGE_RADII),
                fwhm_pix=fwhm, quadrature=16,
                center_policy="UNCHANGED_P17_CATALOG_CENTER_NOT_DAO_REFIT",
                normalization_policy="FULL_POSITIVE_F2_ONLY_NO_TOTAL_FLUX_OR_MASK_RESTORATION",
                profile_policy="SIGNED_P18_ANNULAR_MEDIAN_NOT_ANNULAR_MEAN_OR_INTEGRAL",
                n_frozen_bright_stars=16, n_train=12,n_holdout=4,
                per_star=records)
