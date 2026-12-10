"""Explicit JSON settings and staged joint launch, with no scientific defaults."""
from __future__ import annotations

import json
from pathlib import Path
from dataclasses import asdict
import numpy as np

from lsbpipe.photometry.radial_models import EllipseNode, NestedEllipse
from lsbpipe.photometry.stellar_contamination import RayMask
from lsbpipe.photometry.native_workflow import (
    prepare_scene_candidates, run_reviewed_annular_workflow, geometry_candidates,
)
from lsbpipe.photometry.annular_export import export_annular_diagnostic
from .joint_native_inputs import load_joint_native_inputs


def read_launch_settings(path):
    """Require a researcher-authored, explicitly selected settings file."""
    with Path(path).open("rb") as f:
        raw=f.read(256*1024+1)
    if len(raw)>256*1024:
        raise ValueError("Settings file exceeds size limit")
    def unique(pairs):
        d={}
        for k,v in pairs:
            if k in d:
                raise ValueError("Duplicate settings key")
            d[k]=v
        return d
    def invalid(v):
        raise ValueError("Nonfinite JSON number")
    return validate_launch_settings(json.loads(raw,object_pairs_hook=unique,parse_constant=invalid))


def save_launch_settings(path,config):
    """Validate and save an explicit new reusable settings file; never overwrite."""
    authored=validate_launch_settings(config)["authored"]
    data=(json.dumps(authored,indent=2,allow_nan=False)+"\n").encode("utf-8")
    if len(data)>256*1024:
        raise ValueError("Settings exceed the portable file size limit")
    with Path(path).open("xb") as f:
        f.write(data)


def _num(value,name):
    if isinstance(value,bool) or not isinstance(value,(int,float)) or not np.isfinite(value):
        raise ValueError(f"{name}: finite numerical value required")
    return float(value)


def _int(value,name,minimum):
    if type(value) is not int or value<minimum:
        raise ValueError(f"{name}: integer >= {minimum} required")
    return value


def validate_launch_settings(config):
    if not isinstance(config,dict) or set(config)!={"schema","bands","halo","geometry",
                        "annular","covariance","fit","asymptotic"}:
        raise ValueError("Explicit joint launch settings are required; see scientific QA documentation")
    if config["schema"]!="desidera.joint-launch/1":
        raise ValueError("Unknown launch settings schema")
    bands=config["bands"]
    if (not isinstance(bands,list) or len(bands)<2 or len(set(bands))!=len(bands)
            or any(b not in ("g","r","i","z") for b in bands)
            or set(config["halo"])!=set(bands)):
        raise ValueError("Specify unique bands and one halo configuration per band")
    halo={}
    fields={"star_icrs","core_arcsec","cutoff_arcsec","power","pivot_arcsec",
            "galaxy_guard_arcsec","far_star_guard_arcsec","rays","block_size",
            "minimum_block_fraction","holdout_pa_deg","holdout_width_deg","buffer_deg",
            "sky_degree"}
    for b in bands:
        h=dict(config["halo"][b])
        if set(h)!=fields:
            raise ValueError("Explicit halo parameters required for "+b)
        core,cut,pivot,p,gg,fg,frac,pa,hw,buf=(_num(h[k],b+" "+k) for k in
            ("core_arcsec","cutoff_arcsec","pivot_arcsec","power","galaxy_guard_arcsec",
             "far_star_guard_arcsec","minimum_block_fraction","holdout_pa_deg",
             "holdout_width_deg","buffer_deg"))
        if not 0<core<=pivot<cut<=fg or p<0 or gg<=0 or not 0<frac<=1 or not 0<hw<180 or buf<0 or hw/2+buf>=180:
            raise ValueError(b+": invalid halo guards, power, block fraction or holdout")
        ra,dec=(_num(v,b+" star ICRS") for v in h["star_icrs"])
        if not 0<=ra<360 or not -90<=dec<=90:
            raise ValueError(b+": invalid stellar ICRS")
        _int(h["block_size"],b+" block size",2)
        if _int(h["sky_degree"],b+" sky degree",0)>1:
            raise ValueError(b+": sky degree must be 0 or 1")
        h["rays"]=tuple(RayMask(**r) for r in h["rays"])
        halo[b]=h
    geo=config["geometry"]
    if set(geo)!={"inner","outer","transition_start","transition_end"}:
        raise ValueError("Explicit nested geometry required")
    geometry=NestedEllipse(EllipseNode(**geo["inner"]),EllipseNode(**geo["outer"]),
                            geo["transition_start"],geo["transition_end"])
    ann=dict(config["annular"])
    if set(ann)!={"ring_edges","radial_nodes","n_sectors","ring_min","cumulative_min","sector_min"}:
        raise ValueError("Explicit annular settings required")
    edges=np.asarray(ann["ring_edges"],dtype=float)
    nodes=np.asarray(ann["radial_nodes"],dtype=float)
    if (edges.ndim!=1 or len(edges)<5 or len(edges)>61 or edges[0]!=0
            or not np.isfinite(edges).all() or np.any(np.diff(edges)<=0)
            or nodes.ndim!=1 or not 2<=len(nodes)<=20001 or nodes[0]!=0
            or not np.isfinite(nodes).all() or np.any(np.diff(nodes)<=0)):
        raise ValueError("Invalid or oversized radial grids")
    _int(ann["n_sectors"],"Sector count",2)
    if any(not 0<_num(ann[k],k)<=1 for k in ("ring_min","cumulative_min","sector_min")):
        raise ValueError("Coverage fractions must lie in (0, 1]")
    cov=dict(config["covariance"])
    if set(cov)!={"length_arcsec","mix","minimum_control_tiles","clip_sigma"}:
        raise ValueError("Explicit covariance hypothesis required")
    if _num(cov["length_arcsec"],"Correlation length")<=0 or not 0<=_num(cov["mix"],"Mix")<=1 or _num(cov["clip_sigma"],"Clip sigma")<=0:
        raise ValueError("Invalid covariance settings")
    _int(cov["minimum_control_tiles"],"Minimum matched controls",max(3,len(bands)+1))
    if len({h["block_size"] for h in halo.values()})!=1:
        raise ValueError("All bands must use the same native block size")
    fs=dict(config["fit"])
    if set(fs)!={"train_rings","test_rings","initial","lower","upper"}:
        raise ValueError("Explicit ring split and physical profile bounds required")
    train,test=(np.asarray(fs[k]) for k in ("train_rings","test_rings"))
    n=len(edges)-1
    if (train.shape!=(n,) or test.shape!=(n,) or train.dtype.kind!="b"
            or test.dtype.kind!="b" or np.any(train&test) or train.sum()<4 or not test.any()):
        raise ValueError("At least four training rings and an explicit disjoint holdout required")
    initial,lower,upper=(np.asarray(fs[k],dtype=float) for k in ("initial","lower","upper"))
    if (any(a.shape!=(len(bands),3) or not np.isfinite(a).all() for a in (initial,lower,upper))
            or np.any(lower<=0) or np.any(lower>=upper) or np.any(initial<lower)
            or np.any(initial>upper)):
        raise ValueError("Positive physical Sérsic triples and bounds required in band order")
    asym=config["asymptotic"]
    if asym is not None and (not isinstance(asym,dict) or
            set(asym) not in ({"aperture_count"},{"aperture_count","plateau_inner_count",
                                               "fractional_tolerance","normal_multiplier"})):
        raise ValueError("Explicit optional asymptotic settings required")
    if asym is not None:
        count=_int(asym["aperture_count"],"Aperture count",1)
        if count>n:
            raise ValueError("Aperture count exceeds measured rings")
        if "plateau_inner_count" in asym:
            inner=_int(asym["plateau_inner_count"],"Plateau inner count",1)
            if inner>=count or not 0<_num(asym["fractional_tolerance"],"Plateau tolerance")<1 or _num(asym["normal_multiplier"],"Plateau multiplier")<=0:
                raise ValueError("Invalid plateau interval or tolerance")
    # Preserve the exact authored JSON for the resulting archive.
    return {"authored":json.loads(json.dumps(config,allow_nan=False)),
            "bands":tuple(bands),"halo":tuple(halo[b] for b in bands),
            "geometry":geometry,"annular":ann,"covariance":cov,
            "fit":{"train_rings":train,"test_rings":test,
                   "initial":np.log(initial.ravel()),
                   "bounds":(np.log(lower.ravel()),np.log(upper.ravel()))},
            "asymptotic":asym}


def prepare_joint_launch(project_root,dataset,draft,contamination,settings_path,*,sga_prior=None):
    config=(validate_launch_settings(settings_path) if isinstance(settings_path,dict)
            else read_launch_settings(settings_path))
    inputs=load_joint_native_inputs(project_root,dataset,draft,contamination,
                                    bands=config["bands"],sga_prior=sga_prior)
    settings=[]
    for h in config["halo"]:
        # Galaxy anchor is the validated project position, never a file override.
        settings.append(dict(h,galaxy_icrs=inputs.anchor_icrs))
    prepared=prepare_scene_candidates(inputs.frames,inputs.scenes,halo_settings=settings,
        compact_sources=(None,)*len(inputs.frames),psfs=inputs.psfs,
        psf_identities=inputs.psf_identities)
    return {"inputs":inputs,"prepared":prepared,"config":config}


def run_joint_launch(session,*,masks_confirmed,geometry_confirmed,geometry_mode=None):
    config=session["config"]
    inputs=session["inputs"]
    geometry,comparison=resolve_launch_geometry(session,geometry_mode,confirmed=geometry_confirmed)
    out=run_reviewed_annular_workflow(session["prepared"],masks_confirmed=masks_confirmed,
        geometry_confirmed=geometry_confirmed,geometry=geometry,
        anchor_icrs=inputs.anchor_icrs,annular_settings=config["annular"],
        covariance_settings=config["covariance"],fit_settings=config["fit"],
        asymptotic_settings=config["asymptotic"])
    out["fit"]["native_launch_evidence"]={
        "project_id":inputs.project_id,"source_triplet":inputs.source_triplet,
        "scene_draft_sha256":inputs.draft_sha256,"bands":inputs.evidence,
        "settings":config["authored"],"compact_source_subtraction":False,
        "geometry_kind":"EXPLICIT_REVIEWED_HYPOTHESIS_NOT_OPTIMIZED" if comparison is None else "REVIEWED_PSF_FORWARD_CANDIDATE",
        "selected_geometry":asdict(geometry),"geometry_comparison":comparison,
        "science_adopted":False}
    return out


def export_joint_launch(path,session,result,*,publication):
    prepared=session["prepared"]
    context=None
    if publication:
        context=dict(frames=prepared.frames,scenes=prepared.proposed_scenes,
                     psfs=prepared.psfs,corrections_by_band=prepared.corrections)
    return export_annular_diagnostic(path,result["records"],result["covariance"]["covariance"],
                                     result["fit"],publication_context=context)


def validate_geometry_comparison(settings, session):
    """Explicit predeclared comparison controls; no intensity-dependent split."""
    keys={"region_inner_arcsec","region_outer_arcsec","holdout_pa_deg","holdout_width_deg",
          "buffer_tiles","block_size","min_block_fraction","block_scales",
          "midpoint_lower","midpoint_upper","delta_limits","delta_scales","max_nfev"}
    if not isinstance(settings,dict) or set(settings)!=keys:
        raise ValueError("Explicit geometry comparison settings required")
    a,b,pa,w,f=(_num(settings[k],k) for k in
        ("region_inner_arcsec","region_outer_arcsec","holdout_pa_deg",
         "holdout_width_deg","min_block_fraction"))
    if not 0<=a<b or not 0<w<180 or not 0<f<=1:
        raise ValueError("Invalid comparison region, holdout width or usable fraction")
    size=_int(settings["block_size"],"Geometry block side",2)
    buffer=_int(settings["buffer_tiles"],"Holdout buffer tiles",1)
    evaluations=_int(settings["max_nfev"],"Maximum function evaluations",1)
    if evaluations>1000:
        raise ValueError("Maximum 1000 evaluations per candidate")
    bands=session["inputs"].frames
    scales=np.asarray(settings["block_scales"],dtype=float)
    lo,hi,limit,ds=(np.asarray(settings[k],dtype=float) for k in
        ("midpoint_lower","midpoint_upper","delta_limits","delta_scales"))
    if (scales.shape!=(len(bands),) or not np.isfinite(scales).all() or np.any(scales<=0)
            or any(v.shape!=(4,) or not np.isfinite(v).all() for v in (lo,hi,limit,ds))
            or np.any(lo>=hi) or np.any(limit<=0) or np.any(ds<=0)):
        raise ValueError("Explicit positive scales and four geometry bounds/differences required")
    geo=session["config"]["geometry"]
    seed=geo.inner
    p=np.array([seed.east_arcsec,seed.north_arcsec,seed.q,seed.pa_deg])
    if np.any(p<lo) or np.any(p>hi):
        raise ValueError("Midpoint bounds must contain the supplied inner ellipse seed")
    nesting=1.5/(geo.transition_end-geo.transition_start)*(
        np.hypot(*limit[:2])+geo.transition_end*(limit[2]+np.deg2rad(limit[3])))
    if lo[2]-limit[2]/2<=nesting or hi[2]+limit[2]/2>1:
        raise ValueError("Entire comparison box must certify nested ellipses")
    return json.loads(json.dumps(settings,allow_nan=False))


def compare_launch_geometry(session, settings, *, masks_confirmed):
    """Build a geometry-only angular split on the frozen native grid, then fit.

    The fixed reference is the supplied INNER ellipse. The final annular
    holdout can reuse these pixels; it is not an independent validation
    after candidate selection.
    """
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from scipy.ndimage import distance_transform_cdt
    from lsbpipe.photometry.native_annular_diagnostic import numeric_sha256
    if masks_confirmed is not True:
        raise ValueError("Confirm the proposed masks before comparing geometry")
    cfg=validate_geometry_comparison(settings,session)
    p=session["prepared"]
    f=p.frames[0]
    if np.prod(f.shape)>500000:
        raise ValueError("Geometry comparison exceeds 500000 native pixels; no automatic cropping")
    b=cfg["block_size"]
    ny,nx=f.shape
    ty,tx=ny//b,nx//b
    if min(ty,tx)<2:
        raise ValueError("Insufficient complete native tiles")
    center=SkyCoord(*session["inputs"].anchor_icrs,unit=u.deg,frame="icrs")
    yy,xx=np.indices(f.shape)
    sky=f.wcs.pixel_to_world(xx,yy).icrs
    r=center.separation(sky).arcsec
    angle=center.position_angle(sky).deg
    region=(r>=cfg["region_inner_arcsec"])&(r<=cfg["region_outer_arcsec"])
    delta=np.abs((angle-cfg["holdout_pa_deg"]+180)%360-180)
    def tiles(a):
        return a[:ty*b,:tx*b].reshape(ty,b,tx,b).transpose(0,2,1,3)
    domain=tiles(region).any(axis=(2,3))
    held=domain&tiles(delta<=cfg["holdout_width_deg"]/2).all(axis=(2,3))
    train=domain&tiles(delta>cfg["holdout_width_deg"]/2).all(axis=(2,3))
    if not held.any():
        raise ValueError("No complete tiles in predeclared holdout sector")
    train &= distance_transform_cdt(~held,metric="chessboard")>cfg["buffer_tiles"]
    if not train.any():
        raise ValueError("No training tiles outside held-out buffer")
    config=session["config"]
    geo=config["geometry"]
    fit=config["fit"]
    result=geometry_candidates(p,masks_confirmed=True,anchor_icrs=session["inputs"].anchor_icrs,
        region=region,region_grid_id=f.native_grid_fingerprint,
        geometry_settings=dict(train_tiles=train,holdout_tiles=held,block_size=b,
            min_block_fraction=cfg["min_block_fraction"],buffer_tiles=cfg["buffer_tiles"],
            block_scales=cfg["block_scales"],seed=geo.inner,
            transition_start=geo.transition_start,transition_end=geo.transition_end,
            midpoint_bounds=(cfg["midpoint_lower"],cfg["midpoint_upper"]),
            delta_limits=cfg["delta_limits"],delta_scales=cfg["delta_scales"],
            profile_initial=np.exp(fit["initial"]).reshape(-1,3),
            profile_bounds=tuple(np.exp(v).reshape(-1,3) for v in fit["bounds"]),
            max_nfev=cfg["max_nfev"]))
    result["authored_comparison"]=cfg
    result["prepared_identity"]=geometry_session_identity(session)
    result["observed_block_means_sha256"]=numeric_sha256(result["observed_block_means"])
    return result


def geometry_session_identity(session):
    """Identity of the prepared inputs and full authored launch settings."""
    p=session["prepared"]
    return {"project_id":session["inputs"].project_id,
            "draft_sha256":session["inputs"].draft_sha256,
            "frames":tuple(f.native_input_sha256 for f in p.frames),
            "scenes":tuple(s.revision for s in p.proposed_scenes),
            "corrections":tuple(tuple(c.sha256 for c in cs) for cs in p.corrections),
            "psfs":tuple(__import__("hashlib").sha256(k.kernel.tobytes()).hexdigest() for k in p.psfs),
            "settings_sha256":__import__("hashlib").sha256(json.dumps(
                session["config"]["authored"],sort_keys=True,allow_nan=False).encode()).hexdigest()}


def geometry_candidate_usable(candidate, mode, nbands):
    n={"fixed":0,"constant":4,"variable":8}[mode]+3*nbands
    return (candidate["success"] and not candidate["boundary"]
            and candidate["jacobian_rank_with_penalty"]==n)


def resolve_launch_geometry(session, mode, *, confirmed):
    """Use an explicitly confirmed supplied hypothesis or a reviewed candidate."""
    if confirmed is not True:
        raise ValueError("Explicit geometry confirmation required")
    if mode is None:
        return session["config"]["geometry"],None
    from lsbpipe.photometry.geometry_inference import reviewed_geometry_candidate
    result=session.get("geometry_comparison")
    if (result is None or result.get("prepared_identity")!=geometry_session_identity(session)
            or mode not in result["candidates"]):
        raise ValueError("Geometry comparison is absent or stale")
    if not geometry_candidate_usable(result["candidates"][mode],mode,len(result["band_order"])):
        raise ValueError("Candidate failed, reached bounds or lacks full penalized Jacobian rank")
    geo=reviewed_geometry_candidate(result,mode,confirmed=True)
    # Keep support, metrics and all hypotheses, not large model block arrays.
    candidates={}
    for key,row in result["candidates"].items():
        candidates[key]={k:(v.tolist() if isinstance(v,np.ndarray) else v)
                         for k,v in row.items() if k!="prediction"}
    evidence={"status":result["status"],"selected_mode":mode,
        "score_kind":result["score_kind"],"fixed_reference":"SUPPLIED_INNER_ELLIPSE",
        "settings":result["authored_comparison"],"solver_configuration":result["configuration"],
        "prepared_identity":result["prepared_identity"],"inputs":result["inputs"],
        "grid_id":result["grid_id"],"anchor_icrs":result["anchor_icrs"],
        "band_order":result["band_order"],"region_sha256":result["region_sha256"],
        "common_valid_sha256":result["common_valid_sha256"],
        "train_tiles_sha256":result["train_tiles_sha256"],
        "holdout_tiles_sha256":result["holdout_tiles_sha256"],
        "observed_block_means_sha256":result["observed_block_means_sha256"],
        "eligible_training_blocks":int(result["train"].sum()),
        "eligible_holdout_blocks":int(result["holdout"].sum()),
        "candidates":candidates,"annular_holdout_independent_of_geometry_selection":False,
        "geometry_uncertainty_propagated":False}
    return geo,evidence
