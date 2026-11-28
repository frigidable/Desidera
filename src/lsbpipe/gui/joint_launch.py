"""Explicit JSON settings and staged joint launch, with no scientific defaults."""
from __future__ import annotations

import json
from pathlib import Path
import numpy as np

from lsbpipe.photometry.radial_models import EllipseNode, NestedEllipse
from lsbpipe.photometry.stellar_contamination import RayMask
from lsbpipe.photometry.native_workflow import (
    prepare_scene_candidates, run_reviewed_annular_workflow,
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


def run_joint_launch(session,*,masks_confirmed,geometry_confirmed):
    config=session["config"]
    inputs=session["inputs"]
    out=run_reviewed_annular_workflow(session["prepared"],masks_confirmed=masks_confirmed,
        geometry_confirmed=geometry_confirmed,geometry=config["geometry"],
        anchor_icrs=inputs.anchor_icrs,annular_settings=config["annular"],
        covariance_settings=config["covariance"],fit_settings=config["fit"],
        asymptotic_settings=config["asymptotic"])
    out["fit"]["native_launch_evidence"]={
        "project_id":inputs.project_id,"source_triplet":inputs.source_triplet,
        "scene_draft_sha256":inputs.draft_sha256,"bands":inputs.evidence,
        "settings":config["authored"],"compact_source_subtraction":False,
        "geometry_kind":"EXPLICIT_REVIEWED_HYPOTHESIS_NOT_OPTIMIZED",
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
