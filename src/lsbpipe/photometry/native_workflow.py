"""Staged, opt-in native annular photometry workflow.

A candidate scene or geometry is never adopted implicitly. No network calls,
FITS writes, automatic mask restoration or calibrated uncertainties.
"""
from __future__ import annotations

from dataclasses import dataclass, field, asdict
from collections.abc import Mapping
import copy
from hashlib import sha256
import json
import numpy as np

from .contracts import NativeBandFrame, PSFDescription
from lsbpipe.scene import SceneState
from .stellar_contamination import fit_native_independent_sky_halo
from .native_annular_diagnostic import (
    NativeCorrection, common_native_validity, prepare_native_annuli,
    fit_native_covariance_sersic,
)
from .geometry_inference import fit_native_geometry_candidates, reviewed_geometry_candidate
from .radial_models import EllipseNode, NestedEllipse
from .sky_masks import native_boolean_mask_sha256
from .block_covariance import native_scene_block_covariance
from .annular_export import export_annular_diagnostic
from .asymptotic_diagnostic import asymptotic_flux_diagnostic
from .uncertainty_budget import STATUS


class WorkflowBlocked(ValueError):
    """An explicit scientific/input gate stopped the diagnostic workflow."""

    def __init__(self, stage, reason):
        self.stage = stage
        self.reason = str(reason)
        super().__init__(f"{stage}: {self.reason}")


def _stage(stage, fn, *args, **kwargs):
    try:
        return fn(*args, **kwargs)
    except (ValueError, np.linalg.LinAlgError) as exc:
        raise WorkflowBlocked(stage, exc) from exc


@dataclass(frozen=True)
class SceneCandidates:
    frames: tuple
    original_scenes: tuple
    proposed_scenes: tuple
    halo_fits: tuple
    corrections: tuple
    psfs: tuple
    psf_identities: tuple
    status: str = STATUS


def prepare_scene_candidates(frames, scenes, *, halo_settings, compact_sources,
                             psfs, psf_identities):
    """Fit independent sky/halo candidates and propose additional layers.

    halo_settings are explicit ordered per-band keyword mappings for the
    existing fit_native_independent_sky_halo API. Compact-source corrections
    may be None. PSF identities are ordered (input SHA256, grid fingerprint)
    pairs. Neither scene nor FITS is mutated.
    """
    frames, scenes, settings, compact, psfs, identities = map(
        tuple, (frames, scenes, halo_settings, compact_sources, psfs, psf_identities))
    if not frames or any(len(v)!=len(frames) for v in
                         (scenes, settings, compact, psfs, identities)):
        raise WorkflowBlocked("INPUT", "One explicit input set per band required")
    if any(not isinstance(f,NativeBandFrame) for f in frames):
        raise WorkflowBlocked("INPUT", "Validated native frames required")
    if len({f.band for f in frames})!=len(frames):
        raise WorkflowBlocked("INPUT", "Duplicate native band")
    _stage("INPUT",common_native_validity,frames,scenes)
    proposed=[]; fits=[]; corrections=[]
    for f,s,k,c,p,identity in zip(frames,scenes,settings,compact,psfs,identities):
        if (not isinstance(k,Mapping) or "compact_sources" in k
                or (c is not None and (not isinstance(c,NativeCorrection)
                                        or c.kind!="compact_sources"))):
            raise WorkflowBlocked("INPUT", "Explicit halo settings and compact-source correction required")
        if (not isinstance(p,PSFDescription) or p.state!="EMPIRICAL_KERNEL"
                or tuple(identity)!=(f.native_input_sha256,f.native_grid_fingerprint)):
            raise WorkflowBlocked("INPUT", "PSF identity mismatch")
        h=_stage(f"SKY_HALO_{f.band}",fit_native_independent_sky_halo,
                 f,s,compact_sources=c,**dict(k))
        candidate=s
        for layer in h["proposed_layers"]:
            candidate=_stage(f"MASK_PROPOSAL_{f.band}",candidate.with_layer,layer)
        proposed.append(candidate);fits.append(h)
        corrections.append((h["sky"],h["halo"])+(() if c is None else (c,)))
    return SceneCandidates(frames,scenes,tuple(proposed),tuple(fits),
                           tuple(corrections),psfs,tuple(map(tuple,identities)))


def geometry_candidates(prepared, *, masks_confirmed, anchor_icrs, region,
                        region_grid_id, geometry_settings):
    """Fit geometry hypotheses only after explicit review of proposed masks."""
    if not isinstance(prepared,SceneCandidates) or masks_confirmed is not True:
        raise WorkflowBlocked("MASK_REVIEW", "Review and confirm proposed stellar masks first")
    return _stage("GEOMETRY",fit_native_geometry_candidates,
        prepared.frames,prepared.proposed_scenes,anchor_icrs=anchor_icrs,
        corrections_by_band=prepared.corrections,psfs=prepared.psfs,
        psf_identities=prepared.psf_identities,region=region,
        region_grid_id=region_grid_id,**dict(geometry_settings))


def run_reviewed_annular_workflow(prepared, *, masks_confirmed, geometry_confirmed,
                                   geometry, anchor_icrs, annular_settings,
                                   covariance_settings, fit_settings,
                                   output=None, render=False, asymptotic_settings=None,
                                   publication=False):
    """Measure, estimate conditional covariance, fit and optionally export.

    geometry is an explicitly reviewed NestedEllipse (which may come from
    geometry_candidates and reviewed_geometry_candidate). There is no
    automatic fallback to another mask, radial limit, noise or geometry
    hypothesis. A failed or boundary/rank-deficient fit is not exported
    as a successful result. Training/holdout statistics are conditional.
    """
    if not isinstance(prepared,SceneCandidates) or masks_confirmed is not True:
        raise WorkflowBlocked("MASK_REVIEW", "Explicit review of the proposed scene required")
    if geometry_confirmed is not True or not isinstance(geometry,NestedEllipse):
        raise WorkflowBlocked("GEOMETRY_REVIEW", "Explicit reviewed nested geometry required")
    if not isinstance(publication,bool) or (publication and output is None):
        raise WorkflowBlocked("EXPORT", "Six-figure publication export requires an explicit output path")
    frames, scenes=prepared.frames,prepared.proposed_scenes
    common=_stage("COMMON_SUPPORT",common_native_validity,frames,scenes)
    if not common.any():
        raise WorkflowBlocked("COMMON_SUPPORT", "No common valid pixels")
    ann=dict(annular_settings)
    if any(k in ann for k in ("common_valid","retain_pixel_support","anchor_icrs",
                               "corrections","psf","psf_input_sha256","psf_grid_id",
                               "retain_full_aperture_operator")):
        raise WorkflowBlocked("INPUT", "Annular settings cannot override native identities or support")
    records=[]
    for f,s,c,p,identity in zip(frames,scenes,prepared.corrections,
                                  prepared.psfs,prepared.psf_identities):
        rec=_stage(f"ANNULI_{f.band}",prepare_native_annuli,
            f,s,geometry,anchor_icrs=anchor_icrs,corrections=c,psf=p,
            psf_input_sha256=identity[0],psf_grid_id=identity[1],
            common_valid=common,retain_pixel_support=True,
            retain_full_aperture_operator=asymptotic_settings is not None,**ann)
        # Require finite PSF support around measured pixels, separately
        # from the in-frame ring coverage (not a full contour certificate).
        yy,xx=np.nonzero(rec["ring_index"]>=0)
        hy,hx=np.asarray(p.kernel.shape)//2
        if (not len(yy) or yy.min()<hy or xx.min()<hx
                or yy.max()+hy>=f.shape[0] or xx.max()+hx>=f.shape[1]):
            raise WorkflowBlocked(f"ANNULI_{f.band}", "Measured support lacks full finite PSF footprint")
        records.append(rec)
    records=tuple(records)
    tr=np.asarray(fit_settings["train_rings"])
    te=np.asarray(fit_settings["test_rings"])
    nr=len(records[0]["ring_edges_arcsec"])-1
    if (tr.shape!=(nr,) or te.shape!=(nr,) or tr.dtype.kind!="b"
            or te.dtype.kind!="b" or not tr.any() or np.any(tr&te)):
        raise WorkflowBlocked("COVERAGE", "Explicit disjoint training and test rings required")
    if any(np.any((tr|te)&~r["coverage"]["eligible"]) for r in records):
        raise WorkflowBlocked("COVERAGE", "Requested rings fail contiguous coverage; no automatic truncation")
    covariance=_stage("COVARIANCE",native_scene_block_covariance,
                      frames,records,prepared.halo_fits,**dict(covariance_settings))
    fit=_stage("GLS",fit_native_covariance_sersic,records,covariance,**dict(fit_settings))
    if (not fit["success"] or fit["boundary"]
            or fit["conditional_parameter_covariance"] is None):
        raise WorkflowBlocked("GLS", "Fit failed, reached a boundary, or lacks full-rank conditional covariance")
    if te.any() and fit["holdout"] is None:
        raise WorkflowBlocked("HOLDOUT", "Requested predictive check unavailable")
    fit["workflow"]={"status":STATUS,"masks_explicitly_reviewed":True,
                     "geometry_explicitly_reviewed":True,
                     "observed_finite_psf_support":True,
                     "full_geometry_containment_verified":False,
                     "contamination":[{"band":f.band,
                        "sky_coefficients":h["sky_coefficients"].tolist(),
                        "amplitude":h["amplitude"],"sky_condition":h["sky_condition"],
                        "holdout_rmse":h["holdout_rmse"],"block_counts":list(h["counts"]),
                        "background_exclusions":h["background_exclusions"],
                        "background_exclusion_policy":h["background_exclusion_policy"],
                        "n_background_intersecting_complete_blocks":h["n_background_intersecting_complete_blocks"]}
                        for f,h in zip(frames,prepared.halo_fits)],
                     "science_adopted":False,
                     "noise_role_policy":covariance["noise_role_policy"],
                     "matched_calibration_tiles":covariance["matched_far_control_tiles"],
                     "external_validation":covariance["external_validation"]}
    if asymptotic_settings is not None:
        fit["asymptotic_diagnostic"]=_stage("ASYMPTOTIC",asymptotic_flux_diagnostic,
            records,covariance["covariance"],fit,**dict(asymptotic_settings))
    manifest=None
    if output is not None:
        context=None
        if publication:
            context={"frames":frames,"scenes":scenes,"psfs":prepared.psfs,
                     "corrections_by_band":prepared.corrections}
        manifest=_stage("EXPORT",export_annular_diagnostic,output,records,
                        covariance["covariance"],fit,render=render,publication_context=context)
    return {"status":STATUS,"stage":"DIAGNOSTIC_COMPLETE","records":records,
            "covariance":covariance,"fit":fit,"manifest":manifest,
            "science_adopted":False,"covariance_calibrated":False}

def _review_json_sha(value):
    """Canonical JSON identity, including recursively frozen metadata."""
    def plain(v):
        if isinstance(v,Mapping):
            return {k:plain(x) for k,x in v.items()}
        if isinstance(v,(list,tuple)):
            return [plain(x) for x in v]
        return v
    return sha256(json.dumps(plain(value),sort_keys=True,separators=(",",":"),
                             allow_nan=False).encode("utf-8")).hexdigest()


@dataclass(frozen=True,eq=False)
class ReviewedJointSceneInputs:
    """14g.1 explicit, immutable input review for the g/r diagnostic branch.

    One native brick/grid, reviewed SceneState per band, finite PSF per
    observation, and an explicit Boolean candidate region. Common support
    is region & native photometry validity & ownership in BOTH bands.
    Invalid pixels are never restored. The input is raw signed nMgy/pixel
    (no assumed zero sky, halo subtraction, or calibration correction).

    PSF identities use the existing (native input SHA, WCS fingerprint)
    contract. The caller is responsible for verifying original FITS and
    PSF provenance; these identifiers do not certify physical wings,
    spatial applicability, scientific adoption, or independent QA.
    Geometry is a reviewed common reference ellipse, not an adopted fit.
    A review digest binds the content, including sky-only mask changes,
    PSF kernel/provenance, and source evidence. It is not an authenticated
    receipt. No fitting, network calls, writes, or GUI side effects.
    """
    frames: tuple
    scenes: tuple
    psfs: tuple
    psf_identities: tuple
    band_order: tuple
    anchor_icrs: tuple
    reference_geometry: EllipseNode
    region: np.ndarray = field(repr=False)
    region_grid_id: str
    masks_confirmed: bool
    geometry_confirmed: bool
    common_support: np.ndarray = field(init=False,repr=False)
    review_sha256: str = field(init=False)

    def __post_init__(self):
        if self.masks_confirmed is not True:
            raise WorkflowBlocked("MASK_REVIEW","Explicit reviewed scene required")
        if self.geometry_confirmed is not True or not isinstance(self.reference_geometry,EllipseNode):
            raise WorkflowBlocked("GEOMETRY_REVIEW","Explicit reviewed reference ellipse required")
        frames,scenes,psfs,identities,bands=map(tuple,(self.frames,self.scenes,self.psfs,
                                                    self.psf_identities,self.band_order))
        # Scope of the first integrated joint solver, not a statement about
        # validity of other optical filters in existing annular workflows.
        if (bands!=("g","r") or any(len(v)!=2 for v in (frames,scenes,psfs,identities))
                or any(not isinstance(f,NativeBandFrame) for f in frames)
                or tuple(f.band for f in frames)!=bands
                or any(not isinstance(s,SceneState) for s in scenes)):
            raise WorkflowBlocked("INPUT","Explicit ordered g/r native frame and scene pair required")
        if scenes[0].target_id!=scenes[1].target_id:
            raise WorkflowBlocked("INPUT","Scene target identities differ")
        first=frames[0];grid=first.native_grid_fingerprint
        if self.region_grid_id!=grid:
            raise WorkflowBlocked("INPUT","Region native grid differs")
        pos=tuple(self.anchor_icrs)
        if (len(pos)!=2 or any(isinstance(v,(bool,np.bool_,str)) or
                not isinstance(v,(int,float,np.integer,np.floating)) for v in pos)
                or not np.isfinite(pos).all() or not 0<=pos[0]<360 or not -90<=pos[1]<=90):
            raise WorkflowBlocked("INPUT","Invalid reference ICRS anchor")
        pos=tuple(map(float,pos))
        region=np.asarray(self.region)
        if region.shape!=first.shape or region.dtype.kind!="b" or not region.any():
            raise WorkflowBlocked("INPUT","Nonempty Boolean region on exact native grid required")
        region=np.frombuffer(region.tobytes(order="C"),dtype=bool).reshape(first.shape)
        common=_stage("COMMON_SUPPORT",common_native_validity,frames,scenes)
        support=common & region
        metadata=[]
        normalized=[]
        for f,s,p,identity in zip(frames,scenes,psfs,identities):
            if (not isinstance(identity,(tuple,list)) or
                    tuple(identity)!=(f.native_input_sha256,f.native_grid_fingerprint)
                    or not isinstance(p,PSFDescription) or p.state!="EMPIRICAL_KERNEL"
                    or not p.provenance or not np.isclose(p.kernel.sum(),1.,rtol=1e-10,atol=1e-10)):
                raise WorkflowBlocked("PSF_LINEAGE","Explicit matching finite normalized PSF and provenance required")
            support &= ~f.mask_reasons["NPRIMARY"]
            normalized.append(tuple(identity))
            metadata.append(dict(band=f.band,dataset_id=f.dataset_id,
                    native_input_sha256=f.native_input_sha256,grid_id=f.native_grid_fingerprint,
                    source_evidence_sha256=_review_json_sha(f.source_evidence),
                    mask_policy=f.policy.to_dict(),scene_sha256=_review_json_sha(s.to_dict()),
                    psf_kernel_shape=list(p.kernel.shape),
                    psf_kernel_sha256=sha256(p.kernel.tobytes(order="C")).hexdigest(),
                    psf_provenance_sha256=_review_json_sha(p.provenance)))
        yy,xx=np.nonzero(support)
        if not yy.size:
            raise WorkflowBlocked("COMMON_SUPPORT","No common owned valid pixels in requested region")
        for f,p in zip(frames,psfs):
            hy,hx=np.asarray(p.kernel.shape)//2
            if (yy.min()<hy or xx.min()<hx or yy.max()+hy>=f.shape[0] or xx.max()+hx>=f.shape[1]):
                raise WorkflowBlocked("PSF_SUPPORT","Measured region lacks finite PSF model padding")
        support=np.frombuffer(support.tobytes(order="C"),dtype=bool).reshape(first.shape)
        digest=_review_json_sha(dict(schema="desidera.reviewed-joint-scene-inputs/1",
                    band_order=bands,target_id=scenes[0].target_id,grid_id=grid,
                    anchor_icrs=pos,reference_geometry=asdict(self.reference_geometry),
                    region_sha256=native_boolean_mask_sha256(region),
                    support_sha256=native_boolean_mask_sha256(support),
                    support_policy="COMMON_NATIVE_PHOTOMETRY_VALIDITY_AND_OWNERSHIP",
                    bands=metadata))
        for name,value in (("frames",frames),("scenes",scenes),("psfs",psfs),
                           ("psf_identities",tuple(normalized)),("band_order",bands),
                           ("anchor_icrs",pos),("region",region),("common_support",support),
                           ("review_sha256",digest)):
            object.__setattr__(self,name,value)

    @property
    def grid_id(self):
        return self.region_grid_id

    def require_review(self,expected_sha256):
        """Reject stale confirmation; caller retains prior reviewed digest."""
        if expected_sha256!=self.review_sha256:
            raise WorkflowBlocked("INPUT_REVIEW","Stale joint scene input review")
        return self

    def evidence(self):
        """Fresh JSON-safe diagnostic metadata; never science readiness."""
        return dict(schema="desidera.reviewed-joint-scene-inputs/1",
                    status="REVIEWED_INPUTS_DIAGNOSTIC_ONLY",
                    review_sha256=self.review_sha256,target_id=self.scenes[0].target_id,
                    band_order=list(self.band_order),grid_id=self.grid_id,
                    datasets=[f.dataset_id for f in self.frames],
                    native_input_sha256=[f.native_input_sha256 for f in self.frames],
                    scene_sha256=[_review_json_sha(s.to_dict()) for s in self.scenes],
                    psf_kernel_sha256=[sha256(p.kernel.tobytes(order="C")).hexdigest() for p in self.psfs],
                    psf_provenance_sha256=[_review_json_sha(p.provenance) for p in self.psfs],
                    anchor_icrs=list(self.anchor_icrs),reference_geometry=asdict(self.reference_geometry),
                    requested_region_sha256=native_boolean_mask_sha256(self.region),
                    common_support_sha256=native_boolean_mask_sha256(self.common_support),
                    requested_pixels=int(self.region.sum()),observed_pixels=int(self.common_support.sum()),
                    masks_explicitly_reviewed=True,geometry_reference_explicitly_reviewed=True,
                    ownership_required=True,original_fits_reverified=False,
                    sky_estimated=False,science_adopted=False,geometry_adopted=False,
                    covariance_calibrated=False,physical_psf_validated=False,
                    spatial_transfer_validated=False,independent_validation=False)

def _joint_reference_coordinates(inputs):
    """Native pixel-center small-field offsets, as in annular diagnostics."""
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    f=inputs.frames[0]
    center=SkyCoord(ra=inputs.anchor_icrs[0]*u.deg,
                    dec=inputs.anchor_icrs[1]*u.deg,frame="icrs")
    w=f.wcs
    g=inputs.reference_geometry
    pa=np.deg2rad(g.pa_deg)
    radius=np.empty(f.shape,float)
    east_grid=np.empty(f.shape,float);north_grid=np.empty(f.shape,float)
    for start in range(0,f.shape[0],128):
        stop=min(start+128,f.shape[0])
        yy,xx=np.mgrid[start:stop,:f.shape[1]]
        coords=w.pixel_to_world(xx,yy).icrs
        sep=center.separation(coords)
        if not np.isfinite(sep.deg).all() or np.max(sep.deg)>.5:
            raise ValueError("Small-field tangent-plane diagnostic restricted to 0.5 degree")
        angle=center.position_angle(coords).rad
        east_grid[start:stop]=sep.arcsec*np.sin(angle)
        north_grid[start:stop]=sep.arcsec*np.cos(angle)
        east=east_grid[start:stop]-g.east_arcsec
        north=north_grid[start:stop]-g.north_arcsec
        radius[start:stop]=np.hypot(east*np.sin(pa)+north*np.cos(pa),
                                   (east*np.cos(pa)-north*np.sin(pa))/g.q)
    return east_grid,north_grid,radius



def _joint_compact_template(inputs,compact,kernels):
    """Explicit finite compact hypothesis in the reviewed native crop."""
    from scipy.signal import fftconvolve
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from .radial_models import native_finite_elliptical_template
    if compact is None:
        return None,None,dict(mode="GALAXY_ONLY")
    if not isinstance(compact,Mapping):
        raise ValueError("Explicit compact hypothesis mapping required")
    mode=compact.get("mode")
    base={"mode","source_id","center_xy","grid_id","input_review_sha256"}
    morph={"shape_r_arcsec","shape_e1","shape_e2"}
    if mode not in ("POINT","ELLIPTICAL_EXP","ELLIPTICAL_DEV"):
        raise ValueError("Unknown compact hypothesis")
    if (set(compact)!=(base if mode=="POINT" else base|morph)
            or compact["grid_id"]!=inputs.grid_id
            or compact["input_review_sha256"]!=inputs.review_sha256
            or not isinstance(compact["source_id"],str) or not compact["source_id"].strip()):
        raise ValueError("Compact hypothesis identity or fields differ")
    xy=np.asarray(compact["center_xy"])
    shape=inputs.frames[0].shape
    if (xy.shape!=(2,) or xy.dtype.kind not in "fiu" or not np.isfinite(xy).all()
            or not 0<=xy[0]<shape[1] or not 0<=xy[1]<shape[0]):
        raise ValueError("Invalid compact native center")
    cx,cy=map(float,xy)
    ix,iy=int(np.floor(cx)),int(np.floor(cy))
    # The center is in the reviewed grid; no automatic recentering.
    spec=dict(mode=mode,source_id=compact["source_id"],center_xy=[cx,cy],
              grid_id=inputs.grid_id,input_review_sha256=inputs.review_sha256)
    if mode=="POINT":
        point=np.zeros(shape)
        for k in kernels.values():
            hy,hx=np.asarray(k.shape)//2
            if ix-hx<0 or iy-hy<0 or ix+1+hx>=shape[1] or iy+1+hy>=shape[0]:
                raise ValueError("Point template lacks full finite PSF padding")
        for dy in (0,1):
            for dx in (0,1):
                point[iy+dy,ix+dx]=(1-abs(cy-iy-dy))*(1-abs(cx-ix-dx))
        images=[fftconvolve(point,kernels[b],mode="same") for b in inputs.band_order]
        qa=dict(status="FINITE_POINT_HYPOTHESIS",amplitude_kind="FINITE_INTRINSIC_COMPONENT_FLUX",
                science_adopted=False,covariance_calibrated=False,independent_validation=False)
    else:
        values=np.asarray([compact[k] for k in ("shape_r_arcsec","shape_e1","shape_e2")])
        if values.shape!=(3,) or values.dtype.kind not in "fiu" or not np.isfinite(values).all():
            raise ValueError("Invalid catalogue compact morphology")
        source=dict(zip(("shape_r_arcsec","shape_e1","shape_e2"),map(float,values)))
        spec.update(source)
        center=SkyCoord(ra=inputs.anchor_icrs[0]*u.deg,
                        dec=inputs.anchor_icrs[1]*u.deg,frame="icrs")
        coords=inputs.frames[0].wcs.pixel_to_world(
            np.array([cx-.5,cx+.5,cx,cx]),np.array([cy,cy,cy-.5,cy+.5])).icrs
        sep=center.separation(coords)
        if not np.isfinite(sep.deg).all() or np.max(sep.deg)>.5:
            raise ValueError("Compact WCS outside small-field diagnostic")
        pa=center.position_angle(coords).rad
        e,n=sep.arcsec*np.sin(pa),sep.arcsec*np.cos(pa)
        jac=np.array([[e[1]-e[0],e[3]-e[2]],[n[1]-n[0],n[3]-n[2]]])
        qa,images=native_finite_elliptical_template(shape,cx,cy,jac,source,
                  1. if mode=="ELLIPTICAL_EXP" else 4.,kernels,
                  band_order=inputs.band_order,grid_id=inputs.grid_id)
        if images is None:
            raise ValueError("Compact template blocked: "+qa["status"])
    for im in images:
        if (im.shape!=shape or not np.isfinite(im).all() or im.min()<-1e-12
                or not np.isclose(im.sum(),1.,rtol=1e-10,atol=1e-12)):
            raise ValueError("Incomplete finite compact response")
    return dict(zip(inputs.band_order,images)),qa,spec





def _joint_geometry_entry_bound(grouping,kernel):
    """Conservative nonzero-entry upper bound BEFORE sparse allocation.

    Each row can contain at most the area of its PSF-padded bounding box.
    Includes possible tiny positive FFT roundoff; does not threshold mass.
    This is an entry-count budget, not a process-memory estimate.
    """
    from scipy.ndimage import find_objects
    groups=grouping["groups"]
    ny,nx=groups.shape
    hy,hx=map(int,np.asarray(kernel.shape)//2)
    bound=0
    for sl in find_objects(groups+1,max_label=len(grouping["counts"])):
        if sl is None:
            raise ValueError("Empty geometry group")
        sy,sx=sl
        bound+=(min(ny,sy.stop+hy)-max(0,sy.start-hy))*(
                min(nx,sx.stop+hx)-max(0,sx.start-hx))
    return bound



@dataclass(frozen=True,eq=False)
class ReviewedExternalSkyPiece:
    """One explicitly reviewed native sky crop, bound to a target review.

    Parent identities for different crops of the same brick are caller-
    supplied provenance, not authenticated FITS verification. Each piece
    uses its own finite PSF and explicit SKY_TRAIN scene, without resampling.
    """
    frame: NativeBandFrame
    scene: SceneState
    psf: PSFDescription
    psf_identity: tuple
    target_review_sha256: str
    masks_confirmed: bool
    review_sha256: str = field(init=False)

    def __post_init__(self):
        f,s,p=self.frame,self.scene,self.psf
        if (self.masks_confirmed is not True or not isinstance(f,NativeBandFrame)
                or not isinstance(s,SceneState) or not isinstance(p,PSFDescription)
                or s.grid_id!=f.native_grid_fingerprint or s.band!=f.band or s.shape!=f.shape
                or p.state!="EMPIRICAL_KERNEL" or not p.provenance
                or not np.isclose(p.kernel.sum(),1.,rtol=1e-10,atol=1e-10)
                or tuple(self.psf_identity)!=(f.native_input_sha256,f.native_grid_fingerprint)
                or not isinstance(self.target_review_sha256,str)
                or len(self.target_review_sha256)!=64
                or any(c not in "0123456789abcdef" for c in self.target_review_sha256)):
            raise ValueError("Invalid reviewed external sky piece")
        object.__setattr__(self,"psf_identity",tuple(self.psf_identity))
        object.__setattr__(self,"review_sha256",_review_json_sha(self.evidence()))

    def evidence(self):
        f,s,p=self.frame,self.scene,self.psf
        return dict(schema="desidera.reviewed-external-sky-piece/1",
                    target_review_sha256=self.target_review_sha256,dataset_id=f.dataset_id,
                    grid_id=f.native_grid_fingerprint,native_input_sha256=f.native_input_sha256,
                    source_evidence_sha256=_review_json_sha(f.source_evidence),
                    scene_sha256=_review_json_sha(s.to_dict()),mask_policy=f.policy.to_dict(),
                    psf_kernel_sha256=sha256(p.kernel.tobytes(order="C")).hexdigest(),
                    psf_provenance_sha256=_review_json_sha(p.provenance),
                    mask_confirmed=True,science_adopted=False,physical_psf_validated=False)


def _external_spherical_coordinates(frame,anchor,pad):
    """Analytic coordinate padding only; observed data stay on native grid."""
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    center=SkyCoord(ra=anchor[0]*u.deg,dec=anchor[1]*u.deg,frame="icrs")
    w=frame.wcs
    ny,nx=frame.shape
    e=np.empty((ny+2*pad,nx+2*pad));n=np.empty_like(e)
    for y in range(0,len(e),128):
        stop=min(y+128,len(e))
        yy,xx=np.mgrid[y-pad:stop-pad,-pad:nx+pad]
        coords=w.pixel_to_world(xx,yy).icrs
        sep=center.separation(coords)
        if not np.isfinite(sep.deg).all() or np.max(sep.deg)>.5:
            raise ValueError("External sky small-field limit exceeded")
        pa=center.position_angle(coords).rad
        e[y:stop]=sep.arcsec*np.sin(pa);n[y:stop]=sep.arcsec*np.cos(pa)
    return e,n


def _joint_multibrick_sky(inputs,grouping,east,north,config,pieces,expected,
                         compact,max_work_pixels,max_response_elements,target_entries):
    """Separate native sky grids; shared-free solver only in this release.

    One crop per brick/band, explicit ownership, same local pixel area,
    common tangent coordinates and a conservative target radial guard.
    Independent native pixel/band noise is conditional, including across
    overlapping survey exposures. No claim of measured cross-brick noise.
    """
    from scipy.spatial import ConvexHull,QhullError
    from lsbpipe.scene import evaluate_mask,Operation
    from .spatial_inference import (native_external_sky_groups,native_hybrid_group_means,
                                    build_native_geometry_adjoint)
    if not isinstance(config,Mapping) or set(config)!={"degree","tile_size","omit_quadrant"}:
        raise ValueError("Explicit joint sky recipe required")
    degree=config["degree"];tile=config["tile_size"];omit=config["omit_quadrant"]
    if (degree not in ("constant","plane") or isinstance(tile,(bool,np.bool_))
            or not isinstance(tile,(int,np.integer)) or tile<1
            or (omit is not None and (isinstance(omit,(bool,np.bool_))
                 or not isinstance(omit,(int,np.integer)) or omit not in (0,1,2,3)))):
        raise ValueError("Invalid joint sky recipe")
    if not isinstance(pieces,(list,tuple)) or not pieces or not all(isinstance(p,ReviewedExternalSkyPiece) for p in pieces):
        raise ValueError("Explicit reviewed external sky pieces required")
    if not isinstance(expected,(list,tuple)) or tuple(expected)!=tuple(p.review_sha256 for p in pieces):
        raise ValueError("Stale external sky review")
    if any(p.target_review_sha256!=inputs.review_sha256 or
           p.review_sha256!=_review_json_sha(p.evidence()) for p in pieces):
        raise ValueError("External sky review is not bound to target")
    bands=inputs.band_order
    keys=[(p.frame.band,p.frame.brick) for p in pieces]
    if (any(b not in bands for b,_ in keys) or len(set(keys))!=len(keys)
            or keys!=sorted(keys,key=lambda k:(bands.index(k[0]),k[1]))
            or any(not any(k[0]==b for k in keys) for b in bands)):
        raise ValueError("One ordered external crop per brick/band required")
    if compact is not None and compact.get("mode")!="POINT":
        raise ValueError("Multibrick sky currently supports galaxy-only or point hypotheses")
    support=inputs.common_support;labels=grouping["groups"];counts=grouping["counts"]
    X=np.column_stack((np.ones(len(counts)),
        np.bincount(labels[support],weights=east[support]/100.,minlength=len(counts))/counts,
        np.bincount(labels[support],weights=north[support]/100.,minlength=len(counts))/counts))
    target_xy=np.column_stack((east[support],north[support]))
    # Guard the entire requested region, not only observed pixels. Margin
    # of two local pixel diagonals on each grid; local plane area only.
    target_radius=float(np.max(np.hypot(east[inputs.region],north[inputs.region])))
    target_area=inputs.frames[0].local_pixel_area_arcsec2
    point_world=None if compact is None else inputs.frames[0].wcs.pixel_to_world(*compact["center_xy"])
    used=target_entries;work=inputs.region.size
    external={};qa={}
    for j,b in enumerate(bands):
        tf=inputs.frames[j];parts=[];operators=[];metadata=[];data=[];variances=[];design=[];quadrants=[]
        start=0;band_entries=0
        for piece in (p for p in pieces if p.frame.band==b):
            f,s,p=piece.frame,piece.scene,piece.psf
            grid=f.native_grid_fingerprint
            if ((f.release,f.region)!=(tf.release,tf.region)
                    or s.target_id!=inputs.scenes[j].target_id
                    or not np.isclose(f.local_pixel_area_arcsec2,target_area,rtol=1e-8,atol=0.)):
                raise ValueError("External sky observation or local pixel area differs")
            # Same-brick crops must refer to the same native parent.
            if f.brick==tf.brick:
                def parent(frame):
                    ev=frame.source_evidence
                    return (ev.get("parent_native_input_sha256",frame.native_input_sha256),
                            ev.get("parent_grid_id",frame.native_grid_fingerprint))
                if parent(f)!=parent(tf):
                    raise ValueError("Same-brick external crop parent differs")
            hard=f.valid & ~f.mask_reasons["NPRIMARY"] & ~f.mask_reasons[f"SATUR_{b.upper()}"] & ~f.mask_reasons[f"ALLMASK_{b.upper()}"]
            safe=evaluate_mask(s,f.image_nMgy,f.invvar_nMgy2,grid_id=grid,
                               operation=Operation.SKY_FIT,observation_valid=hard).valid
            pad=int(max(np.asarray(p.kernel.shape)//2))+2
            work+=(f.shape[0]+2*pad)*(f.shape[1]+2*pad)
            if work>max_work_pixels:
                raise ValueError("Combined native sky coordinate work exceeds pixel budget")
            ep,np_=_external_spherical_coordinates(f,inputs.anchor_icrs,pad)
            sl=np.s_[pad:pad+f.shape[0],pad:pad+f.shape[1]]
            e,n=ep[sl],np_[sl]
            guard=target_radius+2*np.sqrt(2.)*(np.sqrt(target_area)+np.sqrt(f.local_pixel_area_arcsec2))
            if np.any(safe&(np.hypot(e,n)<=guard)):
                raise ValueError("External sky selection intersects conservative target guard")
            ext=native_external_sky_groups(f.image_nMgy,safe,e,n,brick=f.brick,
                                          tile_size=tile,grid_id=grid)
            if not len(ext["counts"]):
                raise ValueError("Reviewed external crop has no eligible sky blocks")
            keep=ext["groups"]>=0
            # An external point deposited bilinearly on its own native
            # grid can only illuminate this finite kernel bounding box.
            # Reject any intersection; no physical extended-wing claim.
            if point_world is not None:
                cx,cy=f.wcs.world_to_pixel(point_world)
                if not np.isfinite([cx,cy]).all():
                    raise ValueError("External point projection invalid")
                hy,hx=np.asarray(p.kernel.shape)//2
                yy,xx=np.nonzero(keep);ix=int(np.floor(cx));iy=int(np.floor(cy))
                if np.any((xx>=ix-hx)&(xx<=ix+1+hx)&(yy>=iy-hy)&(yy<=iy+1+hy)):
                    raise ValueError("External sky intersects finite point support")
            stat=native_hybrid_group_means(ext,{b:f.image_nMgy},band_order=(b,),
                                          grid_id=grid,ivars={b:f.invvar_nMgy2})
            padded=dict(ext,groups=np.pad(ext["groups"],pad,constant_values=-1))
            opgrid=_review_json_sha(dict(native_grid_id=grid,pad=pad,shape=list(ep.shape),
                                          coordinate_anchor=inputs.anchor_icrs))
            padded["grid_id"]=opgrid
            entries=_joint_geometry_entry_bound(padded,p.kernel)
            used+=entries;band_entries+=entries
            if used>max_response_elements:
                raise ValueError("Combined target/external response exceeds element budget")
            operators.append(build_native_geometry_adjoint(padded,p.kernel,ep,np_,grid_id=opgrid))
            rows=ext["records"];stop=start+len(rows)
            data.append(stat["mean"][:,0]);variances.append(stat["formal_mean_variance"][:,0])
            design.extend(r["design"][:3] for r in rows)
            quadrants.extend(r["quadrant"] for r in rows)
            detail=dict(review_sha256=piece.review_sha256,evidence=piece.evidence(),
                        grid_id=grid,operator_grid_id=opgrid,brick=f.brick,row_slice=[start,stop],
                        requested_safe_sha256=native_boolean_mask_sha256(safe),
                        measured_support_sha256=native_boolean_mask_sha256(keep),
                        n_requested_safe=int(safe.sum()),n_measured=int(keep.sum()),n_blocks=len(rows),
                        response_entry_bound=entries,analytic_padding_pixels=pad,
                        target_guard_arcsec=guard,finite_point_footprint_excluded=True)
            parts.append(dict(detail,grouping=ext));metadata.append(detail);start=stop
        E=np.asarray(design,float)
        try:
            hull=ConvexHull(E[:,1:]*100.)
            enclosed=all(float(np.max(target_xy@eq[:2]+eq[2]))<=1e-9 for eq in hull.equations)
        except QhullError:
            enclosed=False
        external[b]=dict(data=np.concatenate(data),variance=np.concatenate(variances),
                        design=E,quadrant=np.asarray(quadrants,int),full_target_hull=bool(enclosed),
                        geometry_operators=operators)
        qa[b]=dict(pieces=parts,piece_evidence=metadata,n_blocks=start,
                   n_requested_safe=sum(v["n_requested_safe"] for v in metadata),
                   n_measured=sum(v["n_measured"] for v in metadata),full_target_hull=bool(enclosed),
                   response_entry_bound=band_entries,
                   measured_support_sha256=_review_json_sha([v["measured_support_sha256"] for v in metadata]),
                   requested_safe_sha256=_review_json_sha([v["requested_safe_sha256"] for v in metadata]))
    spec=dict(degree=degree,tile_size=int(tile),omit_quadrant=None if omit is None else int(omit),
              sky_selection="EXPLICIT_REVIEWED_NATIVE_SKY_PIECES",
              external_review_sha256=list(expected),full_hull_not_fold_hull=True,
              same_native_pixel_area_required=True,point_finite_support_only=True,
              external_support_sha256={b:qa[b]["measured_support_sha256"] for b in bands},
              combined_response_entry_bound=used,combined_coordinate_pixels=work,
              cross_brick_noise_independence_assumed_not_validated=True)
    return X,external,qa,spec


def _joint_external_sky(inputs,grouping,east,north,radius,nodes,kernels,compact_images,
                        config,max_response_elements,target_response_elements,*,free_geometry=False):
    """Same-brick explicit sky controls; no inferred mask or omitted compact tail."""
    from scipy.spatial import ConvexHull,QhullError
    from lsbpipe.scene import evaluate_mask,Operation
    from .spatial_inference import (native_external_sky_groups,native_hybrid_group_means,
                                    native_hybrid_radial_response,build_native_geometry_adjoint)
    if not isinstance(config,Mapping) or set(config)!={"degree","tile_size","omit_quadrant"}:
        raise ValueError("Explicit joint sky degree, tile size and omitted quadrant required")
    degree=config["degree"];tile=config["tile_size"];omit=config["omit_quadrant"]
    if (degree not in ("constant","plane") or isinstance(tile,(bool,np.bool_))
            or not isinstance(tile,(int,np.integer)) or tile<1
            or (omit is not None and (isinstance(omit,(bool,np.bool_))
                or not isinstance(omit,(int,np.integer)) or omit not in (0,1,2,3)))):
        raise ValueError("Invalid joint sky recipe")
    grid=inputs.grid_id
    support=inputs.common_support
    bands=inputs.band_order
    target=grouping["groups"]
    counts=grouping["counts"]
    X=np.column_stack((np.ones(len(counts)),
        np.bincount(target[support],weights=east[support]/100.,minlength=len(counts))/counts,
        np.bincount(target[support],weights=north[support]/100.,minlength=len(counts))/counts))
    target_xy=np.column_stack((east[support],north[support]))
    external={};qa={};used=target_response_elements
    for f,s,b in zip(inputs.frames,inputs.scenes,bands):
        hard=f.valid & ~f.mask_reasons["NPRIMARY"] & ~f.mask_reasons[f"SATUR_{b.upper()}"] & ~f.mask_reasons[f"ALLMASK_{b.upper()}"]
        safe=evaluate_mask(s,f.image_nMgy,f.invvar_nMgy2,grid_id=grid,
                           operation=Operation.SKY_FIT,observation_valid=hard).valid
        if np.any(safe&inputs.region):
            raise ValueError("External sky selection intersects requested target region")
        ext=native_external_sky_groups(f.image_nMgy,safe,east,north,brick=f.brick,
                                        tile_size=tile,grid_id=grid)
        if not len(ext["counts"]):
            raise ValueError("No eligible external sky blocks")
        keep=ext["groups"]>=0
        # The frozen external model includes the diffuse tail but not the
        # compact tail. With amplitude <=100 nMgy, this numerical-zero
        # mass gate bounds omitted compact light by 1e-10 nMgy per band.
        tail=0. if compact_images is None else float(np.abs(compact_images[b][keep]).sum())
        if tail>1e-12:
            raise ValueError("External sky blocks intersect finite compact response")
        entries=(_joint_geometry_entry_bound(ext,kernels[b]) if free_geometry
                 else len(ext["counts"])*len(nodes))
        used+=entries
        if used>max_response_elements:
            raise ValueError("Combined target/external response exceeds element budget")
        stat=native_hybrid_group_means(ext,{b:f.image_nMgy},band_order=(b,),grid_id=grid,
                                      ivars={b:f.invvar_nMgy2})
        if free_geometry:
            op=build_native_geometry_adjoint(ext,kernels[b],east,north,grid_id=grid)
            operands=dict(geometry_operators=[op])
        else:
            resp=native_hybrid_radial_response(ext,radius,nodes,{b:kernels[b]},
                                              band_order=(b,),grid_id=grid)
            operands=dict(nodes=nodes,response=resp["response"][0])
        rows=ext["records"]
        design=np.asarray([r["design"][:3] for r in rows],float)
        quad=np.asarray([r["quadrant"] for r in rows],int)
        # Full hull, as in SKY-07a; not a separate fold hull. Require
        # ALL target supported pixel centers inside external centroid hull.
        xy=np.asarray([[r["x_pix"],r["y_pix"]] for r in rows],float)
        try:
            hull=ConvexHull(xy)
            enclosed=all(float(np.max(target_xy@eq[:2]+eq[2]))<=1e-9 for eq in hull.equations)
        except QhullError:
            enclosed=False
        external[b]=dict(data=stat["mean"][:,0],variance=stat["formal_mean_variance"][:,0],
                          design=design,quadrant=quad,full_target_hull=bool(enclosed),
                          **operands)
        qa[b]=dict(grouping=ext,requested_safe_sha256=native_boolean_mask_sha256(safe),
                   measured_support_sha256=native_boolean_mask_sha256(keep),
                   n_requested_safe=int(safe.sum()),n_measured=int(keep.sum()),
                   n_blocks=len(rows),full_target_hull=bool(enclosed),
                   omitted_compact_abs_mass=tail,response_entry_bound=entries)
    spec=dict(degree=degree,tile_size=int(tile),omit_quadrant=None if omit is None else int(omit),
              sky_selection="SCENE_SKY_TRAIN_ONLY",full_hull_not_fold_hull=True,
              compact_tail_max_abs_mass=1e-12,
              external_support_sha256={b:qa[b]["measured_support_sha256"] for b in bands},
              combined_response_entry_bound=used)
    return X,external,qa,spec



def _reviewed_aperture_edges(inputs,radius,edges,max_response_elements):
    """Explicit fixed reference aperture; never enlarge the reviewed region."""
    edges=np.asarray(edges)
    if (edges.ndim!=1 or len(edges)<2 or edges.dtype.kind not in "fiu"
            or not np.isfinite(edges).all() or edges[0]!=0 or np.any(np.diff(edges)<=0)):
        raise ValueError("Explicit increasing aperture edges starting at zero required")
    if len(inputs.band_order)*(len(edges)-1)**2>max_response_elements:
        raise ValueError("Formal aperture covariance exceeds element budget")
    edges=edges.astype(float,copy=True)
    geom=radius<edges[-1]
    if not geom.any() or np.any(geom&~inputs.region):
        raise ValueError("Aperture extends beyond reviewed target region")
    if np.any(geom[0]) or np.any(geom[-1]) or np.any(geom[:,0]) or np.any(geom[:,-1]):
        raise ValueError("Aperture touches native crop boundary")
    keep=geom&inputs.common_support
    if not keep.any():
        raise ValueError("No observed common support in aperture")
    rings=np.searchsorted(edges,radius[geom],side="right")-1
    if np.any(np.bincount(rings,minlength=len(edges)-1)==0):
        raise ValueError("Aperture ring has no geometric pixel centers")
    return edges,keep


def _joint_observed_growth(inputs,radius,edges,keep,skies,fit,compact_images,grouping,east,north):
    """TOTAL-10a measured curves on FIXED reference pixel-center apertures.

    Raw flux exists even when the scene fit fails. A supplied sky is a
    conditional correction; fitted sky/compact light requires admitted fit.
    Outer positive nuisance is NOT subtracted from observed pixels.
    Corrected curves retain the original white-IVAR contribution only;
    sky/compact/fit uncertainty and correlations are not propagated.
    No filling, extrapolation, empirical plateau, or adopted total.
    """
    from .radial_models import observed_native_apertures
    from .spatial_inference import native_hybrid_group_means
    bands=inputs.band_order;grid=inputs.grid_id
    images={f.band:f.image_nMgy for f in inputs.frames}
    ivars={f.band:f.invvar_nMgy2 for f in inputs.frames}
    def measure(im):
        return observed_native_apertures(radius,keep,im,ivars,edges,
                pixel_area_arcsec2=inputs.frames[0].local_pixel_area_arcsec2,
                band_order=bands,grid_id=grid)
    raw=measure(images)
    admitted=fit["status"]==STATUS
    sky_images=None
    if skies:
        sky_images={b:c.values for b,c in zip(bands,skies)}
    elif admitted:
        coeff=np.asarray(fit["sky_coefficients_nMgy_pix"])
        sky_images={}
        for j,b in enumerate(bands):
            if coeff.shape==(2,1):
                sky_images[b]=np.full(radius.shape,coeff[j,0])
            elif coeff.shape==(2,3):
                sky_images[b]=coeff[j,0]+coeff[j,1]*east/100.+coeff[j,2]*north/100.
            else:
                raise ValueError("Invalid fitted sky coefficient shape")
        check=native_hybrid_group_means(grouping,sky_images,band_order=bands,grid_id=grid)
        np.testing.assert_allclose(check["mean"],fit["target_sky_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
    corrected=None;diffuse=None;sky_flux=None;compact_flux=None
    if sky_images is not None:
        sky_flux=measure(sky_images)["raw_ring_flux_nMgy"]
        corrected_images={b:images[b]-sky_images[b] for b in bands}
        corrected=measure(corrected_images)
        np.testing.assert_allclose(raw["raw_ring_flux_nMgy"],
            corrected["raw_ring_flux_nMgy"]+sky_flux,rtol=1e-10,atol=1e-9)
        if admitted:
            if compact_images is not None:
                amplitude=np.asarray(fit["compact_flux_nMgy"])
                compact_maps={b:compact_images[b]*amplitude[j] for j,b in enumerate(bands)}
                check=native_hybrid_group_means(grouping,compact_maps,band_order=bands,grid_id=grid)
                np.testing.assert_allclose(grouping["counts"]@check["mean"],
                                fit["compact_support_nMgy"],rtol=1e-10,atol=1e-9)
                compact_flux=measure(compact_maps)["raw_ring_flux_nMgy"]
                diffuse=measure({b:corrected_images[b]-compact_maps[b] for b in bands})
            else:
                compact_flux=np.zeros_like(sky_flux)
                diffuse=corrected
            np.testing.assert_allclose(corrected["raw_ring_flux_nMgy"],
                diffuse["raw_ring_flux_nMgy"]+compact_flux,rtol=1e-10,atol=1e-9)
    def curve(record):
        if record is None:return None
        ring=record["raw_ring_flux_nMgy"]
        cum=record["raw_cumulative_flux_nMgy"]
        # Positive signed cumulative flux is required for AB/color; a
        # completely empty observed aperture is not zero luminosity.
        mags=[[float(22.5-2.5*np.log10(x)) if x>0 and n>0 else None
               for x in row] for row,n in zip(cum,raw["cumulative_counts"])]
        colors=[float(-2.5*np.log10(v[0]/v[1])) if n>0 and np.all(v>0) else None
                for v,n in zip(cum,raw["cumulative_counts"])]
        return dict(ring_flux_nMgy=ring.copy(),cumulative_flux_nMgy=cum.copy(),
                    cumulative_AB=mags,cumulative_gr=colors)
    return dict(status=STATUS,kind="FIXED_REFERENCE_OBSERVED_APERTURES",
                band_order=bands,grid_id=grid,edges_arcsec=edges.copy(),
                reference_geometry=asdict(inputs.reference_geometry),
                support_sha256=native_boolean_mask_sha256(keep),
                ring_counts=raw["ring_counts"],geometric_ring_counts=raw["geometric_ring_counts"],
                ring_coverage=raw["ring_coverage"],cumulative_coverage=raw["cumulative_coverage"],
                cumulative_counts=raw["cumulative_counts"],
                raw_observed=curve(raw),sky_corrected_observed=curve(corrected),
                conditional_diffuse_observed=curve(diffuse),
                sky_ring_flux_nMgy=sky_flux,compact_ring_flux_nMgy=compact_flux,
                formal_raw_ring_variance_nMgy2=raw["formal_ring_variance_nMgy2"],
                formal_raw_cumulative_covariance_nMgy2=raw["formal_cumulative_covariance_nMgy2"],
                uncertainty_kind="RAW_INDEPENDENT_PIXEL_IVAR_ONLY",
                sky_compact_uncertainty_propagated=False,nuisance_subtracted=False,
                aperture_geometry_adopted=False,fractional_pixel_weights=False,
                full_spherical_aperture_containment_verified=False,
                science_adopted=False,covariance_calibrated=False,
                masked_flux_reconstructed=False,empirical_asymptote_verified=False)



def _joint_model_aperture_correction(inputs,growth,radius,keep,east,north,fit,grouping,
                                    radial,step,free,max_response_elements):
    """Conditional model-only missing light and untruncated total.

    Measured apertures remain on the reviewed reference ellipse. Analytic
    intrinsic enclosed/tail terms refer to the fitted model's own ellipse
    at the same numerical semimajor axis. Their transfer to the full
    reference aperture includes geometry, sampling and finite PSF effects.
    No donor assignment, infilled image, empirical asymptote or covariance.
    """
    from scipy.signal import fftconvolve
    from scipy.special import gammaincinv,gammainc,gammaincc
    from .radial_models import sersic_intensity
    from .spatial_inference import native_hybrid_group_means
    meta=dict(kind="CONDITIONAL_MODEL_ONLY_APERTURE_AND_TOTAL",
              band_order=inputs.band_order,grid_id=inputs.grid_id,
              aperture_support_sha256=growth["support_sha256"],
              science_adopted=False,covariance_calibrated=False,
              masked_flux_reconstructed=False,independent_validation=False,
              empirical_asymptote_verified=False,conditional_covariance=None)
    if fit["status"]!=STATUS or growth["conditional_diffuse_observed"] is None:
        return dict(meta,status="BLOCKED_SCENE_FIT")
    edges=growth["edges_arcsec"]
    geom=radius<edges[-1]
    yy,xx=np.nonzero(geom)
    for psf in inputs.psfs:
        hy,hx=np.asarray(psf.kernel.shape)//2
        if (yy.min()<hy or xx.min()<hx or yy.max()+hy>=geom.shape[0]
                or xx.max()+hx>=geom.shape[1]):
            return dict(meta,status="BLOCKED_FULL_APERTURE_PSF_SUPPORT")
    g=inputs.reference_geometry
    node=np.asarray(fit["geometry_node"] if free else
                    [g.east_arcsec,g.north_arcsec,g.q,g.pa_deg],float)
    if free:
        x,y=east-node[0],north-node[1]
        pa=np.deg2rad(node[3])
        r=np.hypot(x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/node[2])
        intervals=r.max()/step
        if not np.isfinite(intervals) or intervals+2>max_response_elements:
            return dict(meta,status="BLOCKED_MODEL_RADIAL_BUDGET")
        nodes=np.arange(int(np.ceil(intervals))+2,dtype=float)*step
    else:
        r=radius
        nodes=radial["radial_nodes_arcsec"]
    pars=np.asarray(fit["parameters"],float)
    totals=np.asarray(fit["galaxy_total_nMgy"],float)
    bands=inputs.band_order
    # Render the same sampled radial model as the solver, not a newly
    # integrated pixel model. Full aperture padding is checked above.
    maps={}
    for j,(b,p) in enumerate(zip(bands,inputs.psfs)):
        intrinsic=np.interp(r,nodes,sersic_intensity(nodes,*pars[j]))
        maps[b]=fftconvolve(intrinsic,p.kernel,mode="same")
    means=native_hybrid_group_means(grouping,maps,band_order=bands,
                                    grid_id=inputs.grid_id)["mean"]
    np.testing.assert_allclose(grouping["counts"]@means,fit["galaxy_support_nMgy"],
                               rtol=1e-10,atol=1e-9)
    if "target_galaxy_mean_nMgy_pix" in fit:
        np.testing.assert_allclose(means,fit["target_galaxy_mean_nMgy_pix"],
                                   rtol=1e-10,atol=1e-12)
    else:
        predicted=np.column_stack([radial["response"][j]@sersic_intensity(nodes,*pars[j])
                                   for j in range(len(bands))])
        np.testing.assert_allclose(means,predicted,rtol=1e-10,atol=1e-12)
    ring=np.searchsorted(edges,radius,side="right")-1
    k=len(edges)-1
    def cumulative(mask):
        return np.cumsum(np.column_stack([
            np.bincount(ring[mask],weights=maps[b][mask],minlength=k)
            for b in bands]),axis=0)
    valid=cumulative(keep)
    full=cumulative(geom)
    missing=cumulative(geom&~keep)
    np.testing.assert_allclose(full,valid+missing,rtol=1e-10,atol=1e-9)
    if np.any(missing < -1e-9):
        raise ValueError("Negative missing diffuse model light")
    # Stable analytic tail in the model's OWN constant ellipse.
    re=pars[:,1];index=pars[:,2]
    z=gammaincinv(2*index,.5)[None,:]*(edges[1:,None]/re[None,:])**(1/index[None,:])
    enclosed=totals[None,:]*gammainc(2*index[None,:],z)
    tail=totals[None,:]*gammaincc(2*index[None,:],z)
    np.testing.assert_allclose(enclosed+tail,np.broadcast_to(totals,enclosed.shape),rtol=1e-10,atol=1e-9)
    observed=growth["conditional_diffuse_observed"]["cumulative_flux_nMgy"]
    hybrid_aperture=observed+missing
    transfer=enclosed-full
    hybrid_total=hybrid_aperture+transfer+tail
    np.testing.assert_allclose(hybrid_total,observed+totals[None,:]-valid,rtol=1e-10,atol=1e-9)
    def photometry(v):
        return dict(AB=[[float(22.5-2.5*np.log10(x)) if x>0 else None for x in row] for row in v],
                    gr=[float(-2.5*np.log10(row[0]/row[1])) if np.all(row>0) else None for row in v])
    return dict(meta,status=STATUS,edges_arcsec=edges.copy(),model_geometry_node=node.copy(),
                aperture_geometry="FIXED_REVIEWED_REFERENCE",
                analytic_enclosed_geometry="MODEL_OWN_ELLIPSE",
                transfer_kind="REFERENCE_CONVOLVED_TO_OWN_INTRINSIC_INCLUDES_GEOMETRY_SAMPLING_PSF",
                observed_diffuse_cumulative_nMgy=observed.copy(),
                model_observed_support_cumulative_nMgy=valid,
                model_full_reference_aperture_cumulative_nMgy=full,
                model_missing_cumulative_nMgy=missing,
                conditional_hybrid_reference_aperture_nMgy=hybrid_aperture,
                intrinsic_enclosed_at_own_geometry_nMgy=enclosed,
                intrinsic_outer_tail_at_own_geometry_nMgy=tail,
                model_transfer_nMgy=transfer,pure_model_total_nMgy=totals.copy(),
                conditional_hybrid_total_nMgy=hybrid_total,
                conditional_hybrid_total_photometry=photometry(hybrid_total),
                full_aperture_finite_psf_padding_verified=True,
                nuisance_subtracted=False,model_missing_light_integrated_only=True,
                total_kind="UNTRUNCATED_MODEL_DEPENDENT_EXTRAPOLATION")



def _joint_aperture_white_operands(inputs,growth,radius,keep,grouping,stats,
                                  external,external_qa,sky_spec,max_response_elements):
    """TOTAL-10b native overlap, before any fitted-parameter propagation.

    White noise assumes independent native pixels and independent bands.
    External blocks are disjoint from target groups within each band;
    same sky pixels in different bands do not imply measured independence.
    Prediction-only quadrant rows remain in the data order, with explicit
    false training flags. Coherent fit scales are not noise covariance.
    """
    from .block_covariance import native_aperture_group_overlap
    from .native_annular_diagnostic import numeric_sha256
    bands=inputs.band_order
    counts=grouping["counts"]
    groups=grouping["groups"]
    support=inputs.common_support
    if not np.array_equal(groups>=0,support):
        raise ValueError("Target group support differs from reviewed support")
    if native_boolean_mask_sha256(keep)!=growth["support_sha256"]:
        raise ValueError("Aperture support differs from measured growth")
    edges=growth["edges_arcsec"]
    nb=len(bands);nt=len(counts);nr=len(edges)-1
    ext_var={};training=[np.ones(nb*nt,bool)]
    ext_slices={};offset=nb*nt
    ext_data=[]
    for b in bands:
        if external is None:
            v=np.empty(0,float)
            train=np.empty(0,bool)
        else:
            t=external[b]
            v=np.asarray(t["variance"],float)
            qa=external_qa[b]
            if "pieces" in qa:
                stop=0
                for piece in qa["pieces"]:
                    ext=piece["grouping"];lab=ext["groups"];selected=lab>=0
                    a,h=piece["row_slice"]
                    if (a!=stop or h-a!=len(ext["counts"])
                            or native_boolean_mask_sha256(selected)!=piece["measured_support_sha256"]
                            or not np.array_equal(np.bincount(lab[selected],minlength=len(ext["counts"])),ext["counts"])):
                        raise ValueError("External white-noise piece census differs")
                    stop=h
                n_ext=stop
            else:
                ext=qa["grouping"];lab=ext["groups"];selected=lab>=0
                if (np.any(selected&inputs.region) or np.any(selected&support)
                        or native_boolean_mask_sha256(selected)!=qa["measured_support_sha256"]
                        or not np.array_equal(np.bincount(lab[selected],minlength=len(ext["counts"])),ext["counts"])):
                    raise ValueError("External white-noise footprint or census differs")
                n_ext=len(ext["counts"])
            if v.shape!=(n_ext,) or np.asarray(t["quadrant"]).shape!=v.shape:
                raise ValueError("External variance or quadrant row order differs")
            omit=sky_spec["omit_quadrant"]
            train=np.ones(len(v),bool) if omit is None else t["quadrant"]!=omit
            ext_data.append(np.asarray(t["data"],float))
        ext_var[b]=v
        training.append(train)
        ext_slices[b]=[offset,offset+len(v)]
        offset+=len(v)
    # Bound V and the two rectangular matrices before allocation. No
    # dense group-by-group covariance or combined joint matrix is needed.
    n=nr*nb
    if n*n+2*n*offset>max_response_elements:
        raise ValueError("Aperture/group covariance operands exceed element budget")
    z=native_aperture_group_overlap(radius,keep,groups,counts,
              {f.band:f.invvar_nMgy2 for f in inputs.frames},edges,
              band_order=bands,grid_id=inputs.grid_id,external_variances=ext_var)
    expected=np.concatenate([stats["formal_mean_variance"].ravel(),
                               *(ext_var[b] for b in bands)])
    np.testing.assert_allclose(z["group_variance"],expected,rtol=1e-12,atol=0.)
    V=z["raw_white"];W=z["raw_group_cross_white"];v=z["group_variance"]
    for j,b in enumerate(bands):
        np.testing.assert_array_equal(V[j::nb,j::nb],
                            growth["formal_raw_cumulative_covariance_nMgy2"][b])
    np.testing.assert_array_equal(W[:,nb*nt:],np.zeros((n,offset-nb*nt)))
    np.testing.assert_array_equal(z["raw_group_response"][:,nb*nt:],np.zeros((n,offset-nb*nt)))
    scaled=W/np.sqrt(v)[None,:]
    gram=scaled@scaled.T
    schur=V-gram
    scale=max(float(np.max(np.abs(V))),float(np.max(np.abs(gram))),np.finfo(float).tiny)
    minimum=float(np.linalg.eigvalsh((schur+schur.T)/2).min())
    if minimum < -1e-12*scale:
        raise ValueError("Joint white aperture/group covariance is not PSD")
    data=np.concatenate([stats["mean"].ravel(),*ext_data])
    train=np.concatenate(training)
    z.update(kind="RAW_APERTURE_GROUP_WHITE_OPERANDS",
             aperture_support_sha256=growth["support_sha256"],
             row_order="APERTURE_MAJOR_BAND_MINOR",
             column_order="TARGET_GROUP_MAJOR_BAND_MINOR_THEN_EXTERNAL_BAND_MAJOR",
             target_column_count=nb*nt,external_column_slices=ext_slices,
             raw_group_data_nMgy_pix=data,training_eligible_rows=train,
             training_flags_are_recipe_not_fit_acceptance=True,
             joint_white_schur_min_eigenvalue=minimum,joint_white_psd_verified=True,
             independent_pixels_and_bands_assumed=True,
             coherent_floor_used_as_noise_covariance=False,
             fitted_parameter_response_available=False,
             correction_uncertainty_propagated=False,conditional_covariance=None,
             uncertainty_calibrated=False)
    z["operand_sha256"]=_review_json_sha(dict(input_review_sha256=inputs.review_sha256,
        aperture_support_sha256=z["aperture_support_sha256"],
        band_order=bands,edges=edges.tolist(),external_column_slices=ext_slices,
        training_flags=train.tolist(),group_data_sha256=numeric_sha256(data),
        target_group_labels_sha256=numeric_sha256(groups),
        external_group_labels_sha256={} if external is None else
            {b:([numeric_sha256(p["grouping"]["groups"]) for p in external_qa[b]["pieces"]]
                if "pieces" in external_qa[b] else numeric_sha256(external_qa[b]["grouping"]["groups"])) for b in bands},
        raw_white_sha256=numeric_sha256(V),cross_sha256=numeric_sha256(W),
        group_variance_sha256=numeric_sha256(v),
        group_offset_response_sha256=numeric_sha256(z["raw_group_response"])))
    return z



def _joint_fixed_score_response(inputs,fit,white,radial,template,sigma,profile,
                                X,external,floor,sky_spec,corrected,max_response_elements,
                                *,geometry_operators=None):
    """Fixed or shared-free robust-score influence, in white operand order.

    Log diffuse parameters, optional finite compact amplitudes, optional
    sky coefficients divided by the solver's fixed sky units. Omitted
    external rows have identically zero influence. Explicit sky rasters
    are held fixed; no uncertainty for their estimation is implied.
    Shared-free mode uses the same sparse adjoints and relative geometry
    coordinates as the joint sky solver; compact positions stay fixed.
    """
    from .spatial_inference import (conditional_profiled_score_response,
                                    conditional_profiled_residuals,_geometry_adjoint_operands,
                                    _variable_geometry_prediction)
    from .radial_models import sersic_intensity
    from .native_annular_diagnostic import numeric_sha256
    free=geometry_operators is not None
    meta=dict(kind="SHARED_FREE_GEOMETRY_ROBUST_SCORE_RESPONSE" if free else "FIXED_GEOMETRY_ROBUST_SCORE_RESPONSE",
              white_operand_sha256=white["operand_sha256"],
              band_order=inputs.band_order,grid_id=inputs.grid_id,
              science_adopted=False,covariance_calibrated=False,
              independent_validation=False,conditional_covariance=None,
              fixed_external_sky_uncertainty_included=False)
    if fit["status"]!=STATUS:
        return dict(meta,status="BLOCKED_SCENE_FIT")
    bands=inputs.band_order
    nt=len(sigma)
    joint=external is not None
    has=template is not None
    k=(1 if sky_spec["degree"]=="constant" else 3) if joint else 0
    names=[b+"_"+p for b in bands for p in ("log_I0","log_Re","log_n")]
    z=list(np.log(np.asarray(fit["parameters"])).ravel())
    lo=list(np.log([.0001,5.,.35]*2));hi=list(np.log([2.,120.,4.]*2))
    natural=[1.]*6;steps=[1e-4]*6
    if has:
        names += [b+"_compact_flux_nMgy" for b in bands]
        z.extend(fit["compact_flux_nMgy"])
        lo.extend([0.,0.]);hi.extend([100.,100.])
        natural.extend([10.,10.]);steps.extend([1e-3,1e-3])
    base=len(z)
    units=np.maximum(floor,1e-8)
    if joint:
        names += [b+"_scaled_sky_"+p for b in bands for p in ("constant","east","north")[:k]]
        z.extend((np.asarray(fit["sky_coefficients_nMgy_pix"])/units[:,None]).ravel())
        lo.extend([-np.inf]*(2*k));hi.extend([np.inf]*(2*k))
        natural.extend([1.]*(2*k));steps.extend([1e-3]*(2*k))
    end=len(z)
    reference=None
    if free:
        if not joint:
            raise ValueError("Free score response requires joint sky")
        g=inputs.reference_geometry
        reference=np.array([g.east_arcsec,g.north_arcsec,g.q,g.pa_deg])
        gn=np.asarray(fit["geometry_node"],float)
        names += ["east_offset_arcsec","north_offset_arcsec","axis_ratio","pa_offset_deg"]
        z.extend([gn[0]-reference[0],gn[1]-reference[1],gn[2],gn[3]-reference[3]])
        lo.extend([-15.,-15.,.25,-90.]);hi.extend([15.,15.,.95,90.])
        natural.extend([5.,5.,.1,15.])
        steps.extend([1e-3,1e-3,1e-4,1e-2])
    z,lo,hi,natural,steps=map(lambda a:np.asarray(a,float),(z,lo,hi,natural,steps))
    if np.any(z-steps<=lo) or np.any(z+steps>=hi) or (has and np.any(z[6:base]<1e-5)):
        return dict(meta,status="BLOCKED_PARAMETER_BOUND",parameter_order=names)
    train=white["training_eligible_rows"]
    y0=white["raw_group_data_nMgy_pix"].copy()
    if not joint:
        y0[:2*nt]=corrected.ravel()
    sig0=np.concatenate([sigma.ravel(),*[
        np.sqrt(external[b]["variance"]+floor[j]**2) for j,b in enumerate(bands)
        ]] if joint else [sigma.ravel()])
    if len(y0)!=len(sig0) or train.shape!=y0.shape or not train[:2*nt].all():
        raise ValueError("Score and white operand row orders differ")
    if 6*len(y0)*len(z)>max_response_elements:
        return dict(meta,status="BLOCKED_SCORE_RESOURCE",parameter_order=names)
    y=y0[train];sig=sig0[train]
    linear=np.zeros((len(y0),len(z)))
    if has:
        for j in range(2):
            linear[j:2*nt:2,6+j]=template[:,j]
    if joint:
        for j,b in enumerate(bands):
            sl=slice(base+j*k,base+(j+1)*k)
            linear[j:2*nt:2,sl]=X[:,:k]*units[j]
            a,h=white["external_column_slices"][b]
            linear[a:h,sl]=external[b]["design"][:,:k]*units[j]
    if free:
        ops=[_geometry_adjoint_operands(geometry_operators[b],inputs.grid_id) for b in bands]
        extops={b:[_geometry_adjoint_operands(op,op["grid_id"])
                    for op in external[b]["geometry_operators"]] for b in bands}
        if any(sum(op[0].shape[0] for op in extops[b])!=len(external[b]["data"]) for b in bands):
            raise ValueError("External geometry score row census differs")
    else:
        response=radial["response"];nodes=radial["radial_nodes_arcsec"]
    def predict(t):
        p=np.exp(t[:6].reshape(2,3))
        if free:
            gn=np.array([reference[0]+t[end],reference[1]+t[end+1],t[end+2],
                         reference[3]+t[end+3]])
            target=np.column_stack([_variable_geometry_prediction(ops[j],p[j],gn)
                                     for j in range(2)])
        else:
            target=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        pieces=[target.ravel()]
        if joint:
            for j,b in enumerate(bands):
                ext=external[b]
                if free:
                    pieces.append(np.concatenate([_variable_geometry_prediction(op,p[j],gn)
                                                   for op in extops[b]]))
                else:
                    pieces.append(ext["response"]@sersic_intensity(ext["nodes"],*p[j]))
        return (np.concatenate(pieces)+linear@t)[train]
    prof=np.zeros(nt,bool) if profile is None else profile
    mu=predict(z)
    residual=conditional_profiled_residuals(mu,y,sig,prof,band_order=bands)
    objective=float(residual@residual)
    if not np.isclose(objective,fit["objective"],rtol=1e-8,atol=1e-9):
        raise ValueError("Score reconstruction does not match admitted objective")
    # Also verify the physical prediction, not just its objective value.
    if joint:
        expected=fit["target_galaxy_mean_nMgy_pix"]+fit["target_compact_mean_nMgy_pix"]+fit["target_sky_mean_nMgy_pix"]
        parts=[expected.ravel()]
        for b in bands:
            ext=fit["external"][b]
            parts.append(ext["galaxy_mean_nMgy_pix"]+ext["sky_mean_nMgy_pix"])
        np.testing.assert_allclose(mu,np.concatenate(parts)[train],rtol=1e-10,atol=1e-12)
    else:
        expected=np.column_stack([response[j]@sersic_intensity(nodes,*fit["parameters"][j])
                                  for j in range(2)])
        if has:expected+=template*np.asarray(fit["compact_flux_nMgy"])
        np.testing.assert_allclose(mu,expected.ravel(),rtol=1e-10,atol=1e-12)
    result=conditional_profiled_score_response(predict,z,y,sig,prof,linear[train],steps,
              band_order=bands,interior_solution=True,
              linear_indices=np.arange(6,end,dtype=int),natural_scales=natural)
    result.update(meta,parameter_order=names,parameters_scaled=z,
                  sky_coefficient_units_nMgy_pix=units.copy() if joint else None,
                  objective_reconstructed=objective,training_row_count=int(train.sum()),
                  training_row_indices=np.flatnonzero(train),
                  full_row_count=len(train),explicit_sky_held_fixed=not joint,
                  geometry_reference_node=reference,geometry_parameter_indices=list(range(end,len(z))),
                  geometry_fitted_influence=free,requested_steps=steps.copy())
    if result["status"]=="CONDITIONAL_SCORE_RESPONSE":
        A=np.zeros((len(z),len(train)))
        A[:,train]=result["influence"]
        Q=np.zeros_like(A);Q[:,train]=result["score_data_response"]
        result.update(influence=A,score_data_response=Q,
                      omitted_rows_zero_influence_verified=True,
                      influence_sha256=numeric_sha256(A))
    return result



def _joint_photometric_white_covariance(inputs,growth,aperture_total,white,score,
                    radius,keep,east,north,radial,compact_images,step,free,
                    max_response_elements):
    """Conditional linearized white-noise propagation for one scene recipe.

    All curves share one raw measured aperture vector. Pure model totals
    have no direct raw term. Use a stacked TOTAL-10b joint propagation,
    not independent parameter-error bars. Model correction derivatives
    hold masks, reference apertures, PSF and compact shape/position fixed.
    The same sampled radial model and analytic total are differentiated.
    No correlated-noise, calibration or model-family uncertainty.
    """
    from scipy.signal import fftconvolve
    from scipy.special import gammaincinv,gammaln
    from .radial_models import sersic_intensity
    from .uncertainty_budget import conditional_joint_aperture_parameter_covariance
    from .native_annular_diagnostic import numeric_sha256
    meta=dict(kind="CONDITIONAL_LINEARIZED_WHITE_PHOTOMETRY",
              science_adopted=False,covariance_calibrated=False,
              independent_validation=False,correlated_noise_included=False,
              calibration_uncertainty_included=False,model_family_uncertainty_included=False,
              fixed_support_and_psf=True,
              white_operand_sha256=white["operand_sha256"])
    if score["status"]!="CONDITIONAL_SCORE_RESPONSE":
        return dict(meta,status="BLOCKED_SCORE_RESPONSE",upstream_status=score["status"])
    if score["white_operand_sha256"]!=white["operand_sha256"]:
        raise ValueError("Score response and white operands differ")
    A=score["influence"]
    if numeric_sha256(A)!=score["influence_sha256"]:
        raise ValueError("Score influence digest differs")
    if not np.array_equal(A[:,~white["training_eligible_rows"]],
                          np.zeros_like(A[:,~white["training_eligible_rows"]])):
        raise ValueError("Nonzero omitted-row influence")
    if growth["support_sha256"]!=white["aperture_support_sha256"]:
        raise ValueError("Photometric support and white operands differ")
    if aperture_total is not None and aperture_total["status"]!=STATUS:
        return dict(meta,status="BLOCKED_APERTURE_TOTAL",upstream_status=aperture_total["status"])
    z=np.asarray(score["parameters_scaled"],float)
    steps=np.asarray(score["requested_steps"],float)
    bands=inputs.band_order
    names=score["parameter_order"]
    nr=len(growth["edges_arcsec"])-1; n=nr*2
    has=compact_images is not None
    units=score["sky_coefficient_units_nMgy_pix"]
    base=6+2*has
    end=len(z)-4 if free else len(z)
    k=(end-base)//2
    if (len(names)!=len(z) or A.shape!=(len(z),len(white["group_variance"]))
            or steps.shape!=z.shape or np.any(steps<=0)
            or k not in (0,1,3) or end!=base+2*k
            or (units is None)!=(k==0)):
        raise ValueError("Photometric derivative parameter order differs")
    edges=growth["edges_arcsec"]
    ring=np.searchsorted(edges,radius,side="right")-1
    geom=radius<edges[-1]
    def cumulative(im,mask):
        return np.cumsum(np.bincount(ring[mask],weights=im[mask],minlength=nr))
    curves=["raw_observed","sky_corrected_observed","conditional_diffuse_observed"]
    values=[growth[key]["cumulative_flux_nMgy"].ravel() for key in curves]
    direct=[np.eye(n)]*3
    if aperture_total is not None:
        curves+=["conditional_hybrid_reference_aperture","conditional_hybrid_total","pure_model_total"]
        values += [aperture_total[key].ravel() for key in
                    ("conditional_hybrid_reference_aperture_nMgy","conditional_hybrid_total_nMgy",
                     "pure_model_total_nMgy")]
        direct += [np.eye(n),np.eye(n),np.zeros((2,n))]
    nf=sum(len(v) for v in values); ng=A.shape[1]; np_=len(z)
    # Bound the stacked covariance and rectangular work, including the
    # magnitude/color transform below. This is not a process-memory cap.
    if 8*nf*ng+12*(2*nf+np_)**2>max_response_elements:
        return dict(meta,status="BLOCKED_PHOTOMETRIC_COVARIANCE_RESOURCE")
    D=np.vstack(direct)
    sky_B=np.zeros((n,len(z)))
    comp_B=np.zeros_like(sky_B)
    if k:
        for j in range(2):
            for m,im in enumerate((np.ones_like(radius),east/100.,north/100.)[:k]):
                sky_B[j::2,base+j*k+m]=cumulative(im,keep)*units[j]
        np.testing.assert_allclose(sky_B@z,np.cumsum(growth["sky_ring_flux_nMgy"],axis=0).ravel(),
                                   rtol=1e-10,atol=1e-9)
    if has:
        for j,b in enumerate(bands):
            comp_B[j::2,6+j]=cumulative(compact_images[b],keep)
        np.testing.assert_allclose(comp_B@z,np.cumsum(growth["compact_ring_flux_nMgy"],axis=0).ravel(),
                                   rtol=1e-10,atol=1e-9)
    B=[np.zeros_like(sky_B),sky_B,sky_B+comp_B]
    derivative_change=None
    if aperture_total is not None:
        g=inputs.reference_geometry
        reference=score["geometry_reference_node"]
        area=inputs.frames[0].local_pixel_area_arcsec2
        def model_terms(t):
            pars=np.exp(t[:6].reshape(2,3))
            if free:
                gn=[reference[0]+t[end],reference[1]+t[end+1],t[end+2],reference[3]+t[end+3]]
                x,y=east-gn[0],north-gn[1];pa=np.deg2rad(gn[3])
                r=np.hypot(x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/gn[2])
                intervals=r.max()/step
                if not np.isfinite(intervals) or intervals+2>max_response_elements:
                    raise ValueError("Photometric derivative radial grid exceeds budget")
                nodes=np.arange(int(np.ceil(intervals))+2,dtype=float)*step
                q=gn[2]
            else:
                r=radius;nodes=radial["radial_nodes_arcsec"];q=g.q
            valid=[];missing=[]
            for j,psf in enumerate(inputs.psfs):
                im=fftconvolve(np.interp(r,nodes,sersic_intensity(nodes,*pars[j])),
                               psf.kernel,mode="same")
                valid.append(cumulative(im,keep))
                missing.append(cumulative(im,geom&~keep))
            i0,re,index=pars.T
            bn=gammaincinv(2*index,.5)
            total=2*np.pi*q*i0/area*index*re**2*np.exp(gammaln(2*index)-2*index*np.log(bn))
            return np.column_stack(valid).ravel(),np.column_stack(missing).ravel(),total
        valid,missing,total=model_terms(z)
        np.testing.assert_allclose(valid,aperture_total["model_observed_support_cumulative_nMgy"].ravel(),
                                   rtol=1e-10,atol=1e-9)
        np.testing.assert_allclose(missing,aperture_total["model_missing_cumulative_nMgy"].ravel(),
                                   rtol=1e-10,atol=1e-9)
        np.testing.assert_allclose(total,aperture_total["pure_model_total_nMgy"],rtol=1e-10,atol=1e-9)
        def derivative(h):
            Jv=np.zeros((n,len(z)));Jm=np.zeros_like(Jv);Jt=np.zeros((2,len(z)))
            for i in list(range(6))+list(range(end,len(z))):
                d=np.zeros_like(z);d[i]=h[i]
                a=model_terms(z+d);b=model_terms(z-d)
                for J,u,v in zip((Jv,Jm,Jt),a,b):J[:,i]=(u-v)/(2*h[i])
            return Jv,Jm,Jt
        a=derivative(steps);b=derivative(steps/2)
        # Compare columns in physical flux units. Tiny derivatives are
        # assessed against a small absolute flux-scale floor, not divided
        # by an almost-zero derivative alone.
        changes=[]
        for big,small,scale in zip(a,b,(valid,missing,total)):
            floor=max(float(np.linalg.norm(scale)),1e-12)*1e-6
            changes.extend((np.linalg.norm(big-small,axis=0)/
                            np.maximum(np.linalg.norm(small,axis=0),floor)).tolist())
        derivative_change=float(max(changes))
        if not np.isfinite(derivative_change) or derivative_change>.02:
            return dict(meta,status="BLOCKED_PHOTOMETRIC_DERIVATIVE",
                        relative_derivative_step_change=derivative_change)
        Jv,Jm,Jt=b
        B += [sky_B+comp_B-Jm,sky_B+comp_B+Jv-np.tile(Jt,(nr,1)),-Jt]
    B=np.vstack(B)
    V=D@white["raw_white"]@D.T
    W=D@white["raw_group_cross_white"]
    M=D@white["raw_group_response"]
    p=conditional_joint_aperture_parameter_covariance(
        V,W,white["group_variance"],A,B,M,parameter_indices=np.arange(len(z)))
    result=p["cases"]["corrected_white"]
    C=result["aperture_covariance"]
    flux=np.concatenate(values)
    # Magnitudes only for positive signed flux; colors require both bands.
    # Preserve explicit index mapping rather than NaN-filled covariance.
    jac=[];mag_order=[];mag_values=[];slices={};offset=0
    c=2.5/np.log(10.)
    for name,value in zip(curves,values):
        slices[name]=[offset,offset+len(value)]
        for i,row in enumerate(value.reshape(-1,2)):
            for j,b in enumerate(bands):
                if row[j]>0:
                    v=np.zeros(nf);v[offset+2*i+j]=-c/row[j]
                    jac.append(v);mag_order.append(dict(curve=name,aperture_index=None if name=="pure_model_total" else i,quantity=b+"_AB"))
                    mag_values.append(float(22.5-2.5*np.log10(row[j])))
            if np.all(row>0):
                v=np.zeros(nf);v[offset+2*i]=-c/row[0];v[offset+2*i+1]=c/row[1]
                jac.append(v);mag_order.append(dict(curve=name,aperture_index=None if name=="pure_model_total" else i,quantity="g-r"))
                mag_values.append(float(-2.5*np.log10(row[0]/row[1])))
        offset+=len(value)
    L=np.asarray(jac,float).reshape(-1,nf)
    mag_cov=L@C@L.T
    mag_cov=(mag_cov+mag_cov.T)/2
    return dict(meta,status=STATUS,score_influence_sha256=score["influence_sha256"],
                parameter_order=list(names),parameters_scaled=z.copy(),
                flux_curve_slices=slices,flux_order="CURVE_MAJOR_APERTURE_MAJOR_BAND_MINOR",
                band_order=bands,flux_nMgy=flux,flux_covariance_nMgy2=C,
                parameter_covariance_scaled=result["selected_parameter_covariance"],
                flux_parameter_cross_covariance=result["flux_parameter_cross"],
                joint_flux_parameter_covariance=result["joint_covariance"],
                raw_direct_response=D,correction_parameter_response=B,
                covariance_components=p["covariance_components"],
                relative_derivative_step_change=derivative_change,
                magnitude_color_order=mag_order,magnitude_color_values=np.asarray(mag_values),
                magnitude_color_jacobian=L,magnitude_color_covariance=mag_cov,
                magnitude_color_sigma=np.sqrt(np.maximum(0.,np.diag(mag_cov))),
                magnitude_color_parameter_cross=L@result["flux_parameter_cross"],
                fixed_explicit_sky_uncertainty_included=False,
                uncertainty_kind="CONDITIONAL_WHITE_NOISE_NOT_CALIBRATED")


def run_reviewed_fixed_scene(inputs,*,expected_review_sha256,sky_corrections,
                             sky_review_sha256,fine_mask,catalogue_mask,mask_grid_id,
                             origin,fine_tile_size,coarse_tile_size,radial_step_arcsec,
                             start,coherent_floor_nMgy_pix,profile_outer,
                             compact=None,joint_sky=None,geometry_mode="FIXED_REFERENCE",
                             external_sky_pieces=None,expected_external_sky_sha256=None,
                             aperture_edges_arcsec=None,model_aperture_correction=False,
                             aperture_white_operands=False,score_response=False,photometric_white_covariance=False,max_work_pixels=2_000_000,max_response_elements=10_000_000):
    """14g.2a-d: reviewed scene, explicit or joint sky, optional compact source.

    SHARED_FREE requires joint_sky and the historical .25 arcsec model
    interpolation. Fixed supports and compact center are not reselected.
    The sparse-entry upper-bound budget includes target and sky groups.
    Both geometry starts come from the frozen reference-node recipe;
    no full-data fitted geometry can enter an omitted-quadrant fit.
    Optional aperture edges request signed pixel-center growth on the
    unchanged reviewed reference ellipse, even for a free geometry fit.
    Explicit model_aperture_correction enables model-only integrated
    missing light and conditional extrapolation, never pixel restoration.
    aperture_white_operands binds the raw aperture/group white covariance
    and group offset response to the same reviewed support and row order.
    It does not propagate fitted parameters or calibrate errors.
    score_response explicitly requests robust-score influence;
    requires white operands. photometric_white_covariance explicitly
    requests conditional linearized white covariance of fluxes and fitted
    parameters, not calibrated errors.

    The sky corrections must be native residual-sky rasters, one per
    ordered band, with explicit caller-declared binding to this review.
    Alternatively joint_sky explicitly selects constant/plane sky from
    reviewed SKY_TRAIN pixels, with sky_corrections=None. Separate native
    sky crops require explicit reviewed pieces/digests and SHARED_FREE.
    No zero-sky default, stellar-halo subtraction, PSF selection or calibrated covariance. Compact=None is galaxy-only;
    explicit POINT/ELLIPTICAL_EXP/ELLIPTICAL_DEV uses a single shared
    native position, separate nonnegative band fluxes, and finite support.
    Source membership is not inferred.
    A review digest is not an authenticated sky receipt. Grouping masks
    are explicitly provided on the same grid and are never exclusions.
    Origin denotes parent tile alignment, not a WCS translation.
    Conditional scales = sqrt(formal mean variance + coherent floor^2).
    The optional positive outer nuisance is not a measured source flux.
    Signed observed-support flux and untruncated model extrapolation
    remain distinct. Blocked fits retain diagnostics, not usable totals.
    """
    from .spatial_inference import (
        native_hybrid_scene_groups,native_hybrid_group_means,
        native_hybrid_radial_response,fit_conditional_fixed_scene,fit_conditional_joint_sky,
        build_native_geometry_adjoint)
    if not isinstance(inputs,ReviewedJointSceneInputs):
        raise WorkflowBlocked("INPUT_REVIEW","Reviewed joint scene inputs required")
    inputs.require_review(expected_review_sha256)
    if type(model_aperture_correction) is not bool or (model_aperture_correction and aperture_edges_arcsec is None):
        raise WorkflowBlocked("APERTURE_RECIPE","Explicit Boolean model correction requires aperture edges")
    if type(aperture_white_operands) is not bool or (aperture_white_operands and aperture_edges_arcsec is None):
        raise WorkflowBlocked("COVARIANCE_RECIPE","Explicit Boolean white operands require aperture edges")
    if type(score_response) is not bool or (score_response and not aperture_white_operands):
        raise WorkflowBlocked("COVARIANCE_RECIPE","Explicit score response requires white operands")
    if type(photometric_white_covariance) is not bool or (photometric_white_covariance and not score_response):
        raise WorkflowBlocked("COVARIANCE_RECIPE","Explicit photometric white covariance requires score response")
    if sky_review_sha256!=inputs.review_sha256:
        raise WorkflowBlocked("SKY_LINEAGE","Residual sky is not bound to current input review")
    bands=inputs.band_order
    grid=inputs.grid_id
    frames=inputs.frames
    support=inputs.common_support
    if geometry_mode not in ("FIXED_REFERENCE","SHARED_FREE"):
        raise WorkflowBlocked("GEOMETRY_RECIPE","Explicit fixed or shared-free geometry mode required")
    free=geometry_mode=="SHARED_FREE"
    multi=external_sky_pieces is not None or expected_external_sky_sha256 is not None
    if multi and (not free or joint_sky is None or external_sky_pieces is None or expected_external_sky_sha256 is None):
        raise WorkflowBlocked("SKY_LINEAGE","Separate reviewed sky crops require shared-free joint sky and review digests")
    g=inputs.reference_geometry
    node=np.array([g.east_arcsec,g.north_arcsec,g.q,g.pa_deg])
    if free and (joint_sky is None or not .25<g.q<.95):
        raise WorkflowBlocked("GEOMETRY_RECIPE","Shared-free geometry requires joint sky and .25 < reference q < .95")
    if joint_sky is not None:
        if sky_corrections is not None:
            raise WorkflowBlocked("SKY_LINEAGE","Joint sky cannot use pre-subtracted sky corrections")
        skies=()
    else:
        if not isinstance(sky_corrections,(tuple,list)) or len(sky_corrections)!=2:
            raise WorkflowBlocked("SKY_LINEAGE","One explicit residual-sky raster per ordered band required")
        skies=tuple(sky_corrections)
        for f,c in zip(frames,skies):
            if (not isinstance(c,NativeCorrection) or c.kind!="residual_sky"
                    or c.grid_id!=grid or c.input_sha256!=f.native_input_sha256
                    or c.values.shape!=f.shape or not np.isfinite(c.values[support]).all()):
                raise WorkflowBlocked("SKY_LINEAGE","Invalid aligned native residual-sky correction")
    fine,cat=map(np.asarray,(fine_mask,catalogue_mask))
    if (mask_grid_id!=grid or any(a.shape!=support.shape or a.dtype.kind!="b" for a in (fine,cat))
            or type(profile_outer) is not bool):
        raise WorkflowBlocked("RECIPE","Explicit native grouping masks and outer profile policy required")
    # Make defensive snapshots of caller-owned arrays before building the recipe.
    fine,cat=fine.copy(),cat.copy()
    integer=lambda v:isinstance(v,(int,np.integer)) and not isinstance(v,(bool,np.bool_))
    if (not integer(max_work_pixels) or not integer(max_response_elements)
            or min(max_work_pixels,max_response_elements)<1
            or support.size>max_work_pixels):
        raise WorkflowBlocked("RESOURCE","Native scene exceeds explicit work-pixel budget")
    if (isinstance(radial_step_arcsec,(bool,np.bool_,str))
            or not isinstance(radial_step_arcsec,(int,float,np.integer,np.floating))
            or not np.isfinite(radial_step_arcsec) or radial_step_arcsec<=0):
        raise WorkflowBlocked("RECIPE","Positive radial step required")
    step=float(radial_step_arcsec)
    if free and step!=.25:
        raise WorkflowBlocked("GEOMETRY_RECIPE","Shared-free geometry uses frozen 0.25 arcsec interpolation")
    initial=np.asarray(start)
    floor=np.asarray(coherent_floor_nMgy_pix)
    if (initial.shape!=(2,3) or floor.shape!=(2,)
            or any(v.dtype.kind not in "fiu" or not np.isfinite(v).all() for v in (initial,floor))
            or np.any(initial<=[.0001,5.,.35]) or np.any(initial>=[2.,120.,4.])
            or np.any(floor<0)):
        raise WorkflowBlocked("RECIPE","Explicit interior Sersic start and nonnegative coherent scales required")
    initial,floor=initial.astype(float,copy=True),floor.astype(float,copy=True)
    grouping=_stage("GROUPING",native_hybrid_scene_groups,support,fine,cat,origin=origin,
                     fine_tile_size=fine_tile_size,coarse_tile_size=coarse_tile_size,grid_id=grid)
    counts=grouping["counts"]
    if len(counts)<4:
        raise WorkflowBlocked("GROUPING","Insufficient groups for fixed scene fit")
    if profile_outer and not grouping["outer_profile_candidates"].any():
        raise WorkflowBlocked("RECIPE","Requested outer nuisance has no eligible groups")
    east,north,radius=_stage("GEOMETRY",_joint_reference_coordinates,inputs)
    aperture_edges=None;aperture_keep=None
    if aperture_edges_arcsec is not None:
        aperture_edges,aperture_keep=_stage("APERTURE_GEOMETRY",_reviewed_aperture_edges,
            inputs,radius,aperture_edges_arcsec,max_response_elements)
    # Free geometry does not allocate a fixed dense radial response.
    nodes=None
    if not free:
        with np.errstate(over="ignore",divide="ignore"):
            intervals=radius.max()/step
        if not np.isfinite(intervals) or intervals>=max_response_elements:
            raise WorkflowBlocked("RESOURCE","Radial response exceeds explicit element budget")
        nnodes=int(np.ceil(intervals))+2
        if len(bands)*len(counts)*nnodes>max_response_elements:
            raise WorkflowBlocked("RESOURCE","Radial response exceeds explicit element budget")
        nodes=np.arange(nnodes,dtype=float)*step
    images={b:f.image_nMgy for b,f in zip(bands,frames)}
    ivars={b:f.invvar_nMgy2 for b,f in zip(bands,frames)}
    kernels={b:p.kernel for b,p in zip(bands,inputs.psfs)}
    stats=_stage("GROUP_STATISTICS",native_hybrid_group_means,grouping,images,
                  band_order=bands,grid_id=grid,ivars=ivars)
    raw=stats["mean"]
    bg=None
    data=raw
    if joint_sky is None:
        sky_stats=_stage("SKY_STATISTICS",native_hybrid_group_means,grouping,
                          {b:c.values for b,c in zip(bands,skies)},band_order=bands,grid_id=grid)
        bg=sky_stats["mean"]
        data=raw-bg
    sigma=np.sqrt(stats["formal_mean_variance"]+floor[None,:]**2)
    radial=None
    geometry_ops=None
    if free:
        target_entries=sum(_joint_geometry_entry_bound(grouping,kernels[b]) for b in bands)
        if target_entries>max_response_elements:
            raise WorkflowBlocked("RESOURCE","Target geometry response exceeds sparse entry budget")
        geometry_ops={b:_stage("GEOMETRY_ADJOINT",build_native_geometry_adjoint,
                                grouping,kernels[b],east,north,grid_id=grid) for b in bands}
    else:
        radial=_stage("RADIAL_RESPONSE",native_hybrid_radial_response,grouping,radius,nodes,
                       kernels,band_order=bands,grid_id=grid)
        target_entries=radial["response"].size
    profile=grouping["outer_profile_candidates"] if profile_outer else None
    compact_images,compact_qa,compact_spec=_stage("COMPACT_TEMPLATE",_joint_compact_template,
                                                 inputs,compact,kernels)
    template=None
    compact_mass=None
    if compact_images is not None:
        template=_stage("COMPACT_STATISTICS",native_hybrid_group_means,grouping,compact_images,
                        band_order=bands,grid_id=grid)["mean"]
        compact_mass=counts@template
        if np.any(compact_mass<=0) or np.any(compact_mass>1.+1e-10):
            raise WorkflowBlocked("COMPACT_SUPPORT","Compact response has no measured mass or exceeds unity")
    recipe=dict(schema="desidera.reviewed-fixed-scene-recipe/1",
                input_review_sha256=inputs.review_sha256,
                geometry_mode=geometry_mode,compact_mode=compact_spec["mode"],
                geometry_start_policy="FROZEN_REFERENCE_TWO_STARTS" if free else "NOT_APPLICABLE",
                compact_hypothesis=compact_spec,
                sky_mode="EXPLICIT_NATIVE_RESIDUAL_SKY" if joint_sky is None else ("JOINT_REVIEWED_NATIVE_SKY_PIECES" if multi else "JOINT_SAME_BRICK_SKY"),
                sky=[dict(kind=c.kind,source=c.source,sha256=c.sha256) for c in skies],
                fine_mask_sha256=native_boolean_mask_sha256(fine),
                catalogue_mask_sha256=native_boolean_mask_sha256(cat),
                origin=list(grouping["origin"]),fine_tile_size=grouping["fine_tile_size"],
                coarse_tile_size=grouping["coarse_tile_size"],radial_step_arcsec=step,
                start=initial.tolist(),coherent_floor_nMgy_pix=floor.tolist(),
                profile_outer=profile_outer,max_work_pixels=int(max_work_pixels),
                max_response_elements=int(max_response_elements))
    external_qa=None
    external=None
    sky_spec=None
    X=None
    if joint_sky is None:
        fit=_stage("FIXED_SCENE",fit_conditional_fixed_scene,data,sigma,radial["response"],
                    nodes,template,initial,counts,grouping["core"],band_order=bands,grid_id=grid,
                    axis_ratio=inputs.reference_geometry.q,pixel_area_arcsec2=frames[0].local_pixel_area_arcsec2,
                    profile_rows=profile)
    else:
        if multi:
            X,external,external_qa,sky_spec=_stage("EXTERNAL_SKY",_joint_multibrick_sky,
                inputs,grouping,east,north,joint_sky,external_sky_pieces,expected_external_sky_sha256,
                compact,max_work_pixels,max_response_elements,target_entries)
        else:
            X,external,external_qa,sky_spec=_stage("EXTERNAL_SKY",_joint_external_sky,
                inputs,grouping,east,north,radius,nodes,kernels,compact_images,joint_sky,
                max_response_elements,target_entries,free_geometry=free)
        recipe["joint_sky"]=sky_spec
        fit=_stage("JOINT_SKY",fit_conditional_joint_sky,raw,sigma,None if free else radial["response"],
                   nodes,template,initial,counts,grouping["core"],X,external,floor,
                   sky_spec["degree"],profile if profile is not None else np.zeros(len(counts),bool),
                   band_order=bands,grid_id=grid,axis_ratio=inputs.reference_geometry.q,
                   pixel_area_arcsec2=frames[0].local_pixel_area_arcsec2,omit=sky_spec["omit_quadrant"],
                   geometry_operators=geometry_ops,reference_node=node if free else None)
        if fit["status"]==STATUS:
            bg=fit["target_sky_mean_nMgy_pix"]
            data=raw-bg
        else:
            data=None
    raw_flux=counts@raw
    sky_flux=None if bg is None else counts@bg
    corrected_flux=None if data is None else counts@data
    if bg is not None:
        np.testing.assert_allclose(raw_flux,sky_flux+corrected_flux,rtol=1e-10,atol=1e-9)
        np.testing.assert_allclose(raw_flux if joint_sky is not None else corrected_flux,
                                   fit["observed_support_nMgy"],rtol=1e-10,atol=1e-9)
    admitted=fit["status"]==STATUS
    growth=None
    aperture_total=None
    white_operands=None
    score=None
    photometric_cov=None
    if aperture_edges is not None:
        growth=_stage("APERTURE_GROWTH",_joint_observed_growth,inputs,radius,aperture_edges,
                      aperture_keep,skies,fit,compact_images,grouping,east,north)
        recipe["aperture_growth"]=dict(edges_arcsec=aperture_edges.tolist(),
                         geometry="FIXED_REVIEWED_REFERENCE",weighting="PIXEL_CENTER",
                         support_sha256=growth["support_sha256"])
        if model_aperture_correction:
            aperture_total=_stage("APERTURE_TOTAL",_joint_model_aperture_correction,
                inputs,growth,radius,aperture_keep,east,north,fit,grouping,radial,step,
                free,max_response_elements)
            recipe["aperture_growth"]["model_correction"]="MODEL_ONLY_INTEGRATED"
        if aperture_white_operands:
            white_operands=_stage("APERTURE_WHITE_OPERANDS",_joint_aperture_white_operands,
                    inputs,growth,radius,aperture_keep,grouping,stats,external,external_qa,
                    sky_spec,max_response_elements)
            recipe["aperture_growth"]["white_operands_sha256"]=white_operands["operand_sha256"]
        if score_response:
            score=_stage("SCORE_RESPONSE",_joint_fixed_score_response,inputs,fit,white_operands,
                    radial,template,sigma,profile,X,external,floor,sky_spec,data,max_response_elements,
                    geometry_operators=geometry_ops)
            recipe["aperture_growth"]["score_response_policy"]=(
                "SHARED_FREE_GEOMETRY_ROBUST_SCORE_TWO_STEPS" if free else "FIXED_GEOMETRY_ROBUST_SCORE_TWO_STEPS")
        if photometric_white_covariance:
            photometric_cov=_stage("PHOTOMETRIC_WHITE_COVARIANCE",_joint_photometric_white_covariance,
                    inputs,growth,aperture_total,white_operands,score,radius,aperture_keep,
                    east,north,radial,compact_images,step,free,max_response_elements)
            recipe["aperture_growth"]["photometric_covariance_policy"]="CONDITIONAL_WHITE_SCORE_TWO_STEPS"
    stage="JOINT_GEOMETRY_SKY" if free else ("FIXED_SCENE" if joint_sky is None else "JOINT_SKY")
    return dict(status=fit["status"],
                stage=stage+("_DIAGNOSTIC_COMPLETE" if admitted else "_BLOCKED"),
                input_evidence=inputs.evidence(),recipe=recipe,recipe_sha256=_review_json_sha(recipe),
                grouping=grouping,radial_response=radial,geometry_operators=geometry_ops,
                target_response_entry_bound=target_entries,raw_mean_nMgy_pix=raw,
                sky_mean_nMgy_pix=bg,corrected_mean_nMgy_pix=data,
                formal_mean_variance=stats["formal_mean_variance"],conditional_scale_nMgy_pix=sigma,
                observed_raw_support_nMgy=raw_flux,sky_support_nMgy=sky_flux,
                observed_sky_corrected_support_nMgy=corrected_flux,fit=fit,
                model_total_nMgy=fit["galaxy_total_nMgy"].copy() if admitted else None,
                model_total_kind="UNTRUNCATED_MODEL_EXTRAPOLATION",
                compact_template_qa=compact_qa,compact_mean_response=template,
                compact_observed_mass_fraction=compact_mass,
                compact_finite_flux_nMgy=np.asarray(fit["compact_flux_nMgy"]).copy() if admitted and template is not None else None,
                compact_observed_support_nMgy=fit["compact_support_nMgy"].copy() if admitted and template is not None else None,
                compact_membership_inferred=False,
                external_sky_qa=external_qa,external_sky_operands=external,
                fitted_geometry_node=fit["geometry_node"].copy() if free and admitted else None,
                geometry_estimated_in_workflow=bool(free and admitted),
                sky_estimated_in_workflow=bool(joint_sky is not None and admitted),sky_review_binding_caller_declared=True,
                geometry_adopted=False,science_adopted=False,covariance_calibrated=False,
                conditional_covariance=None,independent_validation=False,
                aperture_growth=growth,aperture_total=aperture_total,
                aperture_white_operands=white_operands,score_response=score,
                photometric_white_covariance=photometric_cov,masked_flux_reconstructed=False)

def _split_radial_groups(grouping,support,radius,boundaries):
    """Refine the existing partition at fixed reference radial boundaries."""
    from .spatial_inference import _hybrid_group_census
    lab,counts,keep=_hybrid_group_census(grouping,grouping["grid_id"])
    edges=np.asarray(boundaries,float)
    if (not np.array_equal(keep,support) or radius.shape!=keep.shape
            or not np.isfinite(radius[keep]).all() or np.any(radius[keep]<0)
            or edges.ndim!=1 or not len(edges) or not np.isfinite(edges).all()
            or np.any(edges<=0) or np.any(np.diff(edges)<=0)):
        raise ValueError("Invalid fixed radial partition")
    ring=np.searchsorted(edges,radius[keep],side="right")
    keys,idx=np.unique(np.column_stack((lab[keep],ring)),axis=0,return_inverse=True)
    split=np.full(lab.shape,-1,int);split[keep]=idx
    n=np.bincount(idx,minlength=len(keys))
    if not np.array_equal(np.bincount(keys[:,0],weights=n,minlength=len(counts)),counts):
        raise ValueError("Radial split changed original group counts")
    if not np.array_equal(keys[idx,1],ring):
        raise ValueError("Radial split crosses a fold boundary")
    if len(np.unique(keys[:,1]))!=len(edges)+1:
        raise ValueError("Empty radial interval in reviewed support")
    return dict(grouping,groups=split,counts=n,group_keys=keys,
                core=grouping["core"][keys[:,0]],
                outer_profile_candidates=grouping["outer_profile_candidates"][keys[:,0]]),keys


def _fit_radial_sersic_fold(raw,sigma,grouping,keys,operators,template,X,external,
                            start,floor,node,area,bands,degree,omit,*,family="SERSIC",family_spec=None):
    """Use frozen joint-sky solver on training rows only; predict all rows.

    No full-fit parameter, geometry, sky coefficient or warm start is
    admitted. All external sky rows train in this radial experiment.
    """
    from .spatial_inference import (fit_conditional_joint_sky,native_variable_geometry_prediction,
                                    fit_conditional_radial_family,native_radial_family_prediction)
    counts=grouping["counts"]
    train=np.ones(len(counts),bool) if omit is None else keys[:,1]!=omit
    test=~train
    if train.sum()<4 or (omit is not None and not test.any()):
        raise ValueError("Insufficient radial training or prediction support")
    ops={}
    for b in bands:
        op=operators[b]
        ops[b]=dict(op,matrix=op["matrix"][train,:],counts=counts[train])
    if family=="SERSIC":
        fit=fit_conditional_joint_sky(raw[train],sigma[train],None,None,
                  None if template is None else template[train],start,counts[train],
                  grouping["core"][train],X[train],external,floor,degree,
                  np.zeros(int(train.sum()),bool),band_order=bands,grid_id=grouping["grid_id"],
                  axis_ratio=node[2],pixel_area_arcsec2=area,geometry_operators=ops,reference_node=node)
    else:
        fit=fit_conditional_radial_family(raw[train],sigma[train],ops,
                  None if template is None else template[train],counts[train],X[train],external,
                  start,floor,node,area,bands,degree,grid_id=grouping["grid_id"],family=family)
    row=dict(omit_interval=omit,status=fit["status"],training_rows=train.tolist(),
             n_train=int(train.sum()),n_test=int(test.sum()),
             n_train_pixels=int(counts[train].sum()),n_test_pixels=int(counts[test].sum()))
    if family!="SERSIC":
        row["fit_diagnostics"]={k:fit[k] for k in ("success","boundary","jacobian_rank",
             "data_jacobian_rank","n_parameters","active_or_near_bounds","scaled_condition",
             "objective","regularization_objective","penalized_objective","all_start_objectives",
             "all_start_success","nfev") if k in fit}
    if fit["status"]!=STATUS:
        return row
    gn=fit["geometry_node"];p=fit["parameters"]
    if family=="SERSIC":
        galaxy=np.column_stack([native_variable_geometry_prediction(operators[b],p[j],gn,
                                       grid_id=grouping["grid_id"]) for j,b in enumerate(bands)])
    else:
        galaxy=np.column_stack([native_radial_family_prediction(operators[b],p[j],gn,family_spec,
                                       grid_id=grouping["grid_id"]) for j,b in enumerate(bands)])
    compact=np.zeros_like(raw) if template is None else template*fit["compact_flux_nMgy"]
    sky=X[:,:fit["sky_coefficients_nMgy_pix"].shape[1]]@fit["sky_coefficients_nMgy_pix"].T
    residual=raw-galaxy-compact-sky
    for key,v in (("galaxy_mean",galaxy),("compact_mean",compact),("sky_mean",sky),("residual",residual)):
        np.testing.assert_allclose(v[train],fit["target_"+key+"_nMgy_pix"],rtol=1e-10,atol=1e-12)
    def flux(v,sel):
        return (counts[sel]@v[sel]).tolist()
    rings=[]
    for k in range(int(keys[:,1].max())+1):
        sel=keys[:,1]==k
        measured=flux(raw-sky-compact,sel);model=flux(galaxy,sel)
        rings.append(dict(interval=k,training=bool(train[sel].all()),pixels=int(counts[sel].sum()),
            groups=int(sel.sum()),diffuse_observed_nMgy=measured,model_nMgy=model,
            residual_nMgy=flux(residual,sel),
            group_conditional_rms=np.sqrt(np.mean((residual[sel]/sigma[sel])**2,axis=0)).tolist(),
            group_mean_abs_residual_nMgy_pix=np.abs(residual[sel]).mean(axis=0).tolist()))
    row.update(parameters=p.tolist(),geometry_node=gn.tolist(),
               sky_coefficients_nMgy_pix=fit["sky_coefficients_nMgy_pix"].tolist(),
               compact_flux_nMgy=np.asarray(fit["compact_flux_nMgy"]).tolist(),
               model_total_nMgy=fit["galaxy_total_nMgy"].tolist(),
               model_AB=fit["galaxy_AB"].tolist(),objective_train=fit["objective"],
               all_start_objectives=fit["all_start_objectives"],
               all_start_success=fit["all_start_success"],scaled_condition=fit["scaled_condition"],
               n_parameters=fit["n_parameters"],rings=rings,
               group_galaxy_mean_nMgy_pix=galaxy.tolist(),group_compact_mean_nMgy_pix=compact.tolist(),
               group_sky_mean_nMgy_pix=sky.tolist(),group_residual_nMgy_pix=residual.tolist())
    return row


def run_reviewed_radial_holdout(inputs,result,*,expected_review_sha256,expected_recipe_sha256,
                                boundaries_arcsec,omit_intervals,max_response_elements=20_000_000,
                                radial_family="SERSIC",control=None):
    """Separate, non-adopting radial prediction experiment on native support.

    Use the admitted full scene only as an operand/provenance receipt;
    no fitted quantities enter new training starts or model parameters.
    Refine all groups once, including for the new full-data control.
    No model-selection p values or calibrated uncertainties.
    """
    from .spatial_inference import native_hybrid_group_means,build_native_geometry_adjoint
    from .native_annular_diagnostic import numeric_sha256
    if not isinstance(inputs,ReviewedJointSceneInputs):
        raise ValueError("Reviewed target required")
    inputs.require_review(expected_review_sha256)
    recipe=result["recipe"]
    if (result["input_evidence"]!=inputs.evidence() or result["recipe_sha256"]!=expected_recipe_sha256
            or _review_json_sha(recipe)!=expected_recipe_sha256 or result["status"]!=STATUS
            or recipe["geometry_mode"]!="SHARED_FREE" or recipe["profile_outer"]
            or recipe["sky_mode"]!="JOINT_REVIEWED_NATIVE_SKY_PIECES"
            or recipe["joint_sky"]["omit_quadrant"] is not None):
        raise ValueError("Admitted unprofiled full multibrick reference recipe required")
    if (not isinstance(max_response_elements,int) or isinstance(max_response_elements,bool)
            or max_response_elements<1):
        raise ValueError("Explicit positive radial response budget required")
    east,north,radius=_joint_reference_coordinates(inputs)
    support=inputs.common_support
    grouping,keys=_split_radial_groups(result["grouping"],support,radius,boundaries_arcsec)
    edges=np.asarray(boundaries_arcsec,float)
    if (not isinstance(omit_intervals,(tuple,list)) or not omit_intervals
            or any(type(k) is not int or k<0 or k>len(edges) for k in omit_intervals)
            or len(set(omit_intervals))!=len(omit_intervals)):
        raise ValueError("Explicit unique radial interval indices required")
    bands=inputs.band_order;grid=inputs.grid_id;counts=grouping["counts"]
    kernels={b:p.kernel for b,p in zip(bands,inputs.psfs)}
    retained=result["recipe"]["joint_sky"]["combined_response_entry_bound"]
    entries=sum(_joint_geometry_entry_bound(grouping,kernels[b]) for b in bands)
    if retained+entries>max_response_elements:
        raise ValueError("Retained plus split radial operators exceed element budget")
    stats=native_hybrid_group_means(grouping,{f.band:f.image_nMgy for f in inputs.frames},
           band_order=bands,grid_id=grid,ivars={f.band:f.invvar_nMgy2 for f in inputs.frames})
    raw=stats["mean"]
    np.testing.assert_allclose(counts@raw,result["observed_raw_support_nMgy"],rtol=1e-10,atol=1e-9)
    floor=np.asarray(recipe["coherent_floor_nMgy_pix"])
    sigma=np.sqrt(stats["formal_mean_variance"]+floor[None,:]**2)
    spec=recipe["compact_hypothesis"]
    compact=None if spec["mode"]=="GALAXY_ONLY" else spec
    maps,_,_=_joint_compact_template(inputs,compact,kernels)
    template=None if maps is None else native_hybrid_group_means(grouping,maps,
                    band_order=bands,grid_id=grid)["mean"]
    X=native_hybrid_group_means(grouping,{"e":east/100.,"n":north/100.},
                band_order=("e","n"),grid_id=grid)["mean"]
    X=np.column_stack((np.ones(len(counts)),X))
    operators={b:build_native_geometry_adjoint(grouping,kernels[b],east,north,grid_id=grid) for b in bands}
    g=inputs.reference_geometry;node=np.array([g.east_arcsec,g.north_arcsec,g.q,g.pa_deg])
    external=result["external_sky_operands"]
    audit_recipe=dict(input_review_sha256=expected_review_sha256,parent_recipe_sha256=expected_recipe_sha256,
                    radial_family="SERSIC",radial_boundaries_arcsec=edges.tolist(),
                    omit_intervals=list(omit_intervals),group_labels_sha256=numeric_sha256(grouping["groups"]),
                    parent_group_labels_sha256=numeric_sha256(result["grouping"]["groups"]),
                    start=recipe["start"],reference_geometry=node.tolist(),sky_degree=recipe["joint_sky"]["degree"],
                    max_response_elements=max_response_elements,retained_response_entry_bound=retained,
                    split_response_entry_bound=entries,group_data_sha256=numeric_sha256(raw),
                    group_formal_variance_sha256=numeric_sha256(stats["formal_mean_variance"]))
    family_spec=None
    if radial_family!="SERSIC":
        from .radial_models import radial_holdout_family_spec
        family_spec=radial_holdout_family_spec(radial_family,recipe["start"])
        # Same partition, row measurements, original starts and sky
        # receipt as the admitted Sersic control. No control-fit values
        # enter any alternative start, geometry or correction.
        if (not isinstance(control,Mapping) or control.get("status")!=STATUS
                or control.get("input_evidence")!=inputs.evidence()
                or control.get("band_order")!=list(bands)
                or control.get("recipe")!=audit_recipe
                or control.get("recipe_sha256")!=_review_json_sha(audit_recipe)
                or control.get("group_parent_index")!=keys[:,0].tolist()
                or control.get("group_radial_interval")!=keys[:,1].tolist()
                or control.get("group_pixel_counts")!=counts.tolist()):
            raise ValueError("Alternative profile does not match admitted radial Sersic control")
        for name,value in (("group_raw_mean_nMgy_pix",raw),
              ("group_formal_variance_nMgy_pix2",stats["formal_mean_variance"]),
              ("group_conditional_scale_nMgy_pix",sigma)):
            np.testing.assert_array_equal(control[name],value)
        audit_recipe.update(radial_family=radial_family,radial_family_spec=family_spec,
                            control_recipe_sha256=control["recipe_sha256"])
    elif control is not None:
        raise ValueError("Control supplied to Sersic baseline")
    folds=[]
    for omit in [None,*omit_intervals]:
        folds.append(_fit_radial_sersic_fold(raw,sigma,grouping,keys,operators,template,X,external,
            np.asarray(recipe["start"]),floor,node,inputs.frames[0].local_pixel_area_arcsec2,
            bands,recipe["joint_sky"]["degree"],omit,family=radial_family,family_spec=family_spec))
    comparison=None
    if control is not None:
        from .spatial_inference import conditional_profiled_residuals
        comparison=[]
        for f,c in zip(folds,control["folds"],strict=True):
            if f["omit_interval"]!=c["omit_interval"] or f["training_rows"]!=c["training_rows"]:
                raise ValueError("Alternative fold rows differ from control")
            rec=dict(omit_interval=f["omit_interval"],status=f["status"])
            if f["status"]==STATUS:
                rec["delta_model_AB"]=(np.asarray(f["model_AB"])-c["model_AB"]).tolist()
                test=~np.asarray(f["training_rows"],bool)
                if test.any():
                    def loss(row):
                        res=np.asarray(row["group_residual_nMgy_pix"])[test].ravel()
                        z=conditional_profiled_residuals(res,np.zeros_like(res),sigma[test].ravel(),
                                    np.zeros(int(test.sum()),bool),band_order=bands)
                        return float(z@z)
                    rec.update(heldout_data_loss=loss(f),control_heldout_data_loss=loss(c),
                               heldout_group_conditional_rms=f["rings"][f["omit_interval"]]["group_conditional_rms"],
                               control_heldout_group_conditional_rms=c["rings"][c["omit_interval"]]["group_conditional_rms"])
            comparison.append(rec)
    return dict(schema="desidera.radial-holdout-diagnostic/1",
                **({} if comparison is None else {"control_comparison":comparison}),
                status=STATUS if all(f["status"]==STATUS for f in folds) else "PARTIAL_DIAGNOSTIC_NOT_ADOPTED",
                recipe=audit_recipe,recipe_sha256=_review_json_sha(audit_recipe),
                input_evidence=inputs.evidence(),band_order=list(bands),
                group_parent_index=keys[:,0].tolist(),group_radial_interval=keys[:,1].tolist(),
                group_pixel_counts=counts.tolist(),group_raw_mean_nMgy_pix=raw.tolist(),
                group_formal_variance_nMgy_pix2=stats["formal_mean_variance"].tolist(),
                group_conditional_scale_nMgy_pix=sigma.tolist(),folds=folds,
                science_adopted=False,covariance_calibrated=False,independent_validation=False,
                all_external_sky_rows_training=True,heldout_native_target_pixels_excluded_from_objective=True,
                correlated_noise_not_excluded=True,full_data_fit_used_as_start=False,
                outermost_interval_open_ended_on_reviewed_support=True)

def _stratum_area_weights(reference_counts,reference_strata,counts,strata):
    """Preserve the original total unit-group weight per support stratum.

    Constant area density within each stratum. Weight the transformed
    robust loss, not sigma; external sky weights remain unity. This is
    a sensitivity hypothesis, not a covariance model or calibrated likelihood.
    """
    a,b,c,e=map(np.asarray,(reference_counts,reference_strata,counts,strata))
    if (a.ndim!=1 or c.ndim!=1 or a.shape!=b.shape or c.shape!=e.shape
            or any(v.dtype.kind not in "iu" for v in (a,b,c,e))
            or np.any(a<=0) or np.any(c<=0) or set(b)!=set(e)):
        raise ValueError("Invalid stratum-area weight census")
    weights=np.zeros(len(c),float)
    for k in np.unique(b):
        before=b==k;after=e==k
        if a[before].sum()!=c[after].sum():
            raise ValueError("Stratum measured area changed")
        weights[after]=c[after]*float(before.sum())/a[before].sum()
        np.testing.assert_allclose(weights[after].sum(),before.sum(),rtol=1e-12,atol=1e-12)
    return weights


def run_reviewed_grouping_audit(inputs,result,*,expected_review_sha256,expected_recipe_sha256,
                                fine_mask,catalogue_mask,coarse_sizes,boundaries_arcsec,
                                radial_family="SERSIC",max_response_elements=30_000_000):
    """Full-support discretization stress test on identical native pixels.

    Unit group and area-normalized loss hypotheses, original frozen starts,
    same finite PSFs and external sky operands. Evaluate every admitted fit
    on ONE fixed ring-split native group partition, not on its training
    partition. This is an in-sample sensitivity test, not cross-validation.
    No scientific adoption or calibrated covariance.
    """
    from scipy.signal import fftconvolve
    from .spatial_inference import (native_hybrid_scene_groups,native_hybrid_group_means,
        build_native_geometry_adjoint,fit_conditional_joint_sky,fit_conditional_radial_family,
        conditional_profiled_residuals)
    from .radial_models import sersic_intensity,radial_holdout_family_spec,radial_holdout_family_intensity
    from .native_annular_diagnostic import numeric_sha256
    if not isinstance(inputs,ReviewedJointSceneInputs):
        raise ValueError("Reviewed input required")
    inputs.require_review(expected_review_sha256)
    recipe=result["recipe"]
    if (result["input_evidence"]!=inputs.evidence() or result["recipe_sha256"]!=expected_recipe_sha256
            or _review_json_sha(recipe)!=expected_recipe_sha256 or result["status"]!=STATUS
            or recipe["geometry_mode"]!="SHARED_FREE" or recipe["profile_outer"]
            or recipe["sky_mode"]!="JOINT_REVIEWED_NATIVE_SKY_PIECES"
            or recipe["joint_sky"]["omit_quadrant"] is not None):
        raise ValueError("Admitted full multibrick reference required")
    if (radial_family not in ("SERSIC","TYPE_II") or not isinstance(coarse_sizes,(list,tuple))
            or not coarse_sizes or any(type(k) is not int or k<2*recipe["fine_tile_size"]
                   or k%(2*recipe["fine_tile_size"]) for k in coarse_sizes)
            or len(set(coarse_sizes))!=len(coarse_sizes)
            or type(max_response_elements) is not int or max_response_elements<=0):
        raise ValueError("Explicit family, aligned coarse grids and response budget required")
    support=inputs.common_support
    fine,cat=map(np.asarray,(fine_mask,catalogue_mask))
    if (fine.shape!=support.shape or cat.shape!=support.shape or fine.dtype.kind!="b" or cat.dtype.kind!="b"
            or native_boolean_mask_sha256(fine)!=recipe["fine_mask_sha256"]
            or native_boolean_mask_sha256(cat)!=recipe["catalogue_mask_sha256"]):
        raise ValueError("Grouping audit masks differ from original reviewed recipe")
    east,north,radius=_joint_reference_coordinates(inputs)
    bands=inputs.band_order;grid=inputs.grid_id
    origin=tuple(recipe["origin"]);ft=recipe["fine_tile_size"];ct=recipe["coarse_tile_size"]
    original=result["grouping"]
    replay=native_hybrid_scene_groups(support,fine,cat,origin=origin,fine_tile_size=ft,
                       coarse_tile_size=ct,grid_id=grid)
    np.testing.assert_array_equal(original["groups"],replay["groups"])
    ref,ref_keys=_split_radial_groups(original,support,radius,boundaries_arcsec)
    # Physical strata are fixed masks, not a property inferred from data.
    strata_image=np.where(fine,0,1+cat.astype(int))
    def strata(g):
        ids=g["groups"][support];n=g["counts"]
        val=np.bincount(ids,weights=strata_image[support],minlength=len(n))/n
        v=val.astype(int)
        np.testing.assert_array_equal(strata_image[support],v[ids])
        return v
    reference_strata=strata(original)
    kernels={b:p.kernel for b,p in zip(bands,inputs.psfs)}
    floor=np.asarray(recipe["coherent_floor_nMgy_pix"]);start=np.asarray(recipe["start"])
    external=result["external_sky_operands"];degree=recipe["joint_sky"]["degree"]
    area=inputs.frames[0].local_pixel_area_arcsec2
    gn0=inputs.reference_geometry;node=np.array([gn0.east_arcsec,gn0.north_arcsec,gn0.q,gn0.pa_deg])
    compact_spec=recipe["compact_hypothesis"]
    compact=None if compact_spec["mode"]=="GALAXY_ONLY" else compact_spec
    templates,_,_=_joint_compact_template(inputs,compact,kernels)
    imgs={f.band:f.image_nMgy for f in inputs.frames};ivars={f.band:f.invvar_nMgy2 for f in inputs.frames}
    def means(g,m):
        return native_hybrid_group_means(g,m,band_order=bands,grid_id=grid)["mean"]
    def stats(g):
        v=native_hybrid_group_means(g,imgs,band_order=bands,grid_id=grid,ivars=ivars)
        raw=v["mean"];formal=v["formal_mean_variance"]
        np.testing.assert_allclose(g["counts"]@raw,result["observed_raw_support_nMgy"],rtol=1e-10,atol=1e-9)
        return raw,formal,np.sqrt(formal+floor[None,:]**2)
    eval_raw,eval_var,eval_sigma=stats(ref)
    spec=None if radial_family=="SERSIC" else radial_holdout_family_spec(radial_family,start)
    retained=recipe["joint_sky"]["combined_response_entry_bound"]
    rows=[]
    def evaluate(fit,g):
        p=fit["parameters"];gn=fit["geometry_node"];c=fit["sky_coefficients_nMgy_pix"]
        x=east-gn[0];y=north-gn[1];pa=np.deg2rad(gn[3])
        r=np.hypot(x*np.sin(pa)+y*np.cos(pa),(x*np.cos(pa)-y*np.sin(pa))/gn[2])
        nodes=np.arange(0,np.ceil(r.max()*4)/4+.251,.25)
        gal={};comp={};sky={};res={}
        for j,b in enumerate(bands):
            intensity=(sersic_intensity(nodes,*p[j]) if spec is None else
                            radial_holdout_family_intensity(nodes,p[j],spec))
            gal[b]=fftconvolve(np.interp(r,nodes,intensity),kernels[b],mode="same")
            comp[b]=np.zeros_like(r) if templates is None else templates[b]*fit["compact_flux_nMgy"][j]
            sky[b]=np.full_like(r,c[j,0])
            if c.shape[1]==3:sky[b]+=c[j,1]*east/100.+c[j,2]*north/100.
            res[b]=imgs[b]-gal[b]-comp[b]-sky[b]
        for m,k in ((gal,"galaxy_mean"),(comp,"compact_mean"),(sky,"sky_mean"),(res,"residual")):
            np.testing.assert_allclose(means(g,m),fit["target_"+k+"_nMgy_pix"],rtol=1e-10,atol=1e-12)
        rr=means(ref,res);gg=means(ref,gal);cc=means(ref,comp);ss=means(ref,sky)
        np.testing.assert_allclose(rr,eval_raw-gg-cc-ss,rtol=1e-10,atol=1e-12)
        v=conditional_profiled_residuals(rr.ravel(),np.zeros(rr.size),eval_sigma.ravel(),
                     np.zeros(len(rr),bool),band_order=bands)
        rings=[]
        for k in np.unique(ref_keys[:,1]):
            keep=ref_keys[:,1]==k;n=ref["counts"][keep]
            rings.append(dict(interval=int(k),pixels=int(n.sum()),residual_nMgy=(n@rr[keep]).tolist(),
                diffuse_observed_nMgy=(n@(eval_raw-cc-ss)[keep]).tolist(),model_nMgy=(n@gg[keep]).tolist()))
        return dict(common_evaluation_data_loss=float(v@v),
                    common_evaluation_conditional_rms=np.sqrt(np.mean((rr/eval_sigma)**2,axis=0)).tolist(),
                    common_group_residual_nMgy_pix=rr.tolist(),rings=rings)
    configs=[("ORIGINAL",ct,0,original),("RADIAL_SPLIT",ct,0,ref)]
    # Build candidate partitions lazily, not all image-sized labels at once.
    configs.extend(("GRID",k,shift,None) for k in coarse_sizes for shift in (0,k//2)
                   if (k,shift)!=(ct,0))
    for kind,k,shift,given in configs:
        group=given if given is not None else native_hybrid_scene_groups(support,fine,cat,
            origin=(origin[0]+shift,origin[1]+shift),fine_tile_size=ft,coarse_tile_size=k,grid_id=grid)
        n=group["counts"];st=strata(group)
        # Since shifts are multiples of fine tile size, the fine pixel
        # partition itself must remain unchanged (IDs may be renumbered).
        ids=group["groups"][support&fine];old=original["groups"][support&fine]
        if len(np.unique(np.column_stack((ids,old)),axis=0))!=len(np.unique(old)) and kind!="RADIAL_SPLIT":
            raise ValueError("Candidate changed fine partition")
        weights=_stratum_area_weights(original["counts"],reference_strata,n,st)
        entry=sum(_joint_geometry_entry_bound(group,kernels[b]) for b in bands)
        base=dict(kind=kind,coarse_tile_size=k,origin_shift_xy=[shift,shift],n_groups=len(n),
              n_pixels=int(n.sum()),group_labels_sha256=numeric_sha256(group["groups"]),
              group_pixel_counts=n.tolist(),group_strata=st.tolist(),response_entry_bound=entry,
              area_weights=weights.tolist())
        if retained+entry>max_response_elements:
            rows.append(dict(base,status="BLOCKED_RESPONSE_BUDGET",weight_policy=None));continue
        raw,formal,sigma=stats(group)
        base.update(group_data_sha256=numeric_sha256(raw),group_formal_variance_sha256=numeric_sha256(formal))
        X=native_hybrid_group_means(group,{"e":east/100.,"n":north/100.},
                            band_order=("e","n"),grid_id=grid)["mean"]
        X=np.column_stack((np.ones(len(n)),X))
        template=None if templates is None else means(group,templates)
        ops={b:build_native_geometry_adjoint(group,kernels[b],east,north,grid_id=grid) for b in bands}
        for policy,weight in (("UNIT_GROUP",None),("STRATUM_AREA",weights)):
            if radial_family=="SERSIC" and weight is None:
                fit=fit_conditional_joint_sky(raw,sigma,None,None,template,start,n,group["core"],
                    X,external,floor,degree,np.zeros(len(n),bool),band_order=bands,grid_id=grid,
                    axis_ratio=node[2],pixel_area_arcsec2=area,geometry_operators=ops,reference_node=node)
            else:
                fit=fit_conditional_radial_family(raw,sigma,ops,template,n,X,external,start,floor,node,
                            area,bands,degree,grid_id=grid,family=radial_family,target_loss_weights=weight)
            row=dict(base,weight_policy=policy,status=fit["status"],
                fit_diagnostics={v:fit[v] for v in ("success","boundary","jacobian_rank","data_jacobian_rank",
                    "n_parameters","scaled_condition","objective","all_start_objectives",
                    "all_start_success","nfev") if v in fit})
            if fit["status"]==STATUS:
                row.update(parameters=fit["parameters"].tolist(),geometry_node=fit["geometry_node"].tolist(),
                    compact_flux_nMgy=np.asarray(fit["compact_flux_nMgy"]).tolist(),
                    sky_coefficients_nMgy_pix=fit["sky_coefficients_nMgy_pix"].tolist(),
                    model_total_nMgy=fit["galaxy_total_nMgy"].tolist(),model_AB=fit["galaxy_AB"].tolist(),
                    **evaluate(fit,group))
            rows.append(row)
        del ops
    audit_recipe=dict(input_review_sha256=expected_review_sha256,parent_recipe_sha256=expected_recipe_sha256,
        family=radial_family,coarse_sizes=list(coarse_sizes),shifts="ZERO_AND_HALF_TILE_BOTH_AXES",
        reference_fine_tile=ft,reference_coarse_tile=ct,reference_origin=list(origin),
        evaluation_boundaries_arcsec=list(map(float,boundaries_arcsec)),
        evaluation_group_labels_sha256=numeric_sha256(ref["groups"]),
        evaluation_data_sha256=numeric_sha256(eval_raw),evaluation_variance_sha256=numeric_sha256(eval_var),
        reference_group_labels_sha256=numeric_sha256(original["groups"]),
        weighting="UNIT_GROUP_VS_STRATUM_AREA_AFTER_ROBUST_TRANSFORM",
        max_response_elements=max_response_elements,retained_response_entry_bound=retained,
        start=recipe["start"],reference_geometry=node.tolist(),family_spec=spec)
    return dict(schema="desidera.grouping-audit/1",status=STATUS if all(v["status"]==STATUS for v in rows)
                    else "PARTIAL_DIAGNOSTIC_NOT_ADOPTED",
        recipe=audit_recipe,recipe_sha256=_review_json_sha(audit_recipe),input_evidence=inputs.evidence(),
        band_order=list(bands),reference_counts=original["counts"].tolist(),reference_strata=reference_strata.tolist(),
        evaluation_group_counts=ref["counts"].tolist(),evaluation_group_radial_interval=ref_keys[:,1].tolist(),
        evaluation_raw_mean_nMgy_pix=eval_raw.tolist(),evaluation_formal_variance=eval_var.tolist(),
        evaluation_conditional_scale=eval_sigma.tolist(),trials=rows,
        science_adopted=False,covariance_calibrated=False,independent_validation=False,
        all_target_pixels_training=True,common_evaluation_is_in_sample=True,
        external_sky_loss_unchanged=True,area_weight_is_not_covariance=True)
