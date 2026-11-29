"""Native-frame orchestration of the experimental annular diagnostic.

Explicit raster corrections and PSF identity are required. This function
does not select a background, halo, geometry or covariance automatically.
"""
from __future__ import annotations

from dataclasses import dataclass, asdict
from hashlib import sha256
import math
import numpy as np

from lsbpipe.scene import SceneState, evaluate_mask, Operation
from .contracts import NativeBandFrame, PSFDescription
from .radial_models import NestedEllipse, sersic_intensity, sersic_model_total, EllipseNode
from .annular_inference import (annular_support, adjoint_annular_operator,
                                fit_conditional_gls, conditional_holdout)
from .sky_masks import native_boolean_mask_sha256
from .uncertainty_budget import STATUS


@dataclass(frozen=True)
class NativeCorrection:
    """One explicitly identified correction in nMgy/native pixel."""
    kind: str
    grid_id: str
    input_sha256: str
    source: str
    values: np.ndarray

    def __post_init__(self):
        if self.kind not in ("residual_sky","stellar_halo","compact_sources"):
            raise ValueError("Unknown or overlapping correction kind")
        if not all(isinstance(v,str) and v for v in (self.grid_id,self.input_sha256,self.source)):
            raise ValueError("Correction provenance required")
        v=np.asarray(self.values,dtype=np.float64)
        if v.ndim!=2 or not v.size:
            raise ValueError("Expected a native correction raster")
        object.__setattr__(self,"values",np.frombuffer(v.tobytes(),dtype=v.dtype).reshape(v.shape))

    @property
    def sha256(self):
        return sha256(self.values.tobytes()).hexdigest()


def prepare_native_annuli(frame, scene, geometry, *, anchor_icrs, ring_edges,
                          radial_nodes, corrections, psf, psf_input_sha256,
                          psf_grid_id, n_sectors, ring_min, cumulative_min,
                          sector_min, max_work_pixels=2_000_000, row_chunk=128,
                          common_valid=None, retain_pixel_support=False,
                          retain_full_aperture_operator=False):
    """Build observed signed fluxes and a finite native PSF response matrix.

    The tangent plane is a small-field sky-offset approximation. Coverage
    fractions refer ONLY to the rasterized in-frame geometry. The caller
    must additionally verify no geometric truncation at frame boundaries.
    No interpolation/reprojection of pixels, no correction of missing light.
    """
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    if not isinstance(frame,NativeBandFrame) or not isinstance(scene,SceneState):
        raise ValueError("Validated native frame and explicit scene required")
    if not isinstance(geometry,NestedEllipse):
        raise ValueError("Explicit nested geometry hypothesis required")
    grid=frame.native_grid_fingerprint
    digest=frame.native_input_sha256
    if scene.band!=frame.band or scene.grid_id!=grid or scene.shape!=frame.shape:
        raise ValueError("Scene identity mismatch")
    if (not isinstance(psf,PSFDescription) or psf.state!="EMPIRICAL_KERNEL" or
            psf_input_sha256!=digest or psf_grid_id!=grid):
        raise ValueError("Explicit same-frame finite empirical PSF required")
    corrections=tuple(corrections)
    if not corrections or any(not isinstance(c,NativeCorrection) for c in corrections):
        raise ValueError("Explicit corrections including residual sky required")
    kinds=[c.kind for c in corrections]
    if "residual_sky" not in kinds or len(set(kinds))!=len(kinds):
        raise ValueError("Require one residual sky and no duplicate correction kinds")
    # This conservative diagnostic never restores a native saturation or
    # ALLMASK flag even if the frame's exploratory policy allowed it.
    hard_valid=frame.valid & ~frame.mask_reasons[f"SATUR_{frame.band.upper()}"]
    hard_valid &= ~frame.mask_reasons[f"ALLMASK_{frame.band.upper()}"]
    valid=evaluate_mask(scene,frame.image_nMgy,frame.invvar_nMgy2,grid_id=grid,
                        operation=Operation.PHOTOMETRY,observation_valid=hard_valid).valid
    if common_valid is not None:
        common=np.asarray(common_valid)
        if common.dtype.kind!="b" or common.shape!=frame.shape or np.any(common & ~valid):
            raise ValueError("Common support must be a Boolean subset of native scene validity")
        valid=common.copy()
    image=np.array(frame.image_nMgy,copy=True)
    for c in corrections:
        if c.grid_id!=grid or c.input_sha256!=digest or c.values.shape!=frame.shape:
            raise ValueError("Correction input/grid mismatch")
        if not np.isfinite(c.values[valid]).all():
            raise ValueError("Nonfinite correction on usable pixels")
        image[valid]-=c.values[valid]
    if not np.isfinite(image[valid]).all():
        raise ValueError("Invalid corrected flux")
    edges=np.asarray(ring_edges,dtype=float)
    if (edges.ndim!=1 or len(edges)<2 or edges[0]!=0 or
            not np.isfinite(edges).all() or np.any(np.diff(edges)<=0)):
        raise ValueError("Increasing ring edges beginning at zero required")
    ra,dec=map(float,anchor_icrs)
    if not math.isfinite(ra) or not math.isfinite(dec) or not 0<=ra<360 or not -90<=dec<=90:
        raise ValueError("Invalid ICRS anchor")
    if (not isinstance(max_work_pixels,int) or isinstance(max_work_pixels,bool) or
            max_work_pixels<1 or np.prod(frame.shape)>max_work_pixels):
        raise ValueError("Native diagnostic exceeds explicit work-pixel budget; use a validated cutout or raise budget")
    if not isinstance(row_chunk,int) or isinstance(row_chunk,bool) or row_chunk<1:
        raise ValueError("Invalid row chunk")
    center=SkyCoord(ra=ra*u.deg,dec=dec*u.deg,frame="icrs")
    if not isinstance(n_sectors,int) or n_sectors<1:
        raise ValueError("Explicit sector count required")
    radius=np.empty(frame.shape,dtype=float)
    sectors=np.empty(frame.shape,dtype=np.int32)
    wcs=frame.wcs
    for start in range(0,frame.shape[0],row_chunk):
        stop=min(start+row_chunk,frame.shape[0])
        yy,xx=np.mgrid[start:stop,:frame.shape[1]]
        coords=wcs.pixel_to_world(xx,yy).icrs
        sep=center.separation(coords)
        if np.max(sep.deg)>.5:
            raise ValueError("Small-field tangent-plane diagnostic restricted to 0.5 degree")
        pa=center.position_angle(coords).rad
        east,north=sep.arcsec*np.sin(pa),sep.arcsec*np.cos(pa)
        a=geometry.radius(east,north)
        cx,cy,q,theta=geometry.at(a)
        dx,dy=east-cx,north-cy
        phi=np.mod(np.arctan2((dx*np.cos(theta)-dy*np.sin(theta))/q,
                             dx*np.sin(theta)+dy*np.cos(theta)),2*np.pi)
        radius[start:stop]=a
        sectors[start:stop]=np.minimum(n_sectors-1,np.floor(phi/(2*np.pi)*n_sectors).astype(int))
    labels=np.searchsorted(edges,radius,side="right")-1
    nr=len(edges)-1
    labels[labels>=nr]=-1
    support=annular_support(labels,sectors,valid,n_rings=nr,n_sectors=n_sectors,
                            ring_min=ring_min,cumulative_min=cumulative_min,sector_min=sector_min)
    # Keep any rings with no usable pixels explicitly missing (not zero).
    masks=np.array([valid&(labels==j) for j in range(nr)])
    measured=masks.any(axis=(1,2))
    flux=np.full(nr,np.nan)
    formal=np.full(nr,np.nan)
    for j in np.flatnonzero(measured):
        m=masks[j]
        flux[j]=image[m].sum()
        formal[j]=(1/frame.invvar_nMgy2[m]).sum()
    op=None
    if measured.any():
        op=adjoint_annular_operator(radius,radial_nodes,masks[measured],psf.kernel,
                                    grid_id=grid,mask_grid_id=scene.grid_id)
    ring_index=np.where(valid,labels,-1).astype(np.int32)
    result={"status":STATUS,"dataset_id":frame.dataset_id,"grid_id":grid,
            "native_input_sha256":digest,"scene_revision":scene.revision,
            "pixel_area_arcsec2":frame.local_pixel_area_arcsec2,
            "valid_sha256":native_boolean_mask_sha256(valid),
            "ring_index_sha256":numeric_sha256(ring_index),
            "corrections":[{"kind":c.kind,"source":c.source,"sha256":c.sha256} for c in corrections],
            "psf_sha256":sha256(np.asarray(psf.kernel,dtype=np.float64).tobytes()).hexdigest(),
            "anchor_icrs":[ra,dec],"geometry":asdict(geometry),"ring_edges_arcsec":edges.copy(),
            "coverage_thresholds":{"n_sectors":n_sectors,"ring":ring_min,"cumulative":cumulative_min,"sector":sector_min},
            "psf_shape":list(psf.kernel.shape),
            "radial_nodes_arcsec":np.asarray(radial_nodes,dtype=float).copy(),
            "coverage":support,"observed_flux_nMgy":flux,
            "valid_pixel_count":masks.sum(axis=(1,2)),
            "formal_diagonal_variance_nMgy2":formal,"operator":op,
            "operator_ring_indices":np.flatnonzero(measured),
            "covariance_calibrated":False,"full_geometry_containment_verified":False}
    if "synthetic_injection" in frame.source_evidence:
        result["synthetic_injection_parent_sha256"]=frame.source_evidence["synthetic_injection"]["parent_input_sha256"]
    if retain_full_aperture_operator:
        full=np.array([labels==j for j in range(nr)])
        if not np.all(full.any(axis=(1,2))):
            raise ValueError("Full in-frame aperture contains an empty ring")
        result["full_aperture_operator"]=adjoint_annular_operator(
            radius,radial_nodes,full,psf.kernel,grid_id=grid,mask_grid_id=scene.grid_id)
        yy,xx=np.nonzero(labels>=0)
        hy,hx=np.asarray(psf.kernel.shape)//2
        result["full_aperture_finite_psf_support"]=bool(
            yy.min()>=hy and xx.min()>=hx and yy.max()+hy<frame.shape[0]
            and xx.max()+hx<frame.shape[1])
    if retain_pixel_support:
        result["ring_index"]=np.frombuffer(ring_index.tobytes(),dtype=ring_index.dtype).reshape(ring_index.shape)
    return result


def fit_common_support_sersic(records, covariance, *, band_order,
                              covariance_source, train_rings, test_rings,
                              initial, bounds, fixed_index=None, outer_scale_arcsec=None):
    """Joint conditional fit on explicitly common support, never science adoption.

    Records are ordered by band_order, which also specifies covariance block
    order. Each parameter triple is log(I0 per pixel), log(scale arcsec),
    log(Sersic index). Same native WCS and exact same observed support are
    required for this particular joint diagnostic. The caller supplies the
    full conditional covariance, not just diagonal IVAR.
    """
    records=tuple(records)
    bands=tuple(band_order)
    if (not records or len(records)!=len(bands) or len(set(bands))!=len(bands)
            or not isinstance(covariance_source,str) or not covariance_source.strip()):
        raise ValueError("Explicit band order and covariance provenance required")
    first=records[0]
    n=len(first["ring_edges_arcsec"])-1
    for rec,b in zip(records,bands):
        if rec["status"]!=STATUS or rec["dataset_id"].split("/")[-1]!=b:
            raise ValueError("Record status or band order mismatch")
        if (rec["dataset_id"].rsplit("/",1)[0]!=first["dataset_id"].rsplit("/",1)[0]
                or rec["grid_id"]!=first["grid_id"]
                or rec["valid_sha256"]!=first["valid_sha256"]
                or rec["ring_index_sha256"]!=first["ring_index_sha256"]
                or rec["geometry"]!=first["geometry"]
                or rec["anchor_icrs"]!=first["anchor_icrs"]
                or not np.array_equal(rec["ring_edges_arcsec"],first["ring_edges_arcsec"])):
            raise ValueError("Joint fit requires identical native geometry and support")
        if not np.array_equal(rec["operator_ring_indices"],np.arange(n)):
            raise ValueError("Missing ring support; prepare a smaller explicitly declared range")
    tr,te=np.asarray(train_rings),np.asarray(test_rings)
    if (tr.shape!=(n,) or te.shape!=(n,) or tr.dtype.kind!="b" or te.dtype.kind!="b"
            or not tr.any() or np.any(tr&te)):
        raise ValueError("Explicit disjoint ring selections required")
    for rec in records:
        if np.any((tr|te)&~rec["coverage"]["eligible"]):
            raise ValueError("Training/holdout outside contiguous coverage gate")
    p=np.asarray(initial,dtype=float)
    if p.shape!=(3*len(bands),):
        raise ValueError("Three log parameters per ordered band required")
    d=np.concatenate([rec["observed_flux_nMgy"] for rec in records])
    # The historical free-Sersic parameter order is preserved exactly.
    # Fixed-index alternatives use two log parameters per band.
    # Outer-template alternatives append a linear nonnegative I0 per band
    # in units of the initial core I0 (fixed for the entire fit).
    alternative=fixed_index is not None or outer_scale_arcsec is not None
    if fixed_index is not None and outer_scale_arcsec is not None:
        raise ValueError("Choose a fixed-index or outer-template alternative")
    if alternative:
        lo,hi=map(lambda v:np.asarray(v,dtype=float),bounds)
        if lo.shape!=p.shape or hi.shape!=p.shape:
            raise ValueError("Expected explicit per-parameter bounds")
    nband=len(bands)
    amp_unit=None
    if fixed_index is not None:
        if not np.isfinite(fixed_index) or fixed_index<=0:
            raise ValueError("Positive fixed index required")
        idx=np.arange(nband)*3+2
        if np.any(np.log(fixed_index)<lo[idx]) or np.any(np.log(fixed_index)>hi[idx]):
            raise ValueError("Fixed index outside original bounds")
        keep=np.ones(p.size,dtype=bool); keep[idx]=False
        p=p[keep]; bounds=(lo[keep],hi[keep])
    if outer_scale_arcsec is not None:
        if not np.isfinite(outer_scale_arcsec) or outer_scale_arcsec<=0:
            raise ValueError("Positive outer template scale required")
        amp_unit=np.exp(p[::3])
        cap=np.exp(hi[::3])/amp_unit
        p=np.r_[p,np.minimum(.01,cap/2)]
        bounds=(np.r_[lo,np.zeros(nband)],np.r_[hi,cap])
    def components(z,i):
        if fixed_index is not None:
            amp,re=np.exp(z[2*i:2*i+2])
            return amp,re,float(fixed_index),0.
        amp,re,idx=np.exp(z[3*i:3*i+3])
        ext=0. if amp_unit is None else float(z[3*nband+i]*amp_unit[i])
        return amp,re,idx,ext
    def predictor(z):
        result=[]
        for i,rec in enumerate(records):
            amp,re,idx,ext=components(z,i)
            radius=rec["radial_nodes_arcsec"]
            profile=sersic_intensity(radius,amp,re,idx)
            if amp_unit is not None:
                profile=profile+ext*sersic_intensity(radius,1.,outer_scale_arcsec,1.)
            result.append(rec["operator"]@profile)
        return np.concatenate(result)
    train=np.tile(tr,len(bands))
    test=np.tile(te,len(bands))
    result=fit_conditional_gls(d,covariance,predictor,p,bounds,train=train)
    result["band_order"]=bands
    result["covariance_source"]=covariance_source
    result["train_rings"]=tr.copy()
    result["test_rings"]=te.copy()
    result["record_sha256"]=tuple(annular_record_sha256(rec) for rec in records)
    result["covariance_sha256"]=numeric_sha256(covariance)
    result["model_extrapolations"]=None
    result["holdout"]=None
    result["full_geometry_containment_verified"]=False
    if alternative:
        result["fixed_index"]=fixed_index
        result["outer_scale_arcsec"]=outer_scale_arcsec
        result["outer_index"]=1. if amp_unit is not None else None
        result["outer_amplitude_unit_nMgy_per_pixel"]=amp_unit
        result["parameter_order"]=(
            [f"{b}_{q}" for b in bands for q in ("log_I0","log_scale")]
            if fixed_index is not None else
            [f"{b}_{q}" for b in bands for q in ("log_I0","log_scale","log_n")]
            +[f"{b}_outer_I0_in_fixed_units" for b in bands])
        result["raw_holdout_residual_nMgy"]=(d-result["prediction"])[test]
    if not result["success"]:
        return result
    z=result["parameters"]
    geo=first["geometry"]
    geometry=NestedEllipse(EllipseNode(**geo["inner"]),EllipseNode(**geo["outer"]),
                           geo["transition_start"],geo["transition_end"])
    models={}
    for i,(rec,b) in enumerate(zip(records,bands)):
        amp,re,idx,ext=components(z,i)
        models[b]=sersic_model_total(geometry,amp/rec["pixel_area_arcsec2"],re,idx)
        models[b]["index"]=float(idx)
        if amp_unit is not None:
            core=models[b]
            outer=None if ext<=0 else sersic_model_total(
                geometry,ext/rec["pixel_area_arcsec2"],outer_scale_arcsec,1.)
            outer_total=0. if outer is None else outer["model_total"]
            total=core["model_total"]+outer_total
            models[b]={"status":STATUS,"kind":"UNTRUNCATED_TWO_TEMPLATE_EXTRAPOLATION",
                       "model_total":total,"core":core,"outer":outer,
                       "outer_total_fraction":outer_total/total,
                       "outer_I0_nMgy_per_pixel":ext,
                       "outer_scale_larger_than_core":bool(outer_scale_arcsec>re)}
    result["model_extrapolations"]=models
    if test.any() and result["conditional_parameter_covariance"] is not None:
        eps=1e-5
        jac=np.column_stack([(predictor(z+v*eps)-predictor(z-v*eps))/(2*eps)
                             for v in np.eye(len(z))])
        result["holdout"]=conditional_holdout(
            d,result["prediction"],covariance,jac,
            result["conditional_parameter_covariance"],train=train,test=test)
    return result


def numeric_sha256(values):
    """Canonical float64 array digest including shape."""
    a=np.ascontiguousarray(values,dtype="<f8")
    h=sha256(str(a.shape).encode("ascii")+b":")
    h.update(a.tobytes())
    return h.hexdigest()


def annular_record_sha256(rec):
    """Bind fit/export to the same measured ring arrays and provenance."""
    import json
    fields=("status","dataset_id","grid_id","native_input_sha256",
            "scene_revision","valid_sha256","ring_index_sha256","corrections","psf_sha256",
            "anchor_icrs","geometry","coverage_thresholds","pixel_area_arcsec2")
    meta={k:rec[k] for k in fields}
    if "synthetic_injection_parent_sha256" in rec:
        meta["synthetic_injection_parent_sha256"]=rec["synthetic_injection_parent_sha256"]
    h=sha256(json.dumps(meta,sort_keys=True,allow_nan=False).encode("utf-8"))
    for name in ("ring_edges_arcsec","radial_nodes_arcsec","observed_flux_nMgy",
                 "formal_diagonal_variance_nMgy2","operator","operator_ring_indices",
                 "valid_pixel_count"):
        h.update(name.encode("ascii"))
        h.update(numeric_sha256(rec[name]).encode("ascii"))
    for name in ("ring_fraction","cumulative_fraction","sector_fraction","eligible"):
        h.update(name.encode("ascii"))
        h.update(numeric_sha256(rec["coverage"][name]).encode("ascii"))
    if "full_aperture_operator" in rec:
        h.update(b"full_aperture_operator")
        h.update(numeric_sha256(rec["full_aperture_operator"]).encode("ascii"))
        h.update(str(rec["full_aperture_finite_psf_support"]).encode("ascii"))
    return h.hexdigest()


def common_native_validity(frames, scenes):
    """Intersection of reviewed native scene validity, without reprojection."""
    frames,scenes=tuple(frames),tuple(scenes)
    if not frames or len(frames)!=len(scenes):
        raise ValueError("Explicit aligned native frames and scenes required")
    if any(not isinstance(f,NativeBandFrame) for f in frames):
        raise ValueError("Validated native frames required")
    first=frames[0]
    grid=first.native_grid_fingerprint
    base=np.ones(first.shape,dtype=bool)
    for f,s in zip(frames,scenes):
        if (not isinstance(s,SceneState) or f.native_grid_fingerprint!=grid
                or s.grid_id!=grid or s.band!=f.band or s.shape!=first.shape
                or f.dataset_id.rsplit("/",1)[0]!=first.dataset_id.rsplit("/",1)[0]):
            raise ValueError("Exact common native grid and release/brick required")
        valid=f.valid & ~f.mask_reasons[f"SATUR_{f.band.upper()}"]
        valid &= ~f.mask_reasons[f"ALLMASK_{f.band.upper()}"]
        base &= evaluate_mask(s,f.image_nMgy,f.invvar_nMgy2,grid_id=grid,
                              operation=Operation.PHOTOMETRY,observation_valid=valid).valid
    return np.frombuffer(base.tobytes(),dtype=bool).reshape(base.shape)


def fit_native_covariance_sersic(records, covariance_result, *, train_rings,
                                 test_rings, initial, bounds,
                                 fixed_index=None, outer_scale_arcsec=None):
    """Fit only the records bound to a native conditional covariance result."""
    records=tuple(records)
    if (covariance_result.get("status")!=STATUS
            or covariance_result.get("covariance_model")!="ADDITIVE_COHERENT_TILE_AND_INDEPENDENT_IVAR"
            or covariance_result.get("covariance_calibrated") is not False
            or tuple(annular_record_sha256(r) for r in records)!=tuple(covariance_result["record_sha256"])):
        raise ValueError("Native covariance and exact annular inputs must match")
    result=fit_common_support_sersic(records,covariance_result["covariance"],
        band_order=covariance_result["band_order"],
        covariance_source="ADDITIVE_COHERENT_TILE_AND_INDEPENDENT_IVAR",
        train_rings=train_rings,test_rings=test_rings,initial=initial,bounds=bounds,
        fixed_index=fixed_index,outer_scale_arcsec=outer_scale_arcsec)
    result["covariance_hypothesis"]={
        "model":covariance_result["covariance_model"],
        "length_arcsec":covariance_result["length_arcsec"],
        "mix":covariance_result["mix"],
        "block_size":covariance_result["block_size"],
        "n_matched_far_controls":covariance_result["n_matched_far_controls"],
        "control_sky_prediction_uncertainty_not_removed":True,
    }
    return result
