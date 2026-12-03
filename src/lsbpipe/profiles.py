"""Signed annular photometry and raw curve-of-growth with explicit valid area."""
from __future__ import annotations

from dataclasses import dataclass
from typing import Optional
import numpy as np
from .geometry import ReferenceGeometry, fractional_aperture_weights


@dataclass(frozen=True)
class MeasurementFrame:
    """Image in nanomaggies per pixel, already flux calibrated.

    `valid` is a *measurement* mask (True = usable); a target-protection
    semantic layer must never override hard invalid pixels. `background` and
    `neighbor` are separately supplied removable model arrays or scalars.
    No sky/WCS support in this prototype; pixel scale is isotropic and fixed.
    """
    image: np.ndarray
    pixel_scale_arcsec: float
    valid: Optional[np.ndarray] = None
    inverse_variance: Optional[np.ndarray] = None
    background: float | np.ndarray = 0.0
    neighbor: float | np.ndarray = 0.0

    def __post_init__(self):
        arr = np.asarray(self.image, dtype=np.float64)
        if arr.ndim != 2 or arr.size == 0:
            raise ValueError("image must be a nonempty 2D array")
        if not np.isfinite(self.pixel_scale_arcsec) or self.pixel_scale_arcsec <= 0:
            raise ValueError("pixel scale must be positive and finite")
        for name in ("valid", "inverse_variance"):
            value = getattr(self, name)
            if value is None:
                continue
            val = np.asarray(value, dtype=bool if name == "valid" else float)
            if val.shape != arr.shape:
                raise ValueError(f"{name} shape must match image")
            val = np.array(val, copy=True)
            val.setflags(write=False)
            object.__setattr__(self, name, val)
        for name in ("background", "neighbor"):
            val = np.asarray(getattr(self, name), dtype=float)
            if val.ndim > 0 and val.shape != arr.shape:
                raise ValueError(f"{name} must be scalar or image-sized")
            if not np.all(np.isfinite(val)):
                raise ValueError(f"{name} must be finite")
            val = val.copy()
            val.setflags(write=False)
            object.__setattr__(self, name, val)
        arr = arr.copy()
        arr.setflags(write=False)
        object.__setattr__(self, "image", arr)

    @property
    def usable(self) -> np.ndarray:
        out = np.isfinite(self.image)
        if self.valid is not None:
            out &= self.valid
        if self.inverse_variance is not None:
            out &= np.isfinite(self.inverse_variance) & (self.inverse_variance > 0)
        return out

    @property
    def corrected(self) -> np.ndarray:
        return self.image - self.background - self.neighbor


@dataclass(frozen=True)
class ProfileResult:
    edges_pix: np.ndarray
    annular_flux_valid_nMgy: np.ndarray
    cog_raw_nMgy: np.ndarray
    annular_sigma_diagonal_nMgy: np.ndarray
    cog_sigma_diagonal_nMgy: np.ndarray
    area_geometric_pix2: np.ndarray
    area_imaged_pix2: np.ndarray
    area_valid_pix2: np.ndarray
    intensity_nMgy_arcsec2: np.ndarray
    mu_ab_mag_arcsec2: np.ndarray
    flags: tuple[str, ...]
    backend: str
    subpixels: int

    @property
    def area_fraction(self) -> np.ndarray:
        with np.errstate(divide="ignore", invalid="ignore"):
            return self.area_valid_pix2 / self.area_geometric_pix2

    @property
    def usable_fraction_of_image_footprint(self) -> np.ndarray:
        with np.errstate(divide="ignore", invalid="ignore"):
            return self.area_valid_pix2 / self.area_imaged_pix2


def measure_profiles(
    frame: MeasurementFrame,
    geometry: ReferenceGeometry,
    edges_pix: np.ndarray,
    *, backend: str = "subpixel", subpixels: int = 8,
) -> ProfileResult:
    """Measure independent annuli and raw COG from identical aperture weights.

    Area of a truncated aperture outside the input image remains in the
    geometric denominator, thus loss of footprint isn't silently ignored.
    No inpainting, no extrapolation and no monotonicity imposed on COG.
    Diagonal-only error is NA if inverse variance is missing, and is *not*
    suitable as the complete covariance of resampled Legacy coadds.
    """
    edges = np.asarray(edges_pix, dtype=float)
    if edges.ndim != 1 or len(edges) < 2 or edges[0] != 0 or not np.all(np.isfinite(edges)) or not np.all(np.diff(edges) > 0):
        raise ValueError("edges must start at zero and strictly increase with finite radii")
    usable = frame.usable
    signal = np.where(usable, frame.corrected, 0.0)
    ivar = frame.inverse_variance
    variance = None
    if ivar is not None:
        variance = np.zeros_like(frame.image)
        variance[usable] = 1 / ivar[usable]
    pixarea = frame.pixel_scale_arcsec ** 2
    prev = fractional_aperture_weights(frame.image.shape, geometry, edges[0], backend=backend, subpixels=subpixels)
    fvals, fsum, es, ecs, ag, ai, av, inten, mus, flags = ([] for _ in range(10))
    for i, hi in enumerate(edges[1:]):
        curr = fractional_aperture_weights(frame.image.shape, geometry, hi, backend=backend, subpixels=subpixels)
        ann = curr - prev
        if np.min(ann) < -1e-10:
            raise AssertionError("Aperture geometry is not nested")
        ann = np.maximum(ann, 0.0)  # numerical roundoff only
        ann_valid = ann * usable
        curr_valid = curr * usable
        geometric = geometry.area_pix2(hi) - geometry.area_pix2(edges[i])
        imaged = float(np.sum(ann))
        valid_area = float(np.sum(ann_valid))
        f = float(np.sum(ann * signal)) if valid_area > 0 else np.nan
        cumulative = float(np.sum(curr * signal))
        fvals.append(f)
        fsum.append(cumulative)
        ag.append(geometric)
        ai.append(imaged)
        av.append(valid_area)
        intensity = f / (valid_area * pixarea) if valid_area > 0 else np.nan
        inten.append(intensity)
        mus.append(22.5 - 2.5 * np.log10(intensity) if intensity > 0 else np.nan)
        if variance is None:
            es.append(np.nan)
            ecs.append(np.nan)
        else:
            es.append(float(np.sqrt(np.sum(ann_valid ** 2 * variance))))
            ecs.append(float(np.sqrt(np.sum(curr_valid ** 2 * variance))))
        reasons = []
        if valid_area == 0:
            reasons.append("NO_VALID_AREA")
        if imaged < geometric * (1 - 0.01):
            reasons.append("FRAME_TRUNCATION")
        if valid_area < imaged * (1 - 0.01):
            reasons.append("PARTIAL_MASK")
        if valid_area > 0 and intensity <= 0:
            reasons.append("NONPOSITIVE_INTENSITY")
        if variance is None:
            reasons.append("NO_NOISE_MODEL")
        flags.append("|".join(reasons) if reasons else "OK")
        prev = curr
    if not np.allclose(np.cumsum(np.nan_to_num(fvals)), fsum, atol=1e-8, rtol=1e-10):
        raise AssertionError("Raw cumulative flux and disjoint annuli disagree")
    return ProfileResult(
        edges_pix=np.array(edges, copy=True),
        annular_flux_valid_nMgy=np.array(fvals),
        cog_raw_nMgy=np.array(fsum),
        annular_sigma_diagonal_nMgy=np.array(es),
        cog_sigma_diagonal_nMgy=np.array(ecs),
        area_geometric_pix2=np.array(ag),
        area_imaged_pix2=np.array(ai),
        area_valid_pix2=np.array(av),
        intensity_nMgy_arcsec2=np.array(inten),
        mu_ab_mag_arcsec2=np.array(mus),
        flags=tuple(flags), backend=backend, subpixels=subpixels,
    )


def half_flux_radius(result: ProfileResult, *, target_flux_nMgy: float, nonmonotone_tolerance_nMgy: float = 0.0) -> float:
    """Finite-aperture half-flux radius, only for a valid, monotonic COG.

    This is neither intrinsic Sérsic R_e nor a total/asymptotic R_e.
    Returns a semimajor-axis pixel coordinate. The caller explicitly provides
    target total flux and checks completeness/quality independently.
    """
    if not np.isfinite(target_flux_nMgy) or target_flux_nMgy <= 0:
        raise ValueError("target flux must be positive and finite")
    if nonmonotone_tolerance_nMgy < 0:
        raise ValueError("nonmonotone tolerance cannot be negative")
    vals = result.cog_raw_nMgy
    if not np.all(np.isfinite(vals)) or np.any(np.diff(vals) < -nonmonotone_tolerance_nMgy):
        raise ValueError("Raw COG nonmonotonic: cannot infer half-flux without a declared model")
    x = np.concatenate(([result.edges_pix[0]], result.edges_pix[1:]))
    y = np.concatenate(([0.0], vals))
    if 0.5 * target_flux_nMgy > y[-1]:
        raise ValueError("Target half-flux not contained in sampled aperture")
    return float(np.interp(0.5 * target_flux_nMgy, y, x))



def matched_flux_color(flux, covariance=None, *, support_ok=None):
    """Positive-only color from signed paired fluxes; conditional covariance.

    Flux shape (n,2), covariance interleaves the two bands at each radius.
    The caller must establish a common sky support and PSF interpretation.
    No clipping, upper limit or science acceptance is implied.
    """
    F=np.asarray(flux,float)
    if F.ndim!=2 or F.shape[1]!=2 or not np.isfinite(F).all():
        raise ValueError("Expected finite signed paired fluxes")
    n=len(F)
    ok=np.ones(n,bool) if support_ok is None else np.asarray(support_ok,bool)
    if ok.shape!=(n,):raise ValueError("Invalid support gate")
    positive=np.all(F>0,axis=1)
    good=ok&positive
    color=np.full(n,np.nan)
    color[good]=-2.5*np.log10(F[good,0]/F[good,1])
    out=dict(color_ab=color,positive_flux=positive,support_ok=ok,color_defined=good)
    if covariance is not None:
        C=np.asarray(covariance,float)
        if (C.shape!=(2*n,2*n) or not np.isfinite(C).all()
            or not np.allclose(C,C.T,atol=1e-10,rtol=1e-10)
            or np.linalg.eigvalsh((C+C.T)/2)[0]<-1e-9*max(1.,np.max(abs(C)))):
            raise ValueError("Invalid paired flux covariance")
        J=np.zeros((n,2*n));ii=np.flatnonzero(good);a=2.5/np.log(10.)
        J[ii,2*ii]=-a/F[ii,0];J[ii,2*ii+1]=a/F[ii,1]
        V=J@C@J.T
        sd=np.sqrt(np.maximum(np.diag(V),0.));sd[~good]=np.nan
        V[~good,:]=np.nan;V[:,~good]=np.nan
        out.update(color_covariance_mag2=V,color_sigma_mag=sd)
    return out


def measure_common_native_apertures(bands, node, edges, *, subpixels=8,
                                    common_area_rtol=.01):
    """Independent native grids, common angular aperture AND mask footprint.

    bands maps band name to corrected (signed integrated flux/pixel), valid,
    inverse_variance, pixel_to_offsets(x,y), offsets_to_pixel(e,n).
    Callbacks use a single declared local angular chart in arcsec. A pixel is
    valid on its whole native square; intersect these squares in sky space
    by midpoint quadrature, not by resampling intensities. Inputs must be
    cropped with complete aperture plus boundary guard in EVERY band.
    Pixel flux is assumed constant per unit native pixel area inside a pixel.
    Angular areas are corner-quadrilateral approximations. White covariance
    is conditional on masks, calibration, sky, PSF and independent pixels;
    no PSF matching, model infill, exact overlap or calibrated error claim.
    """
    from .geometry import sky_fractional_aperture_weights
    if len(bands)<2 or not np.isfinite(common_area_rtol) or not 0<common_area_rtol<1:
        raise ValueError("Need multiple bands and an explicit area tolerance")
    node=np.asarray(node,float);edges=np.asarray(edges,float)
    prepared={}
    for name,item in bands.items():
        image=np.asarray(item["corrected"],float);valid=np.asarray(item["valid"],bool)
        ivar=np.asarray(item["inverse_variance"],float)
        if image.ndim!=2 or image.shape!=valid.shape or image.shape!=ivar.shape:
            raise ValueError("Native array shape mismatch")
        if not np.isfinite(image[valid]).all() or not np.isfinite(ivar[valid]).all() or np.any(ivar[valid]<=0):
            raise ValueError("Invalid values on retained native support")
        forward=item["pixel_to_offsets"];inverse=item["offsets_to_pixel"]
        yy,xx=np.indices(image.shape,dtype=float)
        e,n=forward(xx,yy)
        design=sky_fractional_aperture_weights(xx,yy,e,n,node,edges,forward,subpixels=(subpixels,))
        ids=design["flat_indices"]
        # Inverse consistency checked on aperture and guard, not just center.
        rx,ry=inverse(e.ravel()[ids],n.ravel()[ids])
        if (not np.isfinite(rx).all() or not np.isfinite(ry).all()
            or np.max(np.hypot(rx-xx.ravel()[ids],ry-yy.ravel()[ids]))>1e-3):
            raise ValueError("Native angular callback roundtrip failed")
        prepared[name]=(image,valid,ivar,forward,inverse,design)
    pa=np.deg2rad(node[3]);q=node[2];radii=edges[1:]
    def radial(e,n):
        a=e-node[0];b=n-node[1]
        return np.hypot(a*np.sin(pa)+b*np.cos(pa),(a*np.cos(pa)-b*np.sin(pa))/q)
    def membership(inverse,valid,e,n):
        x,y=inverse(e,n)
        finite=np.isfinite(x)&np.isfinite(y)
        inside=finite&(x>=-.5)&(x<valid.shape[1]-.5)&(y>=-.5)&(y<valid.shape[0]-.5)
        ok=np.zeros_like(inside)
        ok[inside]=valid[np.floor(y[inside]+.5).astype(int),np.floor(x[inside]+.5).astype(int)]
        return ok
    result={}
    offsets=(np.arange(subpixels)+.5)/subpixels-.5
    for name,(image,valid,ivar,forward,inverse,design) in prepared.items():
        ids=design["flat_indices"];v=valid.ravel()[ids]
        own=design["weights"][str(subpixels)][:,v]
        idx=ids[v];pa_pix=design["pixel_area_arcsec2"][v]
        iy,ix=np.unravel_index(idx,image.shape)
        counts=np.zeros_like(own,dtype=np.int32)
        # Limit temporary coordinate allocations for large apertures.
        for start in range(0,len(idx),32768):
            sl=slice(start,min(start+32768,len(idx)))
            for dy in offsets:
                for dx in offsets:
                    e,n=forward(ix[sl]+dx,iy[sl]+dy)
                    rr=radial(e,n)
                    if not np.isfinite(rr).all():raise ValueError("Invalid sample coordinates")
                    ok=rr<radii[-1]
                    if ok.any():
                        for other,(_,mask,_,_,inv,_) in prepared.items():
                            if other!=name:
                                jj=np.flatnonzero(ok)
                                ok[jj]=membership(inv,mask,e[jj],n[jj])
                    counts[:,sl]+=(rr[None,:]<radii[:,None])&ok[None,:]
        common=counts/(subpixels*subpixels)
        if np.any(common>own+1e-12) or np.any(np.diff(common,axis=0)<0):
            raise ValueError("Common footprint not nested/subset of own support")
        values=image.ravel()[idx];variance=1./ivar.ravel()[idx]
        def measure(W):
            A=np.diff(W,axis=0,prepend=np.zeros((1,W.shape[1])))
            flux=W@values;ring=A@values;area=W@pa_pix;ring_area=A@pa_pix
            C=(W*variance)@W.T;Cr=(A*variance)@A.T
            T=np.tril(np.ones((len(W),len(W))))
            np.testing.assert_allclose(T@ring,flux,atol=1e-9,rtol=1e-10)
            np.testing.assert_allclose(T@ring_area,area,atol=1e-9,rtol=1e-10)
            np.testing.assert_allclose(T@Cr@T.T,C,atol=1e-9,rtol=1e-10)
            return dict(cumulative_flux_nMgy=flux,ring_flux_nMgy=ring,
                        cumulative_area_arcsec2=area,ring_area_arcsec2=ring_area,
                        cumulative_white_covariance_nMgy2=C,ring_white_covariance_nMgy2=Cr)
        result[name]=dict(independent=measure(own),common=measure(common))
    ca=np.array([x["common"]["cumulative_area_arcsec2"] for x in result.values()])
    ra=np.array([x["common"]["ring_area_arcsec2"] for x in result.values()])
    def gate(a):
        return (a.min(axis=0)>0)&(np.ptp(a,axis=0)<=common_area_rtol*a.mean(axis=0))
    return dict(bands=result,geometric_cumulative_area_arcsec2=np.pi*q*radii**2,
                common_cumulative_area_gate=gate(ca),common_ring_area_gate=gate(ra),
                common_area_rtol=common_area_rtol,subpixels=subpixels,
                status="CONDITIONAL_COMMON_SKY_FOOTPRINT_NOT_PSF_MATCHED")
