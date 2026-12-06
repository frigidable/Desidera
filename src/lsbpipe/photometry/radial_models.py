"""Explicit nested-ellipse hypotheses, radial models and signed growth QA.

No geometry optimization or selection is implicit. A model total is an
extrapolation, not a measured integral or an accepted asymptotic flux.
"""
from __future__ import annotations

from dataclasses import dataclass
import math

import numpy as np
from scipy.integrate import quad
from scipy.optimize import brentq
from scipy.special import gammaincinv, gammainc, gammaincc, gammaln

from .uncertainty_budget import _covariance, STATUS


@dataclass(frozen=True)
class EllipseNode:
    east_arcsec: float
    north_arcsec: float
    q: float
    pa_deg: float

    def __post_init__(self):
        for name in ("east_arcsec","north_arcsec","q","pa_deg"):
            value=getattr(self,name)
            if isinstance(value,(bool,np.bool_,str)) or not math.isfinite(float(value)):
                raise ValueError("Finite ellipse parameters required")
            object.__setattr__(self,name,float(value))
        if not 0 < self.q <= 1:
            raise ValueError("Invalid ellipse axis ratio")


@dataclass(frozen=True)
class NestedEllipse:
    """Smoothstep transition; angles explicitly unwrapped, east of north."""
    inner: EllipseNode
    outer: EllipseNode
    transition_start: float
    transition_end: float

    def __post_init__(self):
        if not isinstance(self.inner,EllipseNode) or not isinstance(self.outer,EllipseNode):
            raise ValueError("Explicit inner and outer nodes required")
        lo,hi=float(self.transition_start),float(self.transition_end)
        if not math.isfinite(lo) or not math.isfinite(hi) or not 0 <= lo < hi:
            raise ValueError("Invalid transition radii")
        object.__setattr__(self,"transition_start",lo)
        object.__setattr__(self,"transition_end",hi)
        # A conservative sufficient bound: the outward normal speed of
        # a homothetic ellipse is >= q. Subtract maximal center, shape
        # and rotation speeds. No sampled-only non-crossing guarantee.
        a,b=self.inner,self.outer
        dcenter=math.hypot(b.east_arcsec-a.east_arcsec,b.north_arcsec-a.north_arcsec)
        dq=abs(b.q-a.q)
        dpa=abs(math.radians(b.pa_deg-a.pa_deg))
        bound=1.5/(hi-lo)*(dcenter+hi*(dq+dpa))
        if min(a.q,b.q)<=bound:
            raise ValueError("Cannot certify nested contours with conservative derivative bound")

    def at(self,a):
        a=np.asarray(a,dtype=float)
        if not np.isfinite(a).all() or np.any(a<0):
            raise ValueError("Invalid radius")
        z=np.clip((a-self.transition_start)/(self.transition_end-self.transition_start),0,1)
        t=z*z*(3-2*z)
        i,o=self.inner,self.outer
        return tuple(v+t*(w-v) for v,w in zip(
            (i.east_arcsec,i.north_arcsec,i.q,np.deg2rad(i.pa_deg)),
            (o.east_arcsec,o.north_arcsec,o.q,np.deg2rad(o.pa_deg))))

    def area(self,a):
        return np.pi*np.asarray(a,dtype=float)**2*self.at(a)[2]

    def radius(self,east,north):
        """Implicit pixel-center radius on a caller-validated tangent plane."""
        e,n=map(lambda v:np.asarray(v,dtype=float),(east,north))
        if e.shape!=n.shape or not np.isfinite(e).all() or not np.isfinite(n).all():
            raise ValueError("Invalid tangent-plane coordinates")
        def rho(a):
            x,y,q,pa=self.at(a)
            dx,dy=e-x,n-y
            return np.hypot(dx*np.sin(pa)+dy*np.cos(pa),
                            (dx*np.cos(pa)-dy*np.sin(pa))/q)
        low=np.zeros_like(e)
        high=np.maximum(self.transition_end,rho(np.full_like(e,self.transition_end)))+1
        for _ in range(52):
            mid=(low+high)/2
            outside=rho(mid)>mid
            low=np.where(outside,mid,low)
            high=np.where(outside,high,mid)
        return (low+high)/2


def sersic_intensity(radius, central_intensity, scale_radius, index):
    """Central-intensity convention; scale radius need not be true half-light."""
    r=np.asarray(radius,dtype=float)
    i0,re,n=map(float,(central_intensity,scale_radius,index))
    if not np.isfinite(r).all() or np.any(r<0) or not all(math.isfinite(v) and v>0 for v in (i0,re,n)):
        raise ValueError("Invalid positive Sersic parameters")
    return i0*np.exp(-gammaincinv(2*n,.5)*(r/re)**(1/n))


def sersic_model_total(geometry, central_intensity, scale_radius, index, *, aperture_radius=None):
    """Model-only integration using d(pi q(a) a^2)/da and analytic outer tail.

    central_intensity is per square arcsec, all radii in arcsec. The result
    assumes the entire untruncated model, including unobserved regions.
    """
    if not isinstance(geometry,NestedEllipse):
        raise ValueError("Explicit nested geometry required")
    i0,re,n=map(float,(central_intensity,scale_radius,index))
    sersic_intensity([0],i0,re,n)
    bn=gammaincinv(2*n,.5)
    lo,hi=geometry.transition_start,geometry.transition_end
    qi,qo=geometry.inner.q,geometry.outer.q
    norm=2*np.pi*i0*n*re**2*np.exp(gammaln(2*n)-2*n*np.log(bn))
    if not np.isfinite(norm) or norm<=0:
        raise ValueError("Nonfinite model total")
    def primitive(a):
        return norm*gammainc(2*n,bn*(a/re)**(1/n))
    def integrand(a):
        z=(a-lo)/(hi-lo)
        q=qi+(qo-qi)*z*z*(3-2*z)
        dq=(qo-qi)*6*z*(1-z)/(hi-lo)
        return float(sersic_intensity(a,i0,re,n)*np.pi*(2*a*q+a*a*dq))
    mid=quad(integrand,lo,hi,epsabs=norm*1e-10,epsrel=1e-9)[0]
    total=qi*primitive(lo)+mid+qo*(norm-primitive(hi))
    def enclosed(a):
        if a<=lo:
            return qi*primitive(a)
        if a<hi:
            return qi*primitive(lo)+quad(integrand,lo,a,epsabs=norm*1e-10,epsrel=1e-9)[0]
        return qi*primitive(lo)+mid+qo*(primitive(a)-primitive(hi))
    upper=max(hi,re)
    for _ in range(100):
        if enclosed(upper)>=total/2:
            break
        upper*=2
    else:
        raise ValueError("Cannot bracket model half-light radius")
    half=brentq(lambda a:enclosed(a)-total/2,0.,upper)
    result={"status":STATUS,"kind":"UNTRUNCATED_MODEL_EXTRAPOLATION",
            "model_total":float(total),"model_half_light_arcsec":float(half),
            "profile_scale_arcsec":re}
    if aperture_radius is not None:
        a=float(aperture_radius)
        if not np.isfinite(a) or a<0:
            raise ValueError("Finite nonnegative aperture radius required")
        # Evaluate the outer tail directly, avoiding loss of precision
        # when the enclosed flux is close to the model total.
        def tail_const(radius):
            return norm*gammaincc(2*n,bn*(radius/re)**(1/n))
        if a>=hi:
            tail=qo*tail_const(a)
        elif a>=lo:
            tail=quad(integrand,a,hi,epsabs=norm*1e-10,epsrel=1e-9)[0]+qo*tail_const(hi)
        else:
            tail=qi*(primitive(lo)-primitive(a))+mid+qo*tail_const(hi)
        result.update({"aperture_radius_arcsec":a,
                       "intrinsic_enclosed_flux":float(enclosed(a)),
                       "intrinsic_outer_tail":float(tail)})
    return result


def signed_curve_of_growth(ring_flux, covariance, eligible):
    """Signed observed annulus sums; never fill holes or enforce monotonicity."""
    f=np.asarray(ring_flux,dtype=float)
    ok=np.asarray(eligible)
    if f.ndim!=1 or not f.size or not np.isfinite(f).all() or ok.shape!=f.shape or ok.dtype.kind!="b":
        raise ValueError("Invalid signed flux/coverage arrays")
    c=_covariance(covariance,len(f))
    l=np.tril(np.ones((len(f),len(f))))
    cc=l@c@l.T
    return {"status":STATUS,"kind":"OBSERVED_VALID_PIXEL_FLUX",
            "flux":np.cumsum(f),"covariance":cc,
            "eligible":np.logical_and.accumulate(ok)}


def conditional_plateau(ring_flux,covariance,eligible,*,inner_count,outer_count,
                        fractional_tolerance,normal_multiplier):
    """Conservative conditional check of equivalence to negligible growth.

    Not an asymptotic total or a calibrated confidence statement. Both
    the tolerance and multiplier must be predeclared; the reference is the
    observed signed inner flux, not an inferred total.
    """
    g=signed_curve_of_growth(ring_flux,covariance,eligible)
    f=g["flux"]; c=g["covariance"]
    i,j=inner_count-1,outer_count-1
    tol,z=float(fractional_tolerance),float(normal_multiplier)
    if not 0<=i<j<len(f) or not 0<tol<1 or not math.isfinite(z) or z<=0 or f[i]<=0:
        raise ValueError("Invalid plateau interval, tolerance or reference flux")
    delta=f[j]-f[i]
    # Test both sides of the equivalence interval including covariance of
    # the random reference flux: +/- delta - tol*Finner <= 0.
    upper_sigma=np.sqrt(max(0.,c[j,j]+(1+tol)**2*c[i,i]-2*(1+tol)*c[i,j]))
    lower_sigma=np.sqrt(max(0.,c[j,j]+(1-tol)**2*c[i,i]-2*(1-tol)*c[i,j]))
    upper=delta-tol*f[i]+z*upper_sigma
    lower=-delta-tol*f[i]+z*lower_sigma
    return {"status":STATUS,"delta_flux":float(delta),"tolerance_flux":float(tol*f[i]),
            "eligible":bool(g["eligible"][j]),"conditional_equivalent":bool(g["eligible"][j] and upper<=0 and lower<=0),
            "adoptable":False}


def observed_native_apertures(radius, support, images, ivars, edges, *,
                              pixel_area_arcsec2, band_order, grid_id):
    """TOTAL-10a signed pixel-center measurements on a reviewed common grid.

    This is not fractional-aperture quadrature or cross-grid photometry.
    Radius and edges are in arcsec; images in nMgy/pixel; IVAR in inverse
    squared nMgy/pixel. The same Boolean support applies to all bands.
    The caller must verify WCS, common grid, masks, calibration and complete
    aperture geometry; grid_id is a provenance label, not a WCS check.
    A boundary-pixel intersection veto is an additional crop check.
    Area uses the explicit constant native pixel area approximation.

    Only retained pixels contribute. Empty observed rings retain zero sums
    and zero formal variance with zero coverage, not inferred zero light.
    Independent-pixel white variance only; no cross-band, sky, PSF, model
    correction, or missing-light uncertainty is estimated here.
    """
    from collections.abc import Mapping
    from hashlib import sha256

    rad, e = np.asarray(radius, float), np.asarray(edges, float)
    keep = np.asarray(support)
    area = float(pixel_area_arcsec2)
    bands = tuple(band_order)
    if (not bands or any(not isinstance(b, str) or not b for b in bands)
            or len(set(bands)) != len(bands)
            or not isinstance(grid_id, str) or not grid_id.strip()
            or not isinstance(images, Mapping) or not isinstance(ivars, Mapping)
            or set(images) != set(bands) or set(ivars) != set(bands)):
        raise ValueError("Explicit band mappings and grid identity required")
    if (rad.ndim != 2 or min(rad.shape) < 3 or keep.shape != rad.shape
            or keep.dtype.kind != "b" or not np.isfinite(rad).all()
            or np.any(rad < 0) or not np.isfinite(area) or area <= 0
            or e.ndim != 1 or len(e) < 2 or not np.isfinite(e).all()
            or e[0] != 0 or np.any(np.diff(e) <= 0)):
        raise ValueError("Invalid observed aperture geometry or Boolean support")
    geom = rad < e[-1]
    if np.any(keep & ~geom):
        raise ValueError("Observed aperture support extends past reference")
    if np.any(geom[0]) or np.any(geom[-1]) or np.any(geom[:,0]) or np.any(geom[:,-1]):
        raise ValueError("Geometric aperture touches crop boundary")
    ring = np.searchsorted(e,rad,side="right")-1
    k = len(e)-1
    n = np.bincount(ring[keep],minlength=k)
    ng = np.bincount(ring[geom],minlength=k)
    if np.any(ng <= 0) or len(n) != k or np.any(n > ng):
        raise ValueError("Invalid aperture ring census")
    sums, var = [], []
    for b in bands:
        v, iv = np.asarray(images[b]), np.asarray(ivars[b])
        if (v.shape != rad.shape or iv.shape != rad.shape
                or v.dtype.kind not in "fiu" or iv.dtype.kind not in "fiu"
                or not np.isfinite(v[keep]).all() or not np.isfinite(iv[keep]).all()
                or np.any(iv[keep] <= 0)):
            raise ValueError("Invalid retained aperture pixels")
        # Preserve native input dtype for 1/IVAR, as in frozen TOTAL-10a.
        sums.append(np.bincount(ring[keep],weights=v[keep],minlength=k))
        var.append(np.bincount(ring[keep],weights=1./iv[keep],minlength=k))
    flux, variance = np.array(sums).T, np.array(var).T
    cv = np.cumsum(variance,axis=0)
    cumulative = np.cumsum(flux,axis=0)
    if (not np.isfinite(cumulative).all() or not np.isfinite(cv).all()
            or np.any(variance[n>0] <= 0)):
        raise ValueError("Invalid accumulated aperture statistics")

    def digest(a, dtype):
        a = np.ascontiguousarray(a,dtype=dtype)
        h = sha256(str(a.shape).encode("ascii")+b":")
        h.update(memoryview(a).cast("B"))
        return h.hexdigest()

    return dict(status=STATUS, science_adopted=False, covariance_calibrated=False,
                kind="OBSERVED_PIXEL_CENTER_ONLY", band_order=bands, grid_id=grid_id,
                edges_arcsec=e.copy(), pixel_area_arcsec2=area,
                support_sha256=digest(keep,np.uint8), radius_sha256=digest(rad,"<f8"),
                ring_counts=n,geometric_ring_counts=ng,ring_observed_area_arcsec2=n*area,
                ring_coverage=n/ng,cumulative_counts=np.cumsum(n),
                cumulative_coverage=np.cumsum(n)/np.cumsum(ng),
                raw_ring_flux_nMgy=flux,raw_cumulative_flux_nMgy=cumulative,
                formal_ring_variance_nMgy2=variance,formal_cumulative_variance_nMgy2=cv,
                formal_cumulative_covariance_nMgy2={
                    b:np.minimum.outer(cv[:,j],cv[:,j]) for j,b in enumerate(bands)})


def conditional_mask_restoration(geometry, keep, original_use, corrected, model, *,
                                 edges_arcsec, band_order, grid_id, bin_width_arcsec,
                                 minimum_donors, minimum_coverage, minimum_octants):
    """Fixed-geometry TOTAL-10c conditional integrated light alternatives.

    Geometry maps geom, ring, bins, octant, reflection must be caller-reviewed
    on the same native grid. Reflection contains flattened native indices
    (or -1 for no match). Donor bins/octants and reflection geometry are
    supplied, not independently established by this function. Images are
    ordered (y,x,band), in signed nMgy/pixel. Exactly two bands are required
    for the paired color diagnostic. No infill of input images, no IVAR
    assignment, no uncertainty calibration, and no scientific adoption.
    """
    from collections.abc import Mapping

    if not isinstance(geometry,Mapping):
        raise ValueError("Explicit restoration geometry required")
    geom,ring,bins,octant,ref = (np.asarray(geometry[key]) for key in
                                    ("geom","ring","bins","octant","reflection"))
    keep,original = np.asarray(keep),np.asarray(original_use)
    corrected,model = np.asarray(corrected),np.asarray(model)
    edges = np.asarray(edges_arcsec,float)
    bands = tuple(band_order)
    if (len(bands)!=2 or any(not isinstance(b,str) or not b for b in bands)
            or len(set(bands))!=2 or not isinstance(grid_id,str) or not grid_id.strip()
            or edges.ndim!=1 or len(edges)<2 or not np.isfinite(edges).all()
            or edges[0]!=0 or np.any(np.diff(edges)<=0)
            or not np.isfinite(bin_width_arcsec) or bin_width_arcsec<=0
            or type(minimum_donors) is not int or minimum_donors<1
            or not np.isfinite(minimum_coverage) or not 0<minimum_coverage<=1
            or type(minimum_octants) is not int or not 1<=minimum_octants<=8):
        raise ValueError("Invalid explicit restoration settings")
    if (geom.ndim!=2 or min(geom.shape)<3 or geom.dtype.kind!="b" or not geom.any()
            or any(a.shape!=geom.shape for a in (ring,bins,octant,ref,keep,original))
            or keep.dtype.kind!="b" or original.dtype.kind!="b"
            or any(a.dtype.kind!="i" for a in (ring,bins,octant,ref))
            or corrected.shape!=geom.shape+(2,) or model.shape!=corrected.shape
            or corrected.dtype.kind not in "fiu" or model.dtype.kind not in "fiu"
            or np.any(keep&~original) or np.any(original&~geom)
            or not np.isfinite(corrected[keep]).all() or not np.isfinite(model[geom]).all()):
        raise ValueError("Invalid restoration support or signed inputs")
    if np.any(geom[0]) or np.any(geom[-1]) or np.any(geom[:,0]) or np.any(geom[:,-1]):
        raise ValueError("Restoration aperture touches crop boundary")
    k = len(edges)-1
    if (np.any(ring[geom]<0) or np.any(ring[geom]>=k)
            or np.any(bins[geom]<0) or np.any(bins[geom]>=geom.size)
            or np.any(octant[geom]<0) or np.any(octant[geom]>=8)
            or np.any(ref[geom]<-1) or np.any(ref[geom]>=geom.size)):
        raise ValueError("Invalid restoration map indices")
    mapped = geom&(ref>=0)
    if not geom.ravel()[ref[mapped]].all():
        raise ValueError("Reflection outside geometric aperture")

    def sums(values,mask):
        return np.column_stack([np.bincount(ring[mask],weights=values[...,j][mask],
                                             minlength=k) for j in range(2)])

    def census(mask):
        return np.bincount(ring[mask],minlength=k)

    missing,invalid,catalogue = geom&~keep,geom&~original,original&~keep
    observed = sums(corrected,keep)
    np.testing.assert_array_equal(census(keep)+census(invalid)+census(catalogue),census(geom))
    nb = int(bins[geom].max())+1
    n_geom = np.bincount(bins[geom],minlength=nb)
    n_donor = np.bincount(bins[keep],minlength=nb)
    oc = np.bincount(8*bins[keep]+octant[keep],minlength=8*nb).reshape(nb,8)
    coverage = np.divide(n_donor,n_geom,out=np.zeros(nb),where=n_geom>0)
    good = ((n_donor>=minimum_donors)&(coverage>=minimum_coverage)
            &((oc>0).sum(axis=1)>=minimum_octants))
    means = np.column_stack([np.divide(
        np.bincount(bins[keep],weights=corrected[...,j][keep],minlength=nb),
        n_donor,out=np.zeros(nb),where=n_donor>0) for j in range(2)])
    iso = np.zeros_like(keep)
    iso[missing] = good[bins[missing]]
    ip = np.zeros(geom.shape+(2,),dtype=float)
    ip[iso] = means[bins[iso]]
    sym = np.zeros_like(keep)
    eligible = missing&(ref>=0)
    sym[eligible] = keep.ravel()[ref[eligible]]
    sp = np.zeros_like(ip)
    sp[sym] = corrected.reshape(-1,2)[ref[sym]]
    result = {}
    for name,donor,values in (("model",np.zeros_like(keep),np.zeros_like(ip)),
                              ("isophote_then_model",iso,ip),("symmetry_then_model",sym,sp)):
        fallback = missing&~donor
        nf,nd = census(fallback),census(donor)
        np.testing.assert_array_equal(nf+nd,census(missing))
        filled_data,filled_model = sums(values,donor),sums(model,fallback)
        filled = filled_data+filled_model
        restored = observed+filled
        cum = np.cumsum(restored,axis=0)
        if not np.isfinite(cum).all() or not np.isfinite(filled).all():
            raise ValueError("Nonfinite restored light")
        frac = np.divide(np.cumsum(filled,axis=0),cum,out=np.zeros_like(cum),where=cum!=0)
        fractions = [[float(frac[i,j]) if cum[i,j]!=0 else None for j in range(2)] for i in range(k)]
        mags = [[float(22.5-2.5*np.log10(x)) if x>0 else None for x in v] for v in cum]
        colors = [float(-2.5*np.log10(v[0]/v[1])) if np.all(v>0) else None for v in cum]
        pure = np.cumsum(observed+filled_data,axis=0)
        pure_values = [[float(x) for x in pure[i]] if np.sum(nf[:i+1])==0 else None for i in range(k)]
        categories = {}
        for label,mask in (("original_excluded",invalid),("catalogue_excluded",catalogue)):
            categories[label] = dict(donor_ring_counts=census(mask&donor),
                model_ring_counts=census(mask&fallback),
                donor_ring_flux_nMgy=sums(values,mask&donor),
                model_ring_flux_nMgy=sums(model,mask&fallback))
        np.testing.assert_allclose(sum(np.asarray(v["donor_ring_flux_nMgy"])+
                        v["model_ring_flux_nMgy"] for v in categories.values()),filled,atol=1e-9,rtol=1e-10)
        result[name] = dict(observed_ring_flux_nMgy=observed,donor_ring_counts=nd,model_ring_counts=nf,
            donor_ring_flux_nMgy=filled_data,model_ring_flux_nMgy=filled_model,
            restored_ring_flux_nMgy=restored,restored_cumulative_flux_nMgy=cum,
            restored_cumulative_AB=mags,restored_cumulative_color_gr=colors,
            signed_restored_light_fraction=fractions,pure_donor_cumulative_flux_nMgy=pure_values,
            pure_donor_complete=bool(not fallback.any()),missing_categories=categories)
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                masked_flux_reconstructed=False,kind="CONDITIONAL_INTEGRATED_LIGHT_ALTERNATIVES",
                band_order=bands,grid_id=grid_id,edges_arcsec=edges.copy(),
                minimum_donors=minimum_donors,minimum_coverage=minimum_coverage,
                minimum_octants=minimum_octants,
                geometric_ring_counts=census(geom),observed_ring_counts=census(keep),
                original_excluded_ring_counts=census(invalid),catalogue_excluded_ring_counts=census(catalogue),
                model_full_ring_flux_nMgy=sums(model,geom),
                isophote_diagnostics=dict(bin_width_arcsec=bin_width_arcsec,
                    geometric_count=n_geom,donor_count=n_donor,donor_octant_count=(oc>0).sum(axis=1),
                    coverage=coverage,passed=good,donor_mean_nMgy_pix=means),
                methods=result)


def native_restoration_geometry(radius, east, north, node, edges_arcsec, *,
                                pixel_area_arcsec2, bin_width_arcsec,
                                reflection_max_pixel_fraction, grid_id):
    """Fixed reference aperture and model-specific donor geometry (TOTAL-10c).

    Radius defines the reference aperture, while node defines the constant
    elliptical donor isophotes and reflection center. They need not describe
    the same ellipse. East/north are pixel-center coordinates in a common
    reviewed tangent plane (arcsec). The caller establishes the WCS identity
    and complete aperture footprint; the grid label is not a WCS proof.

    Reflection candidates are nearest pixel centers within the reference
    aperture, subject to the supplied distance threshold times sqrt(area).
    This is not interpolation, a one-to-one assignment, or a guarantee of
    valid observed donors. Mask eligibility is evaluated separately.
    """
    from scipy.spatial import cKDTree

    rad,e,n = (np.asarray(a,float) for a in (radius,east,north))
    edges = np.asarray(edges_arcsec,float)
    if not isinstance(node,EllipseNode):
        raise ValueError("Explicit constant EllipseNode required")
    area,width,fraction = map(float,(pixel_area_arcsec2,bin_width_arcsec,
                                   reflection_max_pixel_fraction))
    if (rad.ndim!=2 or min(rad.shape)<3 or e.shape!=rad.shape or n.shape!=rad.shape
            or not all(np.isfinite(a).all() for a in (rad,e,n))
            or np.any(rad<0) or edges.ndim!=1 or len(edges)<2
            or not np.isfinite(edges).all() or edges[0]!=0 or np.any(np.diff(edges)<=0)
            or not all(math.isfinite(a) and a>0 for a in (area,width,fraction))
            or not isinstance(grid_id,str) or not grid_id.strip()):
        raise ValueError("Invalid native restoration geometry or settings")
    geom = rad<edges[-1]
    if (not geom.any() or np.any(geom[0]) or np.any(geom[-1])
            or np.any(geom[:,0]) or np.any(geom[:,-1])):
        raise ValueError("Restoration aperture touches crop boundary or is empty")
    x,y = e-node.east_arcsec,n-node.north_arcsec
    p = np.deg2rad(node.pa_deg)
    major = x*np.sin(p)+y*np.cos(p)
    minor = (x*np.cos(p)-y*np.sin(p))/node.q
    donor_radius = np.hypot(major,minor)
    phi = np.mod(np.arctan2(y,x),2*np.pi)
    octant = np.minimum(7,np.floor(phi/(np.pi/4.)).astype(int))
    ix = np.flatnonzero(geom)
    xy = np.column_stack((e.ravel()[ix],n.ravel()[ix]))
    if len(np.unique(xy,axis=0))!=len(xy):
        raise ValueError("Duplicate geometric pixel-center coordinates")
    center = np.array([node.east_arcsec,node.north_arcsec])
    threshold = fraction*np.sqrt(area)
    if not math.isfinite(threshold):
        raise ValueError("Invalid reflection threshold")
    dist,nearest = cKDTree(xy).query(2*center-xy,k=1)
    reflection = np.full(rad.size,-1,int)
    ok = dist<=threshold
    reflection[ix[ok]] = ix[nearest[ok]]
    bin_float = np.floor(donor_radius/width)
    if (not np.isfinite(bin_float).all()
            or np.any(bin_float>=np.iinfo(np.intp).max)
            or np.any(bin_float[geom]>=geom.size)):
        raise ValueError("Unrepresentable donor bin census")
    bins = bin_float.astype(int)
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                grid_id=grid_id,edges_arcsec=edges.copy(),pixel_area_arcsec2=area,
                bin_width_arcsec=width,reflection_max_pixel_fraction=fraction,
                geom=geom,ring=np.searchsorted(edges,rad,side="right")-1,
                bins=bins,octant=octant,reflection=reflection.reshape(rad.shape))


def native_restoration_weights(geometry, keep, method, *, edges_arcsec, grid_id,
                               minimum_donors, minimum_coverage, minimum_octants):
    """Fixed-assignment cumulative observed weights and model fallback (TOTAL-10e).

    Columns of L are retained native pixels in flattened C order. A donor
    outside a smaller aperture may contribute inside it; repeated use adds
    to the same column, not independent samples. F contains cumulative
    Boolean masks of pixels requiring a model contribution. Geometry and
    donor gates must be identical to conditional_mask_restoration. No
    covariance, fitted model derivative or independent accuracy is implied.
    """
    from collections.abc import Mapping

    if not isinstance(geometry,Mapping):
        raise ValueError("Explicit restoration geometry required")
    geom,ring,bins,octant,ref = (np.asarray(geometry[key]) for key in
                                ("geom","ring","bins","octant","reflection"))
    keep = np.asarray(keep)
    edges = np.asarray(edges_arcsec,float)
    if (method not in ("model","isophote_then_model","symmetry_then_model")
            or not isinstance(grid_id,str) or not grid_id.strip()
            or edges.ndim!=1 or len(edges)<2 or not np.isfinite(edges).all()
            or edges[0]!=0 or np.any(np.diff(edges)<=0)
            or type(minimum_donors) is not int or minimum_donors<1
            or not np.isfinite(minimum_coverage) or not 0<minimum_coverage<=1
            or type(minimum_octants) is not int or not 1<=minimum_octants<=8):
        raise ValueError("Invalid restoration weight settings")
    if ("grid_id" in geometry and geometry["grid_id"]!=grid_id
            or "edges_arcsec" in geometry and not np.array_equal(geometry["edges_arcsec"],edges)):
        raise ValueError("Restoration geometry metadata mismatch")
    if (geom.ndim!=2 or min(geom.shape)<3 or geom.dtype.kind!="b" or not geom.any()
            or any(a.shape!=geom.shape for a in (ring,bins,octant,ref,keep))
            or keep.dtype.kind!="b" or np.any(keep&~geom)
            or any(a.dtype.kind!="i" for a in (ring,bins,octant,ref))):
        raise ValueError("Invalid Boolean retained support or geometry")
    if np.any(geom[0]) or np.any(geom[-1]) or np.any(geom[:,0]) or np.any(geom[:,-1]):
        raise ValueError("Restoration aperture touches crop boundary")
    k = len(edges)-1
    if (np.any(ring[geom]<0) or np.any(ring[geom]>=k)
            or np.any(bins[geom]<0) or np.any(bins[geom]>=geom.size)
            or np.any(octant[geom]<0) or np.any(octant[geom]>=8)
            or np.any(ref[geom]<-1) or np.any(ref[geom]>=geom.size)):
        raise ValueError("Invalid restoration map indices")
    mapped = geom&(ref>=0)
    if not geom.ravel()[ref[mapped]].all():
        raise ValueError("Reflection outside geometric aperture")
    missing = geom&~keep
    nb = int(bins[geom].max())+1
    ng = np.bincount(bins[geom],minlength=nb)
    nd = np.bincount(bins[keep],minlength=nb)
    oc = np.bincount(8*bins[keep]+octant[keep],minlength=8*nb).reshape(nb,8)
    coverage = np.divide(nd,ng,out=np.zeros(nb),where=ng>0)
    good = ((nd>=minimum_donors)&(coverage>=minimum_coverage)
            &((oc>0).sum(axis=1)>=minimum_octants))
    donor = np.zeros_like(keep)
    if method=="isophote_then_model":
        donor[missing] = good[bins[missing]]
    elif method=="symmetry_then_model":
        eligible = missing&(ref>=0)
        donor[eligible] = keep.ravel()[ref[eligible]]
    fallback = missing&~donor
    ids = np.flatnonzero(keep)
    lookup = np.full(keep.size,-1,int)
    lookup[ids] = np.arange(len(ids))
    L,F = [],[]
    for i in range(k):
        m = donor&(ring<=i)
        w = (ring[keep]<=i).astype(float)
        if method=="isophote_then_model":
            n = np.bincount(bins[m],minlength=nb)
            w += np.divide(n,nd,out=np.zeros(nb),where=nd>0)[bins[keep]]
        elif method=="symmetry_then_model":
            take = lookup[ref[m]]
            if np.any(take<0):
                raise ValueError("Reflection donor outside support")
            w += np.bincount(take,minlength=len(ids))
        ff = fallback&(ring<=i)
        np.testing.assert_allclose(w.sum()+ff.sum(),(geom&(ring<=i)).sum(),rtol=0,atol=1e-8)
        L.append(w)
        F.append(ff)
    L = np.asarray(L)
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                masked_flux_reconstructed=False,grid_id=grid_id,edges_arcsec=edges.copy(),
                method=method,minimum_donors=minimum_donors,minimum_coverage=minimum_coverage,
                minimum_octants=minimum_octants,retained_flat_indices=ids,
                observed_weights=L,fallback_masks=F,
                donor_weight_sum=L.sum(axis=1),donor_weight_squared_sum=np.sum(L**2,axis=1),
                donor_mask=donor,model_fallback_mask=fallback)


def recovery_truth_metrics(estimate, truth, reference, *, band_order):
    """Signed errors for a fixed held-out region (TOTAL-10d).

    Arrays are aligned ring fluxes in nMgy, not magnitudes. Normalize
    by an explicit positive reference aperture flux per band, never by
    the possibly zero/negative hidden signal. This metric does not certify
    that truth was independent of training or that a method is accurate.
    """
    est,true,ref = (np.asarray(v,float) for v in (estimate,truth,reference))
    bands = tuple(band_order)
    if (not bands or any(not isinstance(b,str) or not b for b in bands)
            or len(set(bands))!=len(bands) or est.ndim!=2
            or not est.shape[0] or est.shape[1]!=len(bands)
            or true.shape!=est.shape or ref.shape!=(len(bands),)
            or not all(np.isfinite(v).all() for v in (est,true,ref))
            or np.any(ref<=0)):
        raise ValueError("Finite aligned fluxes and positive reference required")
    delta = est-true
    total = delta.sum(axis=0)
    absolute = np.abs(delta).sum(axis=0)
    relative = total/ref
    if not all(np.isfinite(v).all() for v in (delta,total,absolute,relative)):
        raise ValueError("Nonfinite recovery metric")
    return dict(status=STATUS,science_adopted=False,band_order=bands,
                independent_validation=False,signed_ring_error_nMgy=delta,
                signed_total_error_nMgy=total,absolute_ring_error_sum_nMgy=absolute,
                relative_error_to_reference_aperture=relative)


def native_sersic_log_derivatives(radius, radial_nodes, parameters, kernels, *,
                                  band_order, grid_id, log_step):
    """Fixed native PSF-convolved diffuse model and two log-parameter steps.

    Radius and interpolation nodes are in arcsec; parameters are central
    intensity in nMgy/pixel, Re in arcsec, and index n, ordered by band.
    Kernels are caller-reviewed, normalized odd-sized pixel-integrated PSFs
    on the same native grid. Render on the full supplied crop, with the
    frozen zero-padded same-mode convolution. Adequate crop padding,
    geometry, PSF and WCS provenance remain caller responsibilities.

    Derivative rows are with respect to log(I0), log(Re), log(n); compare
    integrated fallback derivatives at log_step and log_step/2 in
    native_restored_aperture_operands. No refit or geometry derivatives.
    """
    from collections.abc import Mapping
    from scipy.signal import fftconvolve

    r,x,p = (np.asarray(v,float) for v in (radius,radial_nodes,parameters))
    bands = tuple(band_order)
    if (not bands or any(not isinstance(b,str) or not b for b in bands)
            or len(set(bands))!=len(bands) or not isinstance(grid_id,str)
            or not grid_id.strip() or not isinstance(kernels,Mapping)
            or set(kernels)!=set(bands)):
        raise ValueError("Explicit band order, kernels and grid identity required")
    if (r.ndim!=2 or min(r.shape)<3 or not np.isfinite(r).all() or np.any(r<0)
            or x.ndim!=1 or len(x)<2 or not np.isfinite(x).all()
            or x[0]!=0 or np.any(np.diff(x)<=0) or x[-1]<r.max()
            or p.shape!=(len(bands),3) or not np.isfinite(p).all() or np.any(p<=0)
            or not np.isfinite(log_step) or not 1e-8<=log_step<=.01):
        raise ValueError("Invalid native radius, interpolation nodes, parameters or step")
    model,derivatives,half = {},{},{}
    for j,b in enumerate(bands):
        k = np.asarray(kernels[b])
        if (k.ndim!=2 or min(k.shape)<1 or any(n%2!=1 for n in k.shape)
                or k.dtype.kind not in "fiu" or not np.isfinite(k).all()
                or np.any(k<0) or not np.isclose(k.sum(),1.,rtol=1e-8,atol=1e-10)):
            raise ValueError("Invalid normalized native PSF kernel")
        z = np.log(p[j])

        def render(logp):
            return fftconvolve(np.interp(r,x,sersic_intensity(x,*np.exp(logp))),k,mode="same")

        model[b] = render(z)
        for step,destination in ((log_step,derivatives),(log_step/2,half)):
            dp = []
            for i in range(3):
                delta = np.zeros(3)
                delta[i] = step
                dp.append((render(z+delta)-render(z-delta))/(2*step))
            destination[b] = np.asarray(dp)
        if not all(np.isfinite(v[b]).all() for v in (model,derivatives,half)):
            raise ValueError("Nonfinite native diffuse model or derivative")
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                band_order=bands,grid_id=grid_id,parameter_order=("log_I0","log_Re","log_n"),
                log_step=float(log_step),half_log_step=float(log_step/2),
                model_nMgy_pix=model,derivatives=derivatives,half_step_derivatives=half)

def fit_conditional_growth_curve_gls(flux, covariance, response, *,
                                     radii_arcsec, band_order, grid_id,
                                     axis_ratio, pixel_area_arcsec2,
                                     limit_arcsec, outer_re_arcsec, initial,
                                     alternate_re_arcsec):
    """Fixed two-band TOTAL-10f signed-flux GLS with native aperture responses.

    Rows of flux are increasing cumulative apertures, covariance interleaves
    bands within each aperture. Each response is (nodes in arcsec, cumulative
    pixel-sum operator for the full geometric aperture on the native PSF).
    Initial rows are (intrinsic total nMgy, Re arcsec, n). The optional outer
    exponential has fixed Re and nonnegative independent band amplitudes.
    Axis ratio and pixel area normalize intrinsic totals; the caller checks
    model geometry, PSF, common WCS, response and covariance lineage.

    Preserve the frozen numerical policy: total/Re/n bounds
    [.01,5,.35] to [1e5,120,4], outer amplitude 0..1000 nMgy,
    two starts, outer fractions 0/.20, log parameters, 500 evaluations,
    convergence tolerance 1e-10, boundary margin 1e-5, local scaled Jacobian
    condition <1e6. Alternate start uses supplied Re and n=1.
    This is a diagnostic extrapolation, not a measured total, independent
    model detection or calibrated uncertainty. No refit of sky.
    """
    from scipy.linalg import cholesky,solve_triangular
    from scipy.optimize import least_squares

    flux=np.asarray(flux,float);C=np.asarray(covariance,float)
    radii=np.asarray(radii_arcsec,float)
    bands=tuple(band_order)
    q,area,limit,outer_re=float(axis_ratio),float(pixel_area_arcsec2),float(limit_arcsec),outer_re_arcsec
    if outer_re is not None:
        outer_re=float(outer_re)
    initial=np.asarray(initial,float)
    alternate_re=np.asarray(alternate_re_arcsec,float)
    if (len(bands)!=2 or any(not isinstance(b,str) or not b for b in bands)
            or len(set(bands))!=2 or not isinstance(grid_id,str) or not grid_id.strip()
            or radii.ndim!=1 or not radii.size or not np.isfinite(radii).all()
            or radii[0]<=0 or np.any(np.diff(radii)<=0) or limit not in radii
            or not np.isfinite(q) or not 0<q<=1 or not np.isfinite(area) or area<=0
            or (outer_re is not None and (not np.isfinite(outer_re) or outer_re<=0))
            or flux.shape!=(len(radii),2) or C.shape!=(2*len(radii),)*2
            or initial.shape!=(2,3) or not np.isfinite(initial).all() or np.any(initial<=0)
            or alternate_re.shape!=(2,) or not np.isfinite(alternate_re).all() or np.any(alternate_re<=0)
            or len(response)!=2):
        raise ValueError("Invalid growth-curve inputs")
    m=int(np.sum(radii<=limit))
    if 2*m <= (6 if outer_re is None else 8):
        raise ValueError("Insufficient aperture constraints")
    if not np.isfinite(flux).all() or not np.isfinite(C).all() or not np.allclose(C,C.T,rtol=1e-10,atol=1e-10):
        raise ValueError("Invalid growth-curve covariance")
    checked=[]
    for nodes,R in response:
        nodes,R=np.asarray(nodes,float),np.asarray(R,float)
        if (nodes.ndim!=1 or len(nodes)<2 or not np.isfinite(nodes).all()
                or nodes[0]<0 or np.any(np.diff(nodes)<=0)
                or R.shape!=(len(radii),len(nodes)) or not np.isfinite(R).all()
                or np.any(R<0) or np.any(np.diff(R,axis=0)<0)
                or np.any(R.sum(axis=1)<=0)):
            raise ValueError("Invalid cumulative native aperture response")
        checked.append((nodes,R))
    response=checked
    metadata=dict(science_adopted=False,covariance_calibrated=False,
                  independent_validation=False,band_order=bands,grid_id=grid_id,
                  kind="CONDITIONAL_MODEL_EXTRAPOLATION")
    def total(i0,re,n,q,area):
        bn=gammaincinv(2*n,.5)
        return 2*np.pi*q*i0/area*n*re**2*np.exp(gammaln(2*n)-2*n*np.log(bn))
    def structure_basis(nodes,outer_re,q,area):
        return sersic_intensity(nodes,1./total(1.,outer_re,1.,q,area),outer_re,1.)
    y=flux[:m].ravel();C=C[:2*m,:2*m]
    # Adjacent cumulative differences give nonoverlapping radial shells.
    # Their noise remains correlated; no diagonal approximation here.
    T=np.eye(2*m)
    T[2:,:-2]-=np.eye(2*m-2)
    Cr=T@C@T.T
    try:
        L=cholesky(Cr,lower=True)
        Lc=cholesky(C,lower=True)
    except np.linalg.LinAlgError:
        return dict(status="BLOCKED_COVARIANCE",**metadata)
    npar=6 if outer_re is None else 8
    has=outer_re is not None
    def unpack(z):
        p=np.exp(z[:6].reshape(2,3))
        # Parameter p is [total flux, profile scale, Sersic n].
        amp=100.*z[6:8] if has else np.zeros(2)
        return p,amp
    def forward(z):
        p,amp=unpack(z)
        columns=[]
        for j,(nodes,R) in enumerate(response):
            F,re,n=p[j]
            i0=F/total(1.,re,n,q,area)
            v=sersic_intensity(nodes,i0,re,n)
            if has:
                v=v+amp[j]*structure_basis(nodes,outer_re,q,area)
            columns.append(R@v)
        return np.column_stack(columns)
    def residual(z):
        r=forward(z)[:m].ravel()-y
        return solve_triangular(L,T@r,lower=True)
    lo=np.r_[np.log([.01,5.,.35]*2),[0.,0.] if has else []]
    hi=np.r_[np.log([1e5,120.,4.]*2),[10.,10.] if has else []]
    starts=[initial,np.column_stack((np.maximum(flux[m-1],1.),alternate_re,[1.,1.]))]
    trials=[]
    for p0 in starts:
        for fraction in ((0.,.20) if has else (0.,)):
            z=np.r_[np.log(p0).ravel(),p0[:,0]*fraction/100. if has else []]
            z=np.clip(z,lo+1e-9,hi-1e-9)
            trials.append(least_squares(residual,z,bounds=(lo,hi),x_scale="jac",
                max_nfev=500,ftol=1e-10,xtol=1e-10,gtol=1e-10))
    f=min(trials,key=lambda a:a.cost)
    p,amp=unpack(f.x);pred=forward(f.x);res=pred[:m].ravel()-y
    loss=float(2*f.cost)
    direct=solve_triangular(Lc,res,lower=True)
    np.testing.assert_allclose(loss,direct@direct,rtol=1e-8,atol=1e-8)
    np.testing.assert_allclose(loss,residual(f.x)@residual(f.x),rtol=1e-10,atol=1e-10)
    norm=np.linalg.norm(f.jac,axis=0)
    J=f.jac/np.maximum(norm,1e-30)
    singular=np.linalg.svd(J,compute_uv=False)
    rank=int(np.linalg.matrix_rank(J))
    cond=float(singular[0]/singular[-1]) if singular[-1]>0 else None
    near=(np.minimum(f.x-lo,hi-f.x)<1e-5)|(f.active_mask!=0)
    good=bool(f.success and rank==npar and not near[:6].any() and not (has and np.any(near[6:]&(amp>1.))))
    Ftot=p[:,0]+amp
    outer_fraction=amp/Ftot
    extra=Ftot-pred[m-1]
    obs_extra=Ftot-flux[m-1]
    # Tail relative to the predicted convolved aperture includes PSF
    # transfer and the aperture/fit geometry difference. It is not a
    # direct observation of the exterior and is not added twice.
    own=np.column_stack([p[j,0]*gammainc(2*p[j,2],gammaincinv(2*p[j,2],.5)*(radii/p[j,1])**(1/p[j,2])) for j in range(2)])
    if has:
        own+=gammainc(2.,gammaincinv(2.,.5)*radii/outer_re)[:,None]*amp
    info=dict(status="DIAGNOSTIC_NOT_ADOPTED" if good else "BLOCKED_FIT",
              success=bool(f.success),n_parameters=npar,jacobian_rank=rank,scaled_condition=cond,
              scaled_singular_values=singular,active_or_near_bounds=near,
              limit_arcsec=limit,outer_re_arcsec=outer_re,parameters_total_re_n=p,outer_flux_nMgy=amp,
              outer_fraction=outer_fraction,total_flux_nMgy=Ftot,total_AB=22.5-2.5*np.log10(Ftot),
              predicted_cumulative_flux_nMgy=pred,observed_cumulative_flux_nMgy=flux,
              intrinsic_enclosed_at_own_geometry_nMgy=own,
              observed_aperture_flux_at_limit_nMgy=flux[m-1],
              predicted_aperture_flux_at_limit_nMgy=pred[m-1],
              extrapolation_model_tail_nMgy=extra,extrapolation_model_tail_fraction=extra/Ftot,
              intrinsic_outer_tail_at_own_geometry_nMgy=Ftot-own[m-1],
              asymptote_minus_observed_nMgy=obs_extra,
              cumulative_residual_nMgy=flux-pred,objective=loss,
              direct_cumulative_objective=float(direct@direct),
              all_start_objectives=[float(2*a.cost) for a in trials],
              all_start_success=[bool(a.success) for a in trials],
              covariance_condition=float(np.linalg.cond(C)),ring_covariance_condition=float(np.linalg.cond(Cr)),
              conditional_linear_covariance_status="BLOCKED_BOUNDARY_OR_CONDITION")
    # Local GLS curvature only. No residual variance rescaling and no
    # Gaussian interval for active nonnegative outer-component boundary.
    if good and not near.any() and cond is not None and cond<1e6:
        # SVD on column-scaled Jacobian, then restore parameter units.
        _,sv,vt=np.linalg.svd(J,full_matrices=False)
        inv=(vt.T/sv**2)@vt
        Cp=inv/norm[:,None]/norm[None,:]
        G=np.zeros((2,npar))
        G[0,0]=p[0,0];G[1,3]=p[1,0]
        if has:
            G[0,6]=100.;G[1,7]=100.
        Cf=G@Cp@G.T
        D=np.diag(-2.5/np.log(10)/Ftot)
        Cm=D@Cf@D.T
        color=np.array([1.,-1.])
        info.update(conditional_linear_covariance_status="CONDITIONAL_NOT_CALIBRATED",
                    parameter_covariance=Cp,total_flux_covariance_nMgy2=Cf,
                    total_mag_covariance=Cm,total_mag_sd=np.sqrt(np.maximum(np.diag(Cm),0.)),
                    total_color_sd=float(np.sqrt(max(0.,color@Cm@color))))
    info.update(metadata)
    return info


def recovery_flux_color_score(estimate, truth, *, band_order, max_abs_mag,
                              max_abs_color):
    """RECOVERY-13 paired two-band truth score in explicit band order.

    Signed estimates are preserved. Magnitudes and color are undefined if
    either estimated band flux is nonpositive. Both magnitude gates and
    the ordered first-minus-second color gate must pass. Thresholds must
    be fixed by the caller before inspecting truth scores. A passing case
    is not evidence of independent validation or calibrated uncertainty.
    """
    bands=tuple(band_order)
    est,true=np.asarray(estimate,float),np.asarray(truth,float)
    if (isinstance(band_order,str) or len(bands)!=2 or len(set(bands))!=2
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or est.shape!=(2,) or true.shape!=(2,)
            or not np.isfinite(est).all() or not np.isfinite(true).all()
            or np.any(true<=0) or not np.isfinite(max_abs_mag)
            or not np.isfinite(max_abs_color) or max_abs_mag<=0 or max_abs_color<=0):
        raise ValueError("Invalid paired recovery score inputs or thresholds")
    ratio=est/true
    if not np.isfinite(ratio).all():
        raise ValueError("Nonfinite relative recovery error")
    dm=-2.5*np.log10(ratio) if np.all(est>0) else None
    if dm is not None and not np.isfinite(dm).all():
        raise ValueError("Nonfinite recovery magnitude error")
    color=float(dm[0]-dm[1]) if dm is not None else None
    return dict(status=STATUS,science_adopted=False,independent_validation=False,
                band_order=bands,max_abs_mag=float(max_abs_mag),
                max_abs_color=float(max_abs_color),estimate_nMgy=est.copy(),
                truth_nMgy=true.copy(),relative_error=ratio-1.,delta_mag=dm,
                delta_color_gr=color,
                flux_color_pass=bool(dm is not None and np.all(abs(dm)<=max_abs_mag)
                                     and abs(color)<=max_abs_color))


def recovery_error_decomposition(weights, fallback_masks, keep, truth, model,
                                 background, sky, compact_residual,
                                 true_cumulative, restored_cumulative, *,
                                 band_order, grid_id):
    """Exact fixed-estimator cumulative error partition (RECOVERY-13b).

    All image planes are (y,x,band), nMgy/pixel. Columns of weights follow
    C-order retained pixels; rows and disjoint-from-keep fallback masks
    are cumulative aperture operators. Sky is a per-band constant or an
    explicitly rendered image. Compact residual is true minus subtracted
    compact light; background is the original signed field before sky
    subtraction. True cumulative flux covers the full reference aperture,
    not just retained pixels. Its independence and WCS/model provenance
    are caller responsibilities. No variance attribution or calibration:
    the signed error contributions can cancel and be statistically coupled.
    """
    bands=tuple(band_order)
    L=np.asarray(weights,float)
    F,m=np.asarray(fallback_masks),np.asarray(keep)
    t,g,b,c=map(np.asarray,(truth,model,background,compact_residual))
    s=np.asarray(sky)
    true_cum,restored=map(lambda a:np.asarray(a,float),(true_cumulative,restored_cumulative))
    if (isinstance(band_order,str) or not bands
            or any(not isinstance(v,str) or not v.strip() for v in bands)
            or len(set(bands))!=len(bands) or not isinstance(grid_id,str) or not grid_id.strip()
            or m.ndim!=2 or m.dtype.kind!="b" or not m.size
            or L.ndim!=2 or not len(L) or L.shape[1]!=int(m.sum())
            or not np.isfinite(L).all() or np.any(L<0) or np.any(np.diff(L,axis=0)<0)
            or F.shape!=(len(L),)+m.shape or F.dtype.kind!="b"
            or np.any(F&m) or np.any(F[:-1]&~F[1:])):
        raise ValueError("Invalid cumulative retained weights or fallback masks")
    shape=m.shape+(len(bands),)
    if (any(v.shape!=shape or v.dtype.kind not in "fiu" for v in (t,g,b,c))
            or s.shape not in ((len(bands),),shape) or s.dtype.kind not in "fiu"
            or true_cum.shape!=(len(L),len(bands)) or restored.shape!=true_cum.shape
            or not np.isfinite(true_cum).all() or not np.isfinite(restored).all()):
        raise ValueError("Invalid aligned recovery images or cumulative flux")
    sb=np.broadcast_to(s,shape)
    if (not all(np.isfinite(v[m]).all() for v in (t,b,c,sb))
            or not all(np.isfinite(v[F[-1]]).all() for v in (t,g))):
        raise ValueError("Nonfinite recovery input on contributing pixels")
    # Keep frozen arithmetic, including native pixel dtype before summation.
    raw=L@b[m]
    sky_sub=-L@sb[m]
    compact=L@c[m]
    transfer=L@t[m]+np.array([t[a].sum(axis=0) for a in F])-true_cum
    fallback=np.array([(g[a]-t[a]).sum(axis=0) for a in F])
    reconstructed=raw+sky_sub+compact+transfer+fallback
    error=restored-true_cum
    if not all(np.isfinite(v).all() for v in (raw,sky_sub,compact,transfer,fallback,reconstructed,error)):
        raise ValueError("Nonfinite recovery error contribution")
    np.testing.assert_allclose(reconstructed,error,rtol=1e-10,atol=1e-8)
    return dict(status=STATUS,science_adopted=False,independent_validation=False,
                covariance_calibrated=False,grid_id=grid_id,band_order=bands,
                raw_field_nMgy=raw,sky_subtraction_nMgy=sky_sub,
                residual_field_nMgy=raw+sky_sub,compact_residual_nMgy=compact,
                truth_donor_transfer_nMgy=transfer,fallback_model_bias_nMgy=fallback,
                sum_nMgy=reconstructed,error_nMgy=error,
                closure_max_nMgy=float(np.max(abs(reconstructed-error))))


def conditional_donor_switch_response(L,F,L1,F1,retained,model0,model1,*,
                                      band_order,grid_id):
    """RECOVERY-13i finite geometry stress, separating model and donor changes.

    L and L1 are cumulative observed weights on the SAME retained pixels
    in the SAME order, F and F1 cumulative native fallback masks on the
    SAME reference aperture. The caller verifies identical reference ring
    membership, grid, retained support and disjoint fallback/retained masks.
    Equal weighted area is necessary but not sufficient for that identity.
    Signed retained data are fixed. Model arrays are native nMgy/pixel,
    with a final band axis. No probability or variance is assigned to this
    finite perturbation; it is not a derivative through donor switches.
    """
    bands=tuple(band_order)
    L,L1=np.asarray(L,float),np.asarray(L1,float)
    F,F1=np.asarray(F),np.asarray(F1)
    retained,model0,model1=map(np.asarray,(retained,model0,model1))
    if (isinstance(band_order,str) or not bands
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or len(set(bands))!=len(bands) or not isinstance(grid_id,str) or not grid_id.strip()
            or L.ndim!=2 or not len(L) or L1.shape!=L.shape
            or retained.shape!=(L.shape[1],len(bands))
            or model0.ndim<2 or model1.shape!=model0.shape or model0.shape[-1]!=len(bands)
            or F.shape!=(len(L),)+model0.shape[:-1] or F1.shape!=F.shape
            or F.dtype.kind!="b" or F1.dtype.kind!="b"
            or any(v.dtype.kind not in "fiu" for v in (retained,model0,model1))
            or not all(np.isfinite(v).all() for v in (L,L1,retained))
            or np.any(L<0) or np.any(L1<0)
            or np.any(np.diff(L,axis=0)<0) or np.any(np.diff(L1,axis=0)<0)
            or np.any(F[:-1]&~F[1:]) or np.any(F1[:-1]&~F1[1:])):
        raise ValueError("Invalid aligned cumulative donor switch operands")
    if (not np.isfinite(model0[F[-1]]).all()
            or not np.isfinite(model1[F[-1]|F1[-1]]).all()):
        raise ValueError("Nonfinite contributing fallback model")
    area0=L.sum(axis=1)+F.reshape(len(L),-1).sum(axis=1)
    area1=L1.sum(axis=1)+F1.reshape(len(L1),-1).sum(axis=1)
    if not np.allclose(area0,area1,rtol=0,atol=1e-8):
        raise ValueError("Donor switch changes reference aperture area")
    def measure(weights,masks,model):
        return weights@retained+np.array([model[m].sum(axis=0) for m in masks])
    base=measure(L,F,model0)
    fixed=measure(L,F,model1)
    switched=measure(L1,F1,model1)
    smooth=fixed-base
    jump=switched-fixed
    total=switched-base
    if not all(np.isfinite(v).all() for v in (smooth,jump,total)):
        raise ValueError("Nonfinite donor switch flux")
    np.testing.assert_allclose(total,smooth+jump,atol=1e-9,rtol=1e-10)
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                independent_validation=False,band_order=bands,grid_id=grid_id,
                smooth_delta_nMgy=smooth,donor_switch_delta_nMgy=jump,
                total_delta_nMgy=total,
                changed_weight_counts=np.count_nonzero(abs(L1-L)>1e-12,axis=1),
                fallback_xor_counts=np.array([np.count_nonzero(a^b) for a,b in zip(F,F1)]))

def native_finite_elliptical_template(shape,cx,cy,jac,source,n,kernels,*,
                                      band_order,grid_id):
    """Finite 12Re Sersic hypothesis; integrate native pixels then convolve.

    jac maps local native dx,dy into east,north arcsec. Catalogue shape
    is a hypothesis, not a reconstruction of the Tractor renderer.
    Normalize the intrinsic finite template, not the observed footprint.
    The local WCS Jacobian and PSFs must refer to the same reviewed native
    grid, in explicit band order. A grid label is not a WCS proof.
    The full finite 12 Re profile and every PSF convolution must fit in
    the supplied crop. A coefficient multiplying the returned unit-flux
    template is finite-component flux, not an infinite-profile total.
    No source membership, catalogue model adoption, or calibrated PSF
    uncertainty is inferred. Preserve the frozen SCENE-06e quadrature.
    """
    from collections.abc import Mapping
    from scipy.signal import fftconvolve

    bands=tuple(band_order)
    shape=tuple(shape)
    if (isinstance(band_order,str) or not bands
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or len(set(bands))!=len(bands)
            or not isinstance(grid_id,str) or not grid_id.strip()
            or len(shape)!=2 or any(not isinstance(v,(int,np.integer))
                                    or isinstance(v,(bool,np.bool_)) or v<3 for v in shape)
            or not isinstance(source,Mapping)
            or not {"shape_r_arcsec","shape_e1","shape_e2"}<=set(source)
            or not isinstance(kernels,Mapping) or set(kernels)!=set(bands)):
        raise ValueError("Invalid native compact template metadata")
    cx,cy=float(cx),float(cy)
    if not np.isfinite([cx,cy]).all() or not (0<=cx<shape[1] and 0<=cy<shape[0]):
        raise ValueError("Compact center outside native crop")
    kernels={b:np.asarray(kernels[b]) for b in bands}
    for k in kernels.values():
        if (k.ndim!=2 or not k.size or any(v%2!=1 for v in k.shape)
                or k.dtype.kind not in "fiu" or not np.isfinite(k).all()
                or np.any(k<0) or not np.isclose(k.sum(),1.,rtol=0,atol=1e-12)):
            raise ValueError("Invalid unit-sum finite PSF")
    meta=dict(science_adopted=False,covariance_calibrated=False,
              independent_validation=False,band_order=bands,grid_id=grid_id,
              amplitude_kind="FINITE_INTRINSIC_COMPONENT_FLUX")
    jac=np.asarray(jac,float)
    re=float(source["shape_r_arcsec"])
    e1,e2=float(source["shape_e1"]),float(source["shape_e2"])
    e=np.hypot(e1,e2)
    if jac.shape!=(2,2) or not np.isfinite(jac).all() or not (np.isfinite(re) and re>0 and 0<=e<.95) or n not in (1.,4.):
        raise ValueError("Invalid catalogue morphology")
    minscale=np.linalg.svd(jac,compute_uv=False)[-1]
    if minscale<=0:
        raise ValueError("Singular local WCS")
    q=(1-e)/(1+e);pa=-.5*np.arctan2(e2,e1)
    extent=12*re/minscale
    if not np.isfinite(extent) or extent>=max(shape):
        raise ValueError("Finite template outside analytic crop")
    h=int(np.ceil(extent))+2
    x0=int(np.floor(cx))-h;y0=int(np.floor(cy))-h
    # Reject an incomplete footprint before allocating the fine quadrature.
    for k in kernels.values():
        hy,hx=np.array(k.shape)//2
        if (min(x0-hx,y0-hy)<0 or y0+2*h+3+hy>shape[0]
                or x0+2*h+3+hx>shape[1]):
            raise ValueError("Finite template outside analytic crop")
    yy,xx=np.mgrid[y0:y0+2*h+3,x0:x0+2*h+3]
    bn=gammaincinv(2*n,.5)
    def integrate(samples):
        v=np.zeros(xx.shape)
        offsets=(np.arange(samples)+.5)/samples-.5
        for dy in offsets:
            for dx in offsets:
                x=xx+dx-cx;y=yy+dy-cy
                east=jac[0,0]*x+jac[0,1]*y
                north=jac[1,0]*x+jac[1,1]*y
                major=east*np.sin(pa)+north*np.cos(pa)
                minor=east*np.cos(pa)-north*np.sin(pa)
                radius=np.hypot(major,minor/q)/re
                v+=np.where(radius<=12.,np.exp(-bn*radius**(1/n)),0.)
        return v/samples**2
    prev=integrate(8)
    if not np.isfinite(prev).all() or prev.sum()<=0:
        raise ValueError("Empty finite profile")
    checks=[]
    for samples in (16,32,64):
        a=integrate(samples)
        if a.sum()<=0 or not np.isfinite(a).all():
            raise ValueError("Empty finite profile")
        l1=float(np.abs(a/a.sum()-prev/prev.sum()).sum())
        integral_change=float(abs(a.sum()/prev.sum()-1))
        checks.append(dict(samples=samples,normalized_l1=l1,relative_integral_change=integral_change))
        if max(l1,integral_change)<=.005:
            break
        prev=a
    if max(l1,integral_change)>.005:
        return dict(status="BLOCKED_QUADRATURE",checks=checks,**meta),None
    a/=a.sum()
    result=[]
    for b in bands:
        k=kernels[b];hy,hx=np.array(k.shape)//2
        v=fftconvolve(a,k,mode="full")
        if v.min()<-1e-12:
            raise ValueError("Negative finite morphology response")
        v=np.maximum(v,0.)
        np.testing.assert_allclose(v.sum(),1.,rtol=0,atol=1e-12)
        y,x=y0-hy,x0-hx
        if min(x,y)<0 or y+v.shape[0]>shape[0] or x+v.shape[1]>shape[1]:
            raise ValueError("Finite template outside analytic crop")
        im=np.zeros(shape);im[y:y+v.shape[0],x:x+v.shape[1]]=v
        result.append(im)
    return dict(status="FINITE_CATALOGUE_HYPOTHESIS",index=n,re_arcsec=re,q=q,pa_deg=np.rad2deg(pa),
                local_jacobian_arcsec_pix=jac,cutoff_re=12.,analytic_intrinsic_fraction=float(gammainc(2*n,bn*12**(1/n))),
                quadrature_checks=checks,**meta),result

# Experimental radial families; no implicit selection or adoption.
RADIAL_HOLDOUT_FAMILIES=("TYPE_II","TYPE_III","TRUNCATED_SERSIC","MONOTONE_LOG_SPLINE")


def radial_holdout_family_spec(family,start):
    """Freeze scales, bounds, two starts and optional regularizer from P4 starts.

    The break/taper width is fixed at 0.1 times the mean input Re.
    The spline is degree one in log intensity; strictly negative slopes,
    fixed knots, exponential continuation, unit log-slope roughness
    penalty. These are candidate hypotheses, not calibrated priors.
    """
    p=np.asarray(start,float)
    if (family not in RADIAL_HOLDOUT_FAMILIES or p.shape!=(2,3)
            or not np.isfinite(p).all() or np.any(p<=[.0001,5.,.35])
            or np.any(p>=[2.,120.,4.])):
        raise ValueError("Explicit alternative family and interior reference starts required")
    scale=float(p[:,1].mean())
    width=.1*scale
    if family in ("TYPE_II","TYPE_III"):
        names=["I0_nMgy_pix","h_inner_arcsec","h_outer_over_inner","break_arcsec"]
        low=[.0001,2.,.125 if family=="TYPE_II" else 1.,.4*scale]
        high=[2.,120.,1. if family=="TYPE_II" else 8.,3.*scale]
        ratios=(.55,.8) if family=="TYPE_II" else (1.8,3.)
        starts=[np.column_stack((p[:,0],p[:,1]/1.67834699,
                     np.full(2,ratio),np.full(2,rbreak*scale))).tolist()
                for ratio,rbreak in zip(ratios,(1.5,2.2))]
        knots=[]
    elif family=="TRUNCATED_SERSIC":
        names=["I0_nMgy_pix","Re_arcsec","n","taper_arcsec"]
        low=[.0001,5.,.35,.5*scale];high=[2.,120.,4.,5.*scale]
        starts=[np.column_stack((p,np.full(2,z*scale))).tolist() for z in (2.1,3.4)]
        knots=[]
    else:
        names=["I0_nMgy_pix"]+["scaled_log_slope_"+str(i) for i in range(5)]
        low=[.0001]+[.01]*5;high=[2.]+[20.]*5
        knots=(np.arange(6)*.5*scale).tolist()
        slopes=np.stack([-np.diff(np.log(sersic_intensity(np.asarray(knots),*row)))/.5
                         for row in p])
        slopes=np.clip(slopes,.011,19.9)
        starts=[np.column_stack((p[:,0],slopes)).tolist(),
                np.column_stack((p[:,0],np.full((2,5),1.67834699))).tolist()]
    return dict(family=family,parameter_names=names,reference_scale_arcsec=scale,
                fixed_transition_width_arcsec=width,knots_arcsec=knots,
                lower=low,upper=high,starts=starts,
                spline_degree=1 if knots else None,
                spline_log_slope_penalty_weight=1. if knots else 0.,
                spline_tail="EXPONENTIAL_LAST_LOG_SLOPE" if knots else None)


def radial_holdout_family_intensity(radius,parameters,spec):
    """Positive monotone radial intensity in native nMgy/pixel."""
    r=np.asarray(radius,float);p=np.asarray(parameters,float)
    family=spec["family"];scale=float(spec["reference_scale_arcsec"])
    width=float(spec["fixed_transition_width_arcsec"])
    if (family not in RADIAL_HOLDOUT_FAMILIES or p.shape!=(len(spec["parameter_names"]),)
            or not np.isfinite(p).all() or np.any(p<=0)
            or not np.isfinite(r).all() or np.any(r<0)
            or not np.isfinite([scale,width]).all() or min(scale,width)<=0):
        raise ValueError("Invalid radial family coordinates or parameters")
    if family in ("TYPE_II","TYPE_III"):
        i0,h,ratio,rb=p
        if (family=="TYPE_II" and ratio>1.) or (family=="TYPE_III" and ratio<1.):
            raise ValueError("Broken exponential slope direction differs")
        # Smooth change of logarithmic slope, normalized at r=0.
        transition=width*(np.logaddexp(0.,(r-rb)/width)-np.logaddexp(0.,-rb/width))
        logi=np.log(i0)-r/h-(1./(h*ratio)-1./h)*transition
    elif family=="TRUNCATED_SERSIC":
        i0,re,n,rt=p
        bn=gammaincinv(2*n,.5)
        logi=np.log(i0)-bn*(r/re)**(1/n)-np.logaddexp(0.,(r-rt)/width)+np.logaddexp(0.,-rt/width)
    else:
        knots=np.asarray(spec["knots_arcsec"],float)
        slopes=p[1:]/scale
        if (knots.shape!=(len(p),) or knots[0]!=0. or np.any(np.diff(knots)<=0)):
            raise ValueError("Invalid monotone spline knots")
        lognodes=np.r_[np.log(p[0]),np.log(p[0])-np.cumsum(slopes*np.diff(knots))]
        logi=np.interp(r,knots,lognodes)-slopes[-1]*np.maximum(r-knots[-1],0.)
    return np.exp(logi)


def radial_holdout_family_total(parameters,spec,*,axis_ratio,pixel_area_arcsec2):
    """Integrate the untruncated candidate, including its specified tail."""
    q,area=float(axis_ratio),float(pixel_area_arcsec2)
    if not np.isfinite([q,area]).all() or not 0<q<=1 or area<=0:
        raise ValueError("Invalid radial model integral geometry")
    family=spec["family"];p=np.asarray(parameters,float)
    edges=(spec["knots_arcsec"] if family=="MONOTONE_LOG_SPLINE" else [0.,float(p[-1])])
    # Explicit break points keep quadrature well behaved for spline knots
    # and narrow transitions. No empirical plateau is asserted.
    def fn(r):
        return float(r*radial_holdout_family_intensity(r,p,spec))
    value=0.;error=0.
    for lo,hi in zip(edges,[*edges[1:],np.inf]):
        v,e=quad(fn,lo,hi,epsabs=1e-10,epsrel=1e-9,limit=300)
        value+=v;error+=e
    if not np.isfinite([value,error]).all() or value<=0 or error>1e-6*value:
        raise ValueError("Candidate radial integral not numerically resolved")
    return float(2*np.pi*q/area*value)
