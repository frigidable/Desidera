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
