"""Fixed-reference ellipse in raster pixel coordinates, without sky-WCS claims.

Pixel centres are (column, row): x increases rightward, y increases downwards
on the usual displayed array. theta_image_deg is measured from +column toward
+row. This is NOT astronomical position angle (north through east).
"""
from __future__ import annotations

from dataclasses import dataclass
from math import isfinite, pi
import numpy as np


@dataclass(frozen=True)
class ReferenceGeometry:
    x_pix: float
    y_pix: float
    q: float
    theta_image_deg: float = 0.0

    def __post_init__(self) -> None:
        if not all(map(isfinite, (self.x_pix, self.y_pix, self.q, self.theta_image_deg))):
            raise ValueError("Geometry must have finite parameters")
        if not (0.0 < self.q <= 1.0):
            raise ValueError("Axial ratio must satisfy 0 < q <= 1")

    @property
    def theta_rad(self) -> float:
        return float(np.deg2rad(self.theta_image_deg))

    def elliptical_radius(self, x: np.ndarray, y: np.ndarray) -> np.ndarray:
        dx = x - self.x_pix
        dy = y - self.y_pix
        ct, st = np.cos(self.theta_rad), np.sin(self.theta_rad)
        xx = ct * dx + st * dy
        yy = -st * dx + ct * dy
        return np.hypot(xx, yy / self.q)

    def area_pix2(self, a_pix: float) -> float:
        if a_pix < 0 or not isfinite(a_pix):
            raise ValueError("Semimajor axis must be non-negative and finite")
        return pi * self.q * a_pix * a_pix


def _sampled_weights(
    shape: tuple[int, int], geo: ReferenceGeometry, a_pix: float, subpixels: int
) -> np.ndarray:
    """Subpixel *approximation*; exact backend is provided separately.

    Conservative Lipschitz bounds identify pixels entirely in/out before
    supersampling the uncertain boundary. The same subgrid at every radius
    guarantees nested weights for increasing a_pix.
    """
    if not isinstance(subpixels, (int, np.integer)) or subpixels < 1:
        raise ValueError("subpixels must be positive integer")
    if a_pix == 0:
        return np.zeros(shape, dtype=np.float64)
    ny, nx = shape
    result = np.zeros(shape, dtype=np.float64)
    # Full ellipse lies within a circle of radius a_pix; include pixel extent.
    x0 = max(0, int(np.floor(geo.x_pix - a_pix - 1)))
    x1 = min(nx, int(np.ceil(geo.x_pix + a_pix + 1)))
    y0 = max(0, int(np.floor(geo.y_pix - a_pix - 1)))
    y1 = min(ny, int(np.ceil(geo.y_pix + a_pix + 1)))
    if x0 >= x1 or y0 >= y1:
        return result
    yy, xx = np.mgrid[y0:y1, x0:x1]
    rr = geo.elliptical_radius(xx, yy)
    bound = np.sqrt(0.5) / geo.q  # maximum change from centre to pixel corner
    inside = rr + bound < a_pix
    outside = rr - bound > a_pix
    roi = result[y0:y1, x0:x1]
    roi[inside] = 1.0
    edge = ~(inside | outside)
    if np.any(edge):
        by, bx = np.nonzero(edge)
        xs = (bx + x0).astype(float)
        ys = (by + y0).astype(float)
        frac = np.zeros(len(xs), dtype=np.float64)
        offsets = (np.arange(subpixels, dtype=float) + 0.5) / subpixels - 0.5
        for oy in offsets:
            for ox in offsets:
                frac += geo.elliptical_radius(xs + ox, ys + oy) < a_pix
        roi[edge] = frac / (subpixels * subpixels)
    return result


def fractional_aperture_weights(
    shape: tuple[int, int], geometry: ReferenceGeometry, a_pix: float,
    *, backend: str = "subpixel", subpixels: int = 8,
) -> np.ndarray:
    """Pixel area fractions in an ellipse; no data mask applied.

    backend='exact': Photutils exact pixel/ellipse overlap (optional extra).
    backend='subpixel': controlled subpixel approximation, NOT mathematically
    exact. Pixel centres are integer (column,row), not corners.
    """
    if len(shape) != 2 or any(int(s) != s or s <= 0 for s in shape):
        raise ValueError("shape must be two positive integers")
    if not isfinite(a_pix) or a_pix < 0:
        raise ValueError("a_pix must be non-negative and finite")
    if backend == "subpixel":
        return _sampled_weights(shape, geometry, a_pix, subpixels)
    if backend == "exact":
        if a_pix == 0:
            return np.zeros(shape, dtype=float)
        try:
            from photutils.aperture import EllipticalAperture
        except ImportError as exc:
            raise RuntimeError(
                "Exact overlap needs Photutils. Install: pip install -e '.[exact]'"
            ) from exc
        ap = EllipticalAperture(
            (geometry.x_pix, geometry.y_pix), a=a_pix,
            b=a_pix * geometry.q, theta=geometry.theta_rad,
        )
        patch = ap.to_mask(method="exact").to_image(shape)
        return np.zeros(shape, dtype=float) if patch is None else np.asarray(patch, dtype=float)
    raise ValueError(f"Unknown backend {backend!r}")



def sky_fractional_aperture_weights(x, y, east, north, node, edges, pixel_to_offsets,
                                    *, subpixels=(4, 8, 16)):
    """Native fractional ellipse weights in a declared local angular plane.

    x/y are native pixel centers; east/north and the callable use the same
    angular coordinates in arcsec. Node = east, north, q, PA north through
    east. No reprojection of intensities. Pixel fractions use subpixel
    midpoint quadrature in native pixel coordinates; angular areas use
    corner quadrilaterals in the specified plane, not exact spherical area.
    Boundary search assumes a locally smooth WCS with bounded variation;
    corners and all evaluated boundary subpixels are checked against the
    conservative neighbor-step guard. Not a general distortion certificate.
    Return only pixels in the outer aperture plus its boundary guard.
    """
    x,y,east,north = [np.asarray(a,float) for a in (x,y,east,north)]
    node=np.asarray(node,float);edges=np.asarray(edges,float)
    if (x.ndim!=2 or min(x.shape)<2 or any(a.shape!=x.shape for a in (y,east,north))
        or not all(np.isfinite(a).all() for a in (x,y,east,north,node,edges))
        or node.shape!=(4,) or not 0<node[2]<=1 or edges.ndim!=1
        or len(edges)<2 or edges[0]!=0 or np.any(np.diff(edges)<=0)
        or not subpixels or any(not isinstance(s,(int,np.integer)) or s<2 for s in subpixels)
        or len(set(subpixels))!=len(subpixels)):
        raise ValueError("Invalid native angular aperture design")
    if (not np.all(np.diff(x,axis=1)==1) or not np.all(np.diff(x,axis=0)==0)
        or not np.all(np.diff(y,axis=0)==1) or not np.all(np.diff(y,axis=1)==0)):
        raise ValueError("Native pixel coordinates must be a regular index grid")
    pa=np.deg2rad(node[3]);q=node[2]
    def radial(e,n):
        u=e-node[0];v=n-node[1]
        return np.hypot(u*np.sin(pa)+v*np.cos(pa),(u*np.cos(pa)-v*np.sin(pa))/q)
    r=radial(east,north)
    # Twice the sum of maximum neighboring angular displacements is a
    # conservative local boundary search, checked on sampled corners.
    guard=2*sum(float(np.max(np.hypot(np.diff(east,axis=k),np.diff(north,axis=k)))) for k in (0,1))/q
    if not np.isfinite(guard) or guard<=0:raise ValueError("Degenerate angular grid")
    candidate=r<=edges[-1]+guard
    if not candidate.any() or candidate[[0,-1]].any() or candidate[:,[0,-1]].any():
        raise ValueError("Aperture boundary guard not contained in native frame")
    ids=np.flatnonzero(candidate);rr=r.ravel()[ids]
    xx=x.ravel()[ids];yy=y.ravel()[ids]
    ec,nc=pixel_to_offsets(xx,yy)
    np.testing.assert_allclose(ec,east.ravel()[ids],rtol=0,atol=1e-8)
    np.testing.assert_allclose(nc,north.ravel()[ids],rtol=0,atol=1e-8)
    max_change=0.
    corners=[]
    for dx,dy in ((-.5,-.5),(.5,-.5),(.5,.5),(-.5,.5)):
        e,n=pixel_to_offsets(xx+dx,yy+dy)
        corners.append(np.column_stack((e,n)))
        max_change=max(max_change,float(np.max(abs(radial(e,n)-rr))))
    a,b,c,d=corners
    def cross(u,v):return u[:,0]*v[:,1]-u[:,1]*v[:,0]
    pixel_area=.5*abs(cross(b-a,c-a)+cross(c-a,d-a))
    if not np.isfinite(pixel_area).all() or np.any(pixel_area<=0):
        raise ValueError("Invalid projected native pixel area")
    center=(rr[None,:]<edges[1:,None]).astype(float)
    boundary=np.any(abs(rr[None,:]-edges[1:,None])<=guard,axis=0)
    xb=xx[boundary];yb=yy[boundary];rb=rr[boundary]
    weights={"center":center}
    for size in subpixels:
        val=center.copy()
        acc=np.zeros((len(edges)-1,len(xb)),dtype=np.int32)
        off=(np.arange(size)+.5)/size-.5
        for dy in off:
            for dx in off:
                e,n=pixel_to_offsets(xb+dx,yb+dy)
                rs=radial(e,n)
                if not np.isfinite(rs).all():raise ValueError("Nonfinite subpixel WCS")
                max_change=max(max_change,float(np.max(abs(rs-rb),initial=0.)))
                acc+=(rs[None,:]<edges[1:,None])
        val[:,boundary]=acc/(size*size)
        if np.any(np.diff(val,axis=0)<0) or np.any((val<0)|(val>1)):
            raise ValueError("Invalid nested fractional aperture")
        weights[str(size)]=val
    if max_change>guard:
        raise ValueError("Local WCS boundary guard failed")
    return dict(flat_indices=ids,pixel_area_arcsec2=pixel_area,weights=weights,
                geometric_area_arcsec2=np.pi*q*edges[1:]**2,
                boundary_guard_arcsec=guard,max_sampled_radial_change_arcsec=max_change,
                boundary_pixel_count=int(boundary.sum()))
