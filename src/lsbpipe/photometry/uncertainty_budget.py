"""Conditional calibration and tested-scenario summaries; never science adoption."""
from __future__ import annotations

from collections.abc import Mapping
import numpy as np

STATUS = "DIAGNOSTIC_NOT_ADOPTED"


def _covariance(value, size):
    c = np.asarray(value, dtype=float)
    if c.shape != (size, size) or not np.isfinite(c).all():
        raise ValueError("Expected finite square covariance in parameter order")
    scale = max(float(np.max(np.abs(c))), np.finfo(float).tiny)
    if not np.allclose(c, c.T, rtol=0, atol=1e-12 * scale):
        raise ValueError("Covariance must be symmetric")
    c = (c + c.T) / 2
    if np.linalg.eigvalsh(c).min() < -1e-12 * scale:
        raise ValueError("Covariance must be positive semidefinite")
    return c


def conditional_magnitude_budget(stat_cov, extinction_coefficients, sigma_ebv,
                                 zeropoint_cov):
    """AB magnitude covariance, assuming independent statistics, EBV and ZP.

    ZP covariance is caller-supplied; EBV is common to all bands. This does
    not calibrate either input or include model-family/systematic shifts.
    """
    k = np.asarray(extinction_coefficients, dtype=float)
    s = float(sigma_ebv)
    if k.ndim != 1 or not k.size or not np.isfinite(k).all() or not np.isfinite(s) or s < 0:
        raise ValueError("Invalid extinction inputs")
    stat = _covariance(stat_cov, k.size)
    zp = _covariance(zeropoint_cov, k.size)
    cal = zp + s**2 * np.outer(k, k)
    combined = _covariance(stat + cal, k.size)
    return {"status": STATUS, "stat_cov": stat, "assumed_cal_cov": cal,
            "conditional_plus_assumed_cal_cov": combined}


def linear_sigma(covariance, weights):
    """Standard deviation of a linear combination in the given band order."""
    w = np.asarray(weights, dtype=float)
    if w.ndim != 1 or not w.size or not np.isfinite(w).all():
        raise ValueError("Expected finite weights")
    c = _covariance(covariance, w.size)
    return float(np.sqrt(max(0., w @ c @ w)))


def scenario_envelope(values, reference, eligible):
    """Finite tested extrema, NOT a confidence interval or a probability law."""
    x = np.asarray(values, dtype=float)
    ok = np.asarray(eligible)
    ref = float(reference)
    if x.ndim != 1 or ok.shape != x.shape or ok.dtype.kind != 'b' or not np.isfinite(ref):
        raise ValueError("Expected a reference and explicit Boolean eligibility")
    x = x[ok]
    if not x.size or not np.isfinite(x).all():
        raise ValueError("No finite eligible scenario set")
    low, high = float(x.min()), float(x.max())
    return {"status": STATUS, "kind": "TESTED_EXTREMA_NOT_CONFIDENCE_INTERVAL",
            "n": int(x.size), "reference": ref, "minimum": low, "maximum": high,
            "delta_min": low - ref, "delta_max": high - ref}


def conditional_aperture_correction_covariance(
        raw_white, raw_group_cross_white, group_variance, parameter_response,
        aperture_response, raw_group_response, *, coherent_hypotheses=None):
    """Propagate fixed fitted corrections, including shared white noise.

    With raw aperture vector f, group vector d and correction P d,
    P = aperture_response @ parameter_response. The white joint covariance
    of (f,d) must be PSD and group noise must be diagonal. Coherent
    hypotheses specify separate additive group covariance matrices K; the
    response of corrected flux to each is raw_group_response - P.

    This is the TOTAL-10b linearized diagnostic operator, not an estimator
    of group covariance, an uncertainty calibration or an adopted result.
    It assumes fixed support and operators; geometry/donor switching,
    model discrepancy, and cross terms between white and coherent noise
    are outside this contract. Hypotheses are alternatives, not summed.
    """
    v = np.asarray(group_variance, dtype=float)
    w = np.asarray(raw_group_cross_white, dtype=float)
    a = np.asarray(parameter_response, dtype=float)
    b = np.asarray(aperture_response, dtype=float)
    m = np.asarray(raw_group_response, dtype=float)
    if (v.ndim != 1 or not v.size or np.any(v < 0) or
            w.ndim != 2 or not w.shape[0] or w.shape[1] != v.size or
            a.ndim != 2 or not a.shape[0] or a.shape[1] != v.size or
            b.shape != (w.shape[0], a.shape[0]) or m.shape != w.shape or
            not all(np.isfinite(x).all() for x in (v, w, a, b, m))):
        raise ValueError("Invalid ordered aperture/group covariance operands")
    n, g = w.shape
    V = _covariance(raw_white, n)
    # Diagonal group block: use its Schur complement instead of allocating
    # a dense (n+g)^2 joint covariance. Zero-variance groups cannot covary.
    positive = v > 0
    if np.any(w[:, ~positive] != 0):
        raise ValueError("Nonzero cross covariance for zero-variance group")
    scaled = w[:, positive] / np.sqrt(v[positive])
    gram = scaled @ scaled.T
    schur = V - gram
    joint_scale = max(np.max(np.abs(V)), np.max(np.abs(gram)), np.finfo(float).tiny)
    if (not np.isfinite(schur).all() or
            np.linalg.eigvalsh((schur + schur.T) / 2).min() < -1e-12 * joint_scale):
        raise ValueError("Joint white covariance must be positive semidefinite")
    p = b @ a
    correction = _covariance((p * v[None, :]) @ p.T, n)
    cross = w @ p.T
    # Retain the original TOTAL-10b algebra for replay.
    white = V + correction - cross - cross.T
    white = (white + white.T) / 2
    scale = max(np.max(np.abs(V)), np.max(np.abs(correction)),
                np.max(np.abs(cross)), np.finfo(float).tiny)
    if not np.isfinite(white).all() or np.linalg.eigvalsh(white).min() < -1e-12 * scale:
        raise ValueError("Invalid propagated white covariance")
    stresses = {}
    if coherent_hypotheses is not None and not isinstance(coherent_hypotheses, Mapping):
        raise ValueError("Coherent hypotheses must be a mapping")
    for name, value in ({} if coherent_hypotheses is None else coherent_hypotheses).items():
        if not isinstance(name, str) or not name.strip():
            raise ValueError("Coherent hypothesis must have a nonempty name")
        k = _covariance(value, g)
        c = (m - p) @ k @ (m - p).T
        combined = white + (c + c.T) / 2
        combined_scale = max(scale, np.max(np.abs(c)))
        if (not np.isfinite(combined).all() or
                np.linalg.eigvalsh(combined).min() < -1e-12 * combined_scale):
            raise ValueError("Invalid propagated coherent covariance")
        stresses[name] = combined
    return {"status": STATUS, "covariance_calibrated": False,
            "raw_white": V, "fitted_correction_white": correction,
            "raw_correction_cross_white": cross, "corrected_white": white,
            "coherent_hypotheses": stresses}


def leave_site_out_error_moments(site_errors, held_site, *, band_order, n_rings,
                                shrinkages):
    """Equal-site uncentered ring-error second moments (RECOVERY-13e).

    Each mapping key is a unique (brick, x, y) spatial site identifier.
    Values are arrays of cumulative signed flux errors in nMgy, with shape
    (n_cases, n_rings, n_bands). All morphologies of one site must be grouped
    under the same key. The held site's values are never read. Caller must
    fix eligibility, site grouping, common aperture and band order before
    scoring; different sites can still share sky/exposures.

    Average E[e e^T] within each training site, then average sites equally.
    Diagonal shrinkage acts on nonoverlapping ring errors before returning
    cumulative risk matrices. This includes bias, background and noise;
    do not center, rescale by sample variance or add another IVAR term.
    Not a calibrated covariance or independent-field validation.
    """
    bands = tuple(band_order)
    if (isinstance(band_order,str) or not bands
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or len(set(bands))!=len(bands) or type(n_rings) is not int or n_rings<1
            or not isinstance(site_errors,Mapping) or len(site_errors)<3
            or held_site not in site_errors):
        raise ValueError("Invalid site cohort, band order or ring count")
    for site in site_errors:
        if (not isinstance(site,tuple) or len(site)!=3
                or not isinstance(site[0],str) or not site[0].strip()
                or any(not isinstance(v,(int,np.integer)) or isinstance(v,(bool,np.bool_))
                       for v in site[1:])):
            raise ValueError("Expected unique (brick, x, y) site identifiers")
    shrink = np.asarray(shrinkages,float)
    if (shrink.ndim!=1 or not shrink.size or not np.isfinite(shrink).all()
            or np.any(shrink<=0) or np.any(shrink>1)
            or len(np.unique(shrink))!=len(shrink)):
        raise ValueError("Explicit unique shrinkages in (0,1] required")
    nb=len(bands)
    T=np.kron(np.tril(np.ones((n_rings,n_rings))),np.eye(nb))
    D=np.kron(np.eye(n_rings)-np.eye(n_rings,k=-1),np.eye(nb))
    training=[]
    for site in sorted(site_errors):
        if site==held_site:
            continue
        E=np.asarray(site_errors[site],float)
        if E.ndim!=3 or E.shape[1:]!=(n_rings,nb) or not len(E) or not np.isfinite(E).all():
            raise ValueError("Invalid training errors")
        R=E.reshape(-1,n_rings*nb)@D.T
        training.append(dict(site=list(site),n_cases=len(R),ring_second_moment=R.T@R/len(R)))
    M=np.mean([v["ring_second_moment"] for v in training],axis=0)
    if not np.isfinite(M).all() or np.any(np.diag(M)<=0):
        raise ValueError("Degenerate empirical second moment")
    candidates={}
    for s in shrink:
        S=(1-s)*M+s*np.diag(np.diag(M))
        C=T@S@T.T
        if not np.isfinite(C).all():
            raise ValueError("Nonfinite cumulative empirical second moment")
        np.linalg.cholesky(C)
        np.testing.assert_allclose(D@C@D.T,S,rtol=1e-10,atol=1e-8)
        candidates[str(float(s))]=dict(ring_second_moment=S,cumulative_second_moment=C)
    return dict(status=STATUS,kind="UNCENTERED_ERROR_SECOND_MOMENT",
                science_adopted=False,covariance_calibrated=False,
                independent_validation=False,additional_ivar_permitted=False,
                band_order=bands,n_rings=n_rings,held_site=list(held_site),
                training=training,raw_ring_second_moment=M,candidates=candidates)


def conditional_group_offset_hypotheses(positions, band_indices, noise_floor, *,
                                        correlation_length_arcsec, cross_band_rho):
    """Fixed group-center coherent stresses, not a calibrated noise model."""
    from scipy.spatial.distance import cdist
    pos=np.asarray(positions,float)
    band=np.asarray(band_indices)
    noise=np.asarray(noise_floor,float)
    length=float(correlation_length_arcsec)
    rho=float(cross_band_rho)
    if (band.ndim!=1 or not band.size or band.dtype.kind not in "iu"
            or pos.shape!=(len(band),2) or not np.isfinite(pos).all()
            or noise.shape!=(2,) or not np.isfinite(noise).all() or np.any(noise<0)
            or np.any((band<0)|(band>1)) or not np.isfinite(length) or length<=0
            or not np.isfinite(rho) or not -1<=rho<=1):
        raise ValueError("Invalid coherent group design")
    same=band[:,None]==band[None,:]
    amplitude=noise[band,None]*noise[band][None,:]
    spatial=np.exp(-cdist(pos,pos)/length)
    return dict(group_independent=np.diag(noise[band]**2),
                exponential_uncorrelated=amplitude*spatial*same,
                exponential_correlated=amplitude*spatial*np.where(same,1.,rho))


def _scaled_joint_covariance(value):
    """PSD check in dimensionless coordinates, including zero variances."""
    c=np.asarray(value,float)
    if c.ndim!=2 or c.shape[0]!=c.shape[1] or not c.size or not np.isfinite(c).all():
        raise ValueError("Invalid joint covariance")
    diag=np.diag(c)
    if np.any(diag<0):
        raise ValueError("Negative joint variance")
    positive=diag>0
    if np.any(c[~positive]!=0) or np.any(c[:,~positive]!=0):
        raise ValueError("Nonzero covariance with zero variance")
    if positive.any():
        scale=np.sqrt(diag[positive])
        corr=c[np.ix_(positive,positive)]/scale[:,None]/scale[None,:]
        if (not np.isfinite(corr).all() or not np.allclose(corr,corr.T,rtol=0,atol=1e-10)
                or np.linalg.eigvalsh((corr+corr.T)/2).min()<-1e-8):
            raise ValueError("Invalid scaled joint covariance")
    return c


def conditional_joint_aperture_parameter_covariance(
        raw_white, raw_group_cross_white, group_variance, parameter_response,
        aperture_response, raw_group_response, *, parameter_indices,
        coherent_hypotheses=None):
    """Joint covariance of corrected apertures and selected fitted parameters.

    For P=B A, U=selected rows of A, and N=M-P, the white cross
    block is (W-P diag(v)) U^T; coherent addition is N K U^T.
    Parameter indices preserve caller-supplied order and units. B includes
    all signed subtraction/fallback derivatives, including geometry when
    appropriate. No derivative through discrete support, donor or active-set
    changes; input influence and coherent stresses are conditional.
    """
    base=conditional_aperture_correction_covariance(
        raw_white,raw_group_cross_white,group_variance,parameter_response,
        aperture_response,raw_group_response,coherent_hypotheses=coherent_hypotheses)
    A,B,W,M,v=map(lambda x:np.asarray(x,float),(parameter_response,aperture_response,
                 raw_group_cross_white,raw_group_response,group_variance))
    ix=np.asarray(parameter_indices)
    if (ix.ndim!=1 or not ix.size or ix.dtype.kind not in "iu"
            or np.any(ix<0) or np.any(ix>=len(A)) or len(np.unique(ix))!=len(ix)):
        raise ValueError("Invalid selected parameter indices")
    if coherent_hypotheses is not None and "corrected_white" in coherent_hypotheses:
        raise ValueError("Reserved white hypothesis name")
    U=A[ix]
    P=B@A
    N=M-P
    cross0=(W-P*v)@U.T
    geom0=(U*v)@U.T
    cases={}
    for name,C in {"corrected_white":base["corrected_white"],**base["coherent_hypotheses"]}.items():
        cross,G=cross0,geom0
        if name!="corrected_white":
            K=_covariance(coherent_hypotheses[name],len(v))
            cross=cross0+N@K@U.T
            G=geom0+U@K@U.T
        joint=np.block([[C,cross],[cross.T,G]])
        _scaled_joint_covariance(joint)
        cases[name]=dict(aperture_covariance=C,flux_parameter_cross=cross,
                         selected_parameter_covariance=G,joint_covariance=joint)
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                parameter_indices=ix.copy(),net_group_operator=N,cases=cases,
                covariance_components=base)


def conditional_joint_gls_covariance(flux_influence, geometry_influence,
                                     aperture_covariance, flux_geometry_cross,
                                     geometry_covariance, *, log_total_indices):
    """Propagate fixed local GLS influences with shared flux/geometry data.

    D and E must be derivatives of the same conditional GLS estimate with
    respect to aperture data and geometry, in explicitly matched units.
    The input covariance must include the cross block. Output magnitude
    errors use selected log-total-flux parameters (two ordered bands).
    No inference of derivatives, geometry re-fit or calibrated intervals.
    """
    D,E,C,X,G=map(lambda a:np.asarray(a,float),(flux_influence,geometry_influence,
                        aperture_covariance,flux_geometry_cross,geometry_covariance))
    ix=np.asarray(log_total_indices)
    if (D.ndim!=2 or E.ndim!=2 or not D.size or not E.size or len(D)!=len(E)
            or C.shape!=(D.shape[1],)*2 or G.shape!=(E.shape[1],)*2
            or X.shape!=(D.shape[1],E.shape[1])
            or not all(np.isfinite(a).all() for a in (D,E,C,X,G))
            or ix.shape!=(2,) or ix.dtype.kind not in "iu"
            or np.any(ix<0) or np.any(ix>=len(D)) or ix[0]==ix[1]):
        raise ValueError("Invalid joint GLS operands")
    CJ=_scaled_joint_covariance(np.block([[C,X],[X.T,G]]))
    J=np.hstack((D,E))
    fixed=D@C@D.T
    geom=E@G@E.T
    co=D@X@E.T
    cov=J@CJ@J.T
    np.testing.assert_allclose(cov,fixed+geom+co+co.T,rtol=1e-9,atol=1e-10)
    cov=(cov+cov.T)/2
    _scaled_joint_covariance(cov)
    mag=cov[np.ix_(ix,ix)]*(2.5/np.log(10.))**2
    col=np.array([1.,-1.])
    sd=np.sqrt(np.maximum(np.diag(mag),0.))
    cs=float(np.sqrt(max(col@mag@col,0.)))
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                fixed_geometry_covariance=fixed,geometry_term=geom,
                flux_geometry_cross_term=co,parameter_covariance=cov,
                total_mag_covariance=mag,total_mag_sd=sd,total_color_sd=cs)

def conditional_restoration_geometry_covariance(
        raw_white, raw_group_cross_white, group_variance, parameter_response,
        net_subtraction_jacobian, raw_group_response, *, relative_step_change,
        parameter_indices, cumulative_error, band_order, coherent_hypotheses):
    """RECOVERY-13i fixed-donor flux/geometry covariance and truth diagnostics.

    Inputs are ordered native overlap operands and a previously checked
    net subtraction derivative B-H, including free geometry. The caller
    supplies the relative Frobenius difference between the two integrated
    fallback derivative stencils (coarse minus fine, divided by fine norm).
    The historical .02 derivative gate is retained. Donor assignments,
    support, fit influence, noise hypotheses and covariance weights are
    held fixed. No variance for discrete switches or extra pixel noise.

    cumulative_error is signed estimate minus truth in (aperture,band)
    order, for diagnostics only; never used to construct covariance.
    No calibrated coverage or independent validation is implied.
    """
    bands=tuple(band_order)
    err=np.asarray(cumulative_error,float)
    change=float(relative_step_change)
    V=np.asarray(raw_white,float)
    if (isinstance(band_order,str) or len(bands)!=2 or len(set(bands))!=2
            or any(not isinstance(b,str) or not b.strip() for b in bands)
            or err.ndim!=2 or err.shape[1]!=2 or not err.size
            or V.shape!=(err.size,err.size) or not np.isfinite(err).all()
            or not np.isfinite(change) or change<0):
        raise ValueError("Invalid restoration covariance diagnostic operands")
    meta=dict(science_adopted=False,covariance_calibrated=False,
              independent_validation=False,band_order=bands)
    if change>.02:
        return dict(status="BLOCKED_FALLBACK_DERIVATIVE",relative_step_change=change,**meta)
    got=conditional_joint_aperture_parameter_covariance(
        V,raw_group_cross_white,group_variance,parameter_response,
        net_subtraction_jacobian,raw_group_response,
        parameter_indices=parameter_indices,coherent_hypotheses=coherent_hypotheses)
    base=got["covariance_components"]
    components={k:base[k] for k in ("raw_white","fitted_correction_white",
                                   "raw_correction_cross_white","corrected_white")}
    components.update(base["coherent_hypotheses"])
    cases={}
    for name,row in got["cases"].items():
        C=row["aperture_covariance"]
        CJ=row["joint_covariance"]
        scale=np.sqrt(np.maximum(np.diag(CJ),0.))
        if np.any(scale<=0):
            cases[name]=dict(status="BLOCKED_JOINT_COVARIANCE")
            continue
        eigen=np.linalg.eigvalsh(CJ/scale[:,None]/scale[None,:])
        if eigen[0]<-1e-8:
            cases[name]=dict(status="BLOCKED_JOINT_COVARIANCE",
                             minimum_scaled_eigenvalue=float(eigen[0]))
            continue
        sd=np.sqrt(np.diag(C)).reshape(err.shape)
        cases[name]=dict(status="CONDITIONAL_APERTURE_COVARIANCE",flux_covariance=C,
            flux_geometry_cross=row["flux_parameter_cross"],
            geometry_covariance=row["selected_parameter_covariance"],
            minimum_scaled_eigenvalue=float(eigen[0]),aperture_sigma_nMgy=sd,
            aperture_inside_sigma=abs(err)<=sd)
    return dict(status="CONDITIONAL_FIXED_DONOR_RESPONSE",relative_step_change=change,
                net_group_operator=got["net_group_operator"],
                covariance_components=components,cases=cases,**meta)
