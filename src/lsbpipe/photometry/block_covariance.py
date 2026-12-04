"""Conditional spatial block covariance, including fitted sky/halo influence.

The block model is a sensitivity hypothesis, not a calibrated detector-noise
model. All bands use the same explicitly ordered tile identities and coordinate
system; no missing tile measurements are synthesized here.
"""
from __future__ import annotations

import numpy as np
from scipy.spatial.distance import cdist

from .uncertainty_budget import _covariance, STATUS


def correction_influence(ring_counts, sky_design_sums, halo_template_sums,
                         sky_influence, halo_influence, *, training_tiles):
    """Linear response of signed ring flux to the mean of every block.

    Influence arrays are derivatives of fitted sky coefficients and halo
    amplitude with respect to all block means, including sky/halo coupling.
    Observed ring counts and training tiles must have disjoint footprints.
    Inputs use the same ordered tile IDs; sky design sums and halo sums
    are evaluated on exactly the valid pixels used in ring_counts.
    """
    c,x,h,b,a=map(lambda v:np.asarray(v,dtype=float),
                (ring_counts,sky_design_sums,halo_template_sums,
                 sky_influence,halo_influence))
    if c.ndim!=2 or min(c.shape)<1:
        raise ValueError("Expected nonempty ring by tile counts")
    nr,nt=c.shape
    if (x.ndim!=2 or x.shape[0]!=nr or b.shape!=(x.shape[1],nt)
            or h.shape!=(nr,) or a.shape!=(nt,)):
        raise ValueError("Inconsistent correction influence dimensions")
    if (not all(np.isfinite(v).all() for v in (c,x,h,b,a))
            or np.any(c<0) or np.any(c!=np.floor(c)) or np.any(h<0)):
        raise ValueError("Invalid count, design or influence arrays")
    t=np.asarray(training_tiles)
    if t.shape!=(nt,) or t.dtype.kind!="b":
        raise ValueError("Explicit Boolean training tile selection required")
    if np.any(c[:,t]!=0) or np.any(b[:,~t]!=0) or np.any(a[~t]!=0):
        raise ValueError("Training and observed footprints must be disjoint")
    return c-x@b-np.outer(h,a)


def within_tile_diagonal_remainder(ring_tile_variance):
    """Conditional IVAR component orthogonal to each tile sum.

    For independent pixel errors with variances summed over disjoint rings,
    subtract the covariance explained by the total of those same pixels
    in each tile. This is NOT the covariance of an arbitrary block estimator.
    """
    v=np.asarray(ring_tile_variance,dtype=float)
    if v.ndim!=2 or min(v.shape)<1 or not np.isfinite(v).all() or np.any(v<0):
        raise ValueError("Expected finite nonnegative ring by tile IVAR variances")
    total=v.sum(axis=0)
    use=total>0
    w=v[:,use]/np.sqrt(total[use])
    # Pairwise Laplacian form avoids subtracting almost equal diagonal
    # terms, including the exact single-ring/zero-remainder case.
    d=-(w@w.T)
    np.fill_diagonal(d,0.)
    np.fill_diagonal(d,-d.sum(axis=1))
    return (d+d.T)/2


def conditional_block_covariance(tile_xy_arcsec, operators, band_scales,
                                 band_correlation, diagonal_remainders, *,
                                 band_order, length_arcsec, mix, max_tiles=4096):
    """C_ij = scale_i scale_j rho_ij L_i K L_j^T plus within-tile terms.

    K = mix exp(-distance/length) + (1-mix) I. The band correlation
    and robust block-mean scales are explicit caller inputs; no inference
    of spatial stationarity or calibration is claimed.
    """
    xy=np.asarray(tile_xy_arcsec,dtype=float)
    bands=tuple(band_order)
    scales=np.asarray(band_scales,dtype=float)
    length,m=float(length_arcsec),float(mix)
    if (xy.ndim!=2 or xy.shape[1]!=2 or not len(xy) or
            not isinstance(max_tiles,int) or len(xy)>max_tiles
            or not np.isfinite(xy).all() or len(np.unique(xy,axis=0))!=len(xy)):
        raise ValueError("Unique finite tile coordinates and explicit memory budget required")
    if (not bands or len(set(bands))!=len(bands) or
            any(not isinstance(b,str) or not b for b in bands)
            or scales.shape!=(len(bands),) or not np.isfinite(scales).all()
            or np.any(scales<=0) or not np.isfinite(length) or length<=0
            or not np.isfinite(m) or not 0<=m<=1):
        raise ValueError("Invalid band order, block scales or kernel hypothesis")
    rho=_covariance(band_correlation,len(bands))
    if not np.allclose(np.diag(rho),1.,rtol=0,atol=1e-12):
        raise ValueError("Band correlation diagonal must equal one")
    ops=tuple(np.asarray(v,dtype=float) for v in operators)
    rem=tuple(diagonal_remainders)
    if len(ops)!=len(bands) or len(rem)!=len(bands):
        raise ValueError("Each ordered band requires an operator and remainder")
    if any(v.ndim!=2 or not v.shape[0] or v.shape[1]!=len(xy)
           or not np.isfinite(v).all() for v in ops):
        raise ValueError("Incompatible tile operator")
    rem=tuple(_covariance(v,o.shape[0]) for v,o in zip(rem,ops))
    k=cdist(xy,xy)
    k/=(-length)
    np.exp(k,out=k)
    k*=m
    k.flat[::len(xy)+1]+=1-m
    rows=[]
    projected=[o@k for o in ops]
    for i,oi in enumerate(ops):
        row=[]
        for j,oj in enumerate(ops):
            block=scales[i]*scales[j]*rho[i,j]*(projected[i]@oj.T)
            if i==j:
                block+=rem[i]
            row.append(block)
        rows.append(row)
    c=np.block(rows)
    c=_covariance((c+c.T)/2,len(c))
    return {"status":STATUS,"covariance":c,"band_order":bands,
            "ring_counts_by_band":tuple(o.shape[0] for o in ops),
            "length_arcsec":length,"mix":m,"n_tiles":len(xy),
            "covariance_calibrated":False}


def paired_control_statistics(residuals, *, band_order, tile_ids, minimum_tiles, clip_sigma):
    """Robust marginal scales and PSD sample correlation on matched far tiles.

    Rows must represent the same disjoint control footprints in every band.
    Clip and minimum count are explicit diagnostic choices, not calibration.
    No assumption of independent samples or effective degrees of freedom.
    """
    r=np.asarray(residuals,dtype=float)
    bands=tuple(band_order)
    ids=tuple(tile_ids)
    clip=float(clip_sigma)
    if (r.ndim!=2 or r.shape[1]!=len(bands) or not bands or len(set(bands))!=len(bands)
            or len(ids)!=len(r) or len(set(ids))!=len(ids) or not np.isfinite(r).all()
            or not isinstance(minimum_tiles,int) or minimum_tiles<max(3,len(bands)+1)
            or len(r)<minimum_tiles or not np.isfinite(clip) or clip<=0):
        raise ValueError("Insufficient matched finite control tiles or invalid configuration")
    center=np.median(r,axis=0)
    scale=1.4826*np.median(np.abs(r-center),axis=0)
    if np.any(scale<=0) or not np.isfinite(scale).all():
        raise ValueError("Degenerate robust control scale")
    z=np.clip((r-center)/scale,-clip,clip)
    z-=z.mean(axis=0)
    norm=np.linalg.norm(z,axis=0)
    if np.any(norm<=0) or not np.isfinite(norm).all():
        raise ValueError("Degenerate matched control correlation")
    unit=z/norm
    rho=_covariance(unit.T@unit,len(bands))
    return {"status":STATUS,"band_order":bands,"n_matched_tiles":len(r),
            "scales":scale,"correlation":rho,"clip_sigma":clip,
            "covariance_calibrated":False}


def split_control_block_noise(scales, correlation, formal_mean_variances):
    """Separate an explicit independent-IVAR component from control scatter.

    A conditional additive model: total control covariance = coherent
    block covariance + independent formal mean variance. Subtract the
    median formal variance per band, and reject a nonpositive/indefinite
    result rather than clipping eigenvalues or silently using a zero term.
    The empirical estimates remain sensitivity hypotheses.
    """
    s=np.asarray(scales,dtype=float)
    v=np.asarray(formal_mean_variances,dtype=float)
    if (s.ndim!=1 or not len(s) or not np.isfinite(s).all() or np.any(s<=0)
            or v.ndim!=2 or v.shape[1]!=len(s) or not len(v)
            or not np.isfinite(v).all() or np.any(v<=0)):
        raise ValueError("Positive finite control scales and mean variances required")
    rho=_covariance(correlation,len(s))
    if not np.allclose(np.diag(rho),1.,rtol=0,atol=1e-12):
        raise ValueError("Expected a correlation matrix")
    white=np.median(v,axis=0)
    coherent=_covariance(rho*np.outer(s,s)-np.diag(white),len(s))
    if np.any(np.diag(coherent)<=0):
        raise ValueError("Coherent block variance not resolved above formal IVAR")
    sig=np.sqrt(np.diag(coherent))
    return {"status":STATUS,"coherent_scales":sig,
            "coherent_correlation":coherent/np.outer(sig,sig),
            "formal_mean_variance_median":white,"covariance_calibrated":False}


def independent_ivar_covariance(ring_variances, correction_operator, training_mean_variances):
    """Exact linear propagation conditional on independent native pixels.

    Ring sums and fitted training tile means have disjoint support. The
    correction operator contains sky and halo influence, including their
    shared training data. No cross-band white covariance is assumed.
    """
    v=np.asarray(ring_variances,dtype=float)
    q=np.asarray(correction_operator,dtype=float)
    t=np.asarray(training_mean_variances,dtype=float)
    if (v.ndim!=1 or not len(v) or q.ndim!=2 or q.shape[0]!=len(v)
            or t.shape!=(q.shape[1],) or not all(np.isfinite(a).all() for a in (v,q,t))
            or np.any(v<=0) or np.any(t<0)):
        raise ValueError("Invalid formal ring/training variance arrays")
    d=np.diag(v)+(q*t)@q.T
    return _covariance((d+d.T)/2,len(v))


def validate_far_background(frames, fits, split, *, length_arcsec, mix,
                            minimum_tiles, max_tiles=4096):
    """Conditional predictive check on matched far tiles excluded from calibration.

    L = selection - X_eval B (frozen Huber plane influence). Propagate both
    training/evaluation spatial correlations and independent formal variances.
    The calibration residual scatter still includes plane uncertainty; this
    is a diagnostic, not a calibrated target aperture or independent trial.
    """
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    bands=tuple(f.band for f in frames)
    size=fits[0]["block_size"]
    maps=[]; inputs=[]; train_sets=[]; cal_sets=[]
    for f,h in zip(frames,fits):
        keys=[tuple(map(int,k)) for k in h["block_xy"]]
        train=np.asarray(h["far"])|np.asarray(h["near"])
        cal=np.asarray(h["far_control"])
        held=np.asarray(h["far_validation"])
        if (len(set(keys))!=len(keys) or any(m.shape!=(len(keys),) or m.dtype.kind!="b"
                for m in (train,cal,held)) or np.any((train&cal)|(train&held)|(cal&held))):
            raise ValueError("Training, calibration and validation tiles must be disjoint")
        train_sets.append({keys[i] for i in np.flatnonzero(train)})
        cal_sets.append({keys[i] for i in np.flatnonzero(cal)})
        maps.append({keys[i]:(h["block_footprint_sha256"][i],i) for i in np.flatnonzero(held)})
        inputs.append(keys)
    train_union=set.union(*train_sets)
    cal_union=set.union(*cal_sets)
    if train_union&cal_union or (train_union|cal_union)&set.union(*(set(m) for m in maps)):
        raise ValueError("Cross-band block role leakage")
    matched=sorted(set.intersection(*(set(m) for m in maps)))
    matched=[k for k in matched if len({m[k][0] for m in maps})==1]
    if len(matched)<minimum_tiles:
        raise ValueError("Insufficient matched external validation tiles")
    tiles=sorted(train_union|set(matched))
    if len(tiles)>max_tiles:
        raise ValueError("Validation exceeds tile budget")
    lookup={k:i for i,k in enumerate(tiles)}
    ops=[]; white=[]; residuals=[]
    for h,keys,m in zip(fits,inputs,maps):
        ix=np.asarray([m[k][1] for k in matched])
        design=np.asarray(h["block_sky_design"])
        b=np.asarray(h["sky_influence"])
        q=-design[ix]@b
        # Every nonzero influence must point only to training, never
        # calibration or validation. Selection and correction are disjoint.
        tr=np.flatnonzero(h["far"])
        if np.any(q[:,~np.asarray(h["far"])]!=0):
            raise ValueError("Sky influence outside far training")
        l=np.zeros((len(ix),len(tiles)))
        l[np.arange(len(ix)),[lookup[k] for k in matched]]=1.
        l[:,[lookup[keys[i]] for i in tr]]=q[:,tr]
        v=np.asarray(h["block_formal_mean_variance"])
        white.append(np.diag(v[ix])+(q*v)@q.T)
        ops.append(l)
        residuals.append(np.asarray(h["block_means"])[ix]-design[ix]@h["sky_coefficients"])
    xy=np.asarray(tiles,dtype=float)+(size-1)/2
    sky=frames[0].wcs.pixel_to_world(xy[:,0],xy[:,1]).icrs
    anchor=SkyCoord(*fits[0]["star_icrs"],unit=u.deg,frame="icrs")
    rad=anchor.separation(sky).arcsec
    pa=anchor.position_angle(sky).rad
    c=conditional_block_covariance(np.column_stack((rad*np.sin(pa),rad*np.cos(pa))),
        ops,split["coherent_scales"],split["coherent_correlation"],white,
        band_order=bands,length_arcsec=length_arcsec,mix=mix,max_tiles=max_tiles)["covariance"]
    n=len(matched)
    e=np.asarray(residuals)
    sig=np.sqrt(np.diag(c)).reshape(len(bands),n)
    z=e/sig
    from scipy.stats import chi2
    joint=[]
    for i in range(n):
        idx=np.arange(len(bands))*n+i
        joint.append(float(e[:,i]@np.linalg.solve(c[np.ix_(idx,idx)],e[:,i])))
    # Aggregate disjoint complete 2x2 tile groups in the same native grid.
    group_ids={}
    for i,(x,y) in enumerate(matched):
        group_ids.setdefault((x//(2*size),y//(2*size)),[]).append(i)
    groups=[v for v in group_ids.values() if len(v)==4]
    def summarize(e,sig):
        z=e/sig
        return {b:{"rms_standardized":float(np.sqrt(np.mean(z[i]**2))),
                   "mean_standardized":float(z[i].mean()),
                   "fraction_within_1p96":float(np.mean(np.abs(z[i])<=1.96))}
                for i,b in enumerate(bands)}
    group_summary=None
    if groups:
        ge=np.asarray([e[:,g].mean(axis=1) for g in groups]).T
        gs=np.asarray([[np.sqrt(c[np.ix_(np.asarray(g)+i*n,np.asarray(g)+i*n)].sum())/4
                        for g in groups] for i in range(len(bands))])
        group_summary={"n_groups":len(groups),"bands":summarize(ge,gs)}
    return {"status":STATUS,"covariance_calibrated":False,
            "n_matched_validation_tiles":n,"tile_xy_native":matched,
            "band_order":bands,"residual_nMgy_per_pixel":e,
            "predictive_sigma_nMgy_per_pixel":sig,"bands":summarize(e,sig),
            "joint_fraction_within_nominal_95":float(np.mean(np.asarray(joint)<=chi2.ppf(.95,len(bands)))),
            "complete_2x2_tile_groups":group_summary,
            "includes_frozen_plane_influence":True,
            "noise_parameter_uncertainty_propagated":False,
            "independent_trials":False}


def native_scene_block_covariance(frames, records, halo_fits, *,
                                  length_arcsec, mix, minimum_control_tiles,
                                  clip_sigma, max_tiles=4096):
    """Build an additive conditional covariance from exact native ring support.

    Each halo fit must be the independent sky/halo fit whose corrections
    were used in the corresponding annular record. Far held-out controls
    must have identical tile locations AND valid-pixel footprints across
    bands. The common spatial component is assumed uniform within a tile;
    formal IVAR is treated as independent pixel noise. Neither assumption
    constitutes a calibrated coadd covariance. Compact source corrections
    and geometry remain fixed.
    """
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from .contracts import NativeBandFrame
    from .native_annular_diagnostic import numeric_sha256, annular_record_sha256
    from .stellar_contamination import compact_halo_template

    frames,records,halo_fits=map(tuple,(frames,records,halo_fits))
    if not frames or len(frames)!=len(records) or len(frames)!=len(halo_fits):
        raise ValueError("One native record and halo fit per band required")
    if any(not isinstance(f,NativeBandFrame) for f in frames):
        raise ValueError("Validated native frames required")
    first=records[0]
    bands=tuple(f.band for f in frames)
    if len(set(bands))!=len(bands):
        raise ValueError("Repeated band")
    size=halo_fits[0]["block_size"]
    if not isinstance(size,int) or size<2:
        raise ValueError("Invalid block size")
    if not isinstance(max_tiles,int) or max_tiles<1:
        raise ValueError("Invalid tile budget")
    policies={h.get("noise_role_policy","LEGACY_SECTOR_CONTROL") for h in halo_fits}
    if len(policies)!=1 or not policies<= {"LEGACY_SECTOR_CONTROL","DISTRIBUTED_MACROBLOCK_CALIBRATION"}:
        raise ValueError("Inconsistent covariance block role policy")
    policy=next(iter(policies))
    if policy=="DISTRIBUTED_MACROBLOCK_CALIBRATION" and len({
            (h["calibration_macroblock_tiles"],h["calibration_parity"]) for h in halo_fits})!=1:
        raise ValueError("Inconsistent distributed calibration split")
    nr=len(first["ring_edges_arcsec"])-1
    tile_sets=[]; band_inputs=[]; control_maps=[]
    for frame,rec,fit in zip(frames,records,halo_fits):
        if (rec["status"]!=STATUS or fit["status"]!=STATUS
                or rec["dataset_id"]!=frame.dataset_id or fit["dataset_id"]!=frame.dataset_id
                or rec["grid_id"]!=frame.native_grid_fingerprint or fit["grid_id"]!=rec["grid_id"]
                or rec["native_input_sha256"]!=frame.native_input_sha256
                or fit["native_input_sha256"]!=rec["native_input_sha256"]
                or frame.dataset_id.rsplit("/",1)[0]!=frames[0].dataset_id.rsplit("/",1)[0]
                or rec["grid_id"]!=first["grid_id"] or rec["valid_sha256"]!=first["valid_sha256"]
                or rec["ring_index_sha256"]!=first["ring_index_sha256"]
                or rec["geometry"]!=first["geometry"] or rec["anchor_icrs"]!=first["anchor_icrs"]
                or not np.array_equal(rec["ring_edges_arcsec"],first["ring_edges_arcsec"])
                or fit["block_size"]!=size):
            raise ValueError("Native grid, band, geometry, support or block identity mismatch")
        corr={c["kind"]:c["sha256"] for c in rec["corrections"]}
        if (corr.get("residual_sky")!=fit["sky"].sha256
                or corr.get("stellar_halo")!=fit["halo"].sha256
                or corr.get("compact_sources")!=fit["compact_sources_sha256"]):
            raise ValueError("Annular record used different contamination corrections")
        ring=np.asarray(rec.get("ring_index"))
        if (ring.shape!=frame.shape or ring.dtype.kind not in "iu"
                or numeric_sha256(ring)!=rec["ring_index_sha256"]
                or np.any(ring < -1) or np.any(ring>=nr)):
            raise ValueError("Retain the exact native pixel ring support first")
        yy,xx=np.nonzero(ring>=0)
        rr=ring[yy,xx]
        if not len(rr) or not np.array_equal(np.bincount(rr,minlength=nr),rec["valid_pixel_count"]):
            raise ValueError("Ring support count mismatch")
        iv=frame.invvar_nMgy2[yy,xx]
        if not np.isfinite(iv).all() or np.any(iv<=0):
            raise ValueError("Invalid native IVAR on ring support")
        variances=np.bincount(rr,weights=1/iv,minlength=nr)
        if not np.allclose(variances,rec["formal_diagonal_variance_nMgy2"],rtol=1e-10,atol=1e-15):
            raise ValueError("Ring support variance mismatch")
        # The same sky-offset coordinates and analytic basis as the fit.
        star=SkyCoord(*fit["star_icrs"],unit=u.deg,frame="icrs")
        sky=frame.wcs.pixel_to_world(xx,yy).icrs
        rad=star.separation(sky).arcsec
        pa=star.position_angle(sky).rad
        h=compact_halo_template(rad,cutoff_arcsec=fit["cutoff_arcsec"],
            power=fit["power"],pivot_arcsec=fit["pivot_arcsec"],core_arcsec=fit["core_arcsec"])
        if not np.isfinite(h).all():
            raise ValueError("Observed ring intersects excluded stellar core")
        sums=[np.bincount(rr,minlength=nr)]
        if fit["sky_degree"]==1:
            for val in (rad*np.sin(pa),rad*np.cos(pa)):
                sums.append(np.bincount(rr,weights=val/fit["far_star_guard_arcsec"],minlength=nr))
        design=np.asarray(sums,dtype=float).T
        halo=np.bincount(rr,weights=h,minlength=nr)
        # Check the reconstructed bases against the exact correction rasters.
        if not np.allclose(design@fit["sky_coefficients"],
                np.bincount(rr,weights=fit["sky"].values[yy,xx],minlength=nr),rtol=1e-9,atol=1e-10):
            raise ValueError("Sky design does not reproduce the applied correction")
        if not np.allclose(halo*fit["amplitude"],
                np.bincount(rr,weights=fit["halo"].values[yy,xx],minlength=nr),rtol=1e-9,atol=1e-10):
            raise ValueError("Halo template does not reproduce the applied correction")
        nt=len(fit["block_xy"])
        bxy=np.asarray(fit["block_xy"])
        if (bxy.shape!=(nt,2) or bxy.dtype.kind not in "iu" or np.any(bxy<0)
                or np.any(bxy%size) or np.any(bxy[:,0]+size>frame.shape[1])
                or np.any(bxy[:,1]+size>frame.shape[0])):
            raise ValueError("Invalid fitted block coordinates")
        keys=[tuple(map(int,row)) for row in bxy]
        if len(set(keys))!=nt:
            raise ValueError("Repeated fitted block")
        train=np.asarray(fit["far"])|np.asarray(fit["near"])
        held=np.asarray(fit["far_control"])
        if train.shape!=(nt,) or held.shape!=(nt,) or train.dtype.kind!="b" or held.dtype.kind!="b" or np.any(train&held):
            raise ValueError("Invalid disjoint block roles")
        b=np.asarray(fit["sky_influence"],dtype=float)
        a=np.asarray(fit["halo_influence"],dtype=float)
        if b.shape!=(design.shape[1],nt) or a.shape!=(nt,) or np.any(b[:,~train]!=0) or np.any(a[~train]!=0):
            raise ValueError("Invalid fitted influence support")
        q= -design@b-np.outer(halo,a)
        v=np.asarray(fit["block_formal_mean_variance"],dtype=float)
        if v.shape!=(nt,) or not np.isfinite(v).all() or np.any(v<=0):
            raise ValueError("Missing formal block variance")
        # Integer tile indices include incomplete edge tiles for observations.
        obs_xy=np.column_stack((xx//size*size,yy//size*size))
        obs_keys,inv=np.unique(obs_xy,axis=0,return_inverse=True)
        obs_keys=[tuple(map(int,row)) for row in obs_keys]
        validation=np.asarray(fit.get("far_validation",np.zeros(nt,dtype=bool)))
        if (validation.shape!=(nt,) or validation.dtype.kind!="b" or
                np.any(validation&(train|held))):
            raise ValueError("Invalid far validation block roles")
        if set(obs_keys)&{keys[i] for i in np.flatnonzero(train|held|validation)}:
            raise ValueError("Observed ring intersects training or far-control tile")
        counts=np.bincount(rr*len(obs_keys)+inv,minlength=nr*len(obs_keys)).reshape(nr,-1)
        used=set(obs_keys)|{keys[i] for i in np.flatnonzero(train)}
        tile_sets.append(used)
        band_inputs.append((obs_keys,counts,keys,q,train,independent_ivar_covariance(variances,q,v)))
        residual=np.asarray(fit["block_means"])-np.asarray(fit["block_sky_design"])@fit["sky_coefficients"]
        fingerprints=tuple(fit["block_footprint_sha256"])
        if residual.shape!=(nt,) or len(fingerprints)!=nt:
            raise ValueError("Incomplete control block provenance")
        control_maps.append({keys[i]:(fingerprints[i],residual[i],v[i])
                             for i in np.flatnonzero(held)})
    matched=set(control_maps[0])
    for m in control_maps[1:]:
        matched &= set(m)
    matched=sorted(k for k in matched if len({m[k][0] for m in control_maps})==1)
    if not matched:
        raise ValueError("No far-control tiles with identical native support")
    control=np.array([[m[k][1] for m in control_maps] for k in matched])
    formal=np.array([[m[k][2] for m in control_maps] for k in matched])
    stats=paired_control_statistics(control,band_order=bands,tile_ids=matched,
                                    minimum_tiles=minimum_control_tiles,clip_sigma=clip_sigma)
    split=split_control_block_noise(stats["scales"],stats["correlation"],formal)
    tiles=sorted(set.union(*tile_sets))
    if len(tiles)>max_tiles:
        raise ValueError("Native covariance exceeds tile budget")
    lookup={k:i for i,k in enumerate(tiles)}
    ops=[]; white=[]
    for obs,counts,keys,q,train,d in band_inputs:
        l=np.zeros((nr,len(tiles)))
        l[:,[lookup[k] for k in obs]]=counts
        ix=np.flatnonzero(train)
        l[:,[lookup[keys[i]] for i in ix]]+=q[:,ix]
        ops.append(l);white.append(d)
    xy=np.asarray(tiles,dtype=float)+(size-1)/2
    # Incomplete observed edge tiles use their nominal tile centers.
    sky=frames[0].wcs.pixel_to_world(xy[:,0],xy[:,1]).icrs
    anchor=SkyCoord(*first["anchor_icrs"],unit=u.deg,frame="icrs")
    rad=anchor.separation(sky).arcsec
    pa=anchor.position_angle(sky).rad
    result=conditional_block_covariance(np.column_stack((rad*np.sin(pa),rad*np.cos(pa))),
        ops,split["coherent_scales"],split["coherent_correlation"],white,
        band_order=bands,length_arcsec=length_arcsec,mix=mix,max_tiles=max_tiles)
    result.update({"record_sha256":tuple(annular_record_sha256(r) for r in records),
                   "matched_far_control_tiles":matched,"n_matched_far_controls":len(matched),
                   "tile_xy_native":tiles,"block_size":size,"control_statistics":stats,
                   "noise_split":split,"independent_ivar_covariances":white,
                   "covariance_model":"ADDITIVE_COHERENT_TILE_AND_INDEPENDENT_IVAR",
                   "control_sky_prediction_uncertainty_not_removed":True,
                   "noise_role_policy":policy,
                   "external_validation":None})
    if policy=="DISTRIBUTED_MACROBLOCK_CALIBRATION":
        result["external_validation"]=validate_far_background(frames,halo_fits,split,
            length_arcsec=length_arcsec,mix=mix,minimum_tiles=minimum_control_tiles,max_tiles=max_tiles)
    return result


def native_aperture_group_overlap(radius, support, groups, counts, ivars, edges, *,
                                  band_order, grid_id, external_variances):
    """TOTAL-10b raw aperture/group overlap for disjoint native pixel groups.

    All arrays must refer to a caller-verified common native grid and
    fixed operation-specific support. Group labels -1 denote excluded
    pixels; other labels are consecutive indices into counts. The aperture
    support must be a subset of grouped pixels. Radii/edges are in arcsec,
    IVAR in inverse squared nMgy/pixel; retained pixel fluxes are not used.

    Rows of V,W,M interleave bands within each cumulative pixel-center
    aperture. Columns of W,M and entries of v interleave bands within
    target groups, followed by external groups in explicit band order.
    External group variances are caller-provided, with independent white
    noise and disjoint footprints from target and other external groups
    as prerequisites; this function cannot verify those external masks.
    W = Cov(raw aperture sum, group mean); M is the response of raw
    aperture flux to a spatially constant offset per native group.
    This is not a fractional aperture operator or a calibrated noise model.
    """
    from collections.abc import Mapping

    r,e = np.asarray(radius,float),np.asarray(edges,float)
    keep,g,n = map(np.asarray,(support,groups,counts))
    bands = tuple(band_order)
    if (not bands or any(not isinstance(b,str) or not b for b in bands)
            or len(set(bands)) != len(bands)
            or not isinstance(grid_id,str) or not grid_id.strip()
            or not isinstance(ivars,Mapping) or set(ivars) != set(bands)
            or not isinstance(external_variances,Mapping)
            or set(external_variances) != set(bands)):
        raise ValueError("Explicit band order, mappings and grid identity required")
    if (r.ndim != 2 or min(r.shape)<3 or not np.isfinite(r).all()
            or np.any(r<0) or keep.shape != r.shape or keep.dtype.kind != "b"
            or g.shape != r.shape or g.dtype.kind != "i"
            or n.ndim != 1 or not n.size or n.dtype.kind not in "iu"
            or np.any(n<=0) or np.any(g < -1) or np.any(g >= len(n))
            or e.ndim != 1 or len(e)<2 or not np.isfinite(e).all()
            or e[0]!=0 or np.any(np.diff(e)<=0)):
        raise ValueError("Invalid aperture geometry, Boolean support or group labels")
    grouped = g >= 0
    domain = r < e[-1]
    if np.any(keep & (~grouped | ~domain)):
        raise ValueError("Aperture support outside grouped reference")
    if np.any(domain[0]) or np.any(domain[-1]) or np.any(domain[:,0]) or np.any(domain[:,-1]):
        raise ValueError("Geometric aperture touches crop boundary")
    if not np.array_equal(np.bincount(g[grouped],minlength=len(n)),n):
        raise ValueError("Native group count mismatch")
    if np.any(np.bincount(np.searchsorted(e,r[domain],side="right")-1,
                          minlength=len(e)-1)<=0):
        raise ValueError("Empty geometric ring")
    nb,nt,nr = len(bands),len(n),len(e)-1
    ext = [np.asarray(external_variances[b],float) for b in bands]
    if any(a.ndim!=1 or not np.isfinite(a).all() or np.any(a<=0) for a in ext):
        raise ValueError("Invalid external formal variance")
    ng = nb*nt + sum(len(a) for a in ext)
    V = np.zeros((nr*nb,nr*nb))
    W = np.zeros((nr*nb,ng))
    M = np.zeros_like(W)
    gv = np.empty((nt,nb))
    for j,b in enumerate(bands):
        iv = np.asarray(ivars[b])
        if (iv.shape!=r.shape or iv.dtype.kind not in "fiu"
                or not np.isfinite(iv[grouped]).all() or np.any(iv[grouped]<=0)):
            raise ValueError("Invalid IVAR on grouped support")
        # Retain frozen native reciprocal arithmetic, including float32.
        variance = np.zeros(r.shape,dtype=float)
        variance[grouped] = 1./iv[grouped]
        if not np.isfinite(variance[grouped]).all() or np.any(variance[grouped]<=0):
            raise ValueError("Invalid native reciprocal IVAR")
        gv[:,j] = np.bincount(g[grouped],weights=variance[grouped],minlength=nt)/n**2
        # Use disjoint ring sums for V, matching TOTAL-10a accumulation.
        ring = np.searchsorted(e,r[keep],side="right")-1
        cv = np.cumsum(np.bincount(ring,weights=variance[keep],minlength=nr))
        V[j::nb,j::nb] = np.minimum.outer(cv,cv)
        for i,limit in enumerate(e[1:]):
            m = keep & (r<limit)
            ids = g[m]
            k = nb*i+j
            W[k,j:nb*nt:nb] = np.bincount(ids,weights=variance[m],minlength=nt)/n
            M[k,j:nb*nt:nb] = np.bincount(ids,minlength=nt)
    v = np.concatenate([gv.ravel(),*ext])
    if not all(np.isfinite(a).all() for a in (V,W,M,v)) or np.any(v<=0):
        raise ValueError("Invalid aperture/group covariance operands")
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                grid_id=grid_id,band_order=bands,edges_arcsec=e.copy(),
                target_group_counts=n.copy(),external_group_counts=tuple(len(a) for a in ext),
                raw_white=V,raw_group_cross_white=W,raw_group_response=M,
                group_variance=v)


def native_restored_aperture_operands(weights, groups, counts, ivars, templates,
                                      sky_units, fallback_derivatives,
                                      fallback_derivatives_half_step, *,
                                      band_order, grid_id, external_variances):
    """Fixed donor TOTAL-10e covariance operands and net subtraction derivative.

    weights is a native_restoration_weights record. L columns follow retained
    flattened C-order pixels; group means still use the FULL original grouped
    support, not only donors. Each IVAR is inverse squared nMgy/pixel.
    templates are native compact images per unit compact flux. sky_units are
    positive nMgy/pixel per unit scaled sky parameter, ordered by band.
    Each derivative mapping has shape (3,y,x) per band, for the convolved
    diffuse intensity derivatives in log(I0),log(Re),log(n); caller supplies
    the two finite-difference evaluations. Check the original integrated
    derivative step agreement, not the physical validity of the derivative.

    Output aperture rows interleave bands per cumulative aperture; group
    columns interleave bands per target group then external groups by band.
    Parameter columns are three log diffuse parameters per band, followed
    by compact fluxes in band order, then scaled constant skies. B subtracts
    the fitted sky/compact contribution to weighted observed light; H adds
    the missing diffuse model. Pass B-H to the TOTAL-10b propagation core.
    External mean variances and derivative provenance require independent
    caller checks, including common native WCS and disjoint external support.
    No new variance is assigned to reconstructed pixels.
    """
    from collections.abc import Mapping

    bands = tuple(band_order)
    if (not bands or any(not isinstance(b,str) or not b for b in bands)
            or len(set(bands))!=len(bands) or not isinstance(grid_id,str)
            or not grid_id.strip() or not isinstance(weights,Mapping)
            or weights.get("grid_id")!=grid_id
            or weights.get("status")!=STATUS
            or weights.get("science_adopted") is not False
            or weights.get("covariance_calibrated") is not False):
        raise ValueError("Explicit compatible restoration weights and band order required")
    maps = (ivars,templates,fallback_derivatives,fallback_derivatives_half_step,external_variances)
    if any(not isinstance(m,Mapping) or set(m)!=set(bands) for m in maps):
        raise ValueError("Explicit per-band operand mappings required")
    g,n = np.asarray(groups),np.asarray(counts)
    if (g.ndim!=2 or g.dtype.kind!="i" or n.ndim!=1 or not n.size
            or n.dtype.kind not in "iu" or np.any(n<=0)
            or np.any(g< -1) or np.any(g>=len(n))):
        raise ValueError("Invalid native group labels or counts")
    grouped = g>=0
    if not np.array_equal(np.bincount(g[grouped],minlength=len(n)),n):
        raise ValueError("Native group count mismatch")
    ids = np.asarray(weights["retained_flat_indices"])
    L = np.asarray(weights["observed_weights"],float)
    F = np.asarray(weights["fallback_masks"])
    edges = np.asarray(weights["edges_arcsec"],float)
    if (ids.ndim!=1 or ids.dtype.kind not in "iu" or np.any(ids<0)
            or np.any(ids>=g.size) or not np.array_equal(ids,np.unique(ids))
            or not grouped.ravel()[ids].all()
            or edges.ndim!=1 or len(edges)<2 or edges[0]!=0
            or not np.isfinite(edges).all() or np.any(np.diff(edges)<=0)
            or L.shape!=(len(edges)-1,len(ids)) or not np.isfinite(L).all()
            or np.any(L<0) or np.any(np.diff(L,axis=0)<0)
            or F.shape!=(len(edges)-1,)+g.shape or F.dtype.kind!="b"):
        raise ValueError("Invalid retained pixel weights or fallback masks")
    keep = np.zeros(g.size,bool)
    keep[ids] = True
    keep = keep.reshape(g.shape)
    if np.any(F&keep) or np.any(F[:-1]&~F[1:]):
        raise ValueError("Fallback masks overlap retained pixels or are not cumulative")
    donor = np.asarray(weights["donor_mask"])
    fallback = np.asarray(weights["model_fallback_mask"])
    if (donor.shape!=g.shape or donor.dtype.kind!="b"
            or fallback.shape!=g.shape or fallback.dtype.kind!="b"
            or np.any(donor&(keep|fallback)) or not np.array_equal(F[-1],fallback)):
        raise ValueError("Inconsistent donor and model fallback census")
    if (not np.allclose(L.sum(axis=1),weights["donor_weight_sum"],rtol=0,atol=1e-8)
            or not np.allclose(np.sum(L**2,axis=1),weights["donor_weight_squared_sum"],rtol=1e-12,atol=1e-12)
            or not np.isclose(L[-1].sum(),keep.sum()+donor.sum(),rtol=0,atol=1e-8)
            or np.any(L[-1]<1)):
        raise ValueError("Inconsistent restoration weight census")
    nb,nt,nr = len(bands),len(n),len(L)
    units = np.asarray(sky_units,float)
    ext = [np.asarray(external_variances[b],float) for b in bands]
    if (units.shape!=(nb,) or not np.isfinite(units).all() or np.any(units<=0)
            or any(a.ndim!=1 or not np.isfinite(a).all() or np.any(a<=0) for a in ext)):
        raise ValueError("Invalid scaled sky units or external variance")
    ng = nb*nt+sum(len(a) for a in ext)
    V = np.zeros((nr*nb,nr*nb))
    W = np.zeros((nr*nb,ng))
    M = np.zeros_like(W)
    B = np.zeros((nr*nb,5*nb))
    H,H2 = np.zeros_like(B),np.zeros_like(B)
    gv = np.empty((nt,nb))
    group_ids = g[keep]
    for j,b in enumerate(bands):
        iv = np.asarray(ivars[b])
        template = np.asarray(templates[b],float)
        dh = np.asarray(fallback_derivatives[b],float)
        dh2 = np.asarray(fallback_derivatives_half_step[b],float)
        if (iv.shape!=g.shape or iv.dtype.kind not in "fiu"
                or not np.isfinite(iv[grouped]).all() or np.any(iv[grouped]<=0)
                or template.shape!=g.shape or not np.isfinite(template[keep]).all()
                or dh.shape!=(3,)+g.shape or dh2.shape!=dh.shape
                or not np.isfinite(dh[:,fallback]).all() or not np.isfinite(dh2[:,fallback]).all()):
            raise ValueError("Invalid native IVAR, compact template or fallback derivatives")
        all_variance = 1./iv[grouped]
        variance = 1./iv[keep]
        if not np.isfinite(all_variance).all() or np.any(all_variance<=0):
            raise ValueError("Invalid native reciprocal IVAR")
        gv[:,j] = np.bincount(g[grouped],weights=all_variance,minlength=nt)/n**2
        V[j::nb,j::nb] = (L*variance)@L.T
        for i,w in enumerate(L):
            k = nb*i+j
            W[k,j:nb*nt:nb] = np.bincount(group_ids,weights=w*variance,minlength=nt)/n
            M[k,j:nb*nt:nb] = np.bincount(group_ids,weights=w,minlength=nt)
            B[k,3*nb+j] = w@template[keep]
            B[k,4*nb+j] = w.sum()*units[j]
            H[k,3*j:3*j+3] = [im[F[i]].sum() for im in dh]
            H2[k,3*j:3*j+3] = [im[F[i]].sum() for im in dh2]
    v = np.concatenate([gv.ravel(),*ext])
    if not all(np.isfinite(a).all() for a in (V,W,M,B,H,H2,v)) or np.any(v<=0):
        raise ValueError("Invalid restored covariance operands")
    if not np.allclose(H,H2,rtol=1e-5,atol=1e-6):
        raise ValueError("Integrated fallback derivative step disagreement")
    return dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                grid_id=grid_id,band_order=bands,edges_arcsec=edges.copy(),
                parameter_order=tuple((b,p) for b in bands for p in ("log_I0","log_Re","log_n"))
                    +tuple((b,"compact_flux") for b in bands)+tuple((b,"scaled_sky") for b in bands),
                target_group_counts=n.copy(),external_group_counts=tuple(len(a) for a in ext),
                raw_white=V,raw_group_cross_white=W,raw_group_response=M,group_variance=v,
                subtraction_jacobian=B,fallback_galaxy_jacobian=H,net_subtraction_jacobian=B-H,
                max_derivative_step_change=float(np.max(np.abs(H-H2))))
