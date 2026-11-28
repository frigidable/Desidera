"""Conditional translated-aperture transfer on reviewed native sky only."""
from __future__ import annotations

import numpy as np
from scipy.signal import fftconvolve

from lsbpipe.scene import MaskLayer, LayerKind
from .native_annular_diagnostic import common_native_validity, numeric_sha256
from .native_workflow import prepare_scene_candidates
from .block_covariance import (conditional_block_covariance,
    independent_ivar_covariance, paired_control_statistics, split_control_block_noise)
from .uncertainty_budget import STATUS


def select_translations(template, geometrical_safe, pixel_safe, *,
                        stride=32, buffer_pixels=16, min_fraction=.9, max_folds=3):
    """Fixed grid, no flux-dependent ranking. Return nonoverlapping buffered boxes.

    Template contains -1 outside support and consecutive zero-based ring IDs.
    All template support must meet geometric guards; each ring retains at
    least min_fraction of its target observed pixels. No masked flux is filled.
    """
    t=np.asarray(template)
    g=np.asarray(geometrical_safe)
    s=np.asarray(pixel_safe)
    if (t.ndim!=2 or t.dtype.kind not in "iu" or not t.size
            or g.ndim!=2 or g.dtype.kind!="b" or s.dtype.kind!="b"
            or s.shape!=g.shape or np.any(s&~g) or np.any(t < -1)
            or stride<1 or buffer_pixels<0 or max_folds<1 or not 0<min_fraction<=1):
        raise ValueError("Invalid transfer masks or placement policy")
    ids=np.unique(t[t>=0])
    if not len(ids) or not np.array_equal(ids,np.arange(len(ids))):
        raise ValueError("Consecutive nonempty target rings required")
    h,w=t.shape
    ny,nx=g.shape
    if h+2*buffer_pixels>ny or w+2*buffer_pixels>nx:
        return {"n_candidates":0,"selected":[]}
    def counts(mask,footprint):
        return np.rint(fftconvolve(mask.astype(float),footprint[::-1,::-1].astype(float),
                                   mode="valid")).astype(np.int64)
    keep=counts(g,t>=0)==int((t>=0).sum())
    for j in ids:
        k=t==j
        keep &= counts(s,k)>=np.ceil(min_fraction*k.sum())
    b=buffer_pixels
    candidates=[(x,y) for y in range(b,ny-h-b+1,stride)
                      for x in range(b,nx-w-b+1,stride) if keep[y,x]]
    selected=[]
    for x,y in candidates:
        if any(abs(x-u)<w+2*b and abs(y-v)<h+2*b for u,v in selected):
            continue
        selected.append((x,y))
        if len(selected)==max_folds:
            break
    return {"n_candidates":len(candidates),"selected":selected}


def project_control(frames, fits, corrections, ring, *, length_arcsec=15., mix=.5):
    """Signed control ring flux and full conditional C, no PSF or profile fit.

    Use the same coherent tile model and independent IVAR propagation as
    native_scene_block_covariance. Far guard ensures halo template is zero.
    """
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    frames,fits,corrections=map(tuple,(frames,fits,corrections))
    if not frames or len(frames)!=len(fits) or len(frames)!=len(corrections):
        raise ValueError("Incomplete control inputs")
    bands=tuple(f.band for f in frames)
    size=fits[0]["block_size"]
    yy,xx=np.nonzero(ring>=0)
    rr=ring[yy,xx]
    nr=int(rr.max())+1
    counts=np.bincount(rr,minlength=nr)
    if np.any(counts==0):
        raise ValueError("Empty control ring")
    obs,inv=np.unique(np.column_stack((xx//size*size,yy//size*size)),axis=0,return_inverse=True)
    obs=[tuple(map(int,k)) for k in obs]
    nobs=len(obs)
    n=np.bincount(rr*nobs+inv,minlength=nr*nobs).reshape(nr,nobs)
    data=[]; white=[]; maps=[]; flux=[]; formal=[]; tile_sets=[]
    training_sets=[]; calibration_sets=[]; validation_sets=[]
    for f,h,cs in zip(frames,fits,corrections):
        if (h["grid_id"]!=f.native_grid_fingerprint or h["native_input_sha256"]!=f.native_input_sha256
                or h["block_size"]!=size or ring.shape!=f.shape
                or not np.all(f.valid[yy,xx])):
            raise ValueError("Control identity or native validity mismatch")
        keys=[tuple(map(int,k)) for k in h["block_xy"]]
        train=np.asarray(h["far"])|np.asarray(h["near"])
        cal=np.asarray(h["far_control"])
        held=np.asarray(h["far_validation"])
        if set(obs)&{keys[i] for i in np.flatnonzero(train|cal|held)}:
            raise ValueError("Control footprint intersects fitting/calibration/validation tiles")
        if np.any((train&cal)|(train&held)|(cal&held)):
            raise ValueError("Overlapping block roles")
        training_sets.append({keys[i] for i in np.flatnonzero(train)})
        calibration_sets.append({keys[i] for i in np.flatnonzero(cal)})
        validation_sets.append({keys[i] for i in np.flatnonzero(held)})
        star=SkyCoord(*h["star_icrs"],unit=u.deg,frame="icrs")
        sky=f.wcs.pixel_to_world(xx,yy).icrs
        rad=star.separation(sky).arcsec
        pa=star.position_angle(sky).rad
        if np.any(rad<h["far_star_guard_arcsec"]):
            raise ValueError("Control pixel inside stellar guard")
        design=[counts]
        if h["sky_degree"]==1:
            design.extend(np.bincount(rr,weights=v/h["far_star_guard_arcsec"],minlength=nr)
                          for v in (rad*np.sin(pa),rad*np.cos(pa)))
        design=np.asarray(design).T
        if not np.allclose(design@h["sky_coefficients"],
            np.bincount(rr,weights=h["sky"].values[yy,xx],minlength=nr),rtol=1e-9,atol=1e-10):
            raise ValueError("Control sky operator does not reproduce correction")
        if np.any(h["halo"].values[yy,xx]!=0):
            raise ValueError("Nonzero halo in far control")
        b=np.asarray(h["sky_influence"])
        q=-design@b
        if np.any(q[:,~train]!=0):
            raise ValueError("Control sky influence outside training")
        v=np.asarray(h["block_formal_mean_variance"])
        vf=np.bincount(rr,weights=1/f.invvar_nMgy2[yy,xx],minlength=nr)
        white.append(independent_ivar_covariance(vf,q,v))
        formal.append(vf)
        values=f.image_nMgy[yy,xx].astype(float)
        for c in cs:
            if c.grid_id!=f.native_grid_fingerprint or c.input_sha256!=f.native_input_sha256:
                raise ValueError("Correction identity mismatch")
            values-=c.values[yy,xx]
        if not np.isfinite(values).all():
            raise ValueError("Nonfinite control residual")
        flux.append(np.bincount(rr,weights=values,minlength=nr))
        residual=np.asarray(h["block_means"])-np.asarray(h["block_sky_design"])@h["sky_coefficients"]
        maps.append({keys[i]:(h["block_footprint_sha256"][i],residual[i],v[i])
                     for i in np.flatnonzero(cal)})
        tr=np.flatnonzero(train)
        data.append((keys,tr,q))
        tile_sets.append(set(obs)|{keys[i] for i in tr})
    tr_union=set.union(*training_sets)
    cal_union=set.union(*calibration_sets)
    val_union=set.union(*validation_sets)
    if tr_union&cal_union or (tr_union|cal_union)&val_union:
        raise ValueError("Cross-band role leakage")
    matched=sorted(k for k in set.intersection(*(set(m) for m in maps))
                   if len({m[k][0] for m in maps})==1)
    r=np.array([[m[k][1] for m in maps] for k in matched])
    v=np.array([[m[k][2] for m in maps] for k in matched])
    stats=paired_control_statistics(r,band_order=bands,tile_ids=matched,minimum_tiles=12,clip_sigma=3.)
    split=split_control_block_noise(stats["scales"],stats["correlation"],v)
    tiles=sorted(set.union(*tile_sets))
    if len(tiles)>4096:
        raise ValueError("Control covariance exceeds tile budget")
    lookup={k:i for i,k in enumerate(tiles)}
    ops=[]
    for keys,tr,q in data:
        l=np.zeros((nr,len(tiles)))
        l[:,[lookup[k] for k in obs]]=n
        l[:,[lookup[keys[i]] for i in tr]]=q[:,tr]
        ops.append(l)
    xy=np.asarray(tiles,dtype=float)+(size-1)/2
    sky=frames[0].wcs.pixel_to_world(xy[:,0],xy[:,1]).icrs
    star=SkyCoord(*fits[0]["star_icrs"],unit=u.deg,frame="icrs")
    rad=star.separation(sky).arcsec
    pa=star.position_angle(sky).rad
    c=conditional_block_covariance(np.column_stack((rad*np.sin(pa),rad*np.cos(pa))),
        ops,split["coherent_scales"],split["coherent_correlation"],white,
        band_order=bands,length_arcsec=length_arcsec,mix=mix)["covariance"]
    if np.linalg.eigvalsh(c)[0]<=0:
        raise ValueError("Nonpositive control covariance")
    # All nested sums and cross-band terms retain full correlations.
    a=np.kron(np.eye(len(bands)),np.tril(np.ones((nr,nr))))
    cumulative=(a@np.concatenate(flux)).reshape(len(bands),nr)
    cc=a@c@a.T
    sig=np.sqrt(np.diag(cc)).reshape(len(bands),nr)
    return {"band_order":bands,"ring_count":counts,"ring_flux_nMgy":flux,
            "formal_ring_variance_nMgy2":formal,"ring_covariance_nMgy2":c,
            "cumulative_flux_nMgy":cumulative,"cumulative_covariance_nMgy2":cc,
            "cumulative_standardized":cumulative/sig,
            "n_matched_far_controls":len(matched),"control_statistics":stats,
            "noise_split":split,"covariance_calibrated":False}


def run_transfer(stage, frames, scenes, psfs, frozen, settings, records):
    """First gate on the existing reviewed window; never extrapolate its masks."""
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    stage.update(status="RUNNING",protocol="TRANSLATED_OBSERVED_SUPPORT_BLOCKED_FOLDS",
                 scope="HISTORICAL_REVIEWED_WINDOW_ONLY",stride_pixels=32,
                 buffer_pixels=16,minimum_ring_retention=.9,max_folds_per_scale=3,
                 independent_trials=False,covariance_calibrated=False,science_adopted=False,
                 scales={})
    ring=np.asarray(records[0]["ring_index"])
    for rec in records[1:]:
        np.testing.assert_array_equal(rec["ring_index"],ring)
    yy,xx=np.indices(ring.shape)
    world=frames[0].wcs.pixel_to_world(xx,yy).icrs
    k=settings[0]
    star=SkyCoord(*k["star_icrs"],unit=u.deg,frame="icrs")
    gal=SkyCoord(*k["galaxy_icrs"],unit=u.deg,frame="icrs")
    geo=(star.separation(world).arcsec>=k["far_star_guard_arcsec"]) & (
        gal.separation(world).arcsec>=k["galaxy_guard_arcsec"])
    safe=common_native_validity(frames,scenes)&geo
    for scene in scenes:
        for layer in scene.layers:
            if layer.kind==LayerKind.BACKGROUND_EXCLUDE:
                geo &= ~layer.data
                safe &= ~layer.data
            elif layer.kind==LayerKind.TARGET_PROTECT:
                safe &= ~layer.data
    for limit in (10,20,30,40,50):
        nr=limit//5
        use=(ring>=0)&(ring<nr)
        y,x=np.nonzero(use)
        t=np.where(use,ring,-1)[y.min():y.max()+1,x.min():x.max()+1]
        h,w=t.shape
        target=np.bincount(t[t>=0],minlength=nr)
        choice=select_translations(t,geo,safe)
        out={"target_ring_counts":target,"template_sha256":numeric_sha256(t),
             "target_bbox_xyxy":[int(x.min()),int(y.min()),int(x.max()+1),int(y.max()+1)],
             "n_candidate_grid_placements":choice["n_candidates"],
             "selected_origins_xy":choice["selected"],"folds":[]}
        stage["scales"][str(limit)]=out
        for i,(px,py) in enumerate(choice["selected"]):
            print(f"Aperture transfer {limit} arcsec fold {i+1}",flush=True)
            fold={"origin_xy":[px,py],"status":"RUNNING"}
            out["folds"].append(fold)
            try:
                label=np.full(ring.shape,-1,dtype=np.int32)
                sl=np.s_[py:py+h,px:px+w]
                label[sl]=np.where(safe[sl],t,-1)
                n=np.bincount(label[label>=0],minlength=nr)
                if np.any(n<np.ceil(.9*target)):
                    raise ValueError("Control retention below declared threshold")
                exclude=np.zeros(ring.shape,dtype=bool)
                exclude[py-16:py+h+16,px-16:px+w+16]=True
                fold_scenes=[s.with_layer(MaskLayer("aperture_transfer_fold",
                    LayerKind.BACKGROUND_EXCLUDE,exclude,f.native_grid_fingerprint,f.band,
                    source="Predeclared translated support bounding box plus 16 pixel buffer"))
                    for f,s in zip(frames,scenes)]
                fit=prepare_scene_candidates(frames,fold_scenes,halo_settings=settings,
                    compact_sources=[c[0] for c in frozen],psfs=psfs,
                    psf_identities=[(f.native_input_sha256,f.native_grid_fingerprint) for f in frames])
                # Whole buffered box must be excluded from every role, not just measured pixels.
                for hfit in fit.halo_fits:
                    size=hfit["block_size"]
                    for bx,by in hfit["block_xy"]:
                        if exclude[by:by+size,bx:bx+size].any():
                            raise ValueError("Buffered control leaks into a fitted block")
                fold.update(project_control(frames,fit.halo_fits,fit.corrections,label),
                            status="CONDITIONAL",support_sha256=numeric_sha256(label),
                            ring_retention=n/target,buffered_exclusion_pixels=int(exclude.sum()),
                            role_counts=[{role:int(hf[role].sum()) for role in
                                          ("far","near","holdout","far_control","far_validation")}
                                         for hf in fit.halo_fits])
            except (ValueError,np.linalg.LinAlgError) as exc:
                fold.update(status="BLOCKED",reason=str(exc))
        good=[f for f in out["folds"] if f["status"]=="CONDITIONAL"]
        out["n_successful"]=len(good)
        out["status"]="CONDITIONAL" if good else "BLOCKED"
        if good:
            z=np.asarray([f["cumulative_standardized"] for f in good])
            out["descriptive_mean_z"]=z.mean(axis=0)
            out["descriptive_rms_z"]=np.sqrt(np.mean(z*z,axis=0))
            out["unique_measured_pixels_within_scale"]=sum(int(np.sum(f["ring_count"])) for f in good)
    n=stage["scales"]["50"]["n_successful"]
    stage["status"]="CONDITIONAL" if n>=3 else "BLOCKED"
    stage["full_scale_gate"]="EXPLORATORY_ONLY" if n>=3 else "INSUFFICIENT_FULL_SCALE_CONTROLS"
    stage["coverage_calibration_claimed"]=False
