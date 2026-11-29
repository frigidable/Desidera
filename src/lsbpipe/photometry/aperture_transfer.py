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


# Source policy recovered from the verified full_brick_controls_script.zip
# SHA256 8df0e70408fd00412bab32f6812b8cfdf89d8499116a9a8e19810adea9beb7e8.
# This is a catalogue-only preliminary exclusion, not a reviewed sky mask.
HISTORICAL_SOURCE_SCRIPT_SHA="8df0e70408fd00412bab32f6812b8cfdf89d8499116a9a8e19810adea9beb7e8"


def historical_source_clean(catalog, shape, *, pixel_scale):
    """Recover the historical all-source circular exclusion policy.

    No source flux is subtracted. Do not treat an unrecognized type as PSF.
    Fail closed on nonfinite positions or missing required columns.
    """
    if not np.isfinite(pixel_scale) or pixel_scale<=0:
        raise ValueError("Positive pixel scale required")
    names={name.lower():name for name in catalog.dtype.names or ()}
    needed=("bx","by","gaia_phot_g_mean_mag","flux_g","flux_r","shape_r","type")
    if not set(needed)<=set(names):
        raise ValueError("Missing historical Tractor source mask columns")
    x,y,g,fg,fr,sh=(np.asarray(catalog[names[k]],dtype=float) for k in needed[:-1])
    if not len(x) or not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Invalid Tractor positions")
    typ=np.asarray(catalog[names["type"]]).astype("U").astype(str)
    typ=np.char.strip(typ)
    if np.any(typ==""):
        raise ValueError("Empty Tractor source type")
    flux=np.maximum(fg,fr)
    radii=np.where(np.isfinite(flux),3+2*np.clip(np.log10(np.maximum(flux,1)),0,3),3.)
    radii=np.where((typ!="PSF")&np.isfinite(sh),np.maximum(radii,4*sh),radii)
    for threshold,r in ((16,25.),(15,50.),(13,100.),(11.5,130.)):
        radii=np.where((g>0)&(g<=threshold),r,radii)
    radii=np.minimum(radii,180.)
    good=np.ones(shape,dtype=bool)
    for cx,cy,r in zip(x,y,radii):
        rp=r/pixel_scale
        x0=max(0,int(np.floor(cx-rp))); x1=min(shape[1],int(np.ceil(cx+rp))+1)
        y0=max(0,int(np.floor(cy-rp))); y1=min(shape[0],int(np.ceil(cy+rp))+1)
        if x0>=x1 or y0>=y1:
            continue
        yy,xx=np.ogrid[y0:y1,x0:x1]
        good[y0:y1,x0:x1]&=((xx-cx)**2+(yy-cy)**2>=rp**2)
    return good,radii


def inventory_full_scale(template, geometrical_safe, pixel_safe, ivars,
                         target_variances, *, stride=32, buffer_pixels=16):
    """Enumerate fixed-grid candidate origins, without residuals or area scaling.

    All ten rings count, unlike the historical profile-only gate.
    Compare the formal variance of a hypothetical area-normalized estimator
    for noise matching only; no such estimator is used to measure flux.
    Retain every geometrically allowed placement, including failed coverage.
    """
    t=np.asarray(template)
    g=np.asarray(geometrical_safe); s=np.asarray(pixel_safe)
    if (t.ndim!=2 or t.dtype.kind not in "iu" or not t.size
            or g.ndim!=2 or g.dtype.kind!="b" or s.shape!=g.shape
            or s.dtype.kind!="b" or np.any(s&~g) or np.any(t < -1)
            or stride<1 or buffer_pixels<0):
        raise ValueError("Invalid full-scale inventory geometry")
    yy,xx=np.nonzero(t>=0); ids=t[yy,xx]
    if not len(ids) or not np.array_equal(np.unique(ids),np.arange(10)):
        raise ValueError("Exactly ten nonempty target rings required")
    n=np.bincount(ids,minlength=10)
    tv=np.asarray(target_variances,dtype=float)
    ivars=tuple(np.asarray(iv) for iv in ivars)
    if (len(ivars)!=2 or any(iv.shape!=g.shape for iv in ivars)
            or tv.shape!=(2,10) or np.any(tv<=0) or not np.isfinite(tv).all()):
        raise ValueError("Invalid matched variance inputs")
    h,w=t.shape; ny,nx=g.shape; b=buffer_pixels
    rows=[]; n_grid=0
    for y in range(b,ny-h-b+1,stride):
        for x in range(b,nx-w-b+1,stride):
            n_grid+=1
            sl=np.s_[y:y+h,x:x+w]
            if not np.all(g[sl][yy,xx]):
                continue
            valid=s[sl][yy,xx]
            count=np.bincount(ids[valid],minlength=10)
            frac=count/n
            row={"origin_xy":[x,y],"ring_counts":count.tolist(),
                 "minimum_ring_retention":float(frac.min()),
                 "outer_ring_retention":float(frac[-1]),
                 "eligible":False}
            # Include near misses >=80% for comparison, but never relax the
            # predeclared 90% acceptance gate to force an eligible placement.
            if np.all(frac>=.8):
                variance=[]
                for iv in ivars:
                    v=iv[sl][yy[valid],xx[valid]]
                    if not np.isfinite(v).all() or np.any(v<=0):
                        raise ValueError("Invalid IVAR in candidate support")
                    variance.append(np.bincount(ids[valid],weights=1/v.astype(float),minlength=10))
                ratio=np.asarray(variance)/(tv*frac**2)
                row.update(formal_variances_nMgy2=np.asarray(variance).tolist(),
                           normalized_formal_variance_ratio=ratio.tolist(),
                           eligible=bool(np.all(frac>=.9) and np.all((ratio>=.5)&(ratio<=2))))
            rows.append(row)
    eligible=[row for row in rows if row["eligible"]]
    # Deterministic spatially separated review shortlist, not independent trials.
    selected=[]
    for row in sorted(eligible,key=lambda r:(-r["minimum_ring_retention"],
                                             r["origin_xy"][1],r["origin_xy"][0])):
        x,y=row["origin_xy"]
        if any(abs(x-u)<w+2*b and abs(y-v)<h+2*b for u,v in selected):
            continue
        selected.append((x,y))
        if len(selected)==3:
            break
    return {"n_grid":n_grid,"n_geometry_eligible":len(rows),
            "retention_counts":{str(k):sum(r["minimum_ring_retention"]>=k for r in rows)
                                for k in (.8,.9,.95,1.)},
            "n_coverage_and_ivar_eligible":len(eligible),
            "best_minimum_retention":max((r["minimum_ring_retention"] for r in rows),default=None),
            "review_origins_xy":selected,"candidates":rows}


def exhaustive_full_scale(template, geometrical_safe, pixel_safe, ivars,
                          target_variances, coarse, *, buffer_pixels=16,
                          coarse_stride=32, max_direct_candidates=100000):
    """Search every integer translation, preserving the coarse mask and gate.

    FFT counts are rounded only after checking their integer closure.
    Every coarse grid count and every 90%-eligible fine position is
    independently checked against direct pixel indexing. No residuals used.
    """
    t=np.asarray(template); g=np.asarray(geometrical_safe); s=np.asarray(pixel_safe)
    if (t.ndim!=2 or t.dtype.kind not in "iu" or not t.size or np.any(t < -1)
            or g.ndim!=2 or g.dtype.kind!="b" or s.shape!=g.shape
            or s.dtype.kind!="b" or np.any(s&~g) or buffer_pixels<0
            or coarse_stride<1 or max_direct_candidates<1):
        raise ValueError("Invalid exhaustive inventory geometry")
    yy,xx=np.nonzero(t>=0); ids=t[yy,xx]
    if not np.array_equal(np.unique(ids),np.arange(10)):
        raise ValueError("Exactly ten nonempty target rings required")
    n=np.bincount(ids,minlength=10)
    tv=np.asarray(target_variances,float); ivars=tuple(map(np.asarray,ivars))
    if (len(ivars)!=2 or any(iv.shape!=g.shape for iv in ivars)
            or tv.shape!=(2,10) or not np.isfinite(tv).all() or np.any(tv<=0)):
        raise ValueError("Invalid matched variance inputs")
    h,w=t.shape; ny,nx=g.shape; b=buffer_pixels
    if ny-h+1<=2*b or nx-w+1<=2*b:
        raise ValueError("No buffered integer translations")
    region=np.s_[b:ny-h+1-b,b:nx-w+1-b]
    # Check every FFT map against integer counts before using the result.
    errors=[]
    def counts(mask, footprint, maximum):
        z=fftconvolve(mask.astype(np.float64), footprint[::-1,::-1].astype(np.float64),
                      mode="valid")
        z=np.array(z[region],copy=True)
        rounded=np.rint(z)
        error=float(np.max(np.abs(z-rounded)))
        errors.append(error)
        if (not np.isfinite(z).all() or error>1e-4
                or rounded.min()<0 or rounded.max()>maximum):
            raise ValueError("FFT integer count closure failed")
        return rounded.astype(np.int32)
    geo=counts(g,t>=0,int(n.sum()))==n.sum()
    coarse_rows=coarse["candidates"]
    coords=np.asarray([r["origin_xy"] for r in coarse_rows],dtype=int).reshape(-1,2)
    cx=coords[:,0]-b; cy=coords[:,1]-b
    gy,gx=np.nonzero(geo[::coarse_stride,::coarse_stride])
    expected=np.column_stack((gx*coarse_stride+b,gy*coarse_stride+b))
    np.testing.assert_array_equal(coords,expected)
    stored=np.asarray([r["ring_counts"] for r in coarse_rows],dtype=int).reshape(-1,10)
    minimum=np.ones(geo.shape,dtype=np.float64)
    eligible=geo.copy()
    for k in range(10):
        count=counts(s,t==k,int(n[k]))
        np.testing.assert_array_equal(count[cy,cx],stored[:,k])
        np.minimum(minimum,count/n[k],out=minimum)
        eligible &= count>=int(np.ceil(.9*n[k]))
        del count
    minimum[~geo]=-1.
    thresholds={str(q):int(np.count_nonzero(minimum>=q)) for q in (.8,.85,.88,.89,.9,.95,1.)}
    best=float(minimum.max())
    if best<0:
        return {"n_grid":int(geo.size),"n_geometry_eligible":0,
                "n_coverage_eligible":0,"n_coverage_and_ivar_eligible":0,
                "retention_counts":thresholds,"best_minimum_retention":None,
                "best_position":None,"review_origins_xy":[],"candidates":[],
                "fft_max_integer_error":max(errors),"coarse_count_closure":True}
    def direct(x,y):
        sl=np.s_[y:y+h,x:x+w]
        if not np.all(g[sl][yy,xx]):
            raise ValueError("Direct geometry check failed")
        valid=s[sl][yy,xx]
        count=np.bincount(ids[valid],minlength=10)
        frac=count/n
        if float(frac.min())!=float(minimum[y-b,x-b]):
            raise ValueError("Direct minimum retention check failed")
        row={"origin_xy":[int(x),int(y)],"ring_counts":count.tolist(),
             "minimum_ring_retention":float(frac.min()),"eligible":False}
        if np.all(frac>=.9):
            vv=[]
            for iv in ivars:
                v=iv[sl][yy[valid],xx[valid]].astype(float)
                if not np.isfinite(v).all() or np.any(v<=0):
                    raise ValueError("Invalid IVAR in direct candidate")
                vv.append(np.bincount(ids[valid],weights=1/v,minlength=10))
            ratio=np.asarray(vv)/(tv*frac**2)
            row.update(formal_variances_nMgy2=np.asarray(vv).tolist(),
                       normalized_formal_variance_ratio=ratio.tolist(),
                       eligible=bool(np.all((ratio>=.5)&(ratio<=2))))
        return row
    by,bx=np.unravel_index(np.argmax(minimum),minimum.shape)
    best_row=direct(bx+b,by+b)
    count=int(eligible.sum())
    if count!=thresholds["0.9"] or count>max_direct_candidates:
        raise ValueError("Fine candidate enumeration inconsistent or exceeds direct-check budget")
    ys,xs=np.nonzero(eligible)
    rows=[direct(x+b,y+b) for x,y in zip(xs,ys)]
    if any(row["minimum_ring_retention"]<.9 for row in rows):
        raise ValueError("Direct coverage check failed")
    accepted=[row for row in rows if row["eligible"]]
    selected=[]
    for row in sorted(accepted,key=lambda r:(-r["minimum_ring_retention"],
                                             r["origin_xy"][1],r["origin_xy"][0])):
        x,y=row["origin_xy"]
        if any(abs(x-u)<w+2*b and abs(y-v)<h+2*b for u,v in selected):
            continue
        selected.append([x,y])
        if len(selected)==3:
            break
    return {"n_grid":int(geo.size),"n_geometry_eligible":int(geo.sum()),
            "n_coverage_eligible":count,"n_coverage_and_ivar_eligible":len(accepted),
            "retention_counts":thresholds,"best_minimum_retention":best,
            "best_position":best_row,"review_origins_xy":selected,"candidates":rows,
            "fft_max_integer_error":max(errors),"coarse_count_closure":True}
