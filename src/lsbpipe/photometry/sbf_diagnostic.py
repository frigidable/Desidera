"""Conditional native-coadd SBF pilot, not an absolute amplitude estimator.

Flux units nMgy/pixel. The fluctuation field is a Gaussian second-moment
surrogate, not a sampled luminosity function. No calibrated significance,
distance, noise PSD transfer, or science adoption follows from this pilot.
"""
from __future__ import annotations

import numpy as np
from scipy.signal import fftconvolve
from scipy.ndimage import binary_dilation

EDGES = np.linspace(0., .5, 26)
FIT_LOW, FIT_HIGH = .04, .20


def power2d(values, mask):
    """Mean-project valid samples, zero outside, divide FFT power by Nvalid."""
    v=np.asarray(values,dtype=float)
    m=np.asarray(mask)
    if v.ndim!=2 or m.shape!=v.shape or m.dtype.kind!="b" or m.sum()<2:
        raise ValueError("Nonempty Boolean Fourier support required")
    if not np.isfinite(v[m]).all():
        raise ValueError("Nonfinite Fourier samples")
    z=np.zeros_like(v)
    z[m]=v[m]-v[m].mean()
    return np.abs(np.fft.fft2(z))**2/m.sum()


def radial_power(power):
    p=np.asarray(power,dtype=float)
    fy,fx=np.meshgrid(np.fft.fftfreq(p.shape[0]),np.fft.fftfreq(p.shape[1]),indexing="ij")
    k=np.hypot(fx,fy)
    idx=np.searchsorted(EDGES,k,side="right")-1
    good=(idx>=0)&(idx<len(EDGES)-1)&(k>0)
    n=np.bincount(idx[good],minlength=len(EDGES)-1)
    v=np.bincount(idx[good],weights=p[good],minlength=len(n))
    result=np.divide(v,n,out=np.full(len(n),np.nan),where=n>0)
    return result,n


def white_expectation(variance,mask):
    """Exact mean-projected masked independent variance expectation."""
    m=np.asarray(mask)
    v=np.asarray(variance,float)
    if m.shape!=v.shape or m.dtype.kind!="b" or m.sum()<2:
        raise ValueError("Invalid white-noise support")
    if not np.isfinite(v[m]).all() or np.any(v[m]<0):
        raise ValueError("Invalid white-noise variance")
    w=np.fft.fft2(m)/m.sum()
    z=np.fft.fft2(np.where(m,v,0.))
    total=float(v[m].sum())
    p=(total*(1+abs(w)**2)-2*np.real(z*np.conj(w)))/m.sum()
    if p.min() < -1e-10*max(1.,total):
        raise ValueError("White expectation not nonnegative")
    return np.maximum(p,0.)


def normalized(values, model, mask):
    if np.any(model[mask]<=0) or not np.isfinite(model[mask]).all():
        raise ValueError("Positive smooth model required")
    z=np.zeros(model.shape,float)
    z[mask]=values[mask]/np.sqrt(model[mask])
    return z


def amplitude_projection(delta, template, mode_counts):
    """Descriptive unweighted-in-bin projection, no likelihood or p-value."""
    mid=(EDGES[1:]+EDGES[:-1])/2
    use=(mid>=FIT_LOW)&(mid<FIT_HIGH)&(mode_counts>0)
    t=template[use]
    if len(t)<3 or not np.isfinite(t).all() or t@t<=0:
        raise ValueError("Insufficient usable transfer frequencies")
    return float(delta[use]@t/(t@t))


def transfer_trials(intrinsic, model, residual, kernel, masks, amplitudes,
                    *, seed=2146, n_template=32, n_trials=64):
    """Disjoint simulated template/trial RNG draws; same real noise in all trials."""
    if min(n_template,n_trials)<2 or np.any(intrinsic<0):
        raise ValueError("Invalid second-moment injection")
    rng=np.random.default_rng(seed)
    root=np.sqrt(intrinsic)
    base={k:normalized(residual,model,m) for k,m in masks.items()}
    observed={k:radial_power(power2d(base[k],m))[0] for k,m in masks.items()}
    samples={k:[] for k in masks}
    def field():
        return fftconvolve(root*rng.standard_normal(root.shape),kernel,mode="same")
    for _ in range(n_template):
        z=field()
        for k,m in masks.items():
            samples[k].append(radial_power(power2d(normalized(z,model,m),m))[0])
    # Bins with no Fourier modes remain explicitly missing.
    templates={k:np.mean(v,axis=0) for k,v in samples.items()}
    out={}
    for k,m in masks.items():
        _,n=radial_power(power2d(base[k],m))
        out[k]={"template":templates[k],"mode_counts":n,"observed_power_nMgy":observed[k],
                "trials":{name:[] for name in amplitudes}}
    for i in range(n_trials):
        z=field()
        for k,m in masks.items():
            v=normalized(z,model,m)
            b=base[k]
            t=templates[k]; n=out[k]["mode_counts"]
            for name,amp in amplitudes.items():
                plus=radial_power(power2d(b+np.sqrt(amp)*v,m))[0]
                minus=radial_power(power2d(b-np.sqrt(amp)*v,m))[0]
                pure=amp*radial_power(power2d(v,m))[0]
                differential=(plus+minus)/2-observed[k]
                use=n>0
                np.testing.assert_allclose(differential[use],pure[use],rtol=1e-7,atol=1e-12)
                out[k]["trials"][name].append({
                    "trial":i,"single_plus_delta_nMgy":amplitude_projection(plus-observed[k],t,n),
                    "single_minus_delta_nMgy":amplitude_projection(minus-observed[k],t,n),
                    "paired_delta_nMgy":amplitude_projection(differential,t,n)})
    return out


def control_tiles(residual, ivar, model, target_mask, sky_residual, sky_ivar,
                  sky_safe, *, size, stride=16, buffer=16, max_controls=2):
    """Translate each fixed target tile mask onto held sky, with no flux selection.

    No overlapping buffered controls within this size. Scale each sky sample
    by sqrt(IVARsky/IVARtarget) before applying the exact target normalizer.
    This matches diagonal noise only and is not a calibrated PSD transfer.
    """
    ny,nx=target_mask.shape
    sy,sx=sky_safe.shape
    selected=[]
    rows=[]
    for y in range(0,ny-size+1,size):
        for x in range(0,nx-size+1,size):
            sl=np.s_[y:y+size,x:x+size]
            m=target_mask[sl]
            if m.sum()<.5*size**2:
                continue
            mm=model[sl]; vi=ivar[sl]
            z=normalized(residual[sl],mm,m)
            p,n=radial_power(power2d(z,m))
            var=np.zeros(m.shape)
            var[m]=1/(vi[m]*mm[m])
            w,_=radial_power(white_expectation(var,m))
            row={"target_origin_crop_xy":[x,y],"pixels":int(m.sum()),
                 "target_power_nMgy":p,"target_white_power_nMgy":w,
                 "mode_counts":n,"controls":[]}
            rows.append(row)
            for cy in range(buffer,sy-size-buffer+1,stride):
                if len(row["controls"])>=max_controls:
                    break
                for cx in range(buffer,sx-size-buffer+1,stride):
                    if len(row["controls"])>=max_controls:
                        break
                    if any(abs(cx-u)<size+2*buffer and abs(cy-v)<size+2*buffer
                           for u,v in selected):
                        continue
                    ss=np.s_[cy:cy+size,cx:cx+size]
                    if not np.all(sky_safe[ss][m]):
                        continue
                    ratio=sky_ivar[ss][m]/vi[m]
                    if not np.isfinite(ratio).all() or np.any((ratio<.5)|(ratio>2.)):
                        continue
                    if not .8<=np.median(ratio)<=1.25:
                        continue
                    corrected=np.zeros(m.shape)
                    corrected[m]=sky_residual[ss][m]*np.sqrt(ratio)
                    bg=normalized(corrected,mm,m)
                    bp,_=radial_power(power2d(bg,m))
                    row["controls"].append({"origin_window_xy":[cx,cy],
                        "ivar_ratio_min_median_max":[ratio.min(),np.median(ratio),ratio.max()],
                        "power_nMgy":bp})
                    selected.append((cx,cy))
    return {"size_pixels":size,"target_tiles":rows,
            "n_target_tiles":len(rows),"n_matched_target_tiles":sum(bool(r["controls"]) for r in rows),
            "n_disjoint_control_boxes":len(selected),"buffer_pixels":buffer,
            "matched_target_pixels":sum(r["pixels"] for r in rows if r["controls"]),
            "target_pixels":int(target_mask.sum()),
            "all_target_pixels_represented":sum(r["pixels"] for r in rows if r["controls"])==target_mask.sum()}


def run_pilot(stage, frames, records, prepared, geometry, anchor, baseline_fits, manifest):
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from .radial_models import sersic_intensity
    from .native_annular_diagnostic import numeric_sha256, common_native_validity
    from lsbpipe.scene import LayerKind

    f=frames[1]; rec=records[1]; kernel=prepared.psfs[1].kernel
    ring=np.asarray(rec["ring_index"])
    np.testing.assert_array_equal(ring,records[0]["ring_index"])
    if f.band!="r" or ring.shape!=f.shape or not np.all(f.nexp[ring>=0]==1):
        raise ValueError("Expected verified NEXP1 r-band support")
    stage.update(status="RUNNING",science_adopted=False,covariance_calibrated=False,
        distance_measured=False,absolute_sbf_amplitude_measured=False,
        psf_spatial_transfer_validated=False,upstream_coadd_response_tested=False,
        population_sampling="GAUSSIAN_SECOND_MOMENT_SURROGATE_NOT_PADOVA",
        correction_policy="FROZEN_BASELINE_SKY_HALO_COMPACT_AND_SERSIC",
        noise_policy="HELD_REAL_SKY_DIAGONAL_IVAR_MATCH_ONLY",
        frequency_edges_cycles_per_pixel=EDGES,projection_range_cycles_per_pixel=[FIT_LOW,FIT_HIGH],
        model_fit_outer_arcsec=50,template_draws=32,trial_draws=64,seed=2146)
    yy,xx=np.nonzero(ring>=0)
    py,px=np.array(kernel.shape)//2
    x0,x1=max(0,int(xx.min()-px)),min(f.shape[1],int(xx.max()+px+1))
    y0,y1=max(0,int(yy.min()-py)),min(f.shape[0],int(yy.max()+py+1))
    sl=np.s_[y0:y1,x0:x1]
    if xx.min()-px<x0 or yy.min()-py<y0 or xx.max()+px>=x1 or yy.max()+py>=y1:
        raise ValueError("Target PSF support clipped")
    stage["window_crop_xyxy"]=[x0,y0,x1,y1]
    y,x=np.mgrid[y0:y1,x0:x1]
    world=f.wcs.pixel_to_world(x,y).icrs
    center=SkyCoord(*anchor,unit=u.deg,frame="icrs")
    sep=center.separation(world).arcsec
    pa=center.position_angle(world).rad
    radius=geometry.radius(sep*np.sin(pa),sep*np.cos(pa))
    nodes=rec["radial_nodes_arcsec"]
    if radius.min()<nodes[0] or radius.max()>nodes[-1]:
        raise ValueError("Model radius outside frozen operator nodes")
    params=np.exp(baseline_fits["50"]["parameters"][3:6])
    profile=sersic_intensity(nodes,*params)
    intrinsic=np.interp(radius,nodes,profile)
    model=fftconvolve(intrinsic,kernel,mode="same")
    local_ring=ring[sl]
    actual=np.bincount(local_ring[local_ring>=0],weights=model[local_ring>=0],minlength=10)
    expected=rec["operator"]@profile
    np.testing.assert_allclose(actual,expected,rtol=1e-8,atol=1e-8)
    corrected=np.array(f.image_nMgy,dtype=float,copy=True)
    compact=None
    for c in prepared.corrections[1]:
        corrected-=c.values
        if c.kind=="compact_sources":
            compact=c.values
    if compact is None:
        raise ValueError("No frozen compact-source model")
    residual=corrected[sl]-model
    measured=np.bincount(local_ring[local_ring>=0],weights=corrected[sl][local_ring>=0],minlength=10)
    np.testing.assert_allclose(measured,rec["observed_flux_nMgy"],rtol=1e-8,atol=1e-8)
    ivar=f.invvar_nMgy2[sl]
    # Extra SBF veto: freeze model-based, not residual-selected, masking.
    # Threshold is an exploratory choice; retain the original-mask comparison.
    sigma=np.full(ivar.shape,np.inf)
    good=np.isfinite(ivar)&(ivar>0)
    sigma[good]=1/np.sqrt(ivar[good])
    veto=binary_dilation(np.abs(compact[sl])>.1*sigma,iterations=2)
    base=(local_ring>=1)&(local_ring<5)
    masks={"5_25_compact_veto":base&~veto,
           "5_25_original":base,"5_30_compact_veto":(local_ring>=1)&(local_ring<6)&~veto}
    stage.update(model_parameters=params,psf_sha256=rec["psf_sha256"],
        intrinsic_model_sha256=numeric_sha256(intrinsic),
        convolved_model_sha256=numeric_sha256(model),
        model_ring_prediction_nMgy=actual,observed_ring_flux_nMgy=measured,
        compact_veto="abs(frozen compact model)>0.1*formal pixel sigma, dilate 2 pixels",
        normalization="FFT of mean-projected masked (corrected image-model)/sqrt(convolved model); |FFT|^2/Nvalid")
    # Fixed empirical calibration scenario, NOT a transformation of Legacy passbands.
    color=.43626764; ar=.20568233679980039
    absolute=4.21*color-3.
    amps={}
    scenarios={}
    for d in (4.5,16.1):
        mag=absolute+5*np.log10(d)+25+ar
        amps[str(d)]=10**((22.5-mag)/2.5)
        scenarios[str(d)]={"mbar_r_observed":mag,"p0_nMgy":amps[str(d)]}
    stage.update(color_scenario=color,absolute_sbf_scenario=absolute,extinction_r=ar,
                 scenarios=scenarios,apertures={})
    for key,m in masks.items():
        var=np.zeros(m.shape)
        var[m]=1/(ivar[m]*model[m])
        p,n=radial_power(white_expectation(var,m))
        stage["apertures"][key]={"pixels":int(m.sum()),"mask_sha256":numeric_sha256(m),
            "model_flux_nMgy":float(model[m].sum()),"white_ivar_expectation_nMgy":p,
            "mean_normalized_residual_sqrt_nMgy":float(normalized(residual,model,m)[m].mean()),
            "mean_subtracted_normalized_rms_sqrt_nMgy":float(normalized(residual,model,m)[m].std())}
    print("SBF: fixed model, 32 transfer draws and 64 differential trials",flush=True)
    trials=transfer_trials(intrinsic,model,residual,kernel,masks,amps)
    for key,v in trials.items():
        stage["apertures"][key].update(v)
    # Held sky blocks from both bands, intersected with original pixel-safe sky.
    safe=common_native_validity(frames,prepared.original_scenes).copy()
    for scene in prepared.original_scenes:
        for layer in scene.layers:
            if layer.kind in (LayerKind.BACKGROUND_EXCLUDE,LayerKind.TARGET_PROTECT):
                safe &= ~layer.data
    role_masks=[]
    for h in prepared.halo_fits:
        roles=np.zeros(f.shape,bool)
        other=np.zeros(f.shape,bool)
        b=h["block_size"]
        for i,(bx,by) in enumerate(h["block_xy"]):
            tile=np.s_[by:by+b,bx:bx+b]
            if h["far_validation"][i]:
                roles[tile]=True
            if any(h[k][i] for k in ("far","near","holdout","far_control")):
                other[tile]=True
        if np.any(roles&other):
            raise ValueError("Held sky overlaps another role")
        role_masks.append(roles)
    safe &= role_masks[0]&role_masks[1]&np.isfinite(corrected)&(f.nexp==1)
    stage["held_sky_pixels"]=int(safe.sum())
    stage["held_sky_mask_sha256"]=numeric_sha256(safe)
    stage["matched_sky_tiles"]={}
    for size in (32,64):
        print("SBF: matching held sky tiles",size,flush=True)
        stage["matched_sky_tiles"][str(size)]=control_tiles(
            residual,ivar,model,masks["5_25_compact_veto"],corrected,
            f.invvar_nMgy2,safe,size=size)
    stage.update(status="CONDITIONAL",gate="NO_ABSOLUTE_AMPLITUDE_OR_DISTANCE",
        limitations=["All real target trials share one coadd noise realization.",
            "Paired +/- differential cancels cross term; not an independent detection.",
            "Only second moment, not stochastic luminosity function or masking response.",
            "No refit of smooth light, compact sources, sky or halo in trial.",
            "Held tiles are spatially disjoint within size, not proven statistically independent.",
            "No full-aperture matched noise PSD; do not subtract tile PSD from full aperture.",
            "No background galaxy/GC variance or empirical passband calibration."])
