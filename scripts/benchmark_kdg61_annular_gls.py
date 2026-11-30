"""DB01 conditional annular GLS with matched native blank-tile controls.

Finite PSF, frozen geometry, observed support only. No scientific adoption.
The coherent block covariance is a sensitivity model, not calibrated errors.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from scipy.special import gammainc, gammaincinv, gammaln
from benchmark_kdg61_psf0 import TARGET, BRICK, RELEASE, REGION, sha, clean
from benchmark_kdg61_annular import ellipse, EDGES, N, NS, read
from benchmark_kdg61_aperture import significant_astrometry
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.photometry.radial_models import sersic_intensity
from lsbpipe.photometry.annular_inference import (
    adjoint_annular_operator, fit_conditional_gls, conditional_holdout, annular_support)
from lsbpipe.photometry.block_covariance import (
    paired_control_statistics, split_control_block_noise, conditional_block_covariance)
from lsbpipe.surveys.legacy import BrickHit, product_for

BANDS=("g","r")
TILE=64
COV_CASES=(("independent_tiles",16.,0.),("correlated_tiles",32.,.5))


def get_controls(images,ivars,safe,origin):
    x0,y0=origin
    records=[]
    ny,nx=safe.shape
    for y in range((-y0)%TILE,ny-TILE+1,TILE):
        for x in range((-x0)%TILE,nx-TILE+1,TILE):
            sl=np.s_[y:y+TILE,x:x+TILE]
            m=safe[sl];n=int(m.sum())
            if n<.65*TILE*TILE:
                continue
            key=((x+x0)//TILE,(y+y0)//TILE)
            records.append(dict(tile_id=key, n=n,
                footprint_sha256=native_boolean_mask_sha256(m),
                mean=[float(images[b][sl][m].mean()) for b in BANDS],
                formal_mean_variance=[float(np.sum(1/ivars[b][sl][m])/n**2) for b in BANDS],
                role="calibration" if (key[0]//2+key[1]//2)%2==0 else "validation"))
    return records


def numerical_jacobian(fn,theta):
    cols=[]
    for i in range(len(theta)):
        step=np.zeros_like(theta);step[i]=1e-5
        cols.append((fn(theta+step)-fn(theta-step))/(2e-5))
    return np.column_stack(cols)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--annular-report",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    p.add_argument("--moffat-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    ann=read(a.annular_report,"annular-report.json")
    ap=read(a.aperture_report,"aperture-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    expected=ann["original_hashes_verified"]
    for r in (ann,ap,ps):
        if (tuple(r["target"])!=TARGET or r["brick"]!=BRICK or r["region"]!=REGION
            or r["release"]!=RELEASE or r["science_adopted"] or r["git_dirty"]
            or not r["originals_unchanged"] or r["original_hashes_verified"]!=expected):
            raise ValueError("Unexpected parent identity")
    if (ann["parent_sha256"]["aperture"]!=sha(a.aperture_report)
        or ann["parent_sha256"]["psf"]!=sha(a.moffat_report)
        or not np.array_equal(ann["edges_arcsec"],EDGES)):
        raise ValueError("Parent lineage mismatch")
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        target=TARGET,brick=BRICK,region=REGION,release=RELEASE,band_order=BANDS,
        git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        parent_sha256={k:sha(v) for k,v in (("annular",a.annular_report),
            ("aperture",a.aperture_report),("psf",a.moffat_report))},
        original_hashes_verified=expected,z_status=ann["z_status"],
        covariance_calibrated=False,masked_flux_reconstructed=False,
        control_policy="Common gr hard support, native BRIGHT/MEDIUM/GALAXY/CLUSTER sky-only exclusions, all Tractor sources masked at max(6 FWHM,3 shape_r), target guard 180 arcsec, outer radius 300 arcsec, 64 pixel native tiles, minimum coverage .65.",
        control_split="Fixed 2x2 macroblock parity; calibration and validation tiles disjoint, spatial correlations remain.",
        covariance_policy="Robust matched control scatter minus median formal IVAR mean variance; reject unresolved/non-PSD coherent component. Independent formal ring variance plus coherent tile covariance; sky constants fixed per trial, not fitted here. Length and mix hypotheses not inferred.",
        fit_policy="Fixed geometry, fixed masks and finite Moffat response; training to 75 arcsec with outer holdout and full 110 arcsec conditional fit; no automatic choice. Model totals include unobserved light by extrapolation, never reconstructed pixels.",
        trials={},blocked_trials={})
    if out["git_dirty"]:
        raise ValueError("Clean checkout required")
    x0,y0,x1,y1=ann["window_xyxy"];sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    images={};ivars={};validity={};kernels={}
    sky_images={};sky_ivars={};sky_valid={}
    for b in BANDS:
        print(f"{b}: validate originals and reconstruct frozen support",flush=True)
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b,
            hash_inputs=True,require_explicit_bunit=True)
        got=dict(frame.source_evidence["local_hashes"])
        if got!={k:expected[f"{k}:{None if k=='maskbits' else b}"] for k in got} or frame.native_grid_fingerprint!=ann["native_grid_id"]:
            raise ValueError("Native frame lineage mismatch")
        if b=="g":
            anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
            coord=frame.wcs.pixel_to_world(xx,yy).icrs
            sep=anchor.separation(coord).arcsec;angle=anchor.position_angle(coord).rad
            east,north=sep*np.sin(angle),sep*np.cos(angle)
            area=float(frame.local_pixel_area_arcsec2);scale=np.sqrt(area)
            tx,ty=map(float,frame.wcs.all_world2pix(*TARGET,0))
            ny,nx=frame.shape;pad=int(np.ceil(300/scale))+1
            sx0,sx1=max(0,int(np.floor(tx))-pad),min(nx,int(np.ceil(tx))+pad+1)
            sy0,sy1=max(0,int(np.floor(ty))-pad),min(ny,int(np.ceil(ty))+pad+1)
            ssl=np.s_[sy0:sy1,sx0:sx1]
            sy,sx=np.ogrid[sy0:sy1,sx0:sx1]
            sr=np.hypot(sx-tx,sy-ty)*scale
            matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,
                brick=BRICK,frame=frame,include_nonprimary=True)
            if matcher.source_sha256!=expected["tractor:None"]:
                raise ValueError("Tractor hash mismatch")
            pos=np.asarray(matcher.pixel_positions)-[x0,y0]
            astrom=np.array([significant_astrometry(s) and s["type"]=="PSF" for s in matcher.rows])
            width=ap["mask_fwhm_reference_pix"]
            astrom_veto=circle_union(sep.shape,pos[astrom],np.full(int(astrom.sum()),3*width))
            candidates=np.array([s["objid"] in (2419,2245) for s in matcher.rows])
            if candidates.sum()!=2:
                raise ValueError("Expected two scene stress identities")
            sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale for s in matcher.rows])
            stress=circle_union(sep.shape,pos[candidates],np.maximum(3*width,3*sizes[candidates]))
            sky_veto=circle_union(sr.shape,np.asarray(matcher.pixel_positions)-[sx0,sy0],
                np.maximum(6*width,3*sizes))
            del matcher
        images[b]=frame.image_nMgy[sl].copy()
        ivars[b]=frame.invvar_nMgy2[sl].copy()
        validity[b]=frame.valid[sl].copy()
        sky_images[b]=frame.image_nMgy[ssl].copy()
        sky_ivars[b]=frame.invvar_nMgy2[ssl].copy()
        sky_valid[b]=frame.valid[ssl].copy()
        for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
            if flag in frame.mask_reasons:
                sky_valid[b]&=~frame.mask_reasons[flag][ssl]
        del frame
        with zipfile.ZipFile(a.moffat_report) as z:
            data=z.read(b+"-kernel.npy")
        br=ps["bands"][b]
        if br["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(data).hexdigest()!=br["kernel_sha256"]:
            raise ValueError("Frozen core receipt mismatch")
        kernels[b]=np.load(io.BytesIO(data),allow_pickle=False)
    common=np.logical_and.reduce(list(validity.values()))
    if native_boolean_mask_sha256(common)!=ann["common_hard_valid_sha256"]:
        raise ValueError("Common gr support differs from annular receipt")
    masks={"gaia_astrometric":common&~astrom_veto,
           "two_source_stress":common&~astrom_veto&~stress}
    for label,v in masks.items():
        if native_boolean_mask_sha256(v)!=ann["mask_sha256"][label]:
            raise ValueError("Mask does not replay: "+label)
    safe=np.logical_and.reduce(list(sky_valid.values()))&~sky_veto&(sr>=180)&(sr<=300)
    controls=get_controls(sky_images,sky_ivars,safe,(sx0,sy0))
    out["controls"]=controls
    out["control_mask_sha256"]=native_boolean_mask_sha256(safe)
    out["control_window_xyxy"]=[sx0,sy0,sx1,sy1]
    cal=[r for r in controls if r["role"]=="calibration"]
    val=[r for r in controls if r["role"]=="validation"]
    print(f"Matched control tiles: {len(cal)} calibration, {len(val)} validation",flush=True)
    del sky_images,sky_ivars,sky_valid,safe,sky_veto
    noise=None
    try:
        if len(val)<12:
            raise ValueError("Fewer than 12 validation tiles")
        raw=np.array([r["mean"] for r in cal])
        formal=np.array([r["formal_mean_variance"] for r in cal])
        stats=paired_control_statistics(raw,band_order=BANDS,
            tile_ids=[tuple(r["tile_id"]) for r in cal],minimum_tiles=24,clip_sigma=4.)
        noise=split_control_block_noise(stats["scales"],stats["correlation"],formal)
        vm=np.array([r["mean"] for r in val])-np.median(raw,axis=0)
        vv=np.array([r["formal_mean_variance"] for r in val])
        sigma=np.sqrt(noise["coherent_scales"]**2+vv)
        zz=vm/sigma
        out["noise"]=dict(status="CONDITIONAL_NOT_CALIBRATED",control_stats=stats,split=noise,
            validation_centered_residuals_nMgy_pix=vm,validation_standardized=zz,
            validation_rms=np.sqrt(np.mean(zz**2,axis=0)),
            validation_median=np.median(zz,axis=0),
            validation_fraction_within_1p96=np.mean(abs(zz)<=1.96,axis=0))
    except (ValueError,np.linalg.LinAlgError) as exc:
        out["noise"]=dict(status="BLOCKED",reason=str(exc))
        noise=None
    if noise is not None:
        for name in ("median_free","fixed_seed"):
            g=ann["profiles"][name];node=np.array(g["node"]);pars=np.array(g["profile_reference"])
            rad,sector=ellipse(east,north,node)
            rings=np.searchsorted(EDGES,rad,side="right")-1
            rings[(rings<0)|(rings>=N)]=-1
            nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
            for label,valid in masks.items():
                print(name,label,flush=True)
                m=g["masks"][label]
                support=(rings>=0)&valid
                if native_boolean_mask_sha256(support)!=m["support_sha256"]:
                    raise ValueError("Ring support differs from prior receipt")
                rr=rings[support]
                count=np.bincount(rr,minlength=N)
                if not np.array_equal(count,m["observed_pixels"]):
                    raise ValueError("Ring count differs from prior receipt")
                coverage=annular_support(rings,sector,valid,n_rings=N,n_sectors=NS,
                    **ann["coverage_thresholds"])
                eligible=np.asarray(coverage["eligible"],dtype=bool)
                for field in ("eligible","ring_fraction","cumulative_fraction","sector_fraction"):
                    if not np.array_equal(coverage[field],m["coverage"][field]):
                        raise ValueError("Coverage receipt replay failed: "+field)
                if not eligible.all():
                    first=int(np.flatnonzero(~eligible)[0])
                    key=f"{name}/{label}"
                    out["blocked_trials"][key]=dict(status="BLOCKED_COVERAGE",
                        reason="Contiguous coverage gate failed",
                        first_ineligible_ring_arcsec=[float(EDGES[first]),float(EDGES[first+1])],
                        eligible_prefix_outer_arcsec=float(EDGES[first]),
                        coverage=coverage,thresholds=ann["coverage_thresholds"],
                        support_sha256=m["support_sha256"],observed_pixels=count,
                        skipped_fit_count=len(COV_CASES)*2*2)
                    print(f"{key}: BLOCKED_COVERAGE at {EDGES[first]:g}–{EDGES[first+1]:g} arcsec; no fits attempted",flush=True)
                    continue
                pixkeys=np.column_stack((xx[support]//TILE,yy[support]//TILE))
                keys,inv=np.unique(pixkeys,axis=0,return_inverse=True)
                nt=len(keys)
                L=np.bincount(rr*nt+inv,minlength=N*nt).reshape(N,nt)
                xy=(keys*TILE+(TILE-1)/2-[tx,ty])*scale
                if set(map(tuple,keys))&{tuple(r["tile_id"]) for r in controls}:
                    raise ValueError("Control and target tile overlap")
                ops={};raws=[];white=[]
                for b in BANDS:
                    f=np.bincount(rr,weights=images[b][support],minlength=N)
                    v=np.bincount(rr,weights=1/ivars[b][support],minlength=N)
                    prior=m["bands"][b]
                    if (not np.allclose(f,prior["sky"]["zero"]["signed_ring_flux_nMgy"],rtol=1e-10,atol=1e-10)
                        or not np.allclose(v,prior["formal_diagonal_variance_nMgy2"],rtol=1e-10,atol=1e-12)):
                        raise ValueError("Annular flux or formal variance replay failed")
                    raws.append(f);white.append(np.diag(v))
                    ops[b]=adjoint_annular_operator(rad,nodes,
                        np.asarray([support&(rings==i) for i in range(N)]),
                        kernels[b],grid_id=ann["native_grid_id"],mask_grid_id=ann["native_grid_id"])
                    check=ops[b]@sersic_intensity(nodes,*pars[BANDS.index(b)])
                    if not np.allclose(check,prior["zero_sky_frozen_model_observed_flux_nMgy"],rtol=.002,atol=.001):
                        raise ValueError("Finite PSF radial interpolation fails frozen-model replay")
                def predictor(z):
                    p=np.exp(z.reshape(2,3))
                    return np.concatenate([ops[b]@sersic_intensity(nodes,*p[i]) for i,b in enumerate(BANDS)])
                for covname,length,mix in COV_CASES:
                    c=conditional_block_covariance(xy,[L,L],noise["coherent_scales"],
                        noise["coherent_correlation"],white,band_order=BANDS,length_arcsec=length,mix=mix)["covariance"]
                    key=f"{name}/{label}/{covname}"
                    t=out["trials"][key]=dict(node=node,covariance=c,ring_tile_counts=L,tile_ids=keys,
                        ring_count=count,finite_psf_interpolation_step_arcsec=.25,fits={})
                    for bg in ("zero","constant_3fwhm_140arcsec"):
                        data=np.concatenate([f-count*ap["bands"][b]["sky_constants_nMgy_pix"][bg]
                            for b,f in zip(BANDS,raws)])
                        for limit in (75,110):
                            train=np.tile(EDGES[1:]<=limit,2)
                            fit=fit_conditional_gls(data,c,predictor,np.log(pars.ravel()),
                                (np.log([.0001,5.,.35]*2),np.log([2.,120.,4.]*2)),train=train)
                            p=np.exp(fit["parameters"].reshape(2,3))
                            fit["profile_parameters"]=p
                            fit["model_totals_nMgy"]=[]
                            fit["model_fraction_outside_110"]=[]
                            for i0,re,n in p:
                                bn=gammaincinv(2*n,.5)
                                total=2*np.pi*node[2]*i0/area*n*re**2*np.exp(gammaln(2*n)-2*n*np.log(bn))
                                fit["model_totals_nMgy"].append(float(total))
                                fit["model_fraction_outside_110"].append(float(1-gammainc(2*n,bn*(110/re)**(1/n))))
                            if limit==75 and fit["conditional_parameter_covariance"] is not None:
                                fit["outer_holdout"]=conditional_holdout(data,fit["prediction"],c,
                                    numerical_jacobian(predictor,fit["parameters"]),
                                    fit["conditional_parameter_covariance"],train=train,test=~train)
                            t["fits"][f"{bg}_{limit}"]=fit
                            print(f"{covname} {bg} {limit}: success={fit['success']} boundary={fit['boundary']}",flush=True)
    attempted=[f for t in out["trials"].values() for f in t["fits"].values()]
    skipped=sum(t["skipped_fit_count"] for t in out["blocked_trials"].values())
    planned=2*len(masks)*len(COV_CASES)*2*2
    out["fit_accounting"]=dict(planned=planned,attempted=len(attempted),
        converged=sum(bool(f["success"]) for f in attempted),
        interior_full_rank=sum(bool(f["success"] and not f["boundary"] and
            f["conditional_parameter_covariance"] is not None) for f in attempted),
        blocked_coverage=skipped,blocked_noise=planned if noise is None else 0)
    if noise is not None and len(attempted)+skipped!=planned:
        raise RuntimeError("Incomplete fit accounting")
    out["run_completion"]=("BLOCKED_NOISE" if noise is None else
        "COMPLETE_WITH_COVERAGE_BLOCKS" if skipped else "COMPLETE")
    h=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in ("g","r","z")})
    for key,digest in expected.items():
        kind,band=key.split(":")
        if sha(root/product_for(h,kind,None if band=="None" else band).relative_path)!=digest:
            raise RuntimeError("Original input changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-annular-gls-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("annular-gls-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)
    return 0 if noise is not None and attempted and all(f["success"] for f in attempted) else 2


if __name__=="__main__":
    raise SystemExit(main())
