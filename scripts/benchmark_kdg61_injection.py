"""DB01 fixed-geometry coadd injection/recovery on prespecified native positions.

Diagnostic only: no upstream CCD reduction, PSF re-estimation, source detection,
geometry recovery, or calibrated uncertainty. Original FITS are read-only.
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
from scipy.signal import fftconvolve
from scipy.special import gammaincinv, gammaln, gammainc
from benchmark_kdg61_psf0 import TARGET, BRICK, RELEASE, REGION, sha, clean
from benchmark_kdg61_annular import ellipse, EDGES, N, NS, read
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.photometry.radial_models import sersic_intensity
from lsbpipe.photometry.annular_inference import annular_support, adjoint_annular_operator, fit_conditional_gls
from lsbpipe.photometry.block_covariance import conditional_block_covariance
from lsbpipe.surveys.legacy import BrickHit, product_for

BANDS=("g","r")
TILE=64
# Frozen grid, not selected on observed residuals or recovery.
CENTERS=(600,1800,3000)
SKY_INNER=125.
SKY_OUTER=145.
CROP=150.
TARGET_GUARD=180.
# (label, semi-major Re, n); same shape in gr, color 0.69 AB.
TRUTHS=(("compact",40.,.8),("extended",57.,1.),("extended_high_n",57.,1.4))
MAGS=(15.05,14.36)


def total(i0,re,n,q,area):
    bn=gammaincinv(2*n,.5)
    return 2*np.pi*q*i0/area*n*re**2*np.exp(gammaln(2*n)-2*n*np.log(bn))


def tile_sky(data, safe, xx, yy, e, n):
    ids=np.column_stack((xx[safe]//TILE,yy[safe]//TILE))
    if not len(ids):
        return None
    keys,inv=np.unique(ids,axis=0,return_inverse=True)
    count=np.bincount(inv)
    use=count>=.5*TILE*TILE
    if use.sum()<12:
        return None
    # Require four quadrants of actual sky support, not just total count.
    ec=np.bincount(inv,weights=e[safe])/count
    nc=np.bincount(inv,weights=n[safe])/count
    quad=(ec>=0).astype(int)+2*(nc>=0).astype(int)
    if np.min(np.bincount(quad[use],minlength=4))<2:
        return None
    means=np.bincount(inv,weights=data[safe])/count
    return dict(offset=float(np.median(means[use])),n_tiles=int(use.sum()),
                tile_ids=keys[use],means=means[use])


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--annular-report",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    p.add_argument("--moffat-report",type=Path,required=True)
    p.add_argument("--gls-report",type=Path,required=True)
    p.add_argument("--atlas-report",type=Path,required=True)
    p.add_argument("--wide-preflight",type=Path)
    p.add_argument("--environment-report",type=Path)
    p.add_argument("--outer-scene-report",type=Path)
    a=p.parse_args()
    if any(v is not None for v in (a.wide_preflight,a.environment_report,a.outer_scene_report)) and not all(v is not None for v in (a.wide_preflight,a.environment_report,a.outer_scene_report)):
        p.error("Wide experiment requires all three widefield receipts")
    root=a.directory.resolve(strict=True)
    ann=read(a.annular_report,"annular-report.json")
    ap=read(a.aperture_report,"aperture-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    gls=read(a.gls_report,"annular-gls-report.json")
    atlas=read(a.atlas_report,"residual-atlas.json")
    expected=ann["original_hashes_verified"]
    for r in (ann,ap,ps,gls,atlas):
        if (tuple(r["target"])!=TARGET or r["brick"]!=BRICK or r["region"]!=REGION
            or r["release"]!=RELEASE or r["science_adopted"] or r["git_dirty"]
            or not r["originals_unchanged"] or r["original_hashes_verified"]!=expected):
            raise ValueError("Unexpected parent identity")
    parents={k:sha(v) for k,v in (("annular",a.annular_report),("aperture",a.aperture_report),("psf",a.moffat_report))}
    if (gls["parent_sha256"]!=parents or atlas["parent_sha256"]!=parents
        or atlas["gls_report_sha256"]!=sha(a.gls_report)
        or gls["fit_accounting"]["interior_full_rank"]!=24
        or not np.array_equal(ann["edges_arcsec"],EDGES)):
        raise ValueError("Parent lineage mismatch")
    if a.wide_preflight is not None:
        return wide_recovery(a,root,ann,ap,ps,gls,parents)
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        target=TARGET,brick=BRICK,region=REGION,release=RELEASE,band_order=BANDS,
        git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        parent_sha256=dict(parents,gls=sha(a.gls_report),atlas=sha(a.atlas_report)),
        original_hashes_verified=expected,z_status=ann["z_status"],
        covariance_calibrated=False,masked_flux_reconstructed=False,
        design="Fixed 3x3 native-pixel grid; no replacements or ranking by observed flux or recovery. Nonoverlapping crop footprints outside target guard.",
        mask_policy="Common gr hard support plus native BRIGHT/MEDIUM/GALAXY/CLUSTER and all Tractor disks max(3 FWHM,3 shape_r). Frozen before injection.",
        truth_policy="Analytic untruncated Sersic total, direct pixel-center finite Moffat convolution; same core in generation and recovery. No added source Poisson noise.",
        sky_policy="Zero and local median of matched 64-pixel tile means on 125-145 arcsec circular annulus; fit from injected pixels independently, includes possible model wings.",
        covariance_policy="Prior correlated-tile sensitivity hypothesis (32 arcsec, mix .5), not independently calibrated. Local sky offsets conditioned on, not propagated.",
        scope="Fixed known geometry and catalogue mask; tests conditional ring-domain flux/shape recovery only, not full pipeline or upstream diffuse signal preservation.",
        coverage_thresholds=ann["coverage_thresholds"],truth_cases=TRUTHS,truth_mags=MAGS,
        grid_centers_pix=CENTERS,positions=[])
    if out["git_dirty"]:
        raise ValueError("Clean checkout required")
    images={};ivars={};kernels={};common=None
    for b in BANDS:
        print(f"{b}: validate native quartet",flush=True)
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b,
            hash_inputs=True,require_explicit_bunit=True)
        got=dict(frame.source_evidence["local_hashes"])
        if got!={k:expected[f"{k}:{None if k=='maskbits' else b}"] for k in got} or frame.native_grid_fingerprint!=ann["native_grid_id"]:
            raise ValueError("Native frame lineage mismatch")
        if b=="g":
            wcs=frame.wcs
            ny,nx=frame.shape
            area=float(frame.local_pixel_area_arcsec2);scale=np.sqrt(area)
            tx,ty=map(float,wcs.all_world2pix(*TARGET,0))
            matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=BRICK,
                frame=frame,include_nonprimary=True)
            if matcher.source_sha256!=expected["tractor:None"]:
                raise ValueError("Tractor hash mismatch")
            pos=np.asarray(matcher.pixel_positions).copy()
            sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale for s in matcher.rows])
            width=ap["mask_fwhm_reference_pix"]
            source_radii=np.maximum(3*width,3*sizes)
            del matcher
        images[b]=frame.image_nMgy.copy()
        ivars[b]=frame.invvar_nMgy2.copy()
        valid=frame.valid.copy()
        for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
            if flag in frame.mask_reasons:
                valid&=~frame.mask_reasons[flag]
        common=valid if common is None else common&valid
        del frame
        with zipfile.ZipFile(a.moffat_report) as z:
            data=z.read(b+"-kernel.npy")
        br=ps["bands"][b]
        if br["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(data).hexdigest()!=br["kernel_sha256"]:
            raise ValueError("Frozen core receipt mismatch")
        kernels[b]=np.load(io.BytesIO(data),allow_pickle=False)
    node=np.asarray(ann["profiles"]["median_free"]["node"],dtype=float)
    node[:2]=0.
    out["injected_geometry"]=node
    out["pixel_area_arcsec2"]=area
    pad=int(np.ceil(CROP/scale))
    if 2*pad+1>=min(np.diff(CENTERS)):
        raise ValueError("Grid crop footprints overlap")
    old_noise=gls["noise"]["split"]
    # Fixed control scatter only, no claim of independent validation.
    for cy in CENTERS:
        for cx in CENTERS:
            t=dict(center_xy_pix=[cx,cy],status="NOT_EVALUATED",cases={})
            out["positions"].append(t)
            x0,x1=cx-pad,cx+pad+1;y0,y1=cy-pad,cy+pad+1
            if min(x0,y0)<0 or x1>nx or y1>ny:
                t["status"]="BLOCKED_EDGE";continue
            # Distance of nearest crop pixel to KDG 61, conservative square guard.
            if np.hypot(max(x0-tx,tx-(x1-1),0.),max(y0-ty,ty-(y1-1),0.))*scale<TARGET_GUARD:
                t["status"]="BLOCKED_TARGET_PROXIMITY";continue
            print(f"Position {cx},{cy}: checking coverage",flush=True)
            sl=np.s_[y0:y1,x0:x1]
            yy,xx=np.mgrid[y0:y1,x0:x1]
            anchor=wcs.pixel_to_world(cx,cy).icrs
            world=wcs.pixel_to_world(xx,yy).icrs
            sep=anchor.separation(world).arcsec;angle=anchor.position_angle(world).rad
            east,north=sep*np.sin(angle),sep*np.cos(angle)
            rad,sector=ellipse(east,north,node)
            rings=np.searchsorted(EDGES,rad,side="right")-1
            rings[(rings<0)|(rings>=N)]=-1
            valid=common[sl]&~circle_union(rad.shape,pos-[x0,y0],source_radii)
            coverage=annular_support(rings,sector,valid,n_rings=N,n_sectors=NS,**out["coverage_thresholds"])
            t["coverage"]=coverage;t["window_xyxy"]=[x0,y0,x1,y1]
            t["center_icrs_deg"]=[float(anchor.ra.deg),float(anchor.dec.deg)]
            if not np.all(coverage["eligible"]):
                t["status"]="BLOCKED_COVERAGE";continue
            support=(rings>=0)&valid
            t["support_sha256"]=native_boolean_mask_sha256(support)
            rr=rings[support]
            count=np.bincount(rr,minlength=N)
            t["ring_count"]=count
            sky_safe=valid&(sep>=SKY_INNER)&(sep<=SKY_OUTER)
            # Same fixed sky footprints for all truth cases and both bands.
            backgrounds={b:images[b][sl] for b in BANDS}
            base_sky={b:tile_sky(backgrounds[b],sky_safe,xx,yy,east,north) for b in BANDS}
            t["blank_sky"]=base_sky
            pixkeys=np.column_stack((xx[support]//TILE,yy[support]//TILE))
            keys,inv=np.unique(pixkeys,axis=0,return_inverse=True)
            nt=len(keys);L=np.bincount(rr*nt+inv,minlength=N*nt).reshape(N,nt)
            xy=(keys*TILE+(TILE-1)/2-[cx,cy])*scale
            white=[np.diag(np.bincount(rr,weights=1/ivars[b][sl][support],minlength=N)) for b in BANDS]
            cov=conditional_block_covariance(xy,[L,L],old_noise["coherent_scales"],
                old_noise["coherent_correlation"],white,band_order=BANDS,length_arcsec=32.,mix=.5)["covariance"]
            nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
            rm=np.asarray([support&(rings==i) for i in range(N)])
            ops=[adjoint_annular_operator(rad,nodes,rm,kernels[b],
                grid_id=ann["native_grid_id"],mask_grid_id=ann["native_grid_id"]) for b in BANDS]
            del rm
            def predictor(z):
                return np.concatenate([op@sersic_intensity(nodes,*p) for op,p in zip(ops,np.exp(z.reshape(2,3)))])
            blank=np.array([np.bincount(rr,weights=backgrounds[b][support],minlength=N) for b in BANDS])
            t["blank_ring_flux_nMgy"]=blank
            t["covariance_nMgy2"]=cov
            truthflux=10**((22.5-np.array(MAGS))/2.5)
            for label,re,n in TRUTHS:
                print(f"  {label}",flush=True)
                pars=np.array([[f/total(1.,re,n,node[2],area),re,n] for f in truthflux])
                injected=[fftconvolve(sersic_intensity(rad,*p),kernels[b],mode="same") for b,p in zip(BANDS,pars)]
                signal=np.array([np.bincount(rr,weights=im[support],minlength=N) for im in injected])
                data=blank+signal
                # Check that the generated direct native model and the finite
                # radial interpolation agree, without forcing a perfect recovery.
                pred=predictor(np.log(pars.ravel())).reshape(2,N)
                if not np.allclose(pred,signal,rtol=.003,atol=.002):
                    raise ValueError("Direct injection versus forward response mismatch")
                c=t["cases"][label]=dict(truth_parameters=pars,truth_total_nMgy=truthflux,
                    truth_observed_ring_flux_nMgy=signal, fits={})
                local={b:tile_sky(backgrounds[b]+im,sky_safe,xx,yy,east,north) for b,im in zip(BANDS,injected)}
                c["injected_local_sky"]=local
                for bg in ("zero","local_constant"):
                    if bg=="local_constant" and any(local[b] is None for b in BANDS):
                        c["fits"][bg]=dict(status="BLOCKED_LOCAL_SKY")
                        continue
                    offsets=np.array([0. if bg=="zero" else local[b]["offset"] for b in BANDS])
                    obs=(data-offsets[:,None]*count).ravel()
                    # Deliberately use a common initialization distinct from truth.
                    start=np.log([[.015,45.,1.],[.028,45.,1.]])
                    fit=fit_conditional_gls(obs,cov,predictor,start.ravel(),
                        (np.log([.0001,5.,.35]*2),np.log([2.,120.,4.]*2)),train=np.ones(2*N,bool))
                    fit["sky_offsets_nMgy_pix"]=offsets
                    if fit["success"] and not fit["boundary"] and fit["conditional_parameter_covariance"] is not None:
                        p=np.exp(fit["parameters"].reshape(2,3))
                        f=np.array([total(*v,node[2],area) for v in p])
                        dm=-2.5*np.log10(f/truthflux)
                        fit.update(recovery_status="INTERIOR_FULL_RANK",recovered_parameters=p,
                            recovered_model_total_nMgy=f,delta_magnitude=dm,
                            delta_color_gr=float(dm[0]-dm[1]),relative_re_error=p[:,1]/re-1)
                    else:
                        fit["recovery_status"]="BLOCKED_FIT"
                    c["fits"][bg]=fit
            t["status"]="EVALUATED_NOT_ADOPTED"
    out["position_counts"]={k:sum(t["status"]==k for t in out["positions"]) for k in sorted({t["status"] for t in out["positions"]})}
    h=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in ("g","r","z")})
    for key,digest in expected.items():
        kind,band=key.split(":")
        if sha(root/product_for(h,kind,None if band=="None" else band).relative_path)!=digest:
            raise RuntimeError("Original input changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-injection-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("injection-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)
    return 0 if out["position_counts"].get("EVALUATED_NOT_ADOPTED",0)>0 else 2


def wide_recovery(a,root,ann,ap,ps,gls,parents):
    """Fixed widefield coadd injection with observed-support and mask-loss controls."""
    env=read(a.environment_report,"widefield-environment.json")
    scene=read(a.outer_scene_report,"outer-scene.json")
    pf=json.loads(a.wide_preflight.read_text(encoding="utf-8-sig"))
    expected=env["original_hashes_verified"]
    bricks=("1485p685","1488p687","1492p685","1495p687","1498p685")
    for r in (env,scene):
        if (tuple(r["target"])!=TARGET or r["release"]!=RELEASE or r["region"]!=REGION
            or r["science_adopted"] or r["git_dirty"] or not r["originals_unchanged"]
            or r["original_hashes_verified"]!=expected):
            raise ValueError("Unexpected widefield parent")
    if (set(expected)!=set(bricks) or not pf["download"]["complete"]
        or env["parent_sha256"]!={"preflight":sha(a.wide_preflight),"aperture":sha(a.aperture_report)}
        or scene["parent_sha256"]!={"preflight":sha(a.wide_preflight),"aperture":sha(a.aperture_report),
            "annular":sha(a.annular_report),"environment":sha(a.environment_report)}
        or any(ann["original_hashes_verified"][k]!=v for k,v in expected[BRICK].items())):
        raise ValueError("Widefield lineage mismatch")
    entries={r["relative_path"]:r for r in pf["download"]["results"]}
    if len(entries)!=40 or len(pf["download"]["results"])!=40:
        raise ValueError("Unexpected widefield census")
    for brick in bricks:
        hit=BrickHit(RELEASE,REGION,brick,0.,0.,0.,0.,{b:1 for b in BANDS})
        for key,digest in expected[brick].items():
            kind,b=key.split(":")
            rel=product_for(hit,kind,None if b=="None" else b).relative_path
            if entries[rel]["sha256"]!=digest or sha(root/rel)!=digest:
                raise ValueError("Original hash mismatch: "+rel)
    repo=Path(__file__).resolve().parent.parent
    edges=np.r_[EDGES,np.arange(120.,181.,10.)];nr=len(edges)-1
    grid_centers=(810,2790)
    # The two truths use distinct known geometries, never inferred.
    med=np.array(ann["profiles"]["median_free"]["node"],float);med[:2]=0.
    truths=(("extended",57.,1.,med),("subaru_shape",81.6,.4,np.array([0.,0.,.72,53.1])))
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,target=TARGET,
        release=RELEASE,region=REGION,band_order=BANDS,git_commit=subprocess.check_output(
        ["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        parent_sha256=dict(parents,gls=sha(a.gls_report),atlas=sha(a.atlas_report),
            preflight=sha(a.wide_preflight),environment=sha(a.environment_report),outer_scene=sha(a.outer_scene_report)),
        original_hashes_verified=expected,covariance_calibrated=False,masked_flux_reconstructed=False,
        design="20 fixed native centers, four per brick; 210 arcsec square half-width, 318 arcsec target guard. No replacements. NPRIMARY and native gr hard validity. Test footprints may share sky/exposures across bricks; not independent trials.",
        truth_policy="Known geometry and direct finite Moffat convolution; same synthetic core from main brick used for generation and inversion, not a measured PSF of neighboring bricks. No source shot noise or upstream CCD recovery.",
        mask_policy="Gaia significant astrometry within full target aperture; outer catalogue 3/6 FWHM capped at 30 arcsec only outside a=110 and only centroids beyond a=110. Target SGA and M81 omitted from outer disks; native warning bits not target exclusions. Local catalogs only, no membership inference.",
        sky_policy="Zero and local paired tile-median sky on 185-205 arcsec circular annulus; all catalog disks except M81 and KDG61, native warning bits retained for sky only. Fixed masks, no residual clipping. No independent absolute sky calibration.",
        covariance_policy="Prior main-brick conditional tile scales transferred as stress hypothesis, not calibrated for other bricks; no sky covariance propagation.",
        edges_arcsec=edges,coverage_thresholds=ann["coverage_thresholds"],truth_cases=truths,truth_mags=MAGS,
        grid_centers_pix=grid_centers,positions=[])
    if out["git_dirty"]:
        raise ValueError("Clean checkout required")
    kernels={}
    for b in BANDS:
        with zipfile.ZipFile(a.moffat_report) as z:
            data=z.read(b+"-kernel.npy")
        br=ps["bands"][b]
        if br["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(data).hexdigest()!=br["kernel_sha256"]:
            raise ValueError("Frozen core mismatch")
        kernels[b]=np.load(io.BytesIO(data),allow_pickle=False)
    noise=gls["noise"]["split"]
    truthflux=10**((22.5-np.array(MAGS))/2.5)
    target=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
    for brick in bricks:
        print(brick,flush=True)
        frames=[load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b,
            hash_inputs=True,require_explicit_bunit=True) for b in BANDS]
        for b,f in zip(BANDS,frames):
            if (dict(f.source_evidence["local_hashes"])!={k:expected[brick][f"{k}:{None if k=='maskbits' else b}"]
                for k in ("image","invvar","nexp","maskbits")}
                or f.native_grid_fingerprint!=env["bricks"][brick]["bands"][b]["grid_id"]):
                raise ValueError("Native frame mismatch")
        g,r=frames
        primary=~g.mask_reasons["NPRIMARY"]
        if g.native_grid_fingerprint!=r.native_grid_fingerprint or not np.array_equal(primary,~r.mask_reasons["NPRIMARY"]):
            raise ValueError("Common gr identity mismatch")
        if native_boolean_mask_sha256(primary)!=env["bricks"][brick]["primary_sha256"]:
            raise ValueError("Native ownership receipt mismatch")
        grid=g.native_grid_fingerprint;wcs=g.wcs
        area=float(g.local_pixel_area_arcsec2);scale=np.sqrt(area);ny,nx=g.shape
        pad=int(np.ceil(210./scale))
        if 2*pad+1>=min(np.diff(grid_centers)):
            raise ValueError("Within-brick crop overlap")
        matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=g,
                                       include_nonprimary=True)
        if matcher.source_sha256!=expected[brick]["tractor:None"]:
            raise ValueError("Tractor mismatch")
        pos=np.asarray(matcher.pixel_positions).copy()
        sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale for s in matcher.rows])
        ast=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in matcher.rows])
        ordinary=np.array([not(s["ref_cat"]=="L4" and s["ref_id"] in (5022052,5054042)) for s in matcher.rows])
        width=float(ap["mask_fwhm_reference_pix"]*ap["pixel_scale_arcsec"]/scale)
        del matcher
        tx,ty=map(float,wcs.all_world2pix(*TARGET,0))
        for cy in grid_centers:
            for cx in grid_centers:
                t=dict(brick=brick,center_xy_pix=[cx,cy],status="NOT_EVALUATED",cases={})
                out["positions"].append(t)
                x0,x1=cx-pad,cx+pad+1;y0,y1=cy-pad,cy+pad+1
                if min(x0,y0)<0 or x1>nx or y1>ny:
                    t["status"]="BLOCKED_EDGE";continue
                if np.hypot(max(x0-tx,tx-(x1-1),0.),max(y0-ty,ty-(y1-1),0.))*scale<318.:
                    t["status"]="BLOCKED_TARGET_PROXIMITY";continue
                print(f"  {cx},{cy}",flush=True)
                sl=np.s_[y0:y1,x0:x1];yy,xx=np.mgrid[y0:y1,x0:x1]
                anchor=wcs.pixel_to_world(cx,cy).icrs;world=wcs.pixel_to_world(xx,yy).icrs
                sep=anchor.separation(world).arcsec;pa=anchor.position_angle(world).rad
                east,north=sep*np.sin(pa),sep*np.cos(pa)
                t["center_icrs_deg"]=[float(anchor.ra.deg),float(anchor.dec.deg)]
                t["window_xyxy"]=[x0,y0,x1,y1]
                hard=g.valid[sl]&r.valid[sl]&primary[sl]
                lp=pos-[x0,y0]
                base=hard&~circle_union(hard.shape,lp[ast],np.full(int(ast.sum()),3*width))
                sky=hard.copy()
                for f in frames:
                    for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                        if flag in f.mask_reasons:
                            sky&=~f.mask_reasons[flag][sl]
                sky&=~circle_union(hard.shape,lp[ordinary],np.maximum(3*width,3*sizes[ordinary]))
                sky&=(sep>=185.)&(sep<=205.)
                backgrounds=[f.image_nMgy[sl] for f in frames]
                t["blank_sky"]=[tile_sky(v,sky,xx,yy,east,north) for v in backgrounds]
                for label,re,n,node in truths:
                    rad,sector=ellipse(east,north,node)
                    rings=np.searchsorted(edges,rad,side="right")-1
                    rings[(rings<0)|(rings>=nr)]=-1
                    px,py=pos.T
                    cen=wcs.pixel_to_world(px,py).icrs
                    dist=anchor.separation(cen).arcsec;ang=anchor.position_angle(cen).rad
                    centrad,_=ellipse(dist*np.sin(ang),dist*np.cos(ang),node)
                    outer=ordinary&(centrad>=110.)&(dist<=213.)
                    masks={"gaia_astrometric":base}
                    for fac in (3,6):
                        disk=circle_union(hard.shape,lp[outer],np.minimum(30./scale,np.maximum(fac*width,3*sizes[outer])))
                        masks[f"outer_catalog_{fac}"]=base&(~disk|(rad<110.))
                    pars=np.array([[f/total(1.,re,n,node[2],area),re,n] for f in truthflux])
                    injected=[fftconvolve(sersic_intensity(rad,*p),kernels[b],mode="same") for b,p in zip(BANDS,pars)]
                    local=[tile_sky(v+im,sky,xx,yy,east,north) for v,im in zip(backgrounds,injected)]
                    c=t["cases"][label]=dict(truth_parameters=pars,truth_total_nMgy=truthflux,node=node,
                        local_sky=local,masks={})
                    inside=rings>=0
                    def ring_sums(im,use):
                        return np.bincount(rings[use],weights=im[use],minlength=nr)
                    full=np.array([ring_sums(im,inside) for im in injected])
                    c["unmasked_model_ring_flux_nMgy"]=full
                    for maskname,valid in masks.items():
                        cover=annular_support(rings,sector,valid,n_rings=nr,n_sectors=NS,**out["coverage_thresholds"])
                        support=inside&valid
                        signal=np.array([ring_sums(im,support) for im in injected])
                        blank=np.array([ring_sums(im,support) for im in backgrounds])
                        mt=c["masks"][maskname]=dict(coverage=cover,
                            observed_injected_ring_flux_nMgy=signal,blank_ring_flux_nMgy=blank,
                            support_sha256=native_boolean_mask_sha256(support),fits={})
                        for limit in (110,180):
                            # Outer recipes are identical inside 110; don't fit duplicates.
                            if limit==110 and maskname!="gaia_astrometric":
                                continue
                            k=int(np.flatnonzero(edges[1:]==limit)[0])+1
                            if not np.all(np.asarray(cover["eligible"])[:k]):
                                mt["fits"][str(limit)]=dict(status="BLOCKED_COVERAGE")
                                continue
                            use=support&(rings<k);rr=rings[use]
                            count=np.bincount(rr,minlength=k)
                            keys,inv=np.unique(np.column_stack((xx[use]//TILE,yy[use]//TILE)),axis=0,return_inverse=True)
                            L=np.bincount(rr*len(keys)+inv,minlength=k*len(keys)).reshape(k,-1)
                            xy=(keys*TILE+(TILE-1)/2-[cx,cy])*scale
                            white=[np.diag(np.bincount(rr,weights=1/f.invvar_nMgy2[sl][use],minlength=k)) for f in frames]
                            cov=conditional_block_covariance(xy,[L,L],noise["coherent_scales"],
                                noise["coherent_correlation"],white,band_order=BANDS,length_arcsec=32.,mix=.5)["covariance"]
                            nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
                            rm=np.asarray([use&(rings==i) for i in range(k)])
                            ops=[adjoint_annular_operator(rad,nodes,rm,kernels[b],grid_id=grid,mask_grid_id=grid) for b in BANDS]
                            del rm
                            def pred(z):
                                return np.concatenate([op@sersic_intensity(nodes,*p) for op,p in zip(ops,np.exp(z.reshape(2,3)))])
                            receipt=mt["fits"][str(limit)]=dict(status="EVALUATED_NOT_ADOPTED",recipes={})
                            if not np.allclose(pred(np.log(pars.ravel())),signal[:,:k].ravel(),rtol=.003,atol=.002):
                                receipt["status"]="BLOCKED_FORWARD_REPLAY";continue
                            for mode in ("signal_only","zero","local_constant"):
                                if mode=="local_constant" and any(v is None for v in local):
                                    receipt["recipes"][mode]=dict(status="BLOCKED_LOCAL_SKY");continue
                                offsets=np.array([v["offset"] for v in local]) if mode=="local_constant" else np.zeros(2)
                                data=signal[:,:k]+(0. if mode=="signal_only" else blank[:,:k])-offsets[:,None]*count
                                try:
                                    fit=fit_conditional_gls(data.ravel(),cov,pred,np.log([[.015,45.,1.],[.028,45.,1.]]).ravel(),
                                        (np.log([.0001,5.,.35]*2),np.log([2.,120.,4.]*2)),train=np.ones(2*k,bool))
                                except (ValueError,np.linalg.LinAlgError) as exc:
                                    receipt["recipes"][mode]=dict(status="BLOCKED_NUMERICAL",reason=str(exc));continue
                                fit["sky_offsets_nMgy_pix"]=offsets
                                if fit["success"] and not fit["boundary"] and fit["conditional_parameter_covariance"] is not None:
                                    params=np.exp(fit["parameters"].reshape(2,3))
                                    recovered=np.array([total(*v,node[2],area) for v in params])
                                    dm=-2.5*np.log10(recovered/truthflux)
                                    fit.update(recovery_status="INTERIOR_FULL_RANK",recovered_parameters=params,
                                        recovered_model_total_nMgy=recovered,delta_magnitude=dm,
                                        delta_color_gr=float(dm[0]-dm[1]),relative_re_error=params[:,1]/re-1)
                                else:
                                    fit["recovery_status"]="BLOCKED_FIT"
                                receipt["recipes"][mode]=fit
                            del ops,cov
                t["status"]="EVALUATED_NOT_ADOPTED"
        del frames,g,r,primary
    out["position_counts"]={k:sum(t["status"]==k for t in out["positions"]) for k in sorted({t["status"] for t in out["positions"]})}
    for rel,entry in entries.items():
        if sha(root/rel)!=entry["sha256"]:
            raise RuntimeError("Original changed: "+rel)
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-wide-injection-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("wide-injection.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)
    return 0 if out["position_counts"].get("EVALUATED_NOT_ADOPTED",0)>0 else 2


if __name__=="__main__":
    raise SystemExit(main())
