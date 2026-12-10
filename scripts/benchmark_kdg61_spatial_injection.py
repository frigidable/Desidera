"""DB01 fixed-support spatial robust fit, paired widefield injections.

Experimental, not a calibrated likelihood or adopted estimator.
All native science pixels retained; common gr block influence.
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
from scipy.optimize import least_squares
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
    p.add_argument("--wide-injection-report",type=Path,required=True)
    p.add_argument("--spatial-parent",type=Path,help="Explicit source-stratified block experiment; replay all previous supports")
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
    if a.wide_preflight is None:
        p.error("All widefield receipts required")
    return wide_recovery(a,root,ann,ap,ps,gls,parents)


def block_system(rad,nodes,support,backgrounds,injected,ivars,kernels,origin,partition=None):
    """Native block means and exact adjoint of sampled radial interpolation.

    Each block has all available pixels, even partial blocks. For each
    finite kernel, convolve the observed-support indicator by the reflected
    PSF in a local padded patch. Integrate the linear radial basis on that
    patch. No full-size mask cube or resampling.
    """
    x0,y0=origin;ny,nx=rad.shape
    counts=[];keys=[];blank=[];signal=[];formal=[];responses=[[],[]]
    step=float(nodes[1]-nodes[0])
    if not np.allclose(np.diff(nodes),step) or nodes[0]!=0 or nodes[-1]<=rad.max():
        raise ValueError("Invalid radial interpolation nodes")
    for y in range((-y0)%TILE-TILE,ny,TILE):
        for x in range((-x0)%TILE-TILE,nx,TILE):
            xa,xb=max(x,0),min(x+TILE,nx);ya,yb=max(y,0),min(y+TILE,ny)
            if xa>=xb or ya>=yb: continue
            sl=np.s_[ya:yb,xa:xb]
            strata=((0,support[sl]),) if partition is None else ((0,support[sl]&~partition[sl]),(1,support[sl]&partition[sl]))
            for group,mask in strata:
                n=int(mask.sum())
                if not n: continue
                counts.append(n);keys.append(((x+x0)//TILE,(y+y0)//TILE) if partition is None else ((x+x0)//TILE,(y+y0)//TILE,group))
                blank.append([float(v[sl][mask].mean()) for v in backgrounds])
                signal.append([float(v[sl][mask].mean()) for v in injected])
                formal.append([float(np.sum(1/v[sl][mask])/n**2) for v in ivars])
                for j,b in enumerate(BANDS):
                    kernel=kernels[b]
                    if any(v%2!=1 for v in kernel.shape) or np.any(kernel<0) or not np.isclose(kernel.sum(),1):
                        raise ValueError("Expected normalized positive odd kernel")
                    hy,hx=np.array(kernel.shape)//2
                    lx,rx=max(0,xa-hx),min(nx,xb+hx);ly,ry=max(0,ya-hy),min(ny,yb+hy)
                    v=np.zeros((ry-ly,rx-lx))
                    v[ya-ly:yb-ly,xa-lx:xb-lx]=mask
                    adj=fftconvolve(v,kernel[::-1,::-1],mode="same")
                    if adj.min()<-1e-10:
                        raise ValueError("Negative adjoint mass")
                    adj=np.maximum(adj,0)/n
                    rr=rad[ly:ry,lx:rx]/step
                    lo=np.floor(rr).astype(int);alpha=rr-lo
                    h=np.bincount(lo.ravel(),weights=(adj*(1-alpha)).ravel(),minlength=len(nodes))
                    h+=np.bincount((lo+1).ravel(),weights=(adj*alpha).ravel(),minlength=len(nodes))
                    if not np.isclose(h.sum(),1,rtol=1e-10,atol=1e-10):
                        raise ValueError("Truncated PSF response in block")
                    responses[j].append(h)
    if len(counts)<12:
        raise ValueError("Insufficient spatial blocks")
    return dict(counts=np.array(counts),keys=np.array(keys),blank=np.array(blank),
        signal=np.array(signal),formal=np.array(formal),response=[np.array(v) for v in responses])


def verify_partition(blocks,old):
    """Prove pixel count, signed flux and formal variance closure per tile."""
    keys=np.asarray(blocks["keys"]);counts=np.asarray(blocks["counts"])
    prior_keys=np.asarray(old["tile_id"])
    unique,idx=np.unique(keys[:,:2],axis=0,return_inverse=True)
    order={tuple(k):i for i,k in enumerate(unique)}
    if len(unique)!=len(prior_keys) or any(tuple(k) not in order for k in prior_keys):
        raise ValueError("Partition changed tile census")
    take=np.array([order[tuple(k)] for k in prior_keys])
    n=np.bincount(idx,weights=counts)
    if not np.array_equal(n[take],old["counts"]):
        raise ValueError("Partition changed tile counts")
    for field,prior,power in (("blank","block_blank_mean_nMgy_pix",1),
                               ("signal","block_injected_mean_nMgy_pix",1),
                               ("formal","formal_mean_variance",2)):
        v=np.column_stack([np.bincount(idx,weights=blocks[field][:,j]*counts**power)/n**power for j in range(2)])
        if not np.allclose(v[take],old[prior],rtol=1e-10,atol=1e-12):
            raise ValueError("Partition closure failed: "+field)


def joint_transform(z,f_scale=2.):
    """Equivalent least-squares residuals for soft-L1 of the gr block norm."""
    s=np.sum(z*z,axis=1)/f_scale**2
    return z*np.sqrt(2/(np.sqrt(1+s)+1))[:,None]


def fit_blocks(data,sigma,response,nodes,method):
    if not np.all(np.isfinite(sigma)) or np.any(sigma<=0):
        raise ValueError("Invalid conditional scale")
    if method not in ("linear","joint_soft_l1"):
        raise ValueError("Unknown estimator")
    def raw(z):
        p=np.exp(z.reshape(2,3))
        pred=np.column_stack([response[j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        return (pred-data)/sigma
    def objective(z):
        v=raw(z)
        return (joint_transform(v) if method=="joint_soft_l1" else v).ravel()
    lower=np.log([.0001,5.,.35]*2);upper=np.log([2.,120.,4.]*2)
    f=least_squares(objective,np.log([[.015,45.,1.],[.028,45.,1.]]).ravel(),
        bounds=(lower,upper),max_nfev=250,ftol=1e-8,xtol=1e-8,gtol=1e-8)
    rank=int(np.linalg.matrix_rank(f.jac))
    boundary=bool(np.any(f.active_mask) or np.any(np.minimum(f.x-lower,upper-f.x)<1e-5))
    v=raw(f.x)
    w=1/np.sqrt(1+np.sum(v*v,axis=1)/4) if method=="joint_soft_l1" else np.ones(len(v))
    return dict(recovery_status="INTERIOR_FULL_RANK" if f.success and rank==6 and not boundary else "BLOCKED_FIT",
        success=bool(f.success),boundary=boundary,jacobian_rank=rank,nfev=f.nfev,
        message=str(f.message),recovered_parameters=np.exp(f.x.reshape(2,3)),
        conditional_objective=float(2*f.cost),raw_standardized_residuals=v,
        shared_block_influence=w,effective_block_count=float(w.sum()**2/np.sum(w*w)),
        conditional_covariance=None)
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
    old=read(a.wide_injection_report,"wide-injection.json")
    parent_hashes=dict(parents,gls=sha(a.gls_report),atlas=sha(a.atlas_report),
        preflight=sha(a.wide_preflight),environment=sha(a.environment_report),outer_scene=sha(a.outer_scene_report))
    if (old["parent_sha256"]!=parent_hashes or old["original_hashes_verified"]!=expected
        or old["git_dirty"] or old["science_adopted"] or not old["originals_unchanged"]):
        raise ValueError("Unexpected baseline injection receipt")
    previous={(t["brick"],tuple(t["center_xy_pix"])):t for t in old["positions"]}
    if len(previous)!=20:
        raise ValueError("Unexpected baseline census")
    spatial=None
    spatial_positions={}
    if a.spatial_parent is not None:
        spatial=read(a.spatial_parent,"spatial-injection.json")
        if (spatial["parent_sha256"]!=parent_hashes or spatial["baseline_injection_sha256"]!=sha(a.wide_injection_report)
            or spatial["original_hashes_verified"]!=expected or spatial["git_dirty"]
            or spatial["science_adopted"] or not spatial["originals_unchanged"]):
            raise ValueError("Unexpected spatial comparator")
        spatial_positions={(t["brick"],tuple(t["center_xy_pix"])):t for t in spatial["positions"]}
        if len(spatial_positions)!=25: raise ValueError("Unexpected spatial census")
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
        baseline_injection_sha256=sha(a.wide_injection_report),original_hashes_verified=expected,covariance_calibrated=False,masked_flux_reconstructed=False,
        design="Replay 20 fixed native centers; additionally one center (1800,1800) per brick, with unchanged guard and edge tests. New centers not chosen from recovered results; crop/sky footprints and exposures may overlap, not independent holdout. No replacements.",
        truth_policy="Known geometry and direct finite Moffat convolution; same synthetic core from main brick used for generation and inversion, not a measured PSF of neighboring bricks. No source shot noise or upstream CCD recovery.",
        mask_policy="Exact previous Gaia significant-astrometry target support. No new target masks, no clipping. Local catalogs only; no membership inference.",
        sky_policy="Zero and local paired tile-median sky on 185-205 arcsec circular annulus; all catalog disks except M81 and KDG61, native warning bits retained for sky only. Fixed masks, no residual clipping. No independent absolute sky calibration.",
        covariance_policy="Diagonal block mean scale sqrt(prior coherent scale squared + formal mean variance), multiplied by sqrt(tile pixel fraction) in objective. Shared gr soft-L1 block influence with f_scale=2; linear identical-support comparator. No calibrated covariance, no sky covariance propagation.",
        edges_arcsec=edges,coverage_thresholds=ann["coverage_thresholds"],truth_cases=truths,truth_mags=MAGS,
        grid_centers_pix=grid_centers,positions=[])
    if spatial is not None:
        out.update(spatial_parent_sha256=sha(a.spatial_parent),
            source_strata_policy="Split each 64x64 tile into pixels inside and outside the union of ordinary local Tractor source disks; radius max(3 reference FWHM,3 shape_r), capped 30 arcsec. M81 and target SGA omitted. All observed science pixels retained; not a membership classifier. No residual-based partition or tuning.",
            covariance_policy="Same diagonal conditional scale and area-fraction weighting as comparator, separately per stratum; within-tile cross-stratum covariance ignored, not a calibrated likelihood. Joint gr soft-L1 influence per stratum.",
            scope="Development replay only; same 25 positions and truth cases, no independent new field.")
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
        for cohort,positions in (("replay",[(x,y) for y in grid_centers for x in grid_centers]),
                                 ("new_center",[(1800,1800)])):
            for cx,cy in positions:
                prior=previous.get((brick,(cx,cy)))
                sp=spatial_positions.get((brick,(cx,cy)))
                t=dict(brick=brick,center_xy_pix=[cx,cy],cohort=cohort,status="NOT_EVALUATED",cases={})
                out["positions"].append(t)
                x0,x1=cx-pad,cx+pad+1;y0,y1=cy-pad,cy+pad+1
                if min(x0,y0)<0 or x1>nx or y1>ny:
                    t["status"]="BLOCKED_EDGE"
                    if prior is not None and prior["status"]!=t["status"]: raise ValueError("Edge replay")
                    if sp is not None and sp["status"]!=t["status"]: raise ValueError("Spatial edge replay")
                    continue
                if np.hypot(max(x0-tx,tx-(x1-1),0.),max(y0-ty,ty-(y1-1),0.))*scale<318.:
                    t["status"]="BLOCKED_TARGET_PROXIMITY"
                    if prior is not None and prior["status"]!=t["status"]: raise ValueError("Guard replay")
                    if sp is not None and sp["status"]!=t["status"]: raise ValueError("Spatial guard replay")
                    continue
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
                partition=None if spatial is None else circle_union(hard.shape,lp[ordinary],np.minimum(30./scale,np.maximum(3*width,3*sizes[ordinary])))
                if partition is not None: t["source_partition_sha256"]=native_boolean_mask_sha256(partition)
                backgrounds=[f.image_nMgy[sl] for f in frames]
                t["blank_sky"]=[tile_sky(v,sky,xx,yy,east,north) for v in backgrounds]
                for label,re,n,node in truths:
                    rad,sector=ellipse(east,north,node)
                    rings=np.searchsorted(edges,rad,side="right")-1
                    rings[(rings<0)|(rings>=nr)]=-1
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
                    cover=annular_support(rings,sector,base,n_rings=nr,n_sectors=NS,**out["coverage_thresholds"])
                    support=inside&base
                    signal=np.array([ring_sums(im,support) for im in injected])
                    blank=np.array([ring_sums(im,support) for im in backgrounds])
                    mt=c["masks"]["gaia_astrometric"]=dict(coverage=cover,
                        observed_injected_ring_flux_nMgy=signal,blank_ring_flux_nMgy=blank,
                        support_sha256=native_boolean_mask_sha256(support),fits={})
                    spmask=None
                    if sp is not None:
                        if sp["status"]!="EVALUATED_NOT_ADOPTED": raise ValueError("Spatial position replay")
                        spmask=sp["cases"][label]["masks"]["gaia_astrometric"]
                        if mt["support_sha256"]!=spmask["support_sha256"] or not np.array_equal(cover["eligible"],spmask["coverage"]["eligible"]):
                            raise ValueError("Spatial support replay")
                    oldmask=None
                    if prior is not None:
                        if prior["status"]!="EVALUATED_NOT_ADOPTED":
                            raise ValueError("Position replay status mismatch")
                        oldcase=prior["cases"][label]
                        oldmask=oldcase["masks"]["gaia_astrometric"]
                        if (mt["support_sha256"]!=oldmask["support_sha256"]
                            or not np.array_equal(cover["eligible"],oldmask["coverage"]["eligible"])
                            or not np.allclose(signal,oldmask["observed_injected_ring_flux_nMgy"],rtol=1e-10,atol=1e-10)
                            or not np.allclose(blank,oldmask["blank_ring_flux_nMgy"],rtol=1e-10,atol=1e-10)):
                            raise ValueError("Baseline pixel/ring replay mismatch")
                        for new,old_sky in zip(local,oldcase["local_sky"]):
                            if (new is None)!=(old_sky is None) or (new is not None and
                                (not np.isclose(new["offset"],old_sky["offset"],rtol=1e-10,atol=1e-13)
                                 or not np.array_equal(new["tile_ids"],old_sky["tile_ids"]))):
                                raise ValueError("Baseline sky replay mismatch")
                    for limit in (110,180):
                        k=int(np.flatnonzero(edges[1:]==limit)[0])+1
                        if not np.all(np.asarray(cover["eligible"])[:k]):
                            mt["fits"][str(limit)]=dict(status="BLOCKED_COVERAGE")
                            if oldmask is not None and oldmask["fits"][str(limit)]["status"]!="BLOCKED_COVERAGE":
                                raise ValueError("Coverage status replay mismatch")
                            if spmask is not None and spmask["fits"][str(limit)]["status"]!="BLOCKED_COVERAGE": raise ValueError("Spatial coverage replay")
                            continue
                        print(f"    {label} {limit} arcsec",flush=True)
                        use=support&(rings<k)
                        nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
                        blocks=block_system(rad,nodes,use,backgrounds,injected,
                            [f.invvar_nMgy2[sl] for f in frames],kernels,(x0,y0),partition=partition)
                        pred=blocks["response"]
                        direct=blocks["signal"]
                        test=np.column_stack([pred[j]@sersic_intensity(nodes,*pars[j]) for j in range(2)])
                        if not np.allclose(test,direct,rtol=.003,atol=2e-6):
                            raise ValueError("Block finite PSF response mismatch")
                        # Confirm all observed pixels are represented exactly once.
                        if (blocks["counts"].sum()!=use.sum() or
                            not np.allclose((blocks["blank"]*blocks["counts"][:,None]).sum(axis=0),
                                blank[:,:k].sum(axis=1),rtol=1e-10,atol=1e-9)):
                            raise ValueError("Block flux conservation failure")
                        receipt=mt["fits"][str(limit)]=dict(status="EVALUATED_NOT_ADOPTED",
                            tile_id=blocks["keys"],counts=blocks["counts"],
                            block_blank_mean_nMgy_pix=blocks["blank"],block_injected_mean_nMgy_pix=direct,
                            formal_mean_variance=blocks["formal"],recipes={},
                            max_forward_mean_error=float(np.max(abs(test-direct))))
                        if oldmask is not None:
                            receipt["prior_annular_gls"]=oldmask["fits"][str(limit)]
                        if spmask is not None:
                            spfit=spmask["fits"][str(limit)]
                            if spfit["status"]!="EVALUATED_NOT_ADOPTED": raise ValueError("Spatial fit replay")
                            verify_partition(blocks,spfit)
                            receipt["prior_spatial_recipes"]=spfit["recipes"]
                        sigma=np.sqrt(np.asarray(noise["coherent_scales"])[None,:]**2+blocks["formal"])
                        sigma/=np.sqrt(blocks["counts"][:,None]/TILE**2)
                        for mode in ("signal_only","zero","local_constant"):
                            if mode=="local_constant" and any(v is None for v in local):
                                receipt["recipes"][mode]=dict(status="BLOCKED_LOCAL_SKY")
                                continue
                            offsets=np.array([v["offset"] for v in local]) if mode=="local_constant" else np.zeros(2)
                            data=direct+(0. if mode=="signal_only" else blocks["blank"])-offsets
                            result=receipt["recipes"][mode]={}
                            for method in ("linear","joint_soft_l1"):
                                try:
                                    fit=fit_blocks(data,sigma,pred,nodes,method)
                                except (ValueError,np.linalg.LinAlgError) as exc:
                                    result[method]=dict(recovery_status="BLOCKED_NUMERICAL",reason=str(exc));continue
                                fit["sky_offsets_nMgy_pix"]=offsets
                                if fit["recovery_status"]=="INTERIOR_FULL_RANK":
                                    params=fit["recovered_parameters"]
                                    recovered=np.array([total(*v,node[2],area) for v in params])
                                    dm=-2.5*np.log10(recovered/truthflux)
                                    fit.update(recovered_model_total_nMgy=recovered,delta_magnitude=dm,
                                        delta_color_gr=float(dm[0]-dm[1]),relative_re_error=params[:,1]/re-1,
                                        delta_n=params[:,2]-n)
                                    fit["joint_engineering_pass"]=bool(np.all(abs(dm)<=.10) and abs(dm[0]-dm[1])<=.05
                                        and np.all(abs(params[:,1]/re-1)<=.10) and np.all(abs(params[:,2]-n)<=.15))
                                result[method]=fit
                        del blocks,pred,sigma
                t["status"]="EVALUATED_NOT_ADOPTED"
        del frames,g,r,primary
    out["position_counts"]={k:sum(t["status"]==k for t in out["positions"]) for k in sorted({t["status"] for t in out["positions"]})}
    for rel,entry in entries.items():
        if sha(root/rel)!=entry["sha256"]:
            raise RuntimeError("Original changed: "+rel)
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix="benchmark-stratified-injection" if spatial is not None else "benchmark-spatial-injection"
    member="stratified-injection.json" if spatial is not None else "spatial-injection.json"
    dest=root/f"{prefix}-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr(member,json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)
    return 0 if out["position_counts"].get("EVALUATED_NOT_ADOPTED",0)>0 else 2




def self_test():
    rng=np.random.default_rng(42)
    yy,xx=np.mgrid[:321,:323]
    rad=np.hypot((xx-160)*.262,(yy-160)*.262/.72)
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    support=(rad<36)&(rng.random(rad.shape)>.08)
    # Asymmetric PSF tests the reflection, not just symmetric kernels.
    kernel=np.array([[.02,.08,.04],[.13,.45,.12],[.03,.08,.05]])
    kernels={b:kernel.copy() for b in BANDS}
    pars=np.array([[.015,25.,.85],[.028,26.,1.05]])
    injected=[fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*p)),kernel,mode="same") for p in pars]
    backgrounds=[np.zeros_like(rad),np.zeros_like(rad)]
    ivars=[np.full_like(rad,1e6),np.full_like(rad,1e6)]
    blocks=block_system(rad,nodes,support,backgrounds,injected,ivars,kernels,(17,25))
    test=np.column_stack([blocks["response"][j]@sersic_intensity(nodes,*p) for j,p in enumerate(pars)])
    if blocks["counts"].sum()!=support.sum() or not np.allclose(test,blocks["signal"],rtol=1e-12,atol=1e-12):
        raise AssertionError("Synthetic forward closure failed")
    z=rng.normal(size=(100,2))*5
    if not np.allclose(np.sum(joint_transform(z)**2,axis=1),8*(np.sqrt(1+np.sum(z*z,axis=1)/4)-1)):
        raise AssertionError("Joint loss identity failed")
    sigma=np.full_like(test,2e-4)
    for method in ("linear","joint_soft_l1"):
        fit=fit_blocks(test,sigma,blocks["response"],nodes,method)
        if fit["recovery_status"]!="INTERIOR_FULL_RANK" or not np.allclose(fit["recovered_parameters"],pars,rtol=1e-5,atol=1e-7):
            raise AssertionError("Synthetic parameter recovery failed: "+method)
    partition=(rng.random(rad.shape)>.65)
    sub=block_system(rad,nodes,support,backgrounds,injected,ivars,kernels,(17,25),partition=partition)
    verify_partition(sub,dict(tile_id=blocks["keys"],counts=blocks["counts"],
        block_blank_mean_nMgy_pix=blocks["blank"],block_injected_mean_nMgy_pix=blocks["signal"],
        formal_mean_variance=blocks["formal"]))
    subpred=np.column_stack([sub["response"][j]@sersic_intensity(nodes,*p) for j,p in enumerate(pars)])
    if not np.allclose(subpred,sub["signal"],rtol=1e-12,atol=1e-12):
        raise AssertionError("Stratified forward closure failed")
    print("SELF_TEST_PASS: native support conservation, asymmetric PSF adjoint, joint loss, both fit closures",flush=True)
    return 0


if __name__=="__main__":
    import sys
    raise SystemExit(self_test() if sys.argv[1:]==["--self-test"] else main())
