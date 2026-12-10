"""DB01 residual atlas, fixed parent GLS fits only. No new fits or source exclusions.

Replays native support and finite-core prediction. Sector statistics are
descriptive; no statistical significance or astrophysical classification.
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
    p.add_argument("--gls-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    ann=read(a.annular_report,"annular-report.json")
    ap=read(a.aperture_report,"aperture-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    gls=read(a.gls_report,"annular-gls-report.json")
    expected=ann["original_hashes_verified"]
    if (gls["git_dirty"] or gls["science_adopted"] or not gls["originals_unchanged"]
        or gls["original_hashes_verified"]!=expected
        or gls["parent_sha256"]!={k:sha(v) for k,v in (("annular",a.annular_report),
            ("aperture",a.aperture_report),("psf",a.moffat_report))}
        or gls["fit_accounting"]["interior_full_rank"]!=24):
        raise ValueError("Unexpected GLS receipt")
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
        gls_report_sha256=sha(a.gls_report),
        residual_policy="Frozen zero-sky full-radius fits, no model selection, no source removal, sectors in prior ellipse coordinates",
        trials={})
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
            catalog=list(matcher.rows)
            catalog_xy=np.asarray(matcher.pixel_positions).copy()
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
    if out["control_mask_sha256"]!=gls["control_mask_sha256"]:
        raise ValueError("Control support replay failed")
    if len(controls)!=len(gls["controls"]):
        raise ValueError("Control census replay failed")
    for new,old in zip(controls,gls["controls"]):
        if (list(new["tile_id"])!=old["tile_id"] or new["footprint_sha256"]!=old["footprint_sha256"]
            or new["role"]!=old["role"] or new["n"]!=old["n"]
            or not np.allclose(new["mean"],old["mean"],rtol=1e-10,atol=1e-13)):
            raise ValueError("Control tile replay failed")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(11,9),constrained_layout=True)
    g=ann["profiles"]["median_free"]
    node=np.array(g["node"])
    rad,sector=ellipse(east,north,node)
    rings=np.searchsorted(EDGES,rad,side="right")-1
    rings[(rings<0)|(rings>=N)]=-1
    nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
    for i,(label,valid) in enumerate(masks.items()):
        support=(rings>=0)&valid
        m=g["masks"][label]
        if native_boolean_mask_sha256(support)!=m["support_sha256"]:
            raise ValueError("Ring support replay failed")
        rr=rings[support]
        index=rr*NS+sector[support]
        count=np.bincount(index,minlength=N*NS).reshape(N,NS)
        for covname,_,_ in COV_CASES:
            key=f"median_free/{label}/{covname}"
            fit=gls["trials"][key]["fits"]["zero_110"]
            t=out["trials"][key]=dict(sector_counts=count,bands={})
            for j,b in enumerate(BANDS):
                pars=np.asarray(fit["profile_parameters"][j])
                model=fftconvolve(np.interp(rad,nodes,sersic_intensity(nodes,*pars)),
                    kernels[b],mode="same")
                obs=np.bincount(rr,weights=images[b][support],minlength=N)
                pred=np.bincount(rr,weights=model[support],minlength=N)
                if (not np.allclose(obs,m["bands"][b]["sky"]["zero"]["signed_ring_flux_nMgy"],rtol=1e-10,atol=1e-10)
                    or not np.allclose(pred,np.asarray(fit["prediction"]).reshape(2,N)[j],rtol=1e-8,atol=1e-8)):
                    raise ValueError("Frozen ring prediction replay failed")
                delta=images[b]-model
                sums=np.bincount(index,weights=delta[support],minlength=N*NS).reshape(N,NS)
                means=np.divide(sums,count,out=np.full((N,NS),np.nan),where=count>0)
                med=np.full((N,NS),np.nan)
                for k in range(N):
                    for q in range(NS):
                        v=support&(rings==k)&(sector==q)
                        if v.any():
                            med[k,q]=np.median(delta[v])
                t["bands"][b]=dict(sector_signed_residual_flux_nMgy=sums,
                    sector_mean_nMgy_pix=means,sector_median_nMgy_pix=med,
                    outer_75_110_sector_flux_nMgy=sums[15:].sum(axis=0),
                    outer_75_110_sector_mean_nMgy_pix=np.divide(sums[15:].sum(axis=0),
                        count[15:].sum(axis=0),out=np.full(NS,np.nan),where=count[15:].sum(axis=0)>0))
                if covname=="correlated_tiles":
                    # Bin only observed residuals, not masked pixels.
                    bs=16;ny,nx=delta.shape
                    h,w=ny//bs,nx//bs
                    keep=support[:h*bs,:w*bs].reshape(h,bs,w,bs)
                    vals=np.where(support,delta,0.)[:h*bs,:w*bs].reshape(h,bs,w,bs)
                    n=keep.sum(axis=(1,3))
                    image=np.divide(vals.sum(axis=(1,3)),n,out=np.full((h,w),np.nan),where=n>=.5*bs**2)
                    extent=[0,w*bs,0,h*bs]
                    lim=np.nanpercentile(abs(image),97)
                    ax[i,j].imshow(image,origin="lower",extent=extent,cmap="RdBu_r",vmin=-lim,vmax=lim)
                    ax[i,j].contour(rad,levels=[30,50,75,110],colors="gray",linewidths=.6)
                    ax[i,j].set_title(b+" / "+label)
    fig.suptitle("KDG 61 frozen correlated-tile GLS residuals (16-pixel means)")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    # Locate extreme validation blocks without removing any.
    zz=np.asarray(gls["noise"]["validation_standardized"])
    order=np.argsort(np.max(abs(zz),axis=1))[::-1][:3]
    out["extreme_validation_tiles"]=[]
    fig,axes=plt.subplots(len(order),2,figsize=(8,3*len(order)),constrained_layout=True,squeeze=False)
    for i,k in enumerate(order):
        record=val[k]; bx,by=np.asarray(record["tile_id"])*TILE
        cx,cy=bx+(TILE-1)/2,by+(TILE-1)/2
        dist=np.hypot(catalog_xy[:,0]-cx,catalog_xy[:,1]-cy)*scale
        near=np.argsort(dist)[:10]
        out["extreme_validation_tiles"].append(dict(record=record,standardized=zz[k],
            nearest_catalog_rows=[dict(catalog[j],distance_arcsec=float(dist[j])) for j in near]))
        x,y=bx-sx0,by-sy0
        ys=slice(max(0,y-TILE),min(sr.shape[0],y+2*TILE))
        xs=slice(max(0,x-TILE),min(sr.shape[1],x+2*TILE))
        for j,b in enumerate(BANDS):
            arr=sky_images[b][ys,xs];lo,hi=np.percentile(arr[np.isfinite(arr)],[5,98])
            axes[i,j].imshow(arr,origin="lower",cmap="gray",vmin=lo,vmax=hi)
            from matplotlib.patches import Rectangle
            axes[i,j].add_patch(Rectangle((x-xs.start-.5,y-ys.start-.5),TILE,TILE,
                fill=False,edgecolor="orange"))
            axes[i,j].set_title(f"{b} tile {record['tile_id']} / z={zz[k,j]:.2f}")
    buf2=io.BytesIO();fig.savefig(buf2,format="png",dpi=140);plt.close(fig)
    print("Residual atlas and control tiles replayed",flush=True)
    h=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in ("g","r","z")})
    for key,digest in expected.items():
        kind,band=key.split(":")
        if sha(root/product_for(h,kind,None if band=="None" else band).relative_path)!=digest:
            raise RuntimeError("Original input changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-residual-atlas-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("residual-atlas.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("galaxy-residuals.png",buf.getvalue())
            z.writestr("validation-tiles.png",buf2.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
