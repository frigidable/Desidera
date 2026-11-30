"""DB01 signed gr elliptical photometry on fixed native support.

No scientific adoption, masked flux replacement, final Sersic fit, or
calibrated covariance. Evaluate frozen geometry and finite core hypotheses.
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
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_aperture import significant_astrometry
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.annular_inference import annular_support
from lsbpipe.photometry.radial_models import sersic_intensity
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.surveys.legacy import BrickHit, product_for

BANDS=("g","r")
EDGES=np.arange(0.,111.,5.)
N=len(EDGES)-1
NS=8


def read(path,member):
    with zipfile.ZipFile(path) as z:
        return json.loads(z.read(member))


def ellipse(e,n,node):
    x,y=e-node[0],n-node[1]
    p=np.deg2rad(node[3])
    major=x*np.sin(p)+y*np.cos(p)
    minor=(x*np.cos(p)-y*np.sin(p))/node[2]
    return np.hypot(major,minor),np.floor((np.arctan2(minor,major)+np.pi)/(2*np.pi)*NS).astype(int)%NS


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    p.add_argument("--stability-report",type=Path,required=True)
    p.add_argument("--moffat-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    ap=read(a.aperture_report,"aperture-report.json")
    st=read(a.stability_report,"geometry-stability-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    expected=ap["original_hashes_verified"]
    for r in (ap,st,ps):
        if (tuple(r["target"])!=TARGET or r["brick"]!=BRICK or r["region"]!=REGION
            or r["release"]!=RELEASE or r["science_adopted"] or r["git_dirty"]
            or not r["originals_unchanged"] or r["original_hashes_verified"]!=expected):
            raise ValueError("Unexpected parent identity")
    if (not st["linear_replay_pass"] or st["parent_sha256"]["aperture"]!=sha(a.aperture_report)
        or st["parent_sha256"]["psf"]!=sha(a.moffat_report) or ps["experiment_recipe"]!="moffat-baseline"):
        raise ValueError("Parent lineage mismatch")
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        target=TARGET,brick=BRICK,region=REGION,release=RELEASE,band_order=BANDS,
        git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        parent_sha256={k:sha(v) for k,v in (("aperture",a.aperture_report),
            ("stability",a.stability_report),("psf",a.moffat_report))},
        original_hashes_verified=expected,z_status=st["z_status"],edges_arcsec=EDGES,
        geometry_note="Fixed seed and median free soft-L1 nodes are controls, plus four actual free soft-L1 folds; median profile triples are synthetic sensitivity references, not new fits.",
        mask_note="Same gr pixels in each band; hard, significant-astrometry Gaia, all Gaia PSF, and two catalogue-candidate veto stress. No astrophysical membership determination.",
        sky_note="Zero and all four previous constant alternatives, no automatic selection.",
        psf_note="Prediction only uses finite frozen Moffat cores; observed flux never deconvolved or filled.",
        formal_variance_note="Sum 1/INVVAR, ignores coadd covariance and sky/scene/geometry systematics, not an error bar.",
        covariance_calibrated=False,masked_flux_reconstructed=False,coverage_thresholds=dict(ring_min=.8,cumulative_min=.9,sector_min=.5),
        profiles={})
    if out["git_dirty"]:
        raise ValueError("Clean checkout required")
    x0,y0,x1,y1=ap["window_xyxy"];sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    images={};ivars={};validity={};kernels={}
    for b in BANDS:
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b,
            hash_inputs=True,require_explicit_bunit=True)
        got=dict(frame.source_evidence["local_hashes"])
        if got!={k:expected[f"{k}:{None if k=='maskbits' else b}"] for k in got} or frame.native_grid_fingerprint!=ap["native_grid_id"]:
            raise ValueError("Native frame lineage mismatch")
        if b=="g":
            anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
            coord=frame.wcs.pixel_to_world(xx,yy).icrs
            sep=anchor.separation(coord).arcsec;angle=anchor.position_angle(coord).rad
            east,north=sep*np.sin(angle),sep*np.cos(angle)
            area=float(frame.local_pixel_area_arcsec2)
            scale=np.sqrt(area)
            matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,
                brick=BRICK,frame=frame,include_nonprimary=True)
            if matcher.source_sha256!=expected["tractor:None"]:
                raise ValueError("Tractor hash mismatch")
            pos=np.asarray(matcher.pixel_positions)-[x0,y0]
            gaia=np.array([s["ref_cat"]=="G3" and s["type"]=="PSF" for s in matcher.rows])
            astrom=np.array([significant_astrometry(s) and s["type"]=="PSF" for s in matcher.rows])
            width=ap["mask_fwhm_reference_pix"]
            gaia_veto=circle_union(sep.shape,pos[gaia],np.full(int(gaia.sum()),3*width))
            astrom_veto=circle_union(sep.shape,pos[astrom],np.full(int(astrom.sum()),3*width))
            candidates=np.array([s["objid"] in (2419,2245) for s in matcher.rows])
            if candidates.sum()!=2:
                raise ValueError("Expected two scene stress identities")
            sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale for s in matcher.rows])
            stress=circle_union(sep.shape,pos[candidates],np.maximum(3*width,3*sizes[candidates]))
            out["stress_source_ids"]=[int(s["objid"]) for s,k in zip(matcher.rows,candidates) if k]
            del matcher
        images[b]=frame.image_nMgy[sl].copy()
        ivars[b]=frame.invvar_nMgy2[sl].copy()
        validity[b]=frame.valid[sl].copy()
        del frame
        with zipfile.ZipFile(a.moffat_report) as z:
            data=z.read(b+"-kernel.npy")
        br=ps["bands"][b]
        if br["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(data).hexdigest()!=br["kernel_sha256"]:
            raise ValueError("Frozen core receipt mismatch")
        k=np.load(io.BytesIO(data),allow_pickle=False)
        if k.ndim!=2 or any(i%2!=1 for i in k.shape) or not np.isfinite(k).all() or np.any(k<0) or not np.isclose(k.sum(),1):
            raise ValueError("Invalid finite core")
        kernels[b]=k
    common=np.logical_and.reduce(list(validity.values()))
    masks={"hard":common,"gaia_astrometric":common&~astrom_veto,
           "all_gaia":common&~gaia_veto,"two_source_stress":common&~astrom_veto&~stress}
    out.update(window_xyxy=[x0,y0,x1,y1],native_grid_id=ap["native_grid_id"],
               common_hard_valid_sha256=native_boolean_mask_sha256(common),pixel_area_arcsec2=area,
               mask_sha256={k:native_boolean_mask_sha256(v) for k,v in masks.items()})
    fixed=[];free=[];geometries={}
    for name,t in st["trials"].items():
        if not name.endswith("_soft_l1"):continue
        for mode,group in (("fixed",fixed),("constant",free)):
            c=t["result"]["candidates"][mode]
            if not c["success"] or c["boundary"]:
                raise ValueError("Invalid robust geometry candidate")
            group.append(c)
            if mode=="constant":
                geometries[name]=(np.array(c["midpoint"]),np.exp(c["log_profile_parameters"]))
    if len(free)!=4 or len(fixed)!=4:
        raise ValueError("Expected four robust splits")
    for name,group in (("fixed_seed",fixed),("median_free",free)):
        geometries[name]=(np.median([c["midpoint"] for c in group],axis=0),
            np.median([np.exp(c["log_profile_parameters"]) for c in group],axis=0))
    hy=max(k.shape[0]//2 for k in kernels.values())
    hx=max(k.shape[1]//2 for k in kernels.values())
    for name,(node,pars) in geometries.items():
        print(f"{name}: signed annular measurement",flush=True)
        rad,sector=ellipse(east,north,node)
        rings=np.searchsorted(EDGES,rad,side="right")-1
        rings[(rings<0)|(rings>=N)]=-1
        domain=rings>=0
        ys,xs=np.nonzero(domain)
        if min(ys.min()-hy,xs.min()-hx,rad.shape[0]-1-ys.max()-hy,rad.shape[1]-1-xs.max()-hx)<0:
            raise ValueError("Ellipse and finite convolution footprint exceed crop")
        if np.hypot(*node[:2])+EDGES[-1]>120:
            raise ValueError("Ellipse outside supported aperture domain")
        predicted={b:fftconvolve(sersic_intensity(rad,*pars[i]),kernels[b],mode="same")
                   for i,b in enumerate(BANDS)}
        g=out["profiles"][name]=dict(node=node,profile_reference=pars,masks={})
        geom_n=np.bincount(rings[domain],minlength=N)
        for label,valid in masks.items():
            support=domain&valid
            ring=rings[support]
            n=np.bincount(ring,minlength=N)
            cov=annular_support(rings,sector,valid,n_rings=N,n_sectors=NS,**out["coverage_thresholds"])
            m=g["masks"][label]=dict(coverage=cov,support_sha256=native_boolean_mask_sha256(support),
                geometric_pixels=geom_n,observed_pixels=n,bands={})
            for b in BANDS:
                raw=np.bincount(ring,weights=images[b][support],minlength=N)
                var=np.bincount(ring,weights=1/ivars[b][support],minlength=N)
                model=np.bincount(ring,weights=predicted[b][support],minlength=N)
                o=m["bands"][b]=dict(formal_diagonal_variance_nMgy2=var,
                    zero_sky_frozen_model_observed_flux_nMgy=model,sky={})
                for k,offset in ap["bands"][b]["sky_constants_nMgy_pix"].items():
                    if k!="zero" and ap["bands"][b]["sky_hull_radii_arcsec"][k]<np.hypot(*node[:2])+EDGES[-1]:
                        raise ValueError("Ellipse outside sky support")
                    f=raw-n*offset
                    mean=np.divide(f,n*area,out=np.full(N,np.nan),where=n>0)
                    o["sky"][k]=dict(signed_ring_flux_nMgy=f,signed_ring_mean_nMgy_arcsec2=mean,
                        signed_cumulative_observed_flux_nMgy=np.cumsum(f))
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
    r=(EDGES[:-1]+EDGES[1:])/2
    for i,b in enumerate(BANDS):
        for name in ("fixed_seed","median_free"):
            g=out["profiles"][name]
            for label in ("gaia_astrometric","two_source_stress"):
                m=g["masks"][label]["bands"][b]["sky"]["zero"]
                ax[0,i].plot(r,m["signed_ring_mean_nMgy_arcsec2"],label=name+" / "+label)
                ax[1,i].plot(EDGES[1:],m["signed_cumulative_observed_flux_nMgy"],label=name+" / "+label)
        ax[0,i].axhline(0,color="gray",lw=.8)
        ax[0,i].set_title(b+" signed annular intensity")
        ax[0,i].set_ylabel("nMgy / arcsec²")
        ax[1,i].set_ylabel("Observed signed flux (nMgy)")
        for a1 in ax[:,i]:
            a1.set_xlabel("Semi-major axis (arcsec)")
        ax[0,i].legend(fontsize=7)
    fig.suptitle("KDG 61 conditional gr photometry — no reconstructed flux")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    h=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in ("g","r","z")})
    for key,digest in expected.items():
        kind,band=key.split(":")
        if sha(root/product_for(h,kind,None if band=="None" else band).relative_path)!=digest:
            raise RuntimeError("Original input changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-annular-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("annular-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("annular-profiles.png",buf.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
