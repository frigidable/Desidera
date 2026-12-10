"""SBF17D: conditional common-grid sky, geometry and photometry diagnostics.

Uses existing DR11 native loaders, finite Moffat kernels, robust sky and
constant-ellipse fit. No source subtraction, adopted photometry or distance.
"""
from __future__ import annotations
import argparse
import io
import json
from pathlib import Path
import subprocess
import time
import zipfile
import numpy as np
from scipy.ndimage import distance_transform_cdt
from scipy.special import gammaincinv,gammaln,gammainc

from sbf_benchmark import ROOT,BANDS,encode,digest,sha,local_path,locked,provenance
from sbf_benchmark_scene import receipt,geometry
from sbf_benchmark_psf import clean,select_case,verify_originals
from benchmark_kdg61_sky import circle_union
from benchmark_kdg61_geometry_stability import fit_experimental_constant_geometry
from lsbpipe.photometry.radial_models import EllipseNode
from lsbpipe.photometry.residual_sky_diagnostic import features,candidate,predict
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

BLOCK=64


def psf_receipt(path,acquisition,plan,inventory,case,brick):
    with zipfile.ZipFile(path) as z:
        expected={"scene-psf-report.json","g-kernel.npy","r-kernel.npy","manifest.json"}
        if (set(z.namelist())!=expected or len(z.namelist())!=4
                or sum(x.file_size for x in z.infolist())>64*1024**2 or z.testzip() is not None):
            raise ValueError("Invalid complete PSF receipt")
        manifest=json.loads(z.read("manifest.json"))
        if manifest["schema"]!="desidera.sbf17.scene-psf-handoff/1":
            raise ValueError("Invalid PSF receipt schema")
        rows=manifest["files"]
        if len(rows)!=3 or {r["path"] for r in rows}!=expected-{"manifest.json"}:
            raise ValueError("Invalid PSF member manifest")
        for r in rows:
            raw=z.read(r["path"])
            if len(raw)!=r["size_bytes"] or digest(raw)!=r["sha256"]:
                raise ValueError("PSF member digest mismatch")
        rep=json.loads(z.read("scene-psf-report.json"))
        if (rep["status"]!="EXPERIMENTAL_CORE_ONLY" or rep["input_sha256"]!=sha(acquisition)
                or rep["plan_sha256"]!=plan["plan_sha256"] or rep["object"]!=case["object"]
                or rep["explicit_psf_brick"]!=brick or rep["settings"]!=plan["settings"]
                or rep["science_adopted"] is not False or rep["psf_adopted"] is not False
                or rep["originals_unchanged"] is not True or rep["tracked_checkout_clean"] is not True):
            raise ValueError("PSF receipt lineage differs")
        kernels={}
        entries={(p["kind"],p["band"]):p["relative_path"] for p in case["manifest"]["products"] if p["brick"]==brick}
        for b in BANDS:
            row=rep["bands"][b];r=row["report"];raw=z.read(b+"-kernel.npy")
            k=np.load(io.BytesIO(raw),allow_pickle=False)
            want={j:inventory[entries[j,None if j=="maskbits" else b]]["sha256"]
                  for j in ("image","invvar","nexp","maskbits")}
            if (row["status"]!="EXPERIMENTAL_CORE_ONLY" or r["source_hashes"]!=want
                    or row["seeing_prior"]["source_sha256_local"]!=inventory[entries["tractor",None]]["sha256"]
                    or r["dataset_id"]!=f"dr11/{plan['settings']['region']}/{brick}/{b}"
                    or digest(raw)!=row["kernel_file_sha256"] or digest(k.tobytes())!=r["kernel_sha256"]
                    or k.shape!=(31,31) or not np.isfinite(k).all() or np.any(k<0)
                    or not np.isclose(k.sum(),1.,rtol=0,atol=1e-8)
                    or not r["diagnostic_metrics"]["final_holdout_coverage_after_clipping"]["all_fixed_holdouts_and_annuli_scored"]):
                raise ValueError("Unusable conditional PSF: "+b)
            kernels[b]=k
    return rep,kernels


def read_catalogues(cache,entries):
    from astropy.io import fits
    rows=[]
    for entry in entries:
        if entry["kind"]!="tractor":continue
        with fits.open(local_path(cache,entry),memmap=True) as h:
            tabs=[v for v in h if isinstance(v,fits.BinTableHDU)]
            if len(tabs)!=1:raise ValueError("Expected one Tractor table")
            d=tabs[0].data
            names={n.upper():n for n in tabs[0].columns.names}
            required=("BRICKNAME","OBJID","REF_CAT","REF_ID","RA","DEC","TYPE","SHAPE_R","BRICK_PRIMARY")
            if set(required)-set(names):raise ValueError("Missing required Tractor columns")
            def col(k):return np.asarray(d[names[k]])
            def st(k):return np.char.strip(col(k).astype(str))
            labels=st("BRICKNAME")
            if np.any(labels!=entry["brick"]):raise ValueError("Tractor brick mismatch")
            ra,dec=col("RA"),col("DEC")
            good=np.isfinite(ra)&np.isfinite(dec)&(ra>=0)&(ra<360)&(abs(dec)<=90)
            if not good.all():raise ValueError("Nonfinite or invalid catalogued coordinates")
            for i,(cat,typ) in enumerate(zip(st("REF_CAT"),st("TYPE"))):
                size=float(col("SHAPE_R")[i])
                rows.append(dict(brick=entry["brick"],objid=int(col("OBJID")[i]),
                    ref_cat=str(cat),ref_id=int(col("REF_ID")[i]),type=str(typ),
                    ra=float(ra[i]),dec=float(dec[i]),primary=bool(col("BRICK_PRIMARY")[i]),
                    shape_r_arcsec=size if np.isfinite(size) and size>=0 else None))
    return rows


def partition(rows,brick,objid):
    hit=[s for s in rows if s["brick"]==brick and s["objid"]==objid]
    if len(hit)!=1 or not hit[0]["primary"] or hit[0]["type"] not in ("EXP","DEV","SER","REX"):
        raise ValueError("Explicit extended primary target candidate not unique")
    t=hit[0]
    # Only same nonempty large-galaxy reference key, not all L* sources.
    def is_target(s):
        return ((s["brick"],s["objid"])==(brick,objid)
                or (t["ref_cat"].startswith("L") and t["ref_id"]>0
                    and (s["ref_cat"],s["ref_id"])==(t["ref_cat"],t["ref_id"])))
    return t,[s for s in rows if not is_target(s)],[s for s in rows if is_target(s)]


def coordinates(wcs,shape,target,outer):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    box,rad=geometry(wcs,shape,target,outer)
    p=SkyCoord(*target,unit="deg",frame="icrs")
    x,y=wcs.world_to_pixel(p)
    xe,ye=wcs.world_to_pixel(p.directional_offset_by(90*u.deg,1*u.arcsec))
    xn,yn=wcs.world_to_pixel(p.directional_offset_by(0*u.deg,1*u.arcsec))
    j=np.linalg.inv(np.array([[xe-x,xn-x],[ye-y,yn-y]],float))
    x0,y0,x1,y1=box;yy,xx=np.ogrid[y0:y1,x0:x1]
    east=j[0,0]*(xx-x)+j[0,1]*(yy-y)
    north=j[1,0]*(xx-x)+j[1,1]*(yy-y)
    np.testing.assert_allclose(np.hypot(east,north),rad,atol=1e-10,rtol=1e-12)
    return box,east,north,rad


def source_mask(wcs,box,rows,seeing,scale,*,cap=None):
    x0,y0,x1,y1=box
    x,y=wcs.all_world2pix([s["ra"] for s in rows],[s["dec"] for s in rows],0)
    if not np.isfinite(x).all() or not np.isfinite(y).all():raise ValueError("Invalid source projection")
    sizes=np.array([s["shape_r_arcsec"] or 0. for s in rows])
    rad=np.maximum(3*seeing,3*sizes)
    if cap is not None:rad=np.minimum(rad,cap)
    return circle_union((y1-y0,x1-x0),np.column_stack((x-x0,y-y0)),rad/scale)


def load_brick(cache,hit,entries,inv,target,outer):
    from lsbpipe.photometry.native_fits import load_native_legacy_quartet
    from lsbpipe.survey import _check_wcs_compatible,named_bit
    brick=hit["name"];by={(v["kind"],v["band"]):v["relative_path"] for v in entries if v["brick"]==brick}
    data={}
    for b in BANDS:
        f=load_native_legacy_quartet(cache,release=hit["release"],region=hit["region"],brick=brick,
                                    band=b,hash_inputs=True,require_explicit_bunit=True)
        for k,h in f.source_evidence["local_hashes"].items():
            if h!=inv[by[k,None if k=="maskbits" else b]]["sha256"]:
                raise ValueError("Native quartet hash mismatch")
        if b=="g":
            w=f.wcs;shape=f.shape;scale=np.sqrt(f.local_pixel_area_arcsec2)
            box,e,n,rad=coordinates(w,shape,target,outer)
        else:
            if f.shape!=shape:raise ValueError("Native shape mismatch")
            _check_wcs_compatible(w,f.wcs,shape,"g/r")
        x0,y0,x1,y1=box;sl=np.s_[y0:y1,x0:x1]
        bits=f.maskbits[sl]
        data[b]=dict(image=f.image_nMgy[sl].copy(),ivar=f.invvar_nMgy2[sl].copy(),
                     valid=f.valid[sl].copy(),primary=~named_bit(bits,"NPRIMARY"),
                     sky_veto=np.logical_or.reduce([named_bit(bits,k) for k in
                            ("BRIGHT","MEDIUM","GALAXY","CLUSTER","BAILOUT")]),
                     bright_veto=np.logical_or.reduce([named_bit(bits,k) for k in
                            ("BRIGHT","MEDIUM","BAILOUT")]))
        del f
    return w,scale,box,e,n,rad,data


def sky_blocks(data,e,n,safe,brick,box):
    rows={b:[] for b in BANDS}
    for y in range(0,safe.shape[0]-BLOCK+1,BLOCK):
        for x in range(0,safe.shape[1]-BLOCK+1,BLOCK):
            sl=np.s_[y:y+BLOCK,x:x+BLOCK];m=safe[sl]
            if m.sum()<BLOCK*BLOCK*.5:continue
            ee,nn=e[sl][m],n[sl][m]
            if (ee.min()<0<=ee.max()) or (nn.min()<0<=nn.max()):continue
            row=dict(brick=brick,tile_x_pix=x+box[0],tile_y_pix=y+box[1],
                     x_pix=float(ee.mean()),y_pix=float(nn.mean()),
                     quadrant=int(ee.mean()>=0)+2*int(nn.mean()>=0),
                     n=int(m.sum()),design=features(ee,nn).mean(axis=0).tolist())
            for b in BANDS:
                v=data[b]["image"][sl][m]
                rows[b].append(dict(row,mean_nMgy_pix=float(v.mean()),median_nMgy_pix=float(np.median(v))))
    return rows


def model_flux(i0,re,index,q,scale,radius):
    """Analytic infinite elliptical Sersic model, NOT aperture measurement."""
    bn=gammaincinv(2*index,.5)
    total=2*np.pi*q*i0*index*(re/scale)**2*np.exp(gammaln(2*index)-2*index*np.log(bn))
    f=total*gammainc(2*index,bn*(radius/re)**(1/index))
    return dict(model_total_nMgy=float(total),model_inside_ellipse_nMgy=float(f),
                extrapolated_fraction=float(1-f/total),model_ab_mag=float(22.5-2.5*np.log10(total)))


def run(cache,case,hit,inv,rep,kernels,cfg,args):
    target=(case["object"]["ra_deg"],case["object"]["dec_deg"]);entries=case["manifest"]["products"]
    rows=read_catalogues(cache,entries)
    central,other,excluded=partition(rows,hit["name"],args.target_objid)
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    if SkyCoord(central["ra"]*u.deg,central["dec"]*u.deg).separation(SkyCoord(*target,unit="deg")).arcsec>30:
        raise ValueError("Explicit target counterpart farther than 30 arcsec")
    seeing=max(rep["bands"][b]["seeing_prior"]["psfsize_arcsec"] for b in BANDS)
    pooled={b:[] for b in BANDS};census=[]
    for h in case["manifest"]["bricks"]:
        w,scale,box,e,n,rad,data=load_brick(cache,h,entries,inv,target,cfg["sky_outer_arcsec"])
        base=np.logical_and.reduce([data[b]["valid"]&data[b]["primary"]&~data[b]["sky_veto"] for b in BANDS])
        ring=(rad>=cfg["sky_inner_arcsec"])&(rad<=cfg["sky_outer_arcsec"])
        # Include all catalogue rows, including target for sky masking.
        # Uncapped radius; no claim of calibrated stellar halo exclusion.
        safe=ring&base&~source_mask(w,box,rows,seeing,scale)
        block=sky_blocks(data,e,n,safe,h["name"],box)
        for b in BANDS:pooled[b].extend(block[b])
        census.append(dict(brick=h["name"],flag_clear=int((ring&base).sum()),source_masked_safe=int(safe.sum()),tiles=len(block["g"])))
        print(h["name"],"sky tiles",len(block["g"]),flush=True)
        del data,e,n,rad,safe,base
    fits={b:{m:candidate(pooled[b],m,[],0.,0.,1.,required_radius_arcsec=cfg["target_radius_arcsec"])
                for m in ("constant","plane")} for b in BANDS}
    # Sky block coordinates are local east/north arcsec, hence scale=1.
    # No empty-aperture statistics: these are conditional sky models.
    w,scale,box,e,n,rad,data=load_brick(cache,hit,entries,inv,target,cfg["target_radius_arcsec"]+15.)
    common=np.logical_and.reduce([data[b]["valid"]&data[b]["primary"]&~data[b]["bright_veto"] for b in BANDS])
    excluded_mask=source_mask(w,box,other,seeing,scale,cap=30.)
    valid=common&~excluded_mask
    region=rad<=cfg["target_radius_arcsec"]
    # Full finite convolution footprint for used block pixels.
    pad=15
    region[:pad]=region[-pad:]=False;region[:,:pad]=region[:,-pad:]=False
    ty,tx=valid.shape[0]//BLOCK,valid.shape[1]//BLOCK
    iy,ix=np.indices((ty,tx));held=(iy%4==1)&(ix%4==1)
    train=distance_transform_cdt(~held,metric="chessboard")>1
    seed=EllipseNode(0.,0.,args.seed_q,args.seed_pa)
    trials={}
    for m in ("constant","plane"):
        if any(fits[b][m]["status"]!="SKY1_CONDITIONAL_NOT_ADOPTED" for b in BANDS):
            trials[m]=dict(status="SKY_BLOCKED");continue
        bg=[predict(fits[b][m]["fit"],e,n) for b in BANDS]
        scales=[float(np.median([v["rms_nMgy_pix"] for v in fits[b][m]["heldout_quadrants"]])) for b in BANDS]
        images=[data[b]["image"]-v for b,v in zip(BANDS,bg)]
        initial=[[float(np.clip(np.median(im[valid&(rad<20)]) if np.any(valid&(rad<20)) else .005,1e-4,.2)),args.seed_re,1.] for im in images]
        try:
            result=fit_experimental_constant_geometry(e,n,images,[kernels[b] for b in BANDS],
                band_order=BANDS,valid=valid,region=region,train_tiles=train,holdout_tiles=held,
                block_size=BLOCK,min_block_fraction=.35,buffer_tiles=1,block_scales=scales,
                seed=seed,transition_start=10.,transition_end=cfg["target_radius_arcsec"],
                midpoint_bounds=([-15.,-15.,.3,args.seed_pa-90],[15.,15.,.97,args.seed_pa+90]),
                delta_limits=[.1,.1,.005,.2],delta_scales=[1.,1.,.04,4.],
                profile_initial=initial,profile_bounds=([[1e-6,5.,.35]]*2,[[1.,300.,4.]]*2),
                max_nfev=60,max_work_pixels=3000000,loss="soft_l1")
            for c in result["candidates"].values():
                c["profile_parameters"]=np.exp(c["log_profile_parameters"])
                c["model_fluxes"]={b:model_flux(*v,float(c["midpoint"][2]),scale,cfg["target_radius_arcsec"])
                                   for b,v in zip(BANDS,c["profile_parameters"])}
            rings=[]
            for lo in np.arange(0,cfg["target_radius_arcsec"],10.):
                hi=min(lo+10,cfg["target_radius_arcsec"]);mask=valid&region&(rad>=lo)&(rad<hi)
                rings.append(dict(radius_arcsec=[float(lo),float(hi)],pixels=int(mask.sum()),
                    bands={b:dict(signed_flux_nMgy=float(im[mask].sum()),
                        diagonal_variance_nMgy2=float(np.sum(1/data[b]["ivar"][mask])))
                        for b,im in zip(BANDS,images)}))
            trials[m]=dict(status="EVALUATED_NOT_ADOPTED",result=result,signed_circular_rings=rings)
        except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
            trials[m]=dict(status="FIT_BLOCKED",reason=str(exc))
        print(m,trials[m]["status"],flush=True)
    return dict(target_candidate=central,excluded_catalogue_counterparts=excluded,
                catalogue_rows=len(rows),non_target_rows=len(other),
                missing_shape_rows=sum(s["shape_r_arcsec"] is None for s in rows),
                seeing_mask_prior_arcsec=seeing,sky_census=census,sky_blocks=pooled,sky=fits,
                native_window_xyxy=list(box),pixel_scale_arcsec=float(scale),
                fit_support=dict(common_primary_flag_clear=int((common&region).sum()),
                    retained_pixels=int((valid&region).sum()),
                    valid_sha256=native_boolean_mask_sha256(valid),
                    region_sha256=native_boolean_mask_sha256(region)),
                trials=trials)


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","psf","cache","output"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--id",required=True);p.add_argument("--brick",required=True)
    p.add_argument("--target-objid",type=int,required=True)
    for k in ("seed-q","seed-pa","seed-re"):p.add_argument("--"+k,type=float,required=True)
    a=p.parse_args(argv);start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():p.error("Need unused output and existing parent")
    if not (.3<=a.seed_q<=.97 and 5<=a.seed_re<=300 and np.isfinite(a.seed_pa)):p.error("Invalid explicit geometry seed")
    plan,prior,_,inv=receipt(a.input);case,hit=select_case(plan,prior,a.id,a.brick)
    rep,kernels=psf_receipt(a.psf,a.input,plan,inv,case,a.brick)
    cache=a.cache.resolve(strict=True);entries=case["manifest"]["products"]
    before=provenance()
    if subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip():
        p.error("Tracked checkout changes")
    with locked(cache):
        verify_originals(cache,entries,inv)
        result=run(cache,case,hit,inv,rep,kernels,plan["settings"],a)
        verify_originals(cache,entries,inv)
    after=provenance()
    if before["git_commit"]!=after["git_commit"] or subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip():
        raise RuntimeError("Checkout changed during run")
    complete=all(t["status"]=="EVALUATED_NOT_ADOPTED" and all(c["success"] and not c["boundary"] for c in t["result"]["candidates"].values())
                 for t in result["trials"].values())
    report=dict(schema="desidera.sbf17.sky-geometry/1",status="DIAGNOSTIC_NOT_ADOPTED" if complete else "PARTIAL_OR_BLOCKED",
                object=case["object"],brick=a.brick,settings=plan["settings"],input_sha256=sha(a.input),
                psf_sha256=sha(a.psf),provenance={**after,"geometry_runner_sha256":sha(Path(__file__)),
                    "geometry_helper_sha256":sha(Path(__file__).with_name("benchmark_kdg61_geometry_stability.py"))},
                tracked_checkout_clean=True,originals_unchanged=True,elapsed_seconds=time.perf_counter()-start,
                science_adopted=False,photometry_adopted=False,distance_measured=False,distance_Mpc=None,
                limitations=["All models conditional; no adopted target counterpart or sky/geometry.",
                    "Catalogue circles 3*max(seeing,shape_r); uncapped sky, 30 arcsec capped galaxy; no source subtraction or calibrated completeness.",
                    "Primary flags, no mosaicking; spatial quadrant sky CV does not imply independent exposures.",
                    "Fixed and free common ellipse with band-specific Sersic profiles, finite native PSF, block soft-L1 loss, no covariance calibration.",
                    "Model totals extrapolate beyond observed support, no extinction correction. Signed ring sums are not total aperture flux.",
                    "No SBF-ready mask, photon calibration, pixel residual archive or distance."],**result)
    raw=encode(clean(report))
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("sky-geometry-report.json",raw)
        z.writestr("manifest.json",encode(dict(files=[dict(path="sky-geometry-report.json",size_bytes=len(raw),sha256=digest(raw))])))
    print(a.output,sha(a.output),flush=True)
    return 0 if complete else 2


if __name__=="__main__":
    raise SystemExit(main())
