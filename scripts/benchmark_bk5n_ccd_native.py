"""T05e: first native Mosaic-3 diagnostic, verified triplet 77275/CCD3 only.

No network, no input edits, no quarantine photometry. Native CP WCS and
conditional scalar CCD zeropoint; no PSF/sky/weight or science adoption.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from benchmark_bk5n_ccd_download import digest, frozen, DOWNLOAD_SHA, LINEAGE_SHA
from benchmark_bk5n_scene_sky import offsets
from benchmark_kdg61_sky import circle_union

CCD_SHA="2de8cb0700416327050395cc0adba04378d0169c9cdff5cfff1ebe2fd8dba425"
SCENE_SHA="425c258cb6ffb25b4260d56678d3e65260f274269bb36acf91b09a4bf6df5396"
TARGET=(151.167917,68.255556)
EXP="77275"
CCD="CCD3"
HDU=3
OUTER=210.
TILE=64

def clean(v):
    if isinstance(v,np.ndarray):return clean(v.tolist())
    if isinstance(v,np.generic):return clean(v.item())
    if isinstance(v,float):return v if np.isfinite(v) else None
    if isinstance(v,dict):return {str(k):clean(a) for k,a in v.items()}
    if isinstance(v,(list,tuple)):return [clean(a) for a in v]
    return v

def stats(v):
    if not len(v):return dict(n=0)
    m=float(np.median(v))
    return dict(n=len(v),mean=float(np.mean(v,dtype=float)),median=m,
                mad_sigma=float(1.4826*np.median(abs(v-m))),
                p01_p99=np.percentile(v,[1,99]),min=float(np.min(v)),max=float(np.max(v)))

def read_product(path,row,role):
    # Validate physical on-disk compressed HDUs separately from decoded images.
    with fits.open(path,mode="readonly",disable_image_compression=True,
                   lazy_load_hdus=False,memmap=True) as hdul:
        hdul.verify("exception")
        checks=[dict(hdu=i,checksum=int(h.verify_checksum()),datasum=int(h.verify_datasum()))
                for i,h in enumerate(hdul)]
    if any(v["checksum"]!=1 or v["datasum"]!=1 for v in checks):
        raise ValueError("Missing or invalid internal checksum: "+role)
    with fits.open(path,mode="readonly",memmap=False) as hdul:
        ph=hdul[0].header.copy();h=hdul[HDU];hdr=h.header.copy()
        expected={"EXPNUM":EXP,"PLVER":row["plver"],"PLPROCID":row["plprocid"],
                  "PRODTYPE":{"ooi":"image","oow":"wtmap","ood":"dqmask"}[role]}
        for k,v in expected.items():
            if str(ph.get(k,"")).strip()!=str(v):raise ValueError("Header mismatch "+role+" "+k)
        if str(hdr.get("CCDNAME","")).upper()!=CCD or str(hdr.get("EXTNAME","")).upper()!=CCD:
            raise ValueError("Detector mismatch")
        if abs(float(ph["EXPTIME"])-row["exptime"])>.001 or not str(ph["FILTER"]).startswith("zd "):
            raise ValueError("Exposure metadata mismatch")
        if role=="ooi" and ph["BUNIT"].strip()!="counts/s":raise ValueError("Unexpected science units")
        data=np.asarray(h.data)
        if role=="ood" and data.dtype.kind not in "iu":raise ValueError("Noninteger DQ array")
        if data.shape!=(row["height"],row["width"]):raise ValueError("Shape mismatch")
        return data,hdr,dict(checks=checks,primary_header=str(ph),selected_header=str(hdr),
                            dtype=str(data.dtype),shape=data.shape)

def sky_geometry(w,shape):
    x,y=map(float,w.all_world2pix(*TARGET,0))
    if not np.isfinite([x,y]).all():raise ValueError("Target inverse WCS failed")
    # Local tangent Jacobian (arcsec/pixel), not a globally constant distortion model.
    ra,dec=w.all_pix2world([x,x+1,x],[y,y,y+1],0)
    e,n=offsets(ra,dec)
    j=np.array([[e[1]-e[0],e[2]-e[0]],[n[1]-n[0],n[2]-n[0]]])
    area=abs(np.linalg.det(j))
    if not np.isfinite(area) or not .03<area<.15:raise ValueError("Unexpected pixel area")
    pad=int(np.ceil(OUTER/min(np.linalg.svd(j,compute_uv=False))*1.05))+10
    ny,nx=shape
    x0=max(0,int(np.floor(x))-pad);x1=min(nx,int(np.ceil(x))+pad+1)
    y0=max(0,int(np.floor(y))-pad);y1=min(ny,int(np.ceil(y))+pad+1)
    if x0>=x1 or y0>=y1:raise ValueError("Target crop outside CCD")
    yy,xx=np.mgrid[y0:y1,x0:x1]
    ra,dec=w.all_pix2world(xx,yy,0);east,north=offsets(ra,dec)
    radius=np.hypot(east,north)
    if not np.isfinite(radius).all():raise ValueError("Nonfinite native WCS")
    # Crop boundary check, allowing true detector edges.
    for edge,physical in ((radius[0],y0==0),(radius[-1],y1==ny),
                          (radius[:,0],x0==0),(radius[:,-1],x1==nx)):
        if not physical and edge.min()<OUTER:raise ValueError("Crop clips diagnostic sky")
    return (x0,y0,x1,y1),(x,y),area,east,north,radius

def compare_wcs(w,hdr,shape):
    other=WCS(hdr).celestial
    if not other.has_celestial:return dict(status="NO_AUXILIARY_CELESTIAL_WCS")
    ny,nx=shape
    x=np.array([0,nx-1,0,nx-1,(nx-1)/2]);y=np.array([0,0,ny-1,ny-1,(ny-1)/2])
    ra,dec=w.all_pix2world(x,y,0);rb,db=other.all_pix2world(x,y,0)
    separation=np.hypot((ra-rb)*np.cos(np.deg2rad(dec))*3600,(dec-db)*3600)
    if not np.isfinite(separation).all():raise ValueError("Auxiliary WCS invalid")
    return dict(status="MATCH" if separation.max()<=.05 else "HOLD_WCS_MISMATCH",
                sample_separation_arcsec=separation,max_arcsec=float(separation.max()))

def tile_summary(data,safe,east,north,origin):
    x0,y0=origin;ny,nx=data.shape;out=[]
    for y in range((-y0)%TILE,ny-TILE+1,TILE):
        for x in range((-x0)%TILE,nx-TILE+1,TILE):
            sl=np.s_[y:y+TILE,x:x+TILE];m=safe[sl]
            if m.sum()<TILE*TILE/2:continue
            e=east[sl][m];n=north[sl][m]
            if e.min()<0<=e.max() or n.min()<0<=n.max():continue
            out.append(dict(x=x+x0,y=y+y0,n=int(m.sum()),east=float(e.mean()),north=float(n.mean()),
                            mean=float(data[sl][m].mean(dtype=float)),
                            quadrant=int(e.mean()>=0)+2*int(n.mean()>=0)))
    counts=[sum(v["quadrant"]==i for v in out) for i in range(4)]
    # Only a screening threshold; never an uncertainty calibration.
    ok=len(out)>=12 and min(counts)>=2
    return dict(status="CONDITIONAL_SKY" if ok else "BLOCKED_SKY_SUPPORT",
                blocks=out,quadrant_counts=counts,
                offset=float(np.median([v["mean"] for v in out])) if ok else None)

def profile(data,valid,rad,area,scale_nmgy,sky):
    out=[]
    for lo in range(0,90,5):
        hi=lo+5;geom=(rad>=lo)&(rad<hi);m=geom&valid;n=int(m.sum())
        v=data[m].astype(float)-sky
        flux=float(v.sum()) if n else None
        out.append(dict(lo_arcsec=lo,hi_arcsec=hi,geometric_pixels=int(geom.sum()),
                        used_pixels=n,approx_full_ring_fraction=n*area/(np.pi*(hi**2-lo**2)),
                        signed_sum_counts_per_s=flux,mean_counts_per_s_pix=float(v.mean()) if n else None,
                        conditional_signed_nMgy=flux*scale_nmgy if n else None,
                        conditional_mean_nMgy_arcsec2=float(v.mean()*scale_nmgy/area) if n else None))
    return out

def self_test():
    r=np.array([[1.,6.],[1.,6.]])
    d=np.array([[3.,2.],[1.,4.]])
    p=profile(d,np.ones_like(r,bool),r,.067,2.,2.)
    assert p[0]["signed_sum_counts_per_s"]==0 and p[1]["conditional_signed_nMgy"]==4
    assert sum(a["used_pixels"] for a in p)==4

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--download-report",type=Path,required=True)
    p.add_argument("--lineage-report",type=Path,required=True)
    p.add_argument("--ccd-report",type=Path,required=True)
    p.add_argument("--scene-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True);repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    self_test()
    ccd=frozen(a.ccd_report,CCD_SHA);lineage=frozen(a.lineage_report,LINEAGE_SHA)
    prior=frozen(a.download_report,DOWNLOAD_SHA)
    if (ccd["git_dirty"] or ccd["science_adopted"] or not ccd["originals_unchanged"]
        or ccd["quarantine_count"]!=3 or not ccd["triplets"][EXP]["bytes_verified"]
        or ccd["parent_sha256"]["lineage"]!=LINEAGE_SHA or ccd["parent_sha256"]["download"]!=DOWNLOAD_SHA):
        raise ValueError("Unexpected CCD receipt")
    if digest(a.scene_report)!=SCENE_SHA:raise ValueError("Scene receipt differs")
    with zipfile.ZipFile(a.scene_report) as z:
        if z.testzip() is not None:raise ValueError("Bad scene ZIP")
        scene=json.loads(z.read("scene-sky-report.json"))
    if scene["download_report_sha256"]!=DOWNLOAD_SHA or tuple(scene["target"])!=TARGET:
        raise ValueError("Scene lineage differs")
    inputs={v["relative_path"]:v["sha256"] for v in prior["results"]}
    if len(inputs)!=22 or not prior["complete"]:raise ValueError("Original census differs")
    inputs.update({v["relative_path"]:v["sha256"] for v in lineage["samples"].values()})
    for v in ccd["results"]:
        if v["status"]=="ARCHIVE_BYTES_VERIFIED":inputs[v["relative_path"]]=v["sha256"]
        else:
            q=v["transfer"]["quarantine"];inputs[q["relative_path"]]=q["sha256"]
    if len(inputs)!=38:raise ValueError("Input census differs")
    def verify():
        for rel,h in inputs.items():
            if digest(root/rel)!=h:raise ValueError("Input changed: "+rel)
    verify()
    rows=[v for v in lineage["samples"]["dr11/1508p682"]["rows"] if str(v["expnum"])==EXP and v["ccdname"]==CCD]
    if len(rows)!=1:raise ValueError("CCD row differs")
    row=rows[0]
    products={v["role"]:v for v in ccd["results"] if v["expnum"]==EXP}
    if set(products)!={"ooi","oow","ood"} or any(v["status"]!="ARCHIVE_BYTES_VERIFIED" for v in products.values()):
        raise ValueError("Incomplete verified triplet")
    arrays={};headers={};metadata={}
    for role,v in products.items():
        path=root/v["relative_path"]
        if path.is_symlink() or digest(path,"md5")!=v["expected_md5"]:raise ValueError("Archive bytes differ")
        arrays[role],headers[role],metadata[role]=read_product(path,row,role)
    im,wt,dq=(arrays[k] for k in ("ooi","oow","ood"))
    w=WCS(headers["ooi"]).celestial
    if not w.has_celestial:raise ValueError("No celestial WCS")
    wcs_checks={k:compare_wcs(w,headers[k],im.shape) for k in ("oow","ood")}
    if any(v["status"]=="HOLD_WCS_MISMATCH" for v in wcs_checks.values()):raise ValueError("Auxiliary WCS mismatch")
    window,center,area,east,north,rad=sky_geometry(w,im.shape)
    x0,y0,x1,y1=window;sl=np.s_[y0:y1,x0:x1]
    data=im[sl];weight=wt[sl];quality=dq[sl]
    positive=np.isfinite(data)&np.isfinite(weight)&(weight>0)
    strict=positive&(quality==0)
    # Strict zero-code diagnostic, not exact Legacy DQ remapping.
    codes,ncodes=np.unique(dq,return_counts=True)
    dq_table=[]
    for code,n in zip(codes,ncodes):
        m=(quality==code)&(rad<=OUTER)
        dq_table.append(dict(code=int(code),full_pixels=int(n),local_pixels=int(m.sum()),
                             local_positive_weight=int((m&positive).sum())))
    # Frozen scene catalogue is used only for conditional masking.
    cat=scene["bands"]["z"]["near_or_large_sources"]
    keep=[v for v in cat if not (v["source_brick"]=="1508p682" and int(v["objid"])==3540)]
    ra=np.array([v["ra_deg"] for v in keep]);dec=np.array([v["dec_deg"] for v in keep])
    cx,cy=w.all_world2pix(ra,dec,0)
    sizes=np.array([max(0.,float(v["shape_r_arcsec"] or 0.)) for v in keep])
    if not np.isfinite([cx,cy]).all():raise ValueError("Invalid catalogue WCS projection")
    scale=np.sqrt(area);fwhm=float(row["fwhm"])*scale
    pos=np.column_stack((cx-x0,cy-y0))
    veto=circle_union(data.shape,pos,np.maximum(3*fwhm,3*sizes)/scale)
    sky_trials={}
    for k in (3,6):
        sky_veto=circle_union(data.shape,pos,np.maximum(k*fwhm,3*sizes)/scale)
        for guard in (120,150):
            safe=strict&~sky_veto&(rad>=guard)&(rad<=OUTER)
            # Guard excludes diffuse target; no assumption that all residual sky is source-free.
            t=tile_summary(data,safe,east,north,(x0,y0))
            t.update(safe_pixels=int(safe.sum()),pixel_stats=stats(data[safe]))
            sky_trials[f"{k}:{guard}"]=t
    # Conditional calibration only: OOI counts/s, CCDZPT magnitude convention.
    factor=10**((22.5-float(row["ccdzpt"]))/2.5)
    offsets_sky={"zero":0.}
    offsets_sky.update({k:v["offset"] for k,v in sky_trials.items() if v["offset"] is not None})
    profiles={label:{k:profile(data,m,rad,area,factor,off) for k,off in offsets_sky.items()}
              for label,m in (("strict_dq0",strict),("catalog_complement",strict&~veto))}
    # Independent native coadd profile with identical angular annuli; not matched pixel support.
    from lsbpipe.photometry.native_fits import load_native_legacy_quartet
    f=load_native_legacy_quartet(root,release="dr11",region="north",brick="1508p682",band="z")
    cw=f.wcs
    cwin,ccenter,carea,ce,cn,cr=sky_geometry(cw,f.shape)
    ax,ay,bx,by=cwin;csl=np.s_[ay:by,ax:bx]
    ci=f.image_nMgy[csl];cv=f.valid[csl]
    coadd=dict(window=cwin,area=carea,target_xy=ccenter,
        zero_sky_profile=profile(ci,cv,cr,carea,1.,0.),
        policy="Native coadd valid pixels, independent sampling and mask. Not matched support; no transfer ratio.")
    # Clarify different raw units in the coadd record.
    for v in coadd["zero_sky_profile"]:
        v["signed_sum_nMgy"]=v.pop("signed_sum_counts_per_s")
        v["mean_nMgy_pix"]=v.pop("mean_counts_per_s_pix")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=commit,git_dirty=False,
        parent_sha256=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,scene=SCENE_SHA),
        exposure=EXP,ccd=CCD,selected_hdu=HDU,target=TARGET,metadata=metadata,
        catalogue_ccd=row,window=window,center_xy=center,approx_pixel_area_arcsec2=area,
        auxiliary_wcs=wcs_checks,mask_policy="finite OOI, positive finite OOW, raw OOD==0. No DQ bit mapping or IVAR calibration. Catalogue complement excludes only main target OBJID3540 from veto; duplicate target rows may remain. No physical membership inferred.",
        dq_histogram=dq_table,full_positive_weight=int((np.isfinite(wt)&(wt>0)).sum()),
        local_weight_stats=stats(weight[strict&(rad<=OUTER)]),
        local_image_stats=stats(data[strict&(rad<=OUTER)]),
        catalog_count=len(keep),conditional_nmgy_per_count_per_s=factor,
        calibration_adopted=False,sky_trials=sky_trials,profiles=profiles,coadd=coadd,
        uncertainty_calibrated=False,quarantine_used=False,synthetic_self_test_pass=True)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,3,figsize=(14,4.7),constrained_layout=True)
    v=data[strict&(rad<=OUTER)];med=float(np.median(v));sig=float(1.4826*np.median(abs(v-med)))
    if sig<=0:raise ValueError("Invalid image stretch")
    ax[0].imshow(np.where(strict,data,np.nan),origin="lower",cmap="gray",vmin=med-2*sig,vmax=med+5*sig)
    ax[0].contour(rad,levels=[75,120,150,210],linewidths=.5,colors=["orange","cyan","white","yellow"])
    ax[0].set_title("Native OOI counts/s")
    ax[1].imshow(strict&~veto,origin="lower",cmap="gray");ax[1].set_title("Catalogue complement")
    for label,series in profiles.items():
        for key in ("zero","3:120"):
            if key not in series:continue
            v=series[key]
            ax[2].plot([(t["lo_arcsec"]+t["hi_arcsec"])/2 for t in v],
                       [t["conditional_mean_nMgy_arcsec2"] for t in v],label=label+" "+key)
    ax[2].axhline(0,color="gray",lw=.5)
    ax[2].set(xlabel="Radius (arcsec)",ylabel="Conditional nMgy / arcsec²")
    ax[2].legend(fontsize=7)
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    verify()
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-ccd-native-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("ccd-native.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("native-profile.png",buf.getvalue())
        tmp.rename(dest)
    finally:tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
