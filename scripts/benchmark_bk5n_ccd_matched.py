"""T05f: conditional reciprocal-center CCD/coadd comparison for 77275.
No interpolation of intensity, no exact common pixel footprints or PSF matching.
No transfer fraction, independent-exposure claim, new data or science adoption.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import io
import hashlib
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

NATIVE_SHA="19e651326eb00fa39175e9cf6054480d35579cde6eb36b359bd1a869eb6b0a3a"
MAX_SEP=.20
MATCHED_SHA="e643fc80c7ef17fefb3ec41d839c3c7ce52d279909d54216961cb02c792747fc"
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

def pair_geometry(w,cw,window,cwin,rad,cr):
    x0,y0,x1,y1=window;ax,ay,bx,by=cwin
    yy,xx=np.nonzero(cr<=OUTER)
    ra,dec=cw.all_pix2world(xx+ax,yy+ay,0)
    ux,uy=w.all_world2pix(ra,dec,0)
    finite=np.isfinite(ux)&np.isfinite(uy)
    xx,yy,ra,dec,ux,uy=[v[finite] for v in (xx,yy,ra,dec,ux,uy)]
    ix=np.rint(ux).astype(int);iy=np.rint(uy).astype(int)
    inside=(ix>=x0)&(ix<x1)&(iy>=y0)&(iy<y1)
    xx,yy,ra,dec,ix,iy=[v[inside] for v in (xx,yy,ra,dec,ix,iy)]
    rb,db=w.all_pix2world(ix,iy,0)
    vx,vy=cw.all_world2pix(rb,db,0)
    dist=np.hypot((ra-rb)*np.cos(np.deg2rad(dec))*3600.,(dec-db)*3600.)
    keep=np.isfinite(vx)&np.isfinite(vy)&np.isfinite(dist)
    keep&=(abs(vx-(xx+ax))<.5)&(abs(vy-(yy+ay))<.5)&(dist<=MAX_SEP)
    xx,yy,ix,iy,dist=[v[keep] for v in (xx,yy,ix,iy,dist)]
    ix-=x0;iy-=y0
    keep=rad[iy,ix]<=OUTER
    xx,yy,ix,iy,dist=[v[keep] for v in (xx,yy,ix,iy,dist)]
    if not len(xx):raise ValueError("No reciprocal pairs")
    if len(np.unique(iy*(x1-x0)+ix))!=len(ix):raise ValueError("Repeated CCD pixel")
    if len(np.unique(yy*(bx-ax)+xx))!=len(xx):raise ValueError("Repeated coadd pixel")
    return yy,xx,iy,ix,dist

def pair_profiles(cp,co,mask,cr,rr,carea,off1,off2):
    out=[]
    for lo in range(0,90,5):
        hi=lo+5
        m=mask&(cr>=lo)&(cr<hi)&(rr>=lo)&(rr<hi)
        n=int(m.sum())
        a=cp[m]-off1;b=co[m]-off2
        row=dict(lo_arcsec=lo,hi_arcsec=hi,pairs=n,
            approximate_sampling_fraction=n*carea/(np.pi*(hi**2-lo**2)))
        if n:
            ma=float(a.mean(dtype=float));mb=float(b.mean(dtype=float));delta=float((a-b).mean(dtype=float))
            np.testing.assert_allclose(delta,ma-mb,atol=1e-12,rtol=1e-10)
            row.update(ccd_mean_SB=ma,coadd_mean_SB=mb,mean_difference_SB=delta,
                ccd_median_SB=float(np.median(a)),coadd_median_SB=float(np.median(b)),
                difference_mad_SB=float(1.4826*np.median(abs(a-b-np.median(a-b)))))
        else:
            row.update(ccd_mean_SB=None,coadd_mean_SB=None,mean_difference_SB=None)
        out.append(row)
    return out

def pair_self_test():
    from astropy.wcs import WCS
    w=WCS(naxis=2);w.wcs.crpix=[5.,5.];w.wcs.crval=list(TARGET)
    w.wcs.cdelt=[-.262/3600,.262/3600];w.wcs.ctype=["RA---TAN","DEC--TAN"]
    rr=np.ones((9,9))
    y,x,iy,ix,dist=pair_geometry(w,w,(0,0,9,9),(0,0,9,9),rr,rr)
    np.testing.assert_array_equal(x,ix);np.testing.assert_array_equal(y,iy)
    assert len(x)==81 and dist.max()<1e-8
    a=np.ones(81)*5.;b=np.ones(81)*2.;m=np.ones(81,bool);rad=np.ones(81)
    t=pair_profiles(a,b,m,rad,rad,.068644,1.,.5)[0]
    assert t["pairs"]==81 and t["mean_difference_SB"]==2.5

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--download-report",type=Path,required=True)
    p.add_argument("--lineage-report",type=Path,required=True)
    p.add_argument("--ccd-report",type=Path,required=True)
    p.add_argument("--scene-report",type=Path,required=True)
    p.add_argument("--native-report",type=Path,required=True)
    p.add_argument("--matched-report",type=Path,help="Replay T05f and export T05g spatial evidence, no network")
    a=p.parse_args()
    root=a.directory.resolve(strict=True);repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    self_test()
    pair_self_test()
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_ccd_native.py")!="dee31a527ca15e2434412525805898c44867b33e":raise ValueError("Frozen T05e driver differs")
    if digest(a.native_report)!=NATIVE_SHA:raise ValueError("Frozen native receipt differs")
    with zipfile.ZipFile(a.native_report) as z:
        if z.testzip() is not None:raise ValueError("Corrupt native receipt")
        native=json.loads(z.read("ccd-native.json"))
    if (native["git_dirty"] or native["science_adopted"] or not native["originals_unchanged"]
        or native["quarantine_used"] or native["parent_sha256"]!=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,scene=SCENE_SHA)):
        raise ValueError("Unexpected T05e receipt")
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
    # Reproduce all T05e summaries before any changed comparison.
    if clean(row)!=native["catalogue_ccd"] or clean(dq_table)!=native["dq_histogram"]:
        raise ValueError("T05e CCD/DQ replay differs")
    for field,v in (("window",window),("center_xy",center),("approx_pixel_area_arcsec2",area),
                    ("conditional_nmgy_per_count_per_s",factor)):
        np.testing.assert_allclose(v,native[field],rtol=1e-10,atol=1e-12)
    def replay_tree(a,b):
        if isinstance(a,dict):
            if a.keys()!=b.keys():raise ValueError("Replay keys differ")
            for k,v in a.items():replay_tree(v,b[k])
        elif isinstance(a,(list,tuple)):
            if len(a)!=len(b):raise ValueError("Replay length differs")
            for u,v in zip(a,b):replay_tree(u,v)
        elif isinstance(a,(int,float,np.number)) and not isinstance(a,bool):
            np.testing.assert_allclose(a,b,rtol=1e-10,atol=1e-10)
        elif a!=b:raise ValueError("Replay value differs")
    for a0,b0 in ((sky_trials,native["sky_trials"]),(profiles,native["profiles"]),(coadd,native["coadd"])):
        replay_tree(clean(a0),b0)
    yy,xx,iy,ix,dist=pair_geometry(w,cw,window,cwin,rad,cr)
    good=strict[iy,ix]&cv[yy,xx]
    if not good.any():raise ValueError("No valid pairs")
    # Two distinct native intensity samples, converted to SB using local
    # scalar pixel areas. This is center matching, not area-overlap integration.
    cp=data[iy,ix].astype(float)*factor/area
    co=ci[yy,xx].astype(float)/carea
    rc=cr[yy,xx];rr=rad[iy,ix]
    cx2,cy2=cw.all_world2pix(ra,dec,0)
    if not np.isfinite([cx2,cy2]).all():raise ValueError("Coadd catalogue projection failed")
    pos2=np.column_stack((cx2-ax,cy2-ay))
    width=max(fwhm,1.017735)
    paired_masks={}
    for k in (3,6):
        radii=np.maximum(k*width,3*sizes)
        vc=circle_union(data.shape,pos,radii/scale)
        vo=circle_union(ci.shape,pos2,radii/np.sqrt(carea))
        paired_masks[str(k)]=good&~vc[iy,ix]&~vo[yy,xx]
    # Store only pair summaries and deterministic index hashes, not resampled FITS.
    pairs=np.column_stack((xx+ax,yy+ay,ix+x0,iy+y0)).astype("<i8")
    def mask_hash(m):return hashlib.sha256(np.packbits(m,bitorder="little").tobytes()).hexdigest()
    a_img=np.full(ci.shape,np.nan);b_img=np.full(ci.shape,np.nan)
    a_img[yy,xx]=cp;b_img[yy,xx]=co
    sky={}
    for k,mask in paired_masks.items():
        for guard in (120,150):
            use=mask&(rc>=guard)&(rr>=guard)&(rc<=OUTER)&(rr<=OUTER)
            m=np.zeros(ci.shape,bool);m[yy[use],xx[use]]=True
            sa=tile_summary(a_img,m,ce,cn,(ax,ay));sb=tile_summary(b_img,m,ce,cn,(ax,ay))
            if [(v["x"],v["y"],v["n"]) for v in sa["blocks"]]!=[(v["x"],v["y"],v["n"]) for v in sb["blocks"]]:
                raise ValueError("Paired sky tile mismatch")
            dif=[dict(x=u["x"],y=u["y"],n=u["n"],difference_SB=u["mean"]-v["mean"])
                 for u,v in zip(sa["blocks"],sb["blocks"])]
            sky[k+":"+str(guard)]=dict(ccd=sa,coadd=sb,paired_difference_tiles=dif,
                pairs=int(use.sum()),mask_sha256=mask_hash(use))
    profiles_out={}
    for name,m in (("strict",good),("catalog3",paired_masks["3"]),("catalog6",paired_masks["6"])):
        profiles_out[name]={}
        for key,t in sky.items():
            aa=t["ccd"]["offset"];bb=t["coadd"]["offset"]
            if aa is None or bb is None:continue
            profiles_out[name][key]=dict(ccd_sky_SB=aa,coadd_sky_SB=bb,
                annuli=pair_profiles(cp,co,m,rc,rr,carea,aa,bb),
                quadrants=[pair_profiles(cp,co,m&(ce[yy,xx]>=0 if q%2 else ce[yy,xx]<0)
                    &(cn[yy,xx]>=0 if q>=2 else cn[yy,xx]<0),rc,rr,carea,aa,bb) for q in range(4)])
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=commit,git_dirty=False,
        parent_sha256=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,scene=SCENE_SHA,native=NATIVE_SHA),
        exposure=EXP,ccd=CCD,target=TARGET,native_replay_pass=True,synthetic_self_test_pass=True,
        quarantine_used=False,calibration_adopted=False,uncertainty_calibrated=False,
        policy="Reciprocal nearest native pixel centers within 0.20 arcsec; no interpolated intensity; both strict CCD DQ=0 and coadd native z validity. Ring membership in both coordinate samples. Approximate common angular sampling, not equal footprints or flux-conserving reprojection. Same catalogue veto union with maximum core width hypothesis; four independent paired-support constant sky estimates. Same photons partly shared; no PSF matching or causal transfer fraction.",
        ccd_area=area,coadd_area=carea,conditional_nmgy_per_count_per_s=factor,
        pair_count=len(pairs),pair_index_sha256=hashlib.sha256(pairs.tobytes()).hexdigest(),
        pair_separation_arcsec=stats(dist),valid_pairs=int(good.sum()),valid_mask_sha256=mask_hash(good),
        catalogue_mask_counts={k:int(v.sum()) for k,v in paired_masks.items()},
        catalogue_mask_hashes={k:mask_hash(v) for k,v in paired_masks.items()},
        sky_trials=sky,profiles=profiles_out)
    spatial_payload=None
    spatial_plot=None
    if a.matched_report is not None:
        if digest(a.matched_report)!=MATCHED_SHA:raise ValueError("Frozen T05f receipt differs")
        with zipfile.ZipFile(a.matched_report) as z:
            if z.testzip() is not None:raise ValueError("Corrupt matched receipt")
            previous=json.loads(z.read("ccd-matched.json"))
        for k in out:
            if k=="git_commit":continue
            replay_tree(clean(out[k]),previous[k])
        if not previous["originals_unchanged"]:raise ValueError("T05f input integrity not certified locally")
        # Save native samples on the frozen matched center support, never a new image.
        local=(rc<90)&(rr<90)
        ex=ce[yy,xx];no=cn[yy,xx]
        mask3=paired_masks["3"];mask6=paired_masks["6"]
        delta=cp-co
        ref=sky["3:120"]
        baseline=ref["ccd"]["offset"]-ref["coadd"]["offset"]
        if not np.isfinite(baseline):raise ValueError("Reference sky unavailable")
        diff=delta-baseline
        audit=dict(policy="Uninterpolated native pairs inside R90 in both grids, display-only cell means. No new science mask, clipping, PSF matching or calibration adoption.",
                   replay_pass=True,baseline_sky="3:120",baseline_difference_SB=baseline,
                   exported_pairs=int(local.sum()),masks={},sky_cv={})
        for name,m in (("strict",good),("catalog3",mask3),("catalog6",mask6)):
            # Use frozen regions for leverage, not post-hoc adopted exclusions.
            regions={"inner25":(rc<25)&(rr<25),
                     "inner35":(rc<35)&(rr<35),
                     "inner35_excluding_25_30":(rc<35)&(rr<35)&~((rc>=25)&(rc<30)&(rr>=25)&(rr<30)),
                     "NE_25_30":(rc>=25)&(rc<30)&(rr>=25)&(rr<30)&(ex>=0)&(no>=0)}
            audit["masks"][name]={key:dict(n=int((m&region).sum()),
                   difference_stats=stats(diff[m&region])) for key,region in regions.items()}
        for key,t in sky.items():
            blocks=t["ccd"]["blocks"]
            X=np.asarray([[1.,v["east"]/OUTER,v["north"]/OUTER] for v in blocks])
            Y=np.asarray([v["difference_SB"] for v in t["paired_difference_tiles"]])
            q=np.asarray([v["quadrant"] for v in blocks])
            if not len(Y):continue
            fits_out={}
            for ncol in (1,3):
                folds=[];residual=[]
                for quadrant in range(4):
                    tr=q!=quadrant;te=~tr
                    if not te.any() or np.linalg.matrix_rank(X[tr,:ncol])!=ncol:
                        raise ValueError("Sky CV rank/coverage failure")
                    coef=np.linalg.lstsq(X[tr,:ncol],Y[tr],rcond=None)[0]
                    e=Y[te]-X[te,:ncol]@coef
                    residual.extend(e.tolist())
                    folds.append(dict(quadrant=quadrant,train=int(tr.sum()),test=int(te.sum()),
                                      coefficients=coef,residual=e))
                e=np.asarray(residual)
                fits_out[str(ncol)]=dict(folds=folds,rms=float(np.sqrt(np.mean(e**2))),
                                        median_abs=float(np.median(abs(e))))
            audit["sky_cv"][key]=fits_out
        # The NPZ contains direct paired observations, not reconstructed pixels.
        payload=io.BytesIO()
        np.savez_compressed(payload,indices=pairs[local],east_arcsec=ex[local],
            north_arcsec=no[local],radius_coadd_arcsec=rc[local],radius_ccd_arcsec=rr[local],
            separation_arcsec=dist[local],ccd_counts_s=data[iy[local],ix[local]],
            ccd_raw_weight=weight[iy[local],ix[local]],ccd_dq=quality[iy[local],ix[local]],
            coadd_nMgy=ci[yy[local],xx[local]],ccd_SB=cp[local],coadd_SB=co[local],
            strict=good[local],catalog3=mask3[local],catalog6=mask6[local])
        spatial_payload=payload.getvalue()
        audit["npz_sha256"]=hashlib.sha256(spatial_payload).hexdigest()
        # Fixed 1 arcsec sky-coordinate display bins: mean over observed pairs.
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
        edges=np.arange(-90.,91.,1.)
        panels=[]
        for m in (good,mask3,mask6):
            use=local&m
            n=np.histogram2d(no[use],ex[use],bins=(edges,edges))[0]
            sm=np.histogram2d(no[use],ex[use],bins=(edges,edges),weights=diff[use])[0]
            grid=np.divide(sm,n,out=np.full_like(sm,np.nan),where=n>=3)
            panels.append(grid)
            np.testing.assert_allclose(sm.sum(),diff[use].sum(),rtol=1e-10,atol=1e-8)
        fig2,axes=plt.subplots(1,3,figsize=(13,4.6),constrained_layout=True)
        for axis,grid,label in zip(axes,panels,("strict","catalog3","catalog6")):
            img=axis.imshow(grid,origin="lower",extent=[-90,90,-90,90],cmap="RdBu_r",vmin=-.04,vmax=.04)
            for radius in (25,30,35,75):
                axis.add_patch(plt.Circle((0,0),radius,fill=False,color="0.35",lw=.5))
            axis.set(xlim=(90,-90),ylim=(-90,90),xlabel="East (arcsec)",ylabel="North (arcsec)",title=label)
        fig2.colorbar(img,ax=axes,label="CCD - coadd (conditional nMgy/arcsec²), display clipped")
        buf2=io.BytesIO();fig2.savefig(buf2,format="png",dpi=140);plt.close(fig2)
        spatial_plot=buf2.getvalue()
        out["parent_sha256"]["matched"]=MATCHED_SHA
        out["spatial_audit"]=audit
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(11,4.5),constrained_layout=True)
    for axis,name in zip(ax,("strict","catalog3")):
        for key,v in profiles_out[name].items():
            rs=v["annuli"];x=[(t["lo_arcsec"]+t["hi_arcsec"])/2 for t in rs]
            axis.plot(x,[t["ccd_mean_SB"] for t in rs],label="CCD "+key)
            axis.plot(x,[t["coadd_mean_SB"] for t in rs],ls="--",label="coadd "+key)
        axis.axhline(0,color="gray",lw=.5)
        axis.set(xlabel="Radius (arcsec)",ylabel="Conditional nMgy / arcsec²",title=name)
        if profiles_out[name]:axis.legend(fontsize=7)
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    verify()
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    tag="ccd-spatial" if spatial_payload is not None else "ccd-matched"
    dest=root/f"benchmark-bk5n-{tag}-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("ccd-matched.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("matched-profile.png",buf.getvalue())
            if spatial_payload is not None:
                z.writestr("matched-native-pairs.npz",spatial_payload)
                z.writestr("spatial-difference.png",spatial_plot)
        tmp.rename(dest)
    finally:tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
