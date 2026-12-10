"""T05h: multi-exposure z diagnostic without using quarantined DQ pixels.
OOI/OOW screening is NOT scientific DQ acceptance. No network or adoption.
"""
from __future__ import annotations
import argparse
from datetime import datetime,timezone
import hashlib
import io
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from astropy.io import fits
from astropy.wcs import WCS
from benchmark_bk5n_ccd_download import digest,frozen,DOWNLOAD_SHA,LINEAGE_SHA
from benchmark_bk5n_ccd_matched import (CCD_SHA,SCENE_SHA,TARGET,OUTER,clean,stats,
    sky_geometry,compare_wcs,pair_geometry,pair_self_test,tile_summary,circle_union)
from lsbpipe.photometry.native_fits import load_native_legacy_quartet

MULTI_SHA="40952c27eeef80a1820ec29010edd3adbe7ffac1e4c8f60b5651ad8c5c3ebc76"
SPATIAL_SHA="b7aeb67f6647f8fc2c476de61edc059ceca236c9dfd34b3fadcfbcb7fe874a98"
EXP_IDS=("77275","82106","101637","123206")
PEAK=(24.65886274243196,8.537716368073234)
CENTRAL=EXP_IDS[:3]

def read_product(path,row,item):
    role=item["role"]
    if path.is_symlink() or digest(path,"md5")!=item["expected_md5"]:raise ValueError("Archive bytes differ")
    with fits.open(path,mode="readonly",disable_image_compression=True,memmap=True,lazy_load_hdus=False) as h:
        h.verify("exception")
        checks=[dict(hdu=i,checksum=int(v.verify_checksum()),datasum=int(v.verify_datasum())) for i,v in enumerate(h)]
    if any(v["checksum"]!=1 or v["datasum"]!=1 for v in checks):raise ValueError("FITS checksums blocked")
    with fits.open(path,mode="readonly",memmap=False) as h:
        ph=h[0].header;ext=h[item["image_hdu"]];eh=ext.header.copy()
        expected=dict(EXPNUM=item["expnum"],PLVER=row["plver"],PLPROCID=row["plprocid"],
                      PRODTYPE={"ooi":"image","oow":"wtmap","ood":"dqmask"}[role])
        for k,v in expected.items():
            if str(ph.get(k,"")).strip()!=str(v):raise ValueError("Header mismatch "+k)
        if str(eh.get("CCDNAME","")).upper()!=item["ccdname"] or str(eh.get("EXTNAME","")).upper()!=item["ccdname"]:
            raise ValueError("Detector mismatch")
        if abs(float(ph["EXPTIME"])-row["exptime"])>.001 or not str(ph["FILTER"]).startswith("zd "):
            raise ValueError("Exposure metadata mismatch")
        if role=="ooi" and ph["BUNIT"].strip()!="counts/s":raise ValueError("Science units differ")
        data=np.asarray(ext.data)
        if data.shape!=(row["height"],row["width"]):raise ValueError("Shape mismatch")
        if role=="ood" and data.dtype.kind not in "iu":raise ValueError("DQ not integer")
    return data,eh,checks

def measure(v,mask,offset):
    return stats(v[mask].astype(float)-offset)

def contrast(a,b,m,sa,sb):
    x=a[m].astype(float)-sa;y=b[m].astype(float)-sb
    if not len(x):return dict(n=0)
    z=stats(x-y)
    np.testing.assert_allclose(z["mean"],x.mean()-y.mean(),atol=1e-12,rtol=1e-10)
    return dict(n=len(x),left=stats(x),right=stats(y),difference=z)

def self_test():
    pair_self_test()
    a=np.array([5.,2.,3.]);b=np.array([2.,1.,3.]);m=np.array([True,False,True])
    assert contrast(a,b,m,1.,.5)["difference"]["mean"]==1.
    assert contrast(a,b,~np.ones(3,bool),0.,0.)==dict(n=0)

def detector_audit(root,ccd,lineage,parent):
    """Forensic DQ inspection only; no flux selected by quarantine flags."""
    rows={str(v["expnum"]):v for v in lineage["samples"]["dr11/1508p682"]["rows"]
          if v["filter"]=="z" and str(v["expnum"]) in EXP_IDS}
    result={}; payload={}
    for exp in EXP_IDS:
        row=rows[exp]
        items={v["role"]:v for v in ccd["results"] if v["expnum"]==exp}
        arrays={};headers={};checks={}
        for role in ("ooi","oow","ood"):
            item=items[role]
            if item["status"]=="ARCHIVE_BYTES_VERIFIED":
                path=root/item["relative_path"]
            elif role=="ood" and item["status"]=="BLOCKED":
                # Explicit forensic-only read of exact quarantined bytes.
                q=item["transfer"]["quarantine"]
                path=root/q["relative_path"]
                if digest(path)!=q["sha256"]:raise ValueError("Quarantine SHA differs")
                item=dict(item,expected_md5=q["actual_md5"])
            else:raise ValueError("Unexpected product status")
            arrays[role],headers[role],checks[role]=read_product(path,row,item)
        im,wt,dq=(arrays[k] for k in ("ooi","oow","ood"))
        w=WCS(headers["ooi"]).celestial
        if not w.has_celestial:raise ValueError("No celestial WCS")
        wc={k:compare_wcs(w,headers[k],im.shape) for k in ("oow","ood")}
        if any(v["status"]=="HOLD_WCS_MISMATCH" for v in wc.values()):raise ValueError("Auxiliary WCS differs")
        good=np.isfinite(im)&np.isfinite(wt)&(wt>0)
        if not good.any():raise ValueError("No finite positive-weight image")
        # No DQ condition on intensity statistics, including 77275. DQ only cross-tabulated.
        med=float(np.median(im[good]))
        mad=float(1.4826*np.median(abs(im[good]-med)))
        ny,nx=im.shape;tile=128
        gy,gx=(ny+tile-1)//tile,(nx+tile-1)//tile
        tile_med=np.full((gy,gx),np.nan)
        tile_high=np.full((gy,gx),np.nan)
        tile_dq=np.full((gy,gx),np.nan)
        tile_rows=[]
        for j,y in enumerate(range(0,ny,tile)):
            for i,x in enumerate(range(0,nx,tile)):
                sl=np.s_[y:y+tile,x:x+tile];m=good[sl];n=int(m.sum())
                if not n:continue
                v=im[sl][m];q=dq[sl][m];weights=wt[sl][m]
                high=v>med+10.
                tile_med[j,i]=np.median(v)-med
                tile_high[j,i]=high.mean()
                tile_dq[j,i]=(q!=0).mean()
                tile_rows.append(dict(x=x,y=y,n=n,median=float(np.median(v)),mean=float(v.mean(dtype=float)),
                    max=float(v.max()),high10=int(high.sum()),high10_dq_nonzero=int((high&(q!=0)).sum()),
                    dq_nonzero=int((q!=0).sum()),weight_median=float(np.median(weights))))
        # Full detector row/column diagnostics, no background subtraction or interpolation.
        def axis_summary(axis):
            n=ny if axis==0 else nx
            rows=[]
            for i in range(n):
                sl=np.s_[i,:] if axis==0 else np.s_[:,i]
                m=good[sl];v=im[sl][m];q=dq[sl][m]
                rows.append(dict(index=i,n=len(v),median=float(np.median(v)) if len(v) else None,
                    high10=int((v>med+10).sum()),dq_nonzero=int((q!=0).sum()),
                    high10_dq_nonzero=int(((v>med+10)&(q!=0)).sum())))
            return rows
        thresholds=[]
        for excess in (5.,10.,50.):
            m=good&(im>med+excess)
            codes,counts=np.unique(dq[m],return_counts=True)
            thresholds.append(dict(excess_counts_s=excess,n=int(m.sum()),
                 dq_codes={str(int(k)):int(v) for k,v in zip(codes,counts)},
                 weight_stats=stats(wt[m])))
        # Fixed sky locations from T05g and T05h; never define an adopted mask.
        positions={"anchor":(0.,0.),"77275_peak":PEAK,"82106_south":(0.,-80.)}
        spots={}
        for label,(e,n) in positions.items():
            ra=TARGET[0]+e/(3600.*np.cos(np.deg2rad(TARGET[1])))
            dec=TARGET[1]+n/3600.
            x,y=map(float,w.all_world2pix(ra,dec,0))
            if not np.isfinite([x,y]).all():raise ValueError("Position transform failed")
            r=20
            x0,x1=max(0,int(np.floor(x))-r),min(nx,int(np.ceil(x))+r+1)
            y0,y1=max(0,int(np.floor(y))-r),min(ny,int(np.ceil(y))+r+1)
            spot=dict(center_xy=[x,y],edge_distance_pixels=min(x,y,nx-1-x,ny-1-y),window=[x0,y0,x1,y1])
            if x1>x0 and y1>y0:
                sl=np.s_[y0:y1,x0:x1]
                for key,v in (("image",im),("weight",wt),("dq",dq),("positive",good)):
                    payload[exp+"_"+label+"_"+key]=v[sl].copy()
                spot["positive_stats"]=stats(im[sl][good[sl]])
            spots[label]=spot
        codes,counts=np.unique(dq,return_counts=True)
        result[exp]=dict(shape=im.shape,checks=checks,wcs_checks=wc,
            dq_status="ARCHIVE_BYTES_VERIFIED" if exp=="77275" else "QUARANTINE_FORENSIC_ONLY",
            positive_pixels=int(good.sum()),median_counts_s=med,mad_counts_s=mad,
            dq_histogram={str(int(k)):int(v) for k,v in zip(codes,counts)},
            thresholds=thresholds,tiles=tile_rows,rows=axis_summary(0),columns=axis_summary(1),spots=spots)
        payload[exp+"_tile_median"]=tile_med
        payload[exp+"_tile_high10_fraction"]=tile_high
        payload[exp+"_tile_dq_nonzero_fraction"]=tile_dq
        print(exp,"DETECTOR_DIAGNOSTIC",flush=True)
        del arrays,im,wt,dq,good
    buf=io.BytesIO();np.savez_compressed(buf,**payload)
    return result,buf.getvalue()

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--download-report",type=Path,required=True)
    p.add_argument("--lineage-report",type=Path,required=True)
    p.add_argument("--ccd-report",type=Path,required=True)
    p.add_argument("--scene-report",type=Path,required=True)
    p.add_argument("--spatial-report",type=Path,required=True)
    p.add_argument("--detector-report",type=Path,help="T05i forensic full-detector audit; no photometry")
    a=p.parse_args()
    root=a.directory.resolve(strict=True);repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_ccd_matched.py")!="8a96a057832704eedd770e5f003fd85e492f1bfe":
        raise ValueError("Frozen helper differs")
    self_test()
    prior=frozen(a.download_report,DOWNLOAD_SHA);lineage=frozen(a.lineage_report,LINEAGE_SHA)
    ccd=frozen(a.ccd_report,CCD_SHA)
    if digest(a.scene_report)!=SCENE_SHA or digest(a.spatial_report)!=SPATIAL_SHA:raise ValueError("Parent ZIP differs")
    with zipfile.ZipFile(a.scene_report) as z:
        if z.testzip() is not None:raise ValueError("Corrupt scene")
        scene=json.loads(z.read("scene-sky-report.json"))
    with zipfile.ZipFile(a.spatial_report) as z:
        if z.testzip() is not None:raise ValueError("Corrupt spatial receipt")
        spatial=json.loads(z.read("ccd-matched.json"));raw=z.read("matched-native-pairs.npz")
    if hashlib.sha256(raw).hexdigest()!=spatial["spatial_audit"]["npz_sha256"]:raise ValueError("NPZ digest differs")
    with np.load(io.BytesIO(raw),allow_pickle=False) as z:
        ref={k:z[k] for k in z.files}
    if (spatial["science_adopted"] or spatial["quarantine_used"] or not spatial["originals_unchanged"]
        or not spatial["spatial_audit"]["replay_pass"] or ccd["quarantine_count"]!=3
        or not ccd["triplets"]["77275"]["bytes_verified"] or not prior["complete"]):
        raise ValueError("Unexpected parent status")
    inputs={v["relative_path"]:v["sha256"] for v in prior["results"]}
    if len(inputs)!=22:raise ValueError("Original census differs")
    inputs.update({v["relative_path"]:v["sha256"] for v in lineage["samples"].values()})
    for v in ccd["results"]:
        q=v if v["status"]=="ARCHIVE_BYTES_VERIFIED" else v["transfer"]["quarantine"]
        inputs[q["relative_path"]]=q["sha256"]
    if len(inputs)!=38:raise ValueError("Input census differs")
    def verify():
        for rel,h in inputs.items():
            if digest(root/rel)!=h:raise ValueError("Input differs "+rel)
    verify()
    if a.detector_report is not None:
        if digest(a.detector_report)!=MULTI_SHA:raise ValueError("Frozen T05h receipt differs")
        with zipfile.ZipFile(a.detector_report) as z:
            if z.testzip() is not None:raise ValueError("Corrupt T05h receipt")
            parent=json.loads(z.read("ccd-multiexposure.json"))
            if hashlib.sha256(z.read("native-center-samples.npz")).hexdigest()!=parent["npz_sha256"]:
                raise ValueError("T05h NPZ differs")
        if (parent["science_adopted"] or parent["quarantine_used"] or parent["failures"]
            or not parent["originals_unchanged"] or not parent["replay_77275_pass"]
            or parent["parent_sha256"]!=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,scene=SCENE_SHA,spatial=SPATIAL_SHA)):
            raise ValueError("Unexpected T05h status")
        evidence,data=detector_audit(root,ccd,lineage,parent)
        verify()
        if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
        out=dict(status="FORENSIC_DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=commit,
            git_dirty=False,originals_unchanged=True,quarantine_read_for_forensics=True,
            quarantine_science_used=False,calibration_adopted=False,uncertainty_calibrated=False,
            parent_sha256=dict(**parent["parent_sha256"],multiexposure=MULTI_SHA),
            policy="Raw OOI counts/s, finite positive OOW. DQ cross-tabulations only, no selection of photometric data by quarantined DQ. No background adoption, no artifact mask, no science flux.",
            exposures=evidence,npz_sha256=hashlib.sha256(data).hexdigest())
        stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
        dest=root/f"benchmark-bk5n-ccd-detector-{stamp}.zip";tmp=dest.with_suffix(".partial")
        try:
            with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
                z.writestr("ccd-detector.json",json.dumps(clean(out),indent=2,allow_nan=False))
                z.writestr("detector-evidence.npz",data)
            tmp.rename(dest)
        finally:tmp.unlink(missing_ok=True)
        print("Report:",dest,flush=True)
        return 0
    f=load_native_legacy_quartet(root,release="dr11",region="north",brick="1508p682",band="z")
    cw=f.wcs
    cwin,ccenter,carea,east,north,cr=sky_geometry(cw,f.shape)
    ax,ay,bx,by=cwin;csl=np.s_[ay:by,ax:bx]
    ci=f.image_nMgy[csl];cv=f.valid[csl]
    co=ci/carea
    cat=[v for v in scene["bands"]["z"]["near_or_large_sources"] if not
         (v["source_brick"]=="1508p682" and int(v["objid"])==3540)]
    ra=np.array([v["ra_deg"] for v in cat]);dec=np.array([v["dec_deg"] for v in cat])
    sizes=np.array([max(0.,float(v["shape_r_arcsec"] or 0.)) for v in cat])
    rows={str(v["expnum"]):v for v in lineage["samples"]["dr11/1508p682"]["rows"]
          if v["filter"]=="z" and str(v["expnum"]) in EXP_IDS}
    if len(rows)!=4:raise ValueError("CCD row census differs")
    # Common angular veto radius: conservative fixed 1.5 arcsec core hypothesis.
    # This is not a measured PSF or PSF matching.
    width=1.5
    cx,cy=cw.all_world2pix(ra,dec,0)
    radii={k:np.maximum(k*width,3*sizes) for k in (3,6)}
    veto={k:circle_union(ci.shape,np.column_stack((cx-ax,cy-ay)),v/np.sqrt(carea)) for k,v in radii.items()}
    maps={};masks={};meta={};native_radius={};failed={}
    verified_dq=None
    for exp in EXP_IDS:
        try:
            row=rows[exp]
            roles=("ooi","oow","ood") if exp=="77275" else ("ooi","oow")
            items={v["role"]:v for v in ccd["results"] if v["expnum"]==exp and v["role"] in roles}
            if set(items)!=set(roles) or any(v["status"]!="ARCHIVE_BYTES_VERIFIED" for v in items.values()):
                raise ValueError("Verified products absent")
            arrays={};headers={};checks={}
            for role,item in items.items():
                arrays[role],headers[role],checks[role]=read_product(root/item["relative_path"],row,item)
            im,wt=arrays["ooi"],arrays["oow"];w=WCS(headers["ooi"]).celestial
            if not w.has_celestial:raise ValueError("No celestial WCS")
            wc={role:compare_wcs(w,headers[role],im.shape) for role in roles if role!="ooi"}
            if any(t["status"]=="HOLD_WCS_MISMATCH" for t in wc.values()):raise ValueError("WCS mismatch")
            win,center,area,ee,nn,rr=sky_geometry(w,im.shape)
            x0,y0,x1,y1=win
            yy,xx,iy,ix,dist=pair_geometry(w,cw,win,cwin,rr,cr)
            u=im[iy+y0,ix+x0];wtv=wt[iy+y0,ix+x0]
            factor=10**((22.5-float(row["ccdzpt"]))/2.5)
            val=u.astype(float)*factor/area
            positive=np.isfinite(u)&np.isfinite(wtv)&(wtv>0)&cv[yy,xx]
            good=positive.copy()
            if exp=="77275":
                dq=arrays["ood"][iy+y0,ix+x0]
                good&=dq==0
                loc=(cr[yy,xx]<90)&(rr[iy,ix]<90)
                np.testing.assert_array_equal(np.column_stack((xx[loc]+ax,yy[loc]+ay,ix[loc]+x0,iy[loc]+y0)),ref["indices"])
                for got,key in ((u,"ccd_counts_s"),(wtv,"ccd_raw_weight"),(dq,"ccd_dq"),(val,"ccd_SB"),(good,"strict")):
                    np.testing.assert_array_equal(got[loc],ref[key])
                verified_dq=np.zeros(ci.shape,bool);verified_dq[yy[good],xx[good]]=True
            image=np.full(ci.shape,np.nan);image[yy,xx]=val
            rmap=np.full(ci.shape,np.nan);rmap[yy,xx]=rr[iy,ix]
            nvx,nvy=w.all_world2pix(ra,dec,0)
            if not np.isfinite([nvx,nvy]).all():raise ValueError("Catalogue projection failed")
            own={}
            base=np.zeros(ci.shape,bool);base[yy[positive],xx[positive]]=True
            own["positive"]=base
            for k,rad in radii.items():
                vc=circle_union((y1-y0,x1-x0),np.column_stack((nvx-x0,nvy-y0)),rad/np.sqrt(area))
                m=positive&~vc[iy,ix]&~veto[k][yy,xx]
                mm=np.zeros(ci.shape,bool);mm[yy[m],xx[m]]=True
                own[str(k)]=mm
            maps[exp]=image;masks[exp]=own;native_radius[exp]=rmap
            meta[exp]=dict(status="DIAGNOSTIC",ccd=row["ccdname"],area=area,center=center,
                shape=im.shape,window=win,checks=checks,wcs_checks=wc,conditional_factor=factor,
                pairs=len(xx),positive_pairs=int(positive.sum()),strict_dq_pairs=int(good.sum()) if exp=="77275" else None,
                dq_verified=exp=="77275",separation=stats(dist),mask_counts={k:int(v.sum()) for k,v in own.items()})
            print(exp,"DIAGNOSTIC",len(xx),flush=True)
            del arrays,headers,im,wt,ee,nn,rr,vc
        except Exception as exc:
            failed[exp]=dict(error=type(exc).__name__,message=str(exc))
            print(exp,"BLOCKED",exc,flush=True)
    if verified_dq is None:raise ValueError("77275 replay required")
    # Matched coadd center intersection; native radii enforced at angular boundaries.
    # Include 77275 DQ=0 in every group containing it, other exposures remain weight-only.
    groups=[("central",CENTRAL)]+[("77275_vs_"+exp,("77275",exp)) for exp in EXP_IDS[1:]]+[(exp,(exp,)) for exp in EXP_IDS]
    out={}
    dr=np.hypot(east-PEAK[0],north-PEAK[1])
    for name,exps in groups:
        if any(exp not in maps for exp in exps):
            out[name]=dict(status="BLOCKED_MISSING_EXPOSURE");continue
        samples={exp:maps[exp] for exp in exps};samples["coadd"]=co
        record={}
        for k in ("positive","3","6"):
            common=cv.copy()
            for exp in exps:common&=masks[exp][k]
            if "77275" in exps:common&=verified_dq
            for guard in (120,150):
                # Use catalogue veto also for positive-only target measurement.
                sky_mask=common&(cr>=guard)&(cr<=OUTER)
                for exp in exps:
                    sky_mask&=masks[exp]["3" if k=="positive" else k]
                    sky_mask&=(native_radius[exp]>=guard)&(native_radius[exp]<=OUTER)
                sky={e:tile_summary(v,sky_mask,east,north,(ax,ay)) for e,v in samples.items()}
                key=k+":"+str(guard)
                trial=dict(sky=sky,common_pairs=int(common.sum()),sky_pairs=int(sky_mask.sum()))
                record[key]=trial
                if any(t["offset"] is None for t in sky.values()):
                    trial["status"]="BLOCKED_SKY";continue
                trial["status"]="DIAGNOSTIC"
                regions={}
                for radius in (25,35,75):
                    m=common&(cr<radius)
                    for exp in exps:m&=native_radius[exp]<radius
                    regions["R"+str(radius)]=m
                for radius in (1,3,5):
                    regions["peak"+str(radius)]=common&(dr<radius)
                regions["R35_excluding_peak5"]=regions["R35"]&(dr>=5)
                trial["regions"]={}
                for reg,m in regions.items():
                    result=dict(n=int(m.sum()),samples={e:measure(v,m,sky[e]["offset"]) for e,v in samples.items()})
                    result["vs_coadd"]={e:contrast(v,co,m,sky[e]["offset"],sky["coadd"]["offset"])
                                        for e,v in samples.items() if e!="coadd"}
                    if len(exps)>1:
                        result["vs_77275"]={e:contrast(v,samples["77275"],m,sky[e]["offset"],sky["77275"]["offset"])
                                            for e,v in samples.items() if e not in ("coadd","77275")}
                    trial["regions"][reg]=result
        out[name]=record
    # Export R90 coadd-coordinate arrays only; no resampled FITS.
    yy,xx=np.nonzero(cr<90)
    payload=dict(indices=np.column_stack((xx+ax,yy+ay)),east=east[yy,xx],north=north[yy,xx],
                 coadd_SB=co[yy,xx],coadd_valid=cv[yy,xx],strict_77275=verified_dq[yy,xx])
    for exp,im in maps.items():
        payload["SB_"+exp]=im[yy,xx];payload["radius_"+exp]=native_radius[exp][yy,xx]
        for k,m in masks[exp].items():payload["mask_"+exp+"_"+k]=m[yy,xx]
    buf=io.BytesIO();np.savez_compressed(buf,**payload);data=buf.getvalue()
    verify()
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    result=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=commit,git_dirty=False,
        parent_sha256=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,scene=SCENE_SHA,spatial=SPATIAL_SHA),
        policy="Exact verified archive OOI/OOW only; 77275 DQ=0, others positive weight only. Reciprocal centers not identical footprints, no PSF matching, scalar conditional calibration. Fixed 1.5 arcsec core veto scale. Central triple, reference CCD pairs and each exposure separately; no quarantine pixels, no adopted masks or fluxes.",
        quarantine_used=False,calibration_adopted=False,uncertainty_calibrated=False,
        replay_77275_pass=True,synthetic_self_test_pass=True,originals_unchanged=True,peak_east_north=PEAK,
        exposures=meta,failures=failed,groups=out,npz_sha256=hashlib.sha256(data).hexdigest())
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-ccd-multiexposure-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("ccd-multiexposure.json",json.dumps(clean(result),indent=2,allow_nan=False))
            z.writestr("native-center-samples.npz",data)
        tmp.rename(dest)
    finally:tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0 if not failed else 2
if __name__=="__main__":
    raise SystemExit(main())
