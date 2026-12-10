"""T05j: conditional same-star relative scale and native sky support audit.
No network, no quarantine pixels, no adopted photometric calibration.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from astropy.wcs import WCS
from benchmark_bk5n_ccd_download import digest, frozen, DOWNLOAD_SHA, LINEAGE_SHA
from benchmark_bk5n_ccd_matched import CCD_SHA, SCENE_SHA, TARGET, OUTER, clean, stats, sky_geometry, compare_wcs, tile_summary, circle_union
from benchmark_bk5n_ccd_multiexposure import EXP_IDS, SPATIAL_SHA, MULTI_SHA, read_product
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
DETECTOR_SHA="16c000e3a5571c0c2c45ba0990e0aa316a366535cbd1f75926dfb94b47db5995"
BRICKS=("1508p682","1515p682")
RADII=(2.,3.,4.)

def offset(ra,dec,center):
    return ((ra-center[0])*np.cos(np.deg2rad(center[1]))*3600.,(dec-center[1])*3600.)

def star_measure(image,valid,w,star,factor,edge):
    center=(star["ra_deg"],star["dec_deg"])
    x,y=map(float,w.all_world2pix(*center,0))
    ny,nx=image.shape
    if not np.isfinite([x,y]).all():return dict(status="BLOCKED_WCS")
    if min(x,y,nx-1-x,ny-1-y)<edge+40:
        return dict(status="BLOCKED_EDGE",center_xy=[x,y])
    ix=int(np.floor(x));iy=int(np.floor(y));pad=40
    sl=np.s_[iy-pad:iy+pad+1,ix-pad:ix+pad+1]
    yy,xx=np.mgrid[iy-pad:iy+pad+1,ix-pad:ix+pad+1]
    ra,dec=w.all_pix2world(xx,yy,0);e,n=offset(ra,dec,center);rr=np.hypot(e,n)
    if not np.isfinite(rr).all() or min(rr[0].min(),rr[-1].min(),rr[:,0].min(),rr[:,-1].min())<7:
        return dict(status="BLOCKED_WCS_SUPPORT")
    use=(rr<4)|((rr>=5)&(rr<7))
    m=valid[sl]
    if not m[use].all():return dict(status="BLOCKED_MASK",center_xy=[x,y],
                                    invalid_pixels=int((use&~m).sum()))
    v=image[sl].astype(float)
    sky=v[(rr>=5)&(rr<7)]
    if len(sky)<30:return dict(status="BLOCKED_SKY")
    bg=float(np.median(sky));a=v-bg
    core=rr<2;signal=np.maximum(a[core],0.)
    if signal.sum()<=0:return dict(status="BLOCKED_CORE")
    shift=[float(np.dot(signal,e[core])/signal.sum()),float(np.dot(signal,n[core])/signal.sum())]
    flux={str(r):float(a[rr<r].sum()*factor) for r in RADII}
    return dict(status="DIAGNOSTIC",center_xy=[x,y],centroid_offset_arcsec=shift,
        centroid_screen=bool(np.hypot(*shift)<=.5),sky_raw=stats(sky),
        aperture_pixels={str(r):int((rr<r).sum()) for r in RADII},flux_nMgy=flux,
        positive_flux=all(v>0 for v in flux.values()))

def cohort(catalog):
    result=[]
    ra=np.array([v["ra_deg"] for v in catalog]);dec=np.array([v["dec_deg"] for v in catalog])
    e,n=offset(ra,dec,TARGET);rad=np.hypot(e,n)
    for i,v in enumerate(catalog):
        if not (v["brick_primary"] and v["ref_cat"]=="G3" and v["type"]=="PSF"
                and v["ref_id"]>0 and not v["gaia_duplicated_source"] and 40<=rad[i]<=400):
            continue
        g=v["gaia_g_mag"];fl=v["flux"];iv=v["flux_ivar"]
        if g is None or fl is None or iv is None or not (16<=g<=20 and fl>0 and iv>0 and fl*np.sqrt(iv)>=20):continue
        # Reject nearby catalogue entries including extended-source wings by a
        # conservative geometric rule. Same Gaia ID duplicates are not neighbors.
        ds=np.hypot((ra-ra[i])*np.cos(np.deg2rad(dec[i]))*3600.,(dec-dec[i])*3600.)
        neighbor=np.array([q["ref_id"]!=v["ref_id"] for q in catalog])
        size=np.array([max(0.,float(q["shape_r_arcsec"] or 0.)) for q in catalog])
        if np.any(neighbor&(ds<np.maximum(8.,3*size+4.))):continue
        result.append(dict(v,offset_arcsec=float(rad[i])))
    if len({v["ref_id"] for v in result})!=len(result):raise ValueError("Duplicate selected primary Gaia IDs")
    return result

def summarize(left,right):
    out=[]
    for k in sorted(left.keys()&right.keys()):
        a,b=left[k],right[k]
        if not all(v["status"]=="DIAGNOSTIC" and v["centroid_screen"] and v["positive_flux"] for v in (a,b)):continue
        dm={str(r):float(-2.5*np.log10(a["flux_nMgy"][str(r)]/b["flux_nMgy"][str(r)])) for r in RADII}
        out.append(dict(gaia_id=k,delta_mag=dm))
    return dict(n=len(out),status="CONDITIONAL_DIAGNOSTIC" if len(out)>=8 else "BLOCKED_SMALL_COHORT",
        rows=out,delta_mag_stats={str(r):stats(np.array([v["delta_mag"][str(r)] for v in out])) for r in RADII})

def self_test():
    a=dict(status="DIAGNOSTIC",centroid_screen=True,positive_flux=True,flux_nMgy={str(r):10. for r in RADII})
    b=dict(a,flux_nMgy={str(r):20. for r in RADII})
    t=summarize({"1":a},{"1":b})
    assert t["n"]==1 and t["status"]=="BLOCKED_SMALL_COHORT"
    np.testing.assert_allclose(t["rows"][0]["delta_mag"]["4.0"],2.5*np.log10(2.))

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--download-report",type=Path,required=True)
    p.add_argument("--lineage-report",type=Path,required=True)
    p.add_argument("--ccd-report",type=Path,required=True)
    p.add_argument("--scene-report",type=Path,required=True)
    p.add_argument("--detector-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True);repo=Path(__file__).resolve().parent.parent
    def git(*args):return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_ccd_multiexposure.py")!="eaff36b2ef446d03453b4496c24f03ee5371976f":
        raise ValueError("Frozen CCD reader differs")
    self_test()
    prior=frozen(a.download_report,DOWNLOAD_SHA);lineage=frozen(a.lineage_report,LINEAGE_SHA);ccd=frozen(a.ccd_report,CCD_SHA)
    if digest(a.scene_report)!=SCENE_SHA or digest(a.detector_report)!=DETECTOR_SHA:raise ValueError("Frozen ZIP differs")
    with zipfile.ZipFile(a.scene_report) as z:
        if z.testzip() is not None:raise ValueError("Scene CRC failure")
        scene=json.loads(z.read("scene-sky-report.json"))
    with zipfile.ZipFile(a.detector_report) as z:
        if z.testzip() is not None:raise ValueError("Detector CRC failure")
        detector=json.loads(z.read("ccd-detector.json"))
        import hashlib
        if hashlib.sha256(z.read("detector-evidence.npz")).hexdigest()!=detector["npz_sha256"]:raise ValueError("Detector NPZ differs")
    if (detector["science_adopted"] or detector["quarantine_science_used"] or not detector["originals_unchanged"]
        or detector["parent_sha256"]!=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,
                    scene=SCENE_SHA,spatial=SPATIAL_SHA,multiexposure=MULTI_SHA)):
        raise ValueError("Detector lineage differs")
    inputs={v["relative_path"]:v["sha256"] for v in prior["results"]}
    if len(inputs)!=22 or not prior["complete"]:raise ValueError("Original census differs")
    inputs.update({v["relative_path"]:v["sha256"] for v in lineage["samples"].values()})
    for v in ccd["results"]:
        q=v if v["status"]=="ARCHIVE_BYTES_VERIFIED" else v["transfer"]["quarantine"]
        inputs[q["relative_path"]]=q["sha256"]
    if len(inputs)!=38:raise ValueError("Input census differs")
    def verify():
        for rel,h in inputs.items():
            if digest(root/rel)!=h:raise ValueError("Input differs "+rel)
    verify()
    catalog=[]
    for brick in BRICKS:
        f=load_native_legacy_quartet(root,release="dr11",region="north",brick=brick,band="z")
        m=read_native_tractor_gaia(root,release="dr11",region="north",brick=brick,frame=f,include_nonprimary=True)
        catalog.extend(dict(v,source_brick=brick) for v in m.rows)
        del f,m
    stars=cohort(catalog)
    print("Fixed catalogue cohort",len(stars),flush=True)
    values={"coadd":{}};support={}
    for brick in BRICKS:
        f=load_native_legacy_quartet(root,release="dr11",region="north",brick=brick,band="z")
        for star in stars:
            if star["source_brick"]==brick:
                values["coadd"][str(star["ref_id"])]=star_measure(f.image_nMgy,f.valid,f.wcs,star,1.,0)
        del f
    rows={str(v["expnum"]):v for v in lineage["samples"]["dr11/1508p682"]["rows"] if v["filter"]=="z" and str(v["expnum"]) in EXP_IDS}
    cat=scene["bands"]["z"]["near_or_large_sources"]
    ra=np.array([v["ra_deg"] for v in cat]);dec=np.array([v["dec_deg"] for v in cat])
    sizes=np.array([max(0.,float(v["shape_r_arcsec"] or 0.)) for v in cat])
    for exp in EXP_IDS:
        row=rows[exp]
        roles=("ooi","oow","ood") if exp=="77275" else ("ooi","oow")
        items={v["role"]:v for v in ccd["results"] if v["expnum"]==exp and v["role"] in roles}
        arrays={};headers={}
        for role in roles:
            item=items[role]
            if item["status"]!="ARCHIVE_BYTES_VERIFIED":raise ValueError("Unverified product")
            arrays[role],headers[role],_=read_product(root/item["relative_path"],row,item)
        im,wt=arrays["ooi"],arrays["oow"];w=WCS(headers["ooi"]).celestial
        for role in roles[1:]:
            if compare_wcs(w,headers[role],im.shape)["status"]!="MATCH":raise ValueError("Auxiliary WCS differs")
        good=np.isfinite(im)&np.isfinite(wt)&(wt>0)
        if exp=="77275":good&=arrays["ood"]==0
        factor=10**((22.5-float(row["ccdzpt"]))/2.5)
        values[exp]={str(v["ref_id"]):star_measure(im,good,w,v,factor,128) for v in stars}
        window,center,area,e,n,rr=sky_geometry(w,im.shape)
        x0,y0,x1,y1=window;sl=np.s_[y0:y1,x0:x1]
        yy,xx=np.mgrid[y0:y1,x0:x1];ny,nx=im.shape
        edge=np.minimum(np.minimum(xx,nx-1-xx),np.minimum(yy,ny-1-yy))
        cx,cy=w.all_world2pix(ra,dec,0)
        pos=np.column_stack((cx-x0,cy-y0))
        veto=circle_union(rr.shape,pos,np.maximum(9.,3*sizes)/np.sqrt(area))
        support[exp]={}
        for guard in (0,64,128):
            for inner in (120,150):
                m=good[sl]&~veto&(edge>=guard)&(rr>=inner)&(rr<=OUTER)
                t=tile_summary(im[sl],m,e,n,(x0,y0))
                support[exp][str(guard)+":"+str(inner)]=dict(t,safe_pixels=int(m.sum()))
        print(exp,"stars",sum(v["status"]=="DIAGNOSTIC" for v in values[exp].values()),flush=True)
        del arrays,headers,im,wt,good
    comparisons={}
    import itertools
    for i,j in itertools.combinations(values,2):comparisons[i+"__"+j]=summarize(values[i],values[j])
    verify()
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=commit,git_dirty=False,
        originals_unchanged=True,quarantine_used=False,calibration_adopted=False,uncertainty_calibrated=False,
        parent_sha256=dict(ccd=CCD_SHA,lineage=LINEAGE_SHA,download=DOWNLOAD_SHA,scene=SCENE_SHA,detector=DETECTOR_SHA),
        policy="Same catalogued sky center, native pixel-center apertures 2/3/4 arcsec, local median sky 5–7 arcsec. Full valid sampled aperture and sky, no area completion, recentering or PSF matching. Fixed centroid screen <=0.5 arcsec; CCD edge guard 128 pixels plus 40-pixel stamp. 77275 strict DQ=0, others weight-only. Coadd-derived Gaia cohort is not independent absolute photometry. No quarantined DQ pixels.",
        catalog_count=len(catalog),cohort=stars,measurements=values,comparisons=comparisons,
        native_sky_support=support,synthetic_self_test_pass=True)
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-ccd-star-scale-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:json.dump(clean(out),f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
