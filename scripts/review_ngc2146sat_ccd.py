"""Inspect verified native r CCD and probe exact calibration filename candidates.

No sky-model reconstruction, SBF measurement, or science adoption.
All CCD data are read-only. Calibration download is explicit.
"""
from __future__ import annotations
import argparse
import hashlib
import io
import json
from pathlib import Path

import numpy as np

from collect_ngc2146sat_ccd import ANCHOR, NAMES, digest

ACQ_SHA = "21793b4678a3418aff5cd166c340b8650b6d98e234342d8d0bd767cd4ede1948"
ROOT = "https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr11/calib/"
EXP = "77870035"
STAR = (96.05949864054752, 77.95275035652402)


def quantiles(x):
    x = np.asarray(x)
    x = x[np.isfinite(x)]
    return dict(n=int(x.size), q=np.percentile(x,[0,1,16,50,84,99,100]).tolist()
                if x.size else [])


def codes(dq):
    a,b=np.unique(dq,return_counts=True)
    return {str(int(x)):int(y) for x,y in zip(a,b)}


def cal_candidates(kind):
    suffix = {"psfex":"psfex","sky":"splinesky"}[kind]
    return [ROOT+kind+"/90prime/CP/V2.3/CP20170202/"
            +"ksb_170203_024901_ooi_r_ls9-"+suffix+".fits"]


def inspect_calibration(raw):
    from astropy.io import fits
    tables=[]
    with fits.open(io.BytesIO(raw),memmap=False) as h:
        h.verify("exception")
        for i,ext in enumerate(h):
            if not isinstance(ext,fits.BinTableHDU):
                continue
            t=ext.data
            names={k.lower():k for k in t.names}
            entry={"hdu":i,"columns":list(t.names),"rows":len(t),"matches":[]}
            if "expnum" in names and "ccdname" in names:
                c=np.char.upper(np.char.strip(t[names["ccdname"]].astype(str)))
                selected=np.flatnonzero((t[names["expnum"]]==int(EXP))&(c=="CCD3"))
                for j in selected:
                    meta={}
                    for k in ("expnum","ccdname","version","legpipev","plver","plprocid","procdate","sig1","psf_fwhm"):
                        if k in names:
                            v=t[names[k]][j]
                            if np.ndim(v)==0:
                                meta[k]=str(v).strip()
                    # Report the actual table schema and selected row payload
                    # summaries without assuming a PSFEx/SplineSky layout.
                    scalars={}
                    arrays={}
                    for name in t.names:
                        v=np.asarray(t[name][j])
                        if v.ndim==0:
                            scalars[name]=str(v.item()).strip()
                        else:
                            summary={"shape":list(v.shape),"dtype":str(v.dtype)}
                            if v.dtype.kind in "iuf":
                                finite=np.isfinite(v)
                                summary["finite_count"]=int(finite.sum())
                                if finite.any():
                                    summary.update(min=float(v[finite].min()),
                                                   max=float(v[finite].max()))
                            arrays[name]=summary
                    meta.update(row_index=int(j),scalar_columns=scalars,
                                array_columns=arrays)
                    entry["matches"].append(meta)
            tables.append(entry)
    return tables


def probe_calibrations(root, acquire):
    import requests
    out={}
    for kind in ("psfex","sky"):
        entry=out[kind]={"attempts":[],"status":"NOT_VERIFIED"}
        valid={}
        for url in cal_candidates(kind):
            a={"url":url}
            entry["attempts"].append(a)
            try:
                with requests.get(url,stream=True,timeout=(15,45)) as resp:
                    a.update(http_status=resp.status_code,response_url=resp.url,
                             content_type=resp.headers.get("Content-Type"))
                    if not resp.ok:
                        continue
                    if not acquire:
                        a["status"]="HTTP_ONLY_NOT_FILE_VERIFIED"
                        continue
                    buf=bytearray()
                    for chunk in resp.iter_content(1024*1024):
                        buf.extend(chunk)
                        if len(buf)>64*1024**2:
                            raise ValueError("Calibration response exceeds 64 MiB")
                    raw=bytes(buf)
                tables=inspect_calibration(raw)
                sha=hashlib.sha256(raw).hexdigest()
                n=sum(len(t["matches"]) for t in tables)
                a.update(bytes=len(raw),sha256=sha,tables=tables,matching_rows=n)
                if n==1:
                    valid[sha]=raw
            except Exception as exc:
                a.update(status="ERROR",error=str(exc)[:1500])
        if len(valid)==1:
            sha,raw=next(iter(valid.items()))
            path=root/f"90prime-{EXP}-{kind}.fits"
            try:
                if path.exists():
                    if digest(path)!=sha:
                        raise ValueError("Existing calibration differs; left intact")
                else:
                    with path.open("xb") as f:
                        f.write(raw)
                entry.update(status="CCD_ROW_FOUND_VERSION_REVIEW_REQUIRED",
                             path=str(path),sha256=sha,bytes=len(raw))
            except Exception as exc:
                entry.update(status="ERROR",error=str(exc))
        elif len(valid)>1:
            entry["status"]="AMBIGUOUS_CALIBRATIONS"
    return out


def tile_diagnostics(im, w, dq, center_xy, star_xy, scale, size=128):
    """Fixed disjoint tile inventory. No source catalogue mask or clean-sky claim."""
    ny,nx=im.shape
    rows=[]
    yy,xx=np.indices((size,size))
    design=np.stack([np.ones(size*size),xx.ravel()/size,yy.ravel()/size],axis=1)
    for y in range(64,ny-size-63,size):
        for x in range(64,nx-size-63,size):
            cx,cy=x+(size-1)/2,y+(size-1)/2
            margin=np.sqrt(2)*size/2*scale
            if (np.hypot(cx-center_xy[0],cy-center_xy[1])*scale<90+margin or
                np.hypot(cx-star_xy[0],cy-star_xy[1])*scale<130+margin):
                continue
            sl=np.s_[y:y+size,x:x+size]
            v=im[sl].astype(float)
            iv=w[sl].astype(float)
            if not (np.all(dq[sl]==0) and np.isfinite(v).all()
                    and np.isfinite(iv).all() and np.all(iv>0)):
                continue
            plane=(design@np.linalg.lstsq(design,v.ravel(),rcond=None)[0]).reshape(v.shape)
            z=(v-plane)*np.sqrt(iv)
            med=np.median(z)
            mad=1.4826*np.median(np.abs(z-med))
            # Report rather than select on positive tails; stars can dominate.
            centered=z-z.mean()
            p=np.abs(np.fft.fft2(centered))**2/z.size
            fy,fx=np.meshgrid(np.fft.fftfreq(size),np.fft.fftfreq(size),indexing="ij")
            k=np.hypot(fx,fy)
            low=(k>=.04)&(k<.20)
            high=(k>=.30)&(k<.45)
            rows.append({"origin_xy":[x,y],"normalized_mad":float(mad),
                         "normalized_std":float(z.std()),
                         "positive_gt5_fraction":float(np.mean(z-med>5)),
                         "lag1_x":float(np.mean(centered[:,1:]*centered[:,:-1])),
                         "lag1_y":float(np.mean(centered[1:,:]*centered[:-1,:])),
                         "power_low":float(p[low].mean()),"power_high":float(p[high].mean())})
    return rows


CAL_SHA = "0f9189bb2e42485d91aa5020b14cfa698569615553a00a997817ee0def168138"


def evaluate_psfex(row,x,y):
    """Tractor PsfExModel.at convention, without subpixel stamp shifting."""
    if (int(row["poldeg1"])!=2 or float(row["psf_samp"])!=1 or
        int(row["polngrp"])!=1 or int(row["polnaxis"])!=2 or
        int(row["polgrp1"])!=1 or int(row["polgrp2"])!=1 or
        str(row["polname1"]).strip()!="X_IMAGE" or
        str(row["polname2"]).strip()!="Y_IMAGE"):
        raise ValueError("Unsupported PSFEx schema")
    b=np.asarray(row["psf_mask"],float)
    if b.shape!=(6,31,31) or not np.isfinite(b).all():
        raise ValueError("Unexpected PSFEx bases")
    dx=(x-float(row["polzero1"]))/float(row["polscal1"])
    dy=(y-float(row["polzero2"]))/float(row["polscal2"])
    return np.einsum("i,ijk->jk",[1,dx,dx*dx,dy,dx*dy,dy*dy],b)


def evaluate_splinesky(row,x,y):
    from scipy.interpolate import RectBivariateSpline
    gx=np.asarray(row["xgrid"],float); gy=np.asarray(row["ygrid"],float)
    v=np.asarray(row["gridvals"],float)
    order=int(row["order"])
    if (v.shape!=(len(gy),len(gx)) or not np.isfinite(v).all() or
        not np.all(np.diff(gx)>0) or not np.all(np.diff(gy)>0) or order!=3):
        raise ValueError("Unexpected SplineSky grid")
    spl=RectBivariateSpline(gx,gy,v.T,kx=order,ky=order)
    np.testing.assert_allclose(spl(gx,gy).T,v,atol=1e-10,rtol=0)
    xx=np.asarray(x)+int(row["x0"]); yy=np.asarray(y)+int(row["y0"])
    if xx.min()<gx[0] or xx.max()>gx[-1] or yy.min()<gy[0] or yy.max()>gy[-1]:
        raise ValueError("SplineSky extrapolation forbidden")
    return spl(xx,yy).T


def kernel_metrics(k):
    total=float(k.sum())
    if not np.isfinite(k).all() or total<=0:
        raise ValueError("Invalid evaluated PSF")
    v=k/total
    iy,ix=np.unravel_index(np.argmax(v),v.shape)
    def fwhm(a,i):
        half=a[i]/2
        l=i; r=i
        while l>0 and a[l]>=half: l-=1
        while r<len(a)-1 and a[r]>=half: r+=1
        if a[l]>=half or a[r]>=half or l==i or r==i:
            return None
        left=l+(half-a[l])/(a[l+1]-a[l])
        right=r-1+(half-a[r-1])/(a[r]-a[r-1])
        return float(right-left)
    y,x=np.indices(v.shape)
    rad=np.hypot(x-ix,y-iy)
    return dict(raw_sum=total,peak_xy=[int(ix),int(iy)],
        negative_absolute_fraction=float(-v[v<0].sum()/np.abs(v).sum()),
        axial_fwhm_pixels=[fwhm(v[iy,:],ix),fwhm(v[:,ix],iy)],
        finite_stamp_signed_growth={str(r):float(v[rad<=r].sum()) for r in (2,4,6,8,12,15)},
        normalized_signed_kernel=v.tolist())


def evaluate_calibrations(args,acq):
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    raw=args.evaluate_calibrations.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=CAL_SHA:
        raise ValueError("Calibration acquisition digest mismatch")
    cal=json.loads(raw)
    if cal["acquisition_sha256"]!=ACQ_SHA or cal["ccd"]!=acq["ccd"]:
        raise ValueError("Calibration acquisition lineage mismatch")
    arrays={}
    for kind,name in NAMES.items():
        path=args.data_root/name
        ref=acq["products"][kind]
        if digest(path)!=ref["inspection"]["sha256"] or digest(path,"md5")!=ref["md5"]:
            raise ValueError("CCD input changed: "+kind)
        with fits.open(path,memmap=False) as h:
            arrays[kind]=h[3].data.copy()
            if kind=="ooi":
                wcs=WCS(h[3].header).celestial
                imgdsum=str(h[3].header["DATASUM"]).strip()
    rows={}
    for kind,key in (("psfex","psfver"),("sky","skyver")):
        path=args.data_root/f"90prime-{EXP}-{kind}.fits"
        ref=cal["calibrations"][kind]
        if digest(path)!=ref["sha256"]:
            raise ValueError("Calibration bytes changed: "+kind)
        with fits.open(path,memmap=False) as h:
            t=h[1].data
            idx=np.flatnonzero((t["expnum"]==int(EXP))&
                (np.char.upper(np.char.strip(t["ccdname"].astype(str)))=="CCD3"))
            if len(idx)!=1:
                raise ValueError("Expected unique calibration CCD row")
            row=t[int(idx[0])]
            expected={"legpipev":acq["ccd"][key],"plver":acq["ccd"]["plver"],
                      "plprocid":acq["ccd"]["plprocid"],"procdate":acq["ccd"]["procdate"],
                      "imgdsum":imgdsum}
            for k,v in expected.items():
                if str(row[k]).strip()!=str(v).strip():
                    raise ValueError("Calibration provenance mismatch: "+kind+"/"+k)
            rows[kind]={k:np.array(row[k],copy=True) if np.ndim(row[k]) else row[k]
                        for k in t.names}
    im,iv,dq=(arrays[k] for k in ("ooi","oow","ood"))
    valid=np.isfinite(im)&np.isfinite(iv)&(iv>0)&(dq==0)
    center=tuple(map(float,wcs.world_to_pixel(SkyCoord(*ANCHOR,unit="deg"))))
    star=tuple(map(float,wcs.world_to_pixel(SkyCoord(*STAR,unit="deg"))))
    scale=float(3600*np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))))
    zpscale=10**(.4*(float(acq["ccd"]["ccdzpt"])-22.5))
    psfs={}
    positions={"target":center,"bright_star":star,"detector_center":(2015.5,2047.5)}
    for dx in (-100,0,100):
        for dy in (-100,0,100):
            positions[f"target_offset_{dx}_{dy}"]=(center[0]+dx,center[1]+dy)
    for name,(x,y) in positions.items():
        k=evaluate_psfex(rows["psfex"],x,y)
        shifted=evaluate_psfex(rows["psfex"],x+1,y+1)
        metrics=kernel_metrics(k)
        metrics.update(xy=[x,y],one_pixel_coordinate_sensitivity_l1=float(
            np.abs(k/k.sum()-shifted/shifted.sum()).sum()))
        psfs[name]=metrics
    sky=evaluate_splinesky(rows["sky"],np.arange(im.shape[1]),np.arange(im.shape[0]))
    residual=im.astype(float)-sky
    sky_stats=quantiles(sky[valid])
    residual_stats=quantiles(residual[valid])
    cx,cy=center
    x0,x1=int(cx)-160,int(cx)+161
    y0,y1=int(cy)-160,int(cy)+161
    sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    rho=SkyCoord(*ANCHOR,unit="deg").separation(wcs.pixel_to_world(xx,yy)).arcsec
    aperture={}
    for rad in (5,10,15,20,25,30,50):
        m=(rho<=rad)&valid[sl]
        aperture[str(rad)]={"pixels":int(m.sum()),
            "sky_adu_per_second":quantiles(sky[sl][m]),
            "residual_nMgy":quantiles(residual[sl][m]/zpscale),
            "unmasked_residual_sum_nMgy":float(residual[sl][m].sum()/zpscale)}
    print("Evaluating same fixed detector tile inventory after archive sky subtraction",flush=True)
    tiles=tile_diagnostics(residual,iv,dq,center,star,scale)
    return dict(schema="desidera.ngc2146sat-ccd-calibration-evaluation/1",
        status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        distance_measured=False,covariance_calibrated=False,
        calibration_acquisition_sha256=CAL_SHA,original_ccd_hashes_match=True,
        calibration_metadata_match=True,psf_empirically_validated=False,
        sky_target_preservation_validated=False,nominal_cp_wcs_only=True,
        nominal_scale_arcsec=scale,zpscale=zpscale,
        psf_coordinate_convention="Tractor PsfExModel.at, unshifted signed basis stamps",
        psf_models=psfs,sky_grid_adu_per_second=rows["sky"]["gridvals"].tolist(),
        sky_xgrid=rows["sky"]["xgrid"].tolist(),sky_ygrid=rows["sky"]["ygrid"].tolist(),
        sky_adu_per_second=sky_stats,residual_adu_per_second=residual_stats,
        circular_aperture_diagnostics=aperture,
        tile_inventory={"count":len(tiles),"rows":tiles,
            "warning":"No source masks; local plane removal; not validated noise controls."},
        limitations=["No compact source or bright-star halo subtraction.",
          "Circular residual sums are NOT galaxy photometry.",
          "No sky pattern or additional legacypipe corrections evaluated.",
          "PSFEx finite signed stamp, no empirical wings or star validation."])


def main():
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--acquisition",required=True,type=Path)
    p.add_argument("--data-root",required=True,type=Path)
    p.add_argument("--output",required=True,type=Path)
    p.add_argument("--fetch-calibrations",action="store_true",
                   help="Probe and save only uniquely matching calibration table files")
    p.add_argument("--calibrations-only",action="store_true",
                   help="Verify original input hashes and fetch calibrations without recomputing CCD statistics")
    p.add_argument("--evaluate-calibrations",type=Path,
                   help="Evaluate verified local PSFEx and SplineSky, no science fit")
    args=p.parse_args()
    if args.evaluate_calibrations is not None and (args.fetch_calibrations or args.calibrations_only):
        p.error("Calibration evaluation is separate from acquisition")
    if args.calibrations_only and not args.fetch_calibrations:
        p.error("--calibrations-only requires --fetch-calibrations")
    if args.output.exists() or not args.output.parent.is_dir():
        p.error("Use a new output in an existing directory")
    raw=args.acquisition.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ACQ_SHA:
        raise ValueError("Acquisition reference digest mismatch")
    acq=json.loads(raw)
    if args.evaluate_calibrations is not None:
        out=evaluate_calibrations(args,acq)
        with args.output.open("x",encoding="utf-8") as f:
            json.dump(out,f,indent=2,ensure_ascii=False,allow_nan=False)
        print(args.output)
        return
    if args.calibrations_only:
        for kind,name in NAMES.items():
            path=args.data_root/name
            ref=acq["products"][kind]
            if digest(path)!=ref["inspection"]["sha256"] or digest(path,"md5")!=ref["md5"]:
                raise ValueError("CCD product digest mismatch: "+kind)
        out=dict(schema="desidera.ngc2146sat-ccd-calibration-acquisition/1",
                 status="REVIEW_REQUIRED",science_adopted=False,
                 distance_measured=False,covariance_calibrated=False,
                 acquisition_sha256=ACQ_SHA,ccd=acq["ccd"],
                 original_ccd_hashes_match=True,
                 calibration_versions_validated=False,
                 calibration_models_evaluated=False,
                 calibrations=probe_calibrations(args.data_root,True))
        with args.output.open("x",encoding="utf-8") as f:
            json.dump(out,f,indent=2,ensure_ascii=False,allow_nan=False)
        print(args.output)
        return
    arrays={}; headers={}; wcs_strings={}
    for kind,name in NAMES.items():
        path=args.data_root/name
        ref=acq["products"][kind]
        if digest(path)!=ref["inspection"]["sha256"] or digest(path,"md5")!=ref["md5"]:
            raise ValueError("CCD product digest mismatch: "+kind)
        with fits.open(path,memmap=False) as h:
            arrays[kind]=h[3].data.copy()
            if arrays[kind].shape!=(4096,4032):
                raise ValueError("Unexpected CCD shape")
            headers[kind]={"primary":h[0].header.tostring(sep="\n"),
                           "ccd3":h[3].header.tostring(sep="\n")}
            w=WCS(h[3].header).celestial
            wcs_strings[kind]=w.to_header(relax=True).tostring(sep="\n")
            if kind=="ooi":
                wcs=w
    if len(set(wcs_strings.values()))!=1:
        raise ValueError("CCD products differ in WCS")
    if wcs_strings["ooi"]!=acq["products"]["ooi"]["inspection"]["wcs_header"]:
        raise ValueError("WCS serialization changed")
    im,iv,dq=(arrays[k] for k in ("ooi","oow","ood"))
    if dq.dtype.kind not in "iu":
        raise ValueError("Noninteger DQ")
    valid=np.isfinite(im)&np.isfinite(iv)&(iv>0)&(dq==0)
    zp=float(acq["ccd"]["ccdzpt"])
    scale=float(3600*np.sqrt(abs(np.linalg.det(wcs.pixel_scale_matrix))))
    zpscale=10**(.4*(zp-22.5))
    center=wcs.world_to_pixel(SkyCoord(*ANCHOR,unit="deg"))
    star=wcs.world_to_pixel(SkyCoord(*STAR,unit="deg"))
    # Circular local apertures, using actual WCS, are coverage diagnostics only.
    cx,cy=map(float,center)
    pad=160
    x0,x1=int(cx)-pad,int(cx)+pad+1
    y0,y1=int(cy)-pad,int(cy)+pad+1
    if not (0<=x0<x1<=im.shape[1] and 0<=y0<y1<=im.shape[0]):
        raise ValueError("Local coverage window not contained")
    yy,xx=np.mgrid[y0:y1,x0:x1]
    rho=SkyCoord(*ANCHOR,unit="deg").separation(wcs.pixel_to_world(xx,yy)).arcsec
    sl=np.s_[y0:y1,x0:x1]
    apertures={}
    for radius in (5,10,15,20,25,30,50):
        m=rho<=radius
        good=m&valid[sl]
        apertures[str(radius)]={"pixels":int(m.sum()),"valid":int(good.sum()),
            "dq_codes":codes(dq[sl][m]),
            "formal_sigma_nMgy":quantiles(1/np.sqrt(iv[sl][good])/zpscale)}
    rows=tile_diagnostics(im,iv,dq,center,star,scale)
    out=dict(schema="desidera.ngc2146sat-native-ccd-review/1",
        status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        distance_measured=False,covariance_calibrated=False,
        acquisition_sha256=ACQ_SHA,headers=headers,
        nominal_cp_wcs_only=True,center_xy=list(map(float,center)),
        star_xy=list(map(float,star)),nominal_cd_scale_arcsec=scale,
        dq_policy="conservative raw code zero; not legacypipe DQ remapping",
        dq_codes=codes(dq),valid_pixels=int(valid.sum()),
        weight_on_nonzero_dq=quantiles(iv[dq!=0]),
        image_adu_per_second=quantiles(im[valid]),
        candidate_zpscale=zpscale,
        candidate_weight_sigma_nMgy=quantiles(1/np.sqrt(iv[valid])/zpscale),
        reference_sig1_nMgy=acq["ccd"]["sig1"],
        circular_coverage=apertures,
        tile_inventory={"tile_size":128,"count":len(rows),"rows":rows,
            "warning":"No catalogue source masks; plane projected CP pixels; not validated blank sky or SBF noise PSD."})
    if args.fetch_calibrations:
        out["calibrations"]=probe_calibrations(args.data_root,True)
    else:
        out["calibrations"]={"status":"NOT_REQUESTED",
                            "candidate_urls":{k:cal_candidates(k) for k in ("psfex","sky")}}
    with args.output.open("x",encoding="utf-8") as f:
        json.dump(out,f,indent=2,ensure_ascii=False,allow_nan=False)
    print(args.output)


if __name__=="__main__":
    main()
