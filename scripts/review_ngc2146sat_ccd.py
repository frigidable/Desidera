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
    args=p.parse_args()
    if args.calibrations_only and not args.fetch_calibrations:
        p.error("--calibrations-only requires --fetch-calibrations")
    if args.output.exists() or not args.output.parent.is_dir():
        p.error("Use a new output in an existing directory")
    raw=args.acquisition.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=ACQ_SHA:
        raise ValueError("Acquisition reference digest mismatch")
    acq=json.loads(raw)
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
