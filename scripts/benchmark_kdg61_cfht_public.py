"""DB01 public MegaPipe cutout retrieval and native QA.

No CCD downloads, reprocessing, sky subtraction, resampling or photometric fit.
Weight maps are relative weights, NOT calibrated inverse variances.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import subprocess
from urllib.parse import urlparse, unquote
import numpy as np
import requests
from astropy.coordinates import SkyCoord
from astropy import units as u
from astropy.io import fits
from astropy.table import Table
from astropy.wcs import WCS
from astropy.wcs.utils import proj_plane_pixel_scales
from astroquery.cadc import Cadc

TARGET=SkyCoord(149.261250,68.591667,unit="deg")
BASE="https://ws.cadc-ccda.hia-iha.nrc-cnrc.gc.ca/caom2ops/sync"
RADIUS=.20
LIMIT=400*1024**2
PRODUCT="G006.149.683+68.863"


def sha(path):
    h=hashlib.sha256()
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024**2),b""):
            h.update(chunk)
    return h.hexdigest()


def artifact(url,product,kind):
    parsed=urlparse(url)
    name=unquote(parsed.path).rsplit("/",1)[-1]
    expected=product+(".weight" if kind=="weight" else "")+".fits"
    if name not in (expected,expected+".fz",expected+".gz"):
        return None
    if parsed.scheme!="https" or not parsed.hostname:
        return None
    # CADC direct-data URL must explicitly identify the archive.
    segments=unquote(parsed.path).split("/")
    archives=[v.removeprefix("cadc:") for v in segments[:-1]
              if v in ("CFHTMEGAPIPE","CFHTSG","cadc:CFHTMEGAPIPE","cadc:CFHTSG")]
    if len(archives)!=1:
        return None
    return "cadc:"+archives[0]+"/"+name


def inspect(path):
    with fits.open(path,memmap=False) as hdus:
        candidates=[]
        for i,hdu in enumerate(hdus):
            h=hdu.header
            if h.get("NAXIS")!=2 or min(h.get("NAXIS1",0),h.get("NAXIS2",0))<2:
                continue
            w=WCS(h).celestial
            if w.has_celestial:
                candidates.append((i,hdu,w))
        if len(candidates)!=1:
            raise ValueError("Expected exactly one celestial image HDU")
        i,hdu,w=candidates[0]
        # Check dimensions before decompressing pixels.
        if max(hdu.header["NAXIS1"],hdu.header["NAXIS2"])>8500:
            raise ValueError("Unexpected full mosaic or oversized cutout")
        arr=np.asarray(hdu.data)
        ny,nx=arr.shape
        x,y=map(float,w.world_to_pixel(TARGET))
        if not (0<=x<nx and 0<=y<ny):
            raise ValueError("Target outside cutout")
        scale=np.asarray(proj_plane_pixel_scales(w))*3600
        if not np.all(np.isfinite(scale)) or np.any((scale<.15)|(scale>.23)):
            raise ValueError("Unexpected MegaCam pixel scale")
        finite=np.isfinite(arr)
        # Native circular coverage at fixed radii, chunked to bound RAM.
        radii=np.array([110.,140.,318.,650.])
        geometric=np.zeros(4,np.int64);good=np.zeros(4,np.int64);positive=np.zeros(4,np.int64)
        for start in range(0,ny,128):
            yy,xx=np.mgrid[start:min(start+128,ny),0:nx]
            sep=TARGET.separation(w.pixel_to_world(xx,yy)).arcsec
            for j,r in enumerate(radii):
                sel=sep<=r
                geometric[j]+=sel.sum()
                good[j]+=(sel&finite[start:start+len(yy)]).sum()
                positive[j]+=(sel&finite[start:start+len(yy)]&(arr[start:start+len(yy)]>0)).sum()
        header={key:str(hdu.header[key]) for key in ("BUNIT","FILTER","PHOTZP","MAGZERO","MAGZP","ZP","EXPTIME","SEEING","FWHM","ORIGIN","OBJECT","DATE-OBS") if key in hdu.header}
        result=dict(hdu=i,shape=[ny,nx],target_xy=[x,y],pixel_scale_arcsec=scale.tolist(),
            finite_fraction=float(finite.mean()),header_keywords=header,
            header=hdu.header.tostring(sep="\n",padding=False),
            circle_coverage=[dict(radius_arcsec=float(r),native_pixels=int(n),finite_pixels=int(k),positive_pixels=int(p),
                approximate_geometric_fraction=float(n/(np.pi*r*r/abs(np.linalg.det(w.pixel_scale_matrix)*3600**2))))
                for r,n,k,p in zip(radii,geometric,good,positive)])
        return result


def download(url,path,params=None):
    if path.exists():
        return dict(state="REUSED_LOCAL_UNVERIFIED",filename=path.name,bytes=path.stat().st_size,
                    sha256=sha(path),inspection=inspect(path),requested_url=url,params=params)
    tmp=path.with_suffix(".partial")
    if tmp.exists():
        raise FileExistsError("Stale partial: "+str(tmp))
    size=0
    try:
        with requests.get(url,params=params,stream=True,timeout=(30,180)) as res:
            res.raise_for_status()
            actual=res.url
            with tmp.open("xb") as f:
                for chunk in res.iter_content(2**20):
                    size+=len(chunk)
                    if size>LIMIT:
                        raise ValueError("400 MiB transfer limit")
                    f.write(chunk)
        info=inspect(tmp)
        digest=sha(tmp)
        tmp.rename(path)
        return dict(state="DOWNLOADED",filename=path.name,bytes=size,sha256=digest,
                    inspection=info,requested_url=url,params=params,resolved_url=actual)
    finally:
        tmp.unlink(missing_ok=True)


def align(image,weight):
    hi=fits.Header.fromstring(image["inspection"]["header"],sep="\n")
    hw=fits.Header.fromstring(weight["inspection"]["header"],sep="\n")
    wi,ww=WCS(hi).celestial,WCS(hw).celestial
    ny,nx=image["inspection"]["shape"]
    # A sampled registration check; not a full-grid proof.
    yy,xx=np.meshgrid(np.linspace(0,ny-1,17),np.linspace(0,nx-1,17),indexing="ij")
    x2,y2=ww.world_to_pixel(wi.pixel_to_world(xx,yy))
    delta=np.hypot(x2-xx,y2-yy)
    err=float(np.max(delta))
    same=image["inspection"]["shape"]==weight["inspection"]["shape"] and np.isfinite(err) and err<1e-4
    return dict(sampled_grid_max_error_pix=err if np.isfinite(err) else None,same_shape=image["inspection"]["shape"]==weight["inspection"]["shape"],
                status="SAMPLED_GRID_MATCH" if same else "BLOCKED_GRID_MISMATCH")


def self_test():
    from urllib.parse import quote
    for band in ("G","I"):
        product=PRODUCT+"."+band
        for kind,suffix in (("image",".fits"),("weight",".weight.fits.fz")):
            name=product+suffix
            for archive in ("cadc:CFHTSG","CFHTSG","cadc%3ACFHTSG"):
                url="https://cadc-west-01.canfar.net/raven/files/"+archive+"/"+name
                assert artifact(url,product,kind)=="cadc:CFHTSG/"+name
                assert artifact(url.replace("+","%2B"),product,kind)=="cadc:CFHTSG/"+name
            assert artifact("https://cadc-west-01.canfar.net/raven/files/cadc:CFHTSG/"+product+".cat",product,kind) is None
            prepared=requests.Request("GET",BASE,params={"id":"cadc:CFHTSG/"+name,"CIRCLE":"149.261250 68.591667 0.2"}).prepare()
            from urllib.parse import parse_qs
            assert parse_qs(urlparse(prepared.url).query)["id"]==["cadc:CFHTSG/"+name]
    print("SELF_TEST_PASS: archive identifiers, literal plus sign and product types",flush=True)


def main():
    self_test()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--download",action="store_true",help="Explicit authorization of public cutout transfers")
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    meta=root/"benchmark-CFHTMEGAPIPE-discovery.ecsv"
    table=Table.read(meta,format="ascii.ecsv")
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    cadc=Cadc()
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=git("rev-parse","HEAD"),
        git_dirty=False,metadata_sha256=sha(meta),target=[149.261250,68.591667],radius_deg=RADIUS,
        scope="Public MegaPipe existing calibrated stacks and relative weight maps only; no individual exposures.",
        photometric_convention="CADC documents AB zeropoint 30 for MegaPipe; verify actual headers before use.",
        weight_convention="Relative inverse-variance weights, not absolute calibrated IVAR.",
        bands={})
    for band in ("g","i"):
        product=PRODUCT+"."+band.upper()
        rec=out["bands"][band]=dict(productID=product,products={})
        try:
            row=table[table["productID"]==product]
            if len(row)!=1: raise ValueError("Expected one discovery row")
            rec["publisherID"]=str(row["publisherID"][0])
            urls=list(map(str,cadc.get_data_urls(row,include_auxiliaries=True)))
            rec["archive_urls"]=urls
            for kind in ("image","weight"):
                item=rec["products"][kind]={}
                try:
                    ids=sorted({v for url in urls if (v:=artifact(url,product,kind)) is not None})
                    item["matched_artifact_ids"]=ids
                    if len(ids)!=1:
                        raise ValueError("No unique matching public artifact in DataLink")
                    params={"id":ids[0],"CIRCLE":f"149.261250 68.591667 {RADIUS}"}
                    item.update(requested_url=BASE,params=params,state="DISCOVERED")
                    if a.download:
                        path=root/f"benchmark-CFHT-G006-{band}-{kind}-cutout.fits"
                        item.update(download(BASE,path,params))
                except Exception as exc:
                    item.update(state="BLOCKED",error=repr(exc))
                print(band,kind,item["state"],flush=True)
            if all("inspection" in rec["products"][k] for k in ("image","weight")):
                rec["registration"]=align(rec["products"]["image"],rec["products"]["weight"])
        except Exception as exc:
            rec["error"]=repr(exc)
            print(band,"BLOCKED",exc,flush=True)
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-CFHT-public-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:
        json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
