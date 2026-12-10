"""T05d: offline replay of T05c and explicitly authorized ls9 FITS acquisition.

No new archive search, no replacement of existing files, no scientific adoption.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import json
import os
from pathlib import Path, PurePosixPath
import shutil
import subprocess
import tempfile
from urllib.request import Request, urlopen
from urllib.parse import urlsplit

from benchmark_bk5n_ccd_archive import parse_response, self_test, select, LINEAGE_SHA, FIELDS, API

RECEIPT_SHA="4c9cf6b4116ad51be53c045c319fcf7730c09d4538ca8a75b1490e55784e164b"
DOWNLOAD_SHA="ce551fbcfde3a3ad8008e9ec6c1f8b9f769151dd26c18cbf69c17a2e6898ebcc"
BASE="https://astroarchive.noirlab.edu/api/retrieve/"
GIB=1024**3
MAX_FILE=GIB
MAX_TRANSFER=8*GIB
RESERVE=GIB

def digest(path,algorithm="sha256"):
    h=hashlib.new(algorithm)
    with path.open("rb") as f:
        for chunk in iter(lambda:f.read(1024*1024),b""):
            h.update(chunk)
    return h.hexdigest()

def frozen(path,expected):
    raw=path.read_bytes()
    if hashlib.sha256(raw).hexdigest()!=expected:raise ValueError("Frozen receipt differs: "+str(path))
    return json.loads(raw)

def replay(q,fields,search,limit):
    raw=q["response_body_utf8"].encode("utf-8")
    spec=dict(outfields=fields,search=search)
    endpoint=API.replace("limit=100","limit="+str(limit))
    if (q["http_status"]!=200 or q["query"]!=spec or q["endpoint"]!=endpoint
        or q["response_bytes"]!=len(raw) or q["response_sha256"]!=hashlib.sha256(raw).hexdigest()):
        raise ValueError("Stored response provenance differs")
    v=json.loads(raw)
    if v[0]!=q["response_metadata"] or len(v)-1!=q["raw_record_count"]:
        raise ValueError("Stored response metadata differs")
    if v[0]["PARAMETERS"]["json_payload"]!=spec:
        raise ValueError("Archive echoed query differs")
    rows=parse_response(v,fields)
    if len(rows)>limit or (limit>1 and len(rows)==limit):raise ValueError("Truncated response")
    return rows

def manifest(receipt,candidates):
    if (receipt["parent_sha256"]!={"lineage":LINEAGE_SHA} or receipt["git_dirty"]
        or receipt["science_adopted"] or not receipt["metadata_only"]
        or receipt["candidates"]!=candidates):raise ValueError("Unexpected T05c lineage")
    if len(replay(receipt["control_query"],["md5sum"],[],1))!=1:
        raise ValueError("Control response differs")
    queries={(q["expnum"],q["field"]):q for q in receipt["queries"]}
    if len(queries)!=8 or len(receipt["queries"])!=8:raise ValueError("Query census differs")
    result=[]; counts={}; inventory=[]
    for c in candidates:
        rows={}
        for field in ("archive_filename","original_filename"):
            raw=replay(queries[c["expnum"],field],FIELDS,[[field,c["prefix"],"contains"]],100)
            counts[c["expnum"]+":"+field]=len(raw)
            for row in raw:
                if row["md5sum"] in rows and rows[row["md5sum"]]!=row:
                    raise ValueError("Conflicting archive records")
                rows[row["md5sum"]]=row
        inventory.extend(rows.values())
        for role in ("ooi","oow","ood"):
            name=c["prefix"]+"_"+role+"_zd_ls9.fits.fz"
            matches=[row for row in rows.values() if PurePosixPath(row["archive_filename"]).name==name]
            if len(matches)!=1:raise ValueError("Missing or nonunique ls9 product: "+name)
            row=matches[0]
            if (row["instrument"]!="mosaic3" or row["proc_type"]!="instcal"
                or PurePosixPath(row["original_filename"]).name!="mos3."+c["expnum"]+".fits"):
                raise ValueError("Unexpected archive identity")
            if role=="ooi" and name!=PurePosixPath(c["legacy_image_filename"]).name:
                raise ValueError("Legacy OOI filename mismatch")
            result.append(dict(**c,role=role,filename=name,archive_record=row,
                               expected_md5=row["md5sum"],url=BASE+row["md5sum"]+"/"))
    if (len(inventory)!=40 or len({v["md5sum"] for v in inventory})!=40
        or len(result)!=12 or len({v["expected_md5"] for v in result})!=12
        or len({v["filename"] for v in result})!=12):raise ValueError("Frozen inventory census differs")
    return result,counts,inventory

def publish_mismatch(tmp,path,root,actual_md5):
    """Preserve diagnostic bytes under an unmistakably noncanonical name."""
    q=path.with_name(path.name+".md5-mismatch-"+actual_md5+".quarantine")
    actual_sha=digest(tmp)
    if q.is_symlink():raise ValueError("Refuse symlink quarantine")
    if q.exists():
        if not q.is_file() or digest(q)!=actual_sha:
            raise ValueError("Existing quarantine differs; left unchanged")
    else:
        os.link(tmp,q)
    return dict(relative_path=q.relative_to(root).as_posix(),sha256=actual_sha,
                actual_md5=actual_md5,size_bytes=q.stat().st_size,
                scientifically_usable=False)

def inspect_mismatch(path,item):
    result={}
    with path.open("rb") as f:result["prefix_hex"]=f.read(80).hex()
    try:
        result["fits"]=inspect_fits(path,item)
    except Exception as exc:
        result["fits_error"]=dict(error=type(exc).__name__,message=str(exc))
    try:
        from astropy.io import fits
        with fits.open(path,mode="readonly",memmap=True,
                       disable_image_compression=True,lazy_load_hdus=False) as hdul:
            result["on_disk_hdu_checksums"]=[
                dict(hdu=i,checksum=int(h.verify_checksum()),datasum=int(h.verify_datasum()))
                for i,h in enumerate(hdul)]
            result["checksum_codes"]="0=invalid,1=valid,2=keyword absent; on-disk HDUs only"
    except Exception as exc:
        result["checksum_error"]=dict(error=type(exc).__name__,message=str(exc))
    return result

def acquire(item,path,root,used):
    if path.exists() or path.is_symlink():raise FileExistsError(str(path))
    allowance=min(MAX_FILE,MAX_TRANSFER-used[0])
    if allowance<=0:raise RuntimeError("Run transfer cap reached")
    req=Request(item["url"],headers={"User-Agent":"Desidera-BK5N-T05d/1.0","Accept-Encoding":"identity"})
    tmp=None
    try:
        with urlopen(req,timeout=90) as response:
            if urlsplit(response.geturl()).scheme!="https":raise ValueError("Unsafe redirect")
            if response.headers.get("Content-Type","").lower().startswith(("text/","application/json")):
                raise ValueError("Archive returned non-FITS content")
            length=response.headers.get("Content-Length")
            length=int(length) if length is not None else None
            if length is not None and not 0<length<=allowance:
                raise ValueError("File exceeds transfer cap or empty response")
            if shutil.disk_usage(root).free<RESERVE+(length if length is not None else allowance):
                raise RuntimeError("Insufficient disk space with 1 GiB reserve")
            total=0; h=hashlib.md5()
            with tempfile.NamedTemporaryFile(dir=path.parent,prefix=path.name+".",suffix=".partial",delete=False) as out:
                tmp=Path(out.name)
                while chunk:=response.read(1024*1024):
                    used[0]+=len(chunk);total+=len(chunk)
                    if total>allowance:raise RuntimeError("File/run transfer cap reached")
                    h.update(chunk);out.write(chunk)
            if total==0 or (length is not None and total!=length):
                raise ValueError("Incomplete transfer")
            actual=h.hexdigest()
            target=urlsplit(response.geturl())
            transfer=dict(http_status=response.status,
                final_host=target.hostname,final_path=target.path,
                content_type=response.headers.get("Content-Type"),
                content_encoding=response.headers.get("Content-Encoding"),
                content_length=length,bytes_received=total,actual_md5=actual,
                expected_md5=item["expected_md5"],md5_match=actual==item["expected_md5"].lower())
        if not transfer["md5_match"]:
            q=publish_mismatch(tmp,path,root,actual)
            q.update(inspect_mismatch(root/q["relative_path"],item))
            transfer["quarantine"]=q
            return transfer
        # Hard-link publication is atomic and refuses an existing destination.
        os.link(tmp,path)
        return transfer
    finally:
        if tmp is not None:tmp.unlink(missing_ok=True)

def inspect_fits(path,item):
    from astropy.io import fits
    with fits.open(path,mode="readonly",memmap=True,lazy_load_hdus=False) as hdul:
        hdul.verify("exception")
        i=item["image_hdu"]
        if not isinstance(i,int) or not 0<i<len(hdul):raise ValueError("Requested image HDU absent")
        h=hdul[i]
        shape=tuple(h.shape)
        if len(shape)!=2 or min(shape)<=0:raise ValueError("Selected HDU not a 2D image")
        keys=("EXPNUM","EXTNAME","CCDNAME","CCDNUM","FILTER","EXPTIME","PLVER","PLPROCID",
              "PROCTYPE","PRODTYPE","BUNIT","BSCALE","BZERO","CHECKSUM","DATASUM")
        primary={k:str(hdul[0].header[k]) for k in keys if k in hdul[0].header}
        selected={k:str(h.header[k]) for k in keys if k in h.header}
        exps=[x["EXPNUM"].strip() for x in (primary,selected) if "EXPNUM" in x]
        exp_ok=bool(exps) and all(v==item["expnum"] for v in exps)
        names=[selected[k].strip().upper() for k in ("CCDNAME","EXTNAME") if k in selected]
        explicit=[n for n in names if n.startswith("CCD")]
        ccd_ok=bool(explicit) and all(v==item["ccdname"] for v in explicit)
        # Missing or unrecognized headers stay unresolved rather than being inferred.
        return dict(hdu_count=len(hdul),selected_hdu=i,shape=shape,primary_header=primary,
                    selected_header=selected,expnum_header_match=exp_ok,ccd_header_match=ccd_ok,
                    header_identity_status="MATCH" if exp_ok and ccd_ok else "HOLD_HEADER_IDENTITY")

F9B_SHA="f64248434cea792fa775d172bfdf7dfa1c6e8ec3d10d984691cd3a2fa027bcdf"
F9C_PILOT={"82230079":("g","CCD3",3),"82470062":("g","CCD2",2),
           "82560060":("r","CCD3",3),"82560079":("r","CCD2",2)}


def f9c_manifest(receipt):
    """Replay all F9b responses; select four predeclared g/r pilot exposures."""
    if (receipt["stage"]!="CCD-F9b" or receipt["git_commit"]!="c7daab4ac964be6ee577218b16e9d49fd43df1c6"
        or receipt["git_dirty"] or receipt["science_adopted"] or not receipt["metadata_only"]
        or receipt["downloads"] or receipt["native_fits_read"]
        or not receipt["service_control_pass"] or receipt["exact_cp_identity_verified"]
        or receipt["exposure_count"]!=15 or receipt["triplet_metadata_candidates"]!=15):
        raise ValueError("Unexpected F9b receipt")
    if len(replay(receipt["control_query"],["md5sum"],[],1))!=1:
        raise ValueError("Control replay failed")
    items=[];all_ids=set();all_names=set();exps=set();nccds=0
    for row in receipt["rows"]:
        exp=row["expnum"];cam=row["camera"];band=row["band"]
        if (cam,exp) in exps:raise ValueError("Duplicate exposure")
        exps.add((cam,exp));nccds+=len(row["ccds"])
        records={}
        for field in ("archive_filename","original_filename"):
            q=row["queries"][field]
            rs=replay(q,FIELDS,[[field,row["prefix"],"contains"]],100)
            if rs!=q["rows"] or q["parse_status"]!="PARSED" or q["limit_reached"]:
                raise ValueError("Query replay differs")
            for rec in rs:
                key=rec["md5sum"].lower()
                if key in records and records[key]!=rec:raise ValueError("Conflicting record")
                records[key]=rec
        if row["result"]["status"]!="METADATA_TRIPLET_CANDIDATE_NOT_VERIFIED":
            raise ValueError("Blocked archive metadata")
        if cam=="90prime" and band in ("g","r") and len(exp)==8 and exp.isdigit():
            rawname="d"+exp[:4]+"."+exp[4:]+".fits";instrument="90prime";token=band;prefix="ksb"
        elif cam=="mosaic" and band=="z" and exp.isdigit():
            rawname="mos3."+exp+".fits";instrument="mosaic3";token="zd";prefix="k4m"
        else:raise ValueError("Unexpected camera/filter")
        import re
        if not re.fullmatch(prefix+r"_\d{6}_\d{6}",row["prefix"]):
            raise ValueError("Unexpected prefix")
        for role in ("ooi","oow","ood"):
            name=row["prefix"]+"_"+role+"_"+token+"_ls9.fits.fz"
            if role=="ooi" and name!=row["ooi_basename"]:raise ValueError("OOI mismatch")
            matches=[v for v in records.values() if PurePosixPath(v["archive_filename"]).name==name]
            stored=row["result"]["products"][role]
            if (len(matches)!=1 or stored["matching_records"]!=matches or stored["expected_basename"]!=name
                or stored["status"]!="METADATA_EXACT_BASENAME_CANDIDATE"):
                raise ValueError("Exact basename replay differs")
            rec=matches[0];md5=rec["md5sum"].lower()
            if (rec["instrument"]!=instrument or rec["proc_type"]!="instcal"
                or PurePosixPath(rec["original_filename"]).name!=rawname
                or name in all_names or md5 in all_ids):
                raise ValueError("Archive record identity differs")
            all_names.add(name);all_ids.add(md5)
            if exp not in F9C_PILOT:continue
            b,ccd,hdu=F9C_PILOT[exp]
            if cam!="90prime" or band!=b or len(row["ccds"])!=1:
                raise ValueError("Pilot identity differs")
            c=row["ccds"][0]
            if (c["ccdname"]!=ccd or c["image_hdu"]!=hdu or not c["rectangle_contains75"]
                or not c["target75_candidate"] or (c["height"],c["width"])!=(4096,4032)):
                raise ValueError("Pilot CCD metadata differs")
            items.append(dict(expnum=exp,camera=cam,band=band,ccdname=ccd,image_hdu=hdu,
                width=c["width"],height=c["height"],plver=c["plver"],plprocid=c["plprocid"],
                role=role,filename=name,archive_record=rec,expected_md5=md5,url=BASE+md5+"/"))
    if len(exps)!=15 or nccds!=18 or len(all_ids)!=45 or len(items)!=12 or {i["expnum"] for i in items}!=set(F9C_PILOT):
        raise ValueError("Frozen manifest census differs")
    return items


def f9c_main():
    p=argparse.ArgumentParser(description="CCD-F9c: bounded four-exposure 90Prime pilot")
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--ccd-f9b-report",type=Path,required=True)
    p.add_argument("--download-report",type=Path,required=True)
    p.add_argument("--download-ls9",action="store_true")
    args=p.parse_args()
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    self_test()
    receipt=frozen(args.ccd_f9b_report,F9B_SHA)
    prior=frozen(args.download_report,DOWNLOAD_SHA)
    originals={v["relative_path"]:v for v in prior["results"]}
    if len(originals)!=22 or len(prior["results"])!=22 or not prior["complete"]:
        raise ValueError("Unexpected original receipt")
    def verify_originals():
        for rel,v in originals.items():
            f=root/rel
            if v["state"]!="DOWNLOADED" or f.stat().st_size!=v["size_bytes"] or digest(f)!=v["sha256"]:
                raise ValueError("Original differs: "+rel)
    verify_originals()
    items=f9c_manifest(receipt)
    print("OFFLINE_REPLAY_PASS: 31 responses; 45 exact products; 12 pilot products",flush=True)
    folder=root/"noirlab"
    if folder.is_symlink() or not folder.is_dir():
        raise ValueError("Existing nonsymlink noirlab directory required")
    # Existing products including quarantined z are never overwritten or opened.
    used=[0];results=[]
    for item in items:
        path=folder/item["filename"]
        v=dict(**item,relative_path=path.relative_to(root).as_posix(),status="NOT_DOWNLOADED",
               md5_verified=False,selected_shape_matches=False)
        try:
            if path.is_symlink():raise ValueError("Refuse symlink")
            if not path.exists() and args.download_ls9:
                v["transfer"]=acquire(item,path,root,used)
                if not v["transfer"]["md5_match"]:
                    raise ValueError("Archive MD5 mismatch; quarantine only")
            if path.exists():
                if not path.is_file() or digest(path,"md5")!=item["expected_md5"]:
                    raise ValueError("Local bytes mismatch; left unchanged")
                v.update(size_bytes=path.stat().st_size,sha256=digest(path),md5_verified=True)
                v["fits"]=inspect_fits(path,item)
                v["selected_shape_matches"]=tuple(v["fits"]["shape"])==(item["height"],item["width"])
                v["status"]="ARCHIVE_BYTES_VERIFIED" if v["selected_shape_matches"] else "HOLD_NATIVE_SHAPE"
        except Exception as exc:
            v.update(status="BLOCKED",error=type(exc).__name__,message=str(exc))
        results.append(v)
        print(item["expnum"],item["role"],v["status"],v.get("fits",{}).get("header_identity_status",""),flush=True)
    triplets={}
    for exp in F9C_PILOT:
        rows=[v for v in results if v["expnum"]==exp]
        bytes_ok=len(rows)==3 and all(v["md5_verified"] for v in rows)
        shape_ok=bytes_ok and all(v["selected_shape_matches"] for v in rows)
        header_ok=shape_ok and all(v["fits"]["header_identity_status"]=="MATCH" for v in rows)
        triplets[exp]=dict(bytes_verified=bytes_ok,selected_shapes_match=shape_ok,
                           all_header_identities_match=header_ok,
                           status="PILOT_BYTES_AND_HEADER_PREFLIGHT" if header_ok else "HOLD_NATIVE_PREFLIGHT")
    verify_originals()
    for v in results:
        if v["md5_verified"] and digest(root/v["relative_path"])!=v["sha256"]:
            raise RuntimeError("Downloaded product changed")
        q=v.get("transfer",{}).get("quarantine")
        if q is not None:
            qp=root/q["relative_path"]
            if digest(qp)!=q["sha256"] or digest(qp,"md5")!=q["actual_md5"]:
                raise RuntimeError("Quarantine changed")
    if digest(args.ccd_f9b_report)!=F9B_SHA or digest(args.download_report)!=DOWNLOAD_SHA:
        raise RuntimeError("Parent receipt changed")
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:
        raise RuntimeError("Checkout changed")
    out=dict(stage="CCD-F9c",status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        exact_cp_identity_verified=False,calibration_adopted=False,psf_adopted=False,
        independence_certified=False,parent_sha256={"ccd_f9b":F9B_SHA,"download":DOWNLOAD_SHA},
        git_commit=commit,git_dirty=False,offline_replay_pass=True,queries_replayed=31,
        download_authorized=args.download_ls9,transfer_bytes=used[0],max_file_bytes=MAX_FILE,
        max_transfer_bytes=MAX_TRANSFER,originals_unchanged=True,results=results,triplets=triplets,
        z_products_requested=0,all_archive_bytes_verified=all(v["bytes_verified"] for v in triplets.values()),
        all_pilot_headers_match=all(v["all_header_identities_match"] for v in triplets.values()),
        policy="Four fixed 90Prime exposures, two per g/r, 12 whole exposure ls9 files. Reuse exact MD5 local files or opt-in bounded retrieval, no overwrite, mismatch quarantine. FITS structural and header preflight only; no WCS, DQ, weight units, processing-version or calibration acceptance. No z product access, no alternate reduction substitution, no science release.")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"ccd-f9c-90prime-pilot-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0 if not args.download_ls9 or out["all_pilot_headers_match"] else 2


F9C_SHA="50af50ac6c86d96ddb4b6c8bddae78a77578f67de9ee97cb202fed59573a2014"
F9D_RETRY=("82230079","oow")


def f9d_header_evidence(path,item):
    """Evidence only: no 90Prime unit, mask, identity or WCS acceptance."""
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from benchmark_bk5n_ccd_lineage import TARGET
    with fits.open(path,mode="readonly",memmap=True,lazy_load_hdus=False) as hdul:
        hdul.verify("exception")
        i=item["image_hdu"];h=hdul[i]
        if tuple(h.shape)!=(item["height"],item["width"]):
            raise ValueError("Frozen CCD shape differs")
        headers={name:[dict(keyword=c.keyword,value=str(c.value),comment=str(c.comment))
                        for c in header.cards]
                 for name,header in (("primary",hdul[0].header),("selected",h.header))}
        expected=PurePosixPath(item["archive_record"]["original_filename"]).name
        raw_hits=[]
        for name,cards in headers.items():
            for c in cards:
                val=c["value"].strip().replace("\\","/")
                if PurePosixPath(val).name==expected:
                    raw_hits.append(dict(header=name,**c))
        evidence=dict(headers=headers,expected_raw_filename=expected,
                      exact_raw_filename_card_hits=raw_hits)
        # Inspect numerical values in the stored physical-array convention
        # exposed by Astropy, without applying our own gain or exposure scale.
        data=np.asarray(h.data)
        if data.shape!=(item["height"],item["width"]) or data.dtype.kind not in "iuf":
            raise ValueError("Unexpected array type or shape")
        samp=data[::32,::32];finite=np.isfinite(samp);val=samp[finite]
        evidence["sample_statistics"]=dict(stride_pix=32,dtype=str(data.dtype),
            sample_count=int(samp.size),finite_count=int(finite.sum()),
            zero_count=int(np.count_nonzero(val==0)),negative_count=int(np.count_nonzero(val<0)),
            positive_count=int(np.count_nonzero(val>0)),
            quantiles=dict(zip(("min","p01","p16","median","p84","p99","max"),
                [float(x) for x in np.percentile(val,[0,1,16,50,84,99,100])])) if val.size else None)
        if item["role"]=="ood":
            # Full selected detector histogram; no mapping to DQ bits.
            counts={}
            for start in range(0,data.shape[0],128):
                values,nums=np.unique(data[start:start+128],return_counts=True)
                for v,n in zip(values,nums):
                    key=str(v.item());counts[key]=counts.get(key,0)+int(n)
            if sum(counts.values())!=data.size:raise ValueError("DQ census differs")
            evidence["dq_value_histogram"]=counts
        del samp,val,data
        try:
            w=WCS(h.header,relax=True).celestial
            if w.pixel_n_dim!=2 or w.world_n_dim!=2 or not w.has_celestial:
                raise ValueError("No selected-HDU celestial WCS")
            ny,nx=h.shape
            yy,xx=np.meshgrid(np.linspace(0,ny-1,5),np.linspace(0,nx-1,5),indexing="ij")
            pts=np.column_stack((xx.ravel(),yy.ravel()))
            sky=w.pixel_to_world(pts[:,0],pts[:,1]).icrs
            rx,ry=w.world_to_pixel(sky)
            coords=np.column_stack((sky.ra.deg,sky.dec.deg))
            err=np.hypot(rx-pts[:,0],ry-pts[:,1])
            target=SkyCoord(*TARGET,unit="deg",frame="icrs")
            tx,ty=w.world_to_pixel(target)
            if not np.isfinite(coords).all() or not np.isfinite(err).all() or not np.isfinite([tx,ty]).all():
                raise ValueError("Nonfinite WCS samples")
            circles={}
            for radius in (75.,210.):
                ring=target.directional_offset_by(np.arange(360)*u.deg,radius*u.arcsec)
                x,y=w.world_to_pixel(ring)
                if not np.isfinite(x).all() or not np.isfinite(y).all():
                    raise ValueError("Nonfinite target circle")
                inside=(x>=-.5)&(x<nx-.5)&(y>=-.5)&(y<ny-.5)
                circles[str(int(radius))]=dict(samples=360,inside=int(inside.sum()),
                                              all_sampled_boundary_inside=bool(inside.all()))
            evidence["wcs"]=dict(status="SAMPLED_CELESTIAL_WCS_NOT_ADOPTED",
                sample_xy_pix=pts.tolist(),sample_icrs_deg=coords.tolist(),
                roundtrip_max_pix=float(err.max()),target_xy_pix=[float(tx),float(ty)],
                target_center_inside=bool(-.5<=tx<nx-.5 and -.5<=ty<ny-.5),
                circle_boundary_sampling=circles)
        except Exception as exc:
            evidence["wcs"]=dict(status="HOLD_WCS_EVIDENCE",error=type(exc).__name__,message=str(exc))
        return evidence


def f9d_main():
    import numpy as np
    p=argparse.ArgumentParser(description="CCD-F9d: one-file retry and read-only 90Prime evidence audit")
    for name in ("directory","ccd-f9b-report","ccd-f9c-report","download-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--retry-missing-oow",action="store_true")
    a=p.parse_args();root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    parents={"ccd_f9b":(a.ccd_f9b_report,F9B_SHA),"ccd_f9c":(a.ccd_f9c_report,F9C_SHA),
             "download":(a.download_report,DOWNLOAD_SHA)}
    sources={k:frozen(pth,sha) for k,(pth,sha) in parents.items()}
    old=sources["ccd_f9c"]
    if (old["git_commit"]!="a0afe1251c1aba03b8eb933a8ff008b7af36c6a5"
        or old["git_dirty"] or old["science_adopted"] or not old["originals_unchanged"]
        or old["parent_sha256"]!={"ccd_f9b":F9B_SHA,"download":DOWNLOAD_SHA}
        or old["all_archive_bytes_verified"] or old["all_pilot_headers_match"]
        or old["z_products_requested"]!=0):
        raise ValueError("Unexpected F9c receipt")
    items=f9c_manifest(sources["ccd_f9b"])
    previous={(v["expnum"],v["role"]):v for v in old["results"]}
    if len(previous)!=12 or len(old["results"])!=12 or sum(v["md5_verified"] for v in previous.values())!=11:
        raise ValueError("Unexpected F9c census")
    blocked=previous[F9D_RETRY]
    if blocked["md5_verified"] or blocked["status"]!="BLOCKED" or blocked["error"]!="TimeoutError":
        raise ValueError("Unexpected retry reason")
    prior=sources["download"]; originals={v["relative_path"]:v for v in prior["results"]}
    if len(originals)!=22 or len(prior["results"])!=22 or not prior["complete"]:
        raise ValueError("Unexpected original receipt")
    def verify_originals():
        for rel,v in originals.items():
            path=root/rel
            if v["state"]!="DOWNLOADED" or path.stat().st_size!=v["size_bytes"] or digest(path)!=v["sha256"]:
                raise ValueError("Original differs: "+rel)
    verify_originals()
    folder=root/"noirlab"
    if folder.is_symlink() or not folder.is_dir():raise ValueError("Existing noirlab directory required")
    # Verify all already received products before making ANY network request.
    for item in items:
        key=(item["expnum"],item["role"]);v=previous[key]
        if any(v[k]!=value for k,value in item.items()):
            raise ValueError("Frozen item identity differs")
        path=folder/item["filename"]
        if path.is_symlink():raise ValueError("Refuse symlink")
        if key!=F9D_RETRY:
            if (not v["md5_verified"] or not path.is_file() or digest(path)!=v["sha256"]
                or digest(path,"md5")!=item["expected_md5"] or path.stat().st_size!=v["size_bytes"]):
                raise ValueError("Previously verified product differs: "+str(path))
    used=[0];results=[]
    for item in items:
        key=(item["expnum"],item["role"]);path=folder/item["filename"]
        v=dict(**item,relative_path=path.relative_to(root).as_posix(),status="NOT_DOWNLOADED",
               md5_verified=False)
        try:
            if key==F9D_RETRY and not path.exists() and a.retry_missing_oow:
                v["transfer"]=acquire(item,path,root,used)
                if not v["transfer"]["md5_match"]:raise ValueError("MD5 mismatch; quarantine only")
            if path.exists():
                if not path.is_file() or path.is_symlink() or digest(path,"md5")!=item["expected_md5"]:
                    raise ValueError("Local bytes mismatch; left unchanged")
                v.update(md5_verified=True,sha256=digest(path),size_bytes=path.stat().st_size)
                v["fits"]=inspect_fits(path,item)
                v["evidence"]=f9d_header_evidence(path,item)
                v["status"]="HEADER_AND_ARRAY_EVIDENCE_NOT_ADOPTED"
        except Exception as exc:
            v.update(status="BLOCKED",error=type(exc).__name__,message=str(exc))
        results.append(v)
        print("CCD-F9d",*key,v["status"],flush=True)
    triplets={}
    from astropy.coordinates import SkyCoord
    for exp in F9C_PILOT:
        rows=[v for v in results if v["expnum"]==exp]
        ready=len(rows)==3 and all(v["status"]=="HEADER_AND_ARRAY_EVIDENCE_NOT_ADOPTED" for v in rows)
        comp={}
        if ready:
            base=next(v for v in rows if v["role"]=="ooi")["evidence"]["wcs"]
            for v in rows:
                q=v["evidence"]["wcs"]
                if base["status"]==q["status"]=="SAMPLED_CELESTIAL_WCS_NOT_ADOPTED":
                    if base["sample_xy_pix"]!=q["sample_xy_pix"]:raise ValueError("WCS sample grid differs")
                    x=np.asarray(base["sample_icrs_deg"]);y=np.asarray(q["sample_icrs_deg"])
                    delta=SkyCoord(x[:,0],x[:,1],unit="deg").separation(SkyCoord(y[:,0],y[:,1],unit="deg")).arcsec
                    comp[v["role"]]=dict(max_sampled_separation_arcsec=float(delta.max()))
                else:comp[v["role"]]=dict(status="HOLD_WCS_EVIDENCE")
        triplets[exp]=dict(all_product_evidence_present=ready,relative_wcs_samples=comp,
                           status="DIAGNOSTIC_NOT_ADOPTED" if ready else "HOLD_INCOMPLETE_EVIDENCE")
    verify_originals()
    for v in results:
        if v["md5_verified"] and digest(root/v["relative_path"])!=v["sha256"]:
            raise RuntimeError("Verified product changed")
        q=v.get("transfer",{}).get("quarantine")
        if q is not None and (digest(root/q["relative_path"])!=q["sha256"]
                              or digest(root/q["relative_path"],"md5")!=q["actual_md5"]):
            raise RuntimeError("Quarantine changed")
    for name,(pth,sha) in parents.items():
        if digest(pth)!=sha:raise RuntimeError("Parent changed: "+name)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out=dict(stage="CCD-F9d",git_commit=commit,git_dirty=False,science_adopted=False,
        exact_cp_identity_verified=False,calibration_adopted=False,psf_adopted=False,
        dq_semantics_validated=False,weight_units_validated=False,wcs_validated=False,
        parent_sha256={k:v[1] for k,v in parents.items()},originals_unchanged=True,
        retry_authorized=a.retry_missing_oow,retry_candidate=list(F9D_RETRY),transfer_bytes=used[0],
        z_products_requested=0,results=results,triplets=triplets,
        all_archive_bytes_verified=all(v["md5_verified"] for v in results),
        policy="Retry only previous missing OOW, never overwrite. Read-only complete primary/selected headers and exact raw-filename card hits (evidence, not acceptance); sampled physical array statistics without additional scaling, full DQ value census, sampled selected-HDU WCS/relative WCS and circle boundary. No mask/unit/calibration interpretation, no new fit or science acceptance.")
    dest=root/("ccd-f9d-90prime-evidence-"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")+".json")
    with dest.open("x",encoding="utf-8") as f:json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0 if all(v["all_product_evidence_present"] for v in triplets.values()) else 2


F9D_SHA="11d1200b21afafebcb864a7967e09c6285a9a7a361a3800d95691f5735bb0720"
F9A_SHA="5319b864300b6a1f97f6d0fedab8a2819a366557226bcf4a1839fef45d993337"


def bok_header_identity(primary,selected,item):
    """Strict 90Prime ls9 identity, independent of absent EXPNUM."""
    import re
    raw=str(primary["DTACQNAM"]).strip()
    match=re.fullmatch(r"d(\d{4})\.(\d{4})\.fits",PurePosixPath(raw).name)
    if (match is None or "".join(match.groups())!=item["expnum"]
        or raw!=item["archive_record"]["original_filename"]
        or str(primary["DTNSANAM"]).strip()!=item["filename"]
        or str(primary["INSTRUME"]).strip().lower()!="90prime"
        or str(primary["PROCTYPE"]).strip().lower()!="instcal"
        or str(primary["PRODTYPE"]).strip().lower()!={"ooi":"image","oow":"wtmap","ood":"dqmask"}[item["role"]]
        or {"g":"g","bokr":"r"}.get(str(primary["FILTER"]).strip())!=item["band"]
        or str(primary["PLVER"]).strip()!=item["plver"]
        or str(primary["PLPROCID"]).strip()!=item["plprocid"]
        or str(selected["CCDNAME"]).strip().upper()!=item["ccdname"]
        or str(selected["EXTNAME"]).strip().upper()!=item["ccdname"]
        or int(selected["CCDNUM"])!=item["image_hdu"]):
        raise ValueError("90Prime native header identity differs")
    if primary.get("EXPNUM") not in (None,"") and int(primary["EXPNUM"])!=int(item["expnum"]):
        raise ValueError("Conflicting EXPNUM")
    return "".join(match.groups())


def bok_provisional_nanomaggies(image,weight,dq,zpt):
    """Diagnostic DR11 CCDZPT scale; OOI/OOW already per-second units.

    Strict CP-code-zero mask, not a reconstruction of legacypipe masks.
    No static-mask, amplifier, shot-noise or astrometric corrections yet.
    Preserve signed image values, never estimate a sky here.
    """
    import numpy as np
    x=np.asarray(image,float);w=np.asarray(weight,float);q=np.asarray(dq)
    if x.shape!=w.shape or x.shape!=q.shape or x.ndim!=2 or q.dtype.kind not in "iu":
        raise ValueError("Invalid native triplet")
    if not np.isfinite(zpt) or not 15<zpt<35:raise ValueError("Invalid CCDZPT")
    if not np.isin(q,np.arange(9)).all():raise ValueError("Unknown CP DQ code")
    scale=10.**(.4*(22.5-zpt))
    valid=np.isfinite(x)&np.isfinite(w)&(w>0)&(q==0)
    return x*scale,np.where(valid,w/scale**2,0.),valid,scale


def f9e_self_test():
    import numpy as np
    x=np.array([[-2.,3.],[4.,5.]]);w=np.array([[4.,9.],[16.,0.]])
    q=np.array([[0,3],[7,0]],dtype=np.int16)
    y,iv,v,s=bok_provisional_nanomaggies(x,w,q,25.)
    np.testing.assert_allclose(s,.1)
    np.testing.assert_allclose(y,x*.1)
    np.testing.assert_allclose(iv,[[400.,0.],[0.,0.]])
    assert np.array_equal(v,[[True,False],[False,False]])
    # The code is categorical: 3 must not become two independent bit flags.
    try:bok_provisional_nanomaggies(x,w,np.full_like(q,9),25.)
    except ValueError:pass
    else:raise AssertionError("Unknown code accepted")
    return True


def f9e_main():
    import numpy as np
    from astropy.io import fits
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from benchmark_bk5n_ccd_lineage import TARGET
    p=argparse.ArgumentParser(description="CCD-F9e offline 90Prime native support and noise diagnostics")
    for name in ("directory","ccd-f9d-report","ccd-f9a-report","download-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    parents={"ccd_f9d":(a.ccd_f9d_report,F9D_SHA),"ccd_f9a":(a.ccd_f9a_report,F9A_SHA),
             "download":(a.download_report,DOWNLOAD_SHA)}
    data={k:frozen(pth,sha) for k,(pth,sha) in parents.items()}
    old=data["ccd_f9d"];inv=data["ccd_f9a"]
    if (old["git_commit"]!="8b302ccbf3fc39db926bcc4db7f6172d25c7ca36"
        or old["git_dirty"] or old["science_adopted"] or not old["all_archive_bytes_verified"]
        or not old["originals_unchanged"] or old["z_products_requested"]!=0
        or inv["git_commit"]!="f143ee855bb1e6b3a9e4fd7c5149243666421fcc"):
        raise ValueError("Unexpected frozen receipt")
    records={(r["expnum"],r["role"]):r for r in old["results"]}
    if len(records)!=12 or len(old["results"])!=12:raise ValueError("Pilot census differs")
    originals={v["relative_path"]:v for v in data["download"]["results"]}
    if len(originals)!=22 or len(data["download"]["results"])!=22:raise ValueError("Original census differs")
    def verify():
        for rel,v in originals.items():
            f=root/rel
            if f.is_symlink() or v["state"]!="DOWNLOADED" or f.stat().st_size!=v["size_bytes"] or digest(f)!=v["sha256"]:
                raise ValueError("Original differs: "+rel)
        for v in records.values():
            path=root/v["relative_path"]
            if (path.is_symlink() or not v["md5_verified"] or digest(path)!=v["sha256"]
                or digest(path,"md5")!=v["expected_md5"] or path.stat().st_size!=v["size_bytes"]):
                raise ValueError("Pilot bytes differ: "+str(path))
    verify();assert f9e_self_test()
    target=SkyCoord(*TARGET,unit="deg",frame="icrs")
    rows=[]
    for exp,(band,ccd,hdu) in F9C_PILOT.items():
        rr=[records[exp,k] for k in ("ooi","oow","ood")]
        candidates=[v for v in inv["candidates"] if v["physical_ccd_identity"]==["90prime",exp,ccd,band]]
        if len(candidates)!=1:raise ValueError("Missing pilot lineage")
        mm=[v["metadata"] for v in candidates[0]["appearances"]]
        fields=("ccdzpt","sig1","exptime","mjd_obs","ccdraoff","ccddecoff","ccdskycounts","plver","plprocid")
        if not mm or any(any(m[k]!=mm[0][k] for k in fields) for m in mm):raise ValueError("Calibration metadata conflicts")
        m=mm[0];zpt=float(m["ccdzpt"]);headers=[];arrays=[];wcs=[]
        for r in rr:
            if r["image_hdu"]!=hdu or r["ccdname"]!=ccd or r["band"]!=band:raise ValueError("Pilot HDU differs")
            with fits.open(root/r["relative_path"],mode="readonly",memmap=True) as hdul:
                hdul.verify("exception")
                h=hdul[hdu];p0=hdul[0].header
                bok_header_identity(p0,h.header,r)
                if (tuple(h.shape)!=(4096,4032) or abs(float(p0["EXPTIME"])-m["exptime"])>1e-3
                    or abs(float(p0["MJD-OBS"])-m["mjd_obs"])>1e-8
                    or str(p0["PLVER"])!=m["plver"] or str(p0["PLPROCID"])!=m["plprocid"]):
                    raise ValueError("Lineage/header mismatch")
                w=WCS(h.header,relax=True).celestial
                # Check serialized celestial WCS including TPV/PV coefficients.
                wcs.append(w);headers.append(dict(w.to_header(relax=True)))
                if len(headers)>1 and headers[-1]!=headers[0]:raise ValueError("Triplet WCS differs")
                if not arrays:
                    ring=target.directional_offset_by(np.arange(720)*u.deg/2,210*u.arcsec)
                    x,y=w.world_to_pixel(ring);tx,ty=w.world_to_pixel(target)
                    if not np.isfinite([x,y]).all() or not np.isfinite([tx,ty]).all():raise ValueError("Invalid target WCS")
                    x0=max(0,int(np.floor(min(x.min(),tx)))-8);x1=min(h.shape[1],int(np.ceil(max(x.max(),tx)))+9)
                    y0=max(0,int(np.floor(min(y.min(),ty)))-8);y1=min(h.shape[0],int(np.ceil(max(y.max(),ty)))+9)
                    if not (x0<x1 and y0<y1):raise ValueError("Empty crop")
                arrays.append(np.array(h.section[y0:y1,x0:x1],copy=True))
        x,w,q=arrays;image,iv,valid,scale=bok_provisional_nanomaggies(x,w,q,zpt)
        yy,xx=np.mgrid[y0:y1,x0:x1]
        radius=wcs[0].pixel_to_world(xx,yy).icrs.separation(target).arcsec
        if not np.isfinite(radius).all():raise ValueError("Nonfinite sky radii")
        # No sample within 210 arcsec may touch a crop edge that is not
        # also a detector edge. This checks sampled pixels, not exact area.
        for edge,on_detector in ((radius[0],y0==0),(radius[-1],y1==4096),
                                 (radius[:,0],x0==0),(radius[:,-1],x1==4032)):
            if not on_detector and np.any(edge<=210):raise ValueError("Crop guard failed")
        def region_stats(mask):
            v=valid&mask;n=int(mask.sum());nv=int(v.sum())
            hist={str(int(k)):int(c) for k,c in zip(*np.unique(q[mask],return_counts=True))}
            out=dict(in_detector_center_count=n,valid_count=nv,cp_dq_histogram=hist,
                     valid_fraction_of_in_detector_centers=nv/n if n else None)
            if nv:
                vals=image[v];wt=iv[v]
                out.update(median_image_nMgy=float(np.median(vals)),
                           median_white_sigma_nMgy=float(1/np.sqrt(np.median(wt))),
                           robust_image_width_nMgy=float(np.diff(np.percentile(vals,[16,84]))[0]/2))
            return out
        regions={str(r):region_stats(radius<=r) for r in (75,100,150,210)}
        outer=(radius>100)&(radius<=210)
        # Adjacent differences reduce smooth sky gradients. Use disjoint
        # pairs, no source selection beyond CP DQ and valid weight.
        noise={}
        for axis in (0,1):
            z=np.swapaxes(image,0,axis);ivv=np.swapaxes(iv,0,axis);v=np.swapaxes(valid&outer,0,axis)
            length=(z.shape[0]//2)*2
            good=v[:length:2]&v[1:length:2]
            left=z[:length:2][good];right=z[1:length:2][good]
            var=1/ivv[:length:2][good]+1/ivv[1:length:2][good]
            diff=(left-right)/np.sqrt(var)
            noise[str(axis)]=dict(pair_count=int(diff.size),median=float(np.median(diff)) if diff.size else None,
                robust_sigma=float(1.4826*np.median(abs(diff-np.median(diff)))) if diff.size else None)
        ow=rr[1]["evidence"]["sample_statistics"]["quantiles"]["median"]
        sigma=scale/np.sqrt(ow)
        rows.append(dict(expnum=exp,band=band,ccdname=ccd,hdu=hdu,
             identity_status="MATCH_DTACQNAM_DTNSANAM_PLVER_PLPROCID_CCD",crop_xyxy=[x0,y0,x1,y1],
             ccdzpt=zpt,provisional_nMgy_per_native_unit=scale,
             archived_sig1_nMgy=m["sig1"],sample_weight_sigma_nMgy=float(sigma),
             sample_sigma_over_sig1=float(sigma/m["sig1"]),regions=regions,
             outer_adjacent_pair_noise=noise,outer_region=region_stats(outer),
             astrometric_offsets_arcsec=[m["ccdraoff"],m["ccddecoff"]]))
        print("CCD-F9e",exp,band,regions["75"]["valid_fraction_of_in_detector_centers"],noise,flush=True)
        del arrays,x,w,q,image,iv,valid,yy,xx,radius
    verify()
    for name,(pth,sha) in parents.items():
        if digest(pth)!=sha:raise RuntimeError("Parent changed: "+name)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out=dict(stage="CCD-F9e",git_commit=commit,git_dirty=False,science_adopted=False,
        originals_unchanged=True,calibration_adopted=False,psf_adopted=False,
        static_mask_applied=False,shotnoise_correction_applied=False,amp_correction_applied=False,
        astrometric_correction_applied=False,independence_certified=False,exact_cp_identity_verified=False,
        parent_sha256={k:v[1] for k,v in parents.items()},self_test_pass=True,rows=rows,
        policy="Strict 90Prime DTACQNAM/DTNSANAM/processing/header identity; frozen DR11 CCDZPT provisional native flux scale, no repeated EXPTIME division; CP categorical codes all nonzero excluded, NOT full legacypipe remapping. Native sampled center counts within spherical radii on cropped detector, no full aperture coverage claim. Adjacent disjoint difference MAD in outer 100-210 arcsec region, no independent source masking. No static mask, amp or astrometric correction, no shot-noise model, sky fitting or adopted calibration.")
    dest=root/("ccd-f9e-90prime-native-support-"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")+".json")
    with dest.open("x",encoding="utf-8") as f:json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0


F9E_SHA="ae7ea951b07b76932fad69121b6d7a21277814c222159f4f33c72acc41ad3e41"
F9F_RADII=(1.,2.,3.,4.,6.,8.)


def f9f_flux(W,image,ivar,valid,sky):
    """Fixed-sky signed finite-aperture flux and conditional white covariance."""
    import numpy as np
    W=np.asarray(W,float);x=np.asarray(image,float).ravel()
    iv=np.asarray(ivar,float).ravel();v=np.asarray(valid,bool).ravel()
    if W.ndim!=2 or W.shape[1]!=len(x) or x.shape!=iv.shape or x.shape!=v.shape:
        raise ValueError("Aperture shape differs")
    if np.any(W[:,~v]>0):raise ValueError("Masked star aperture")
    if not np.isfinite(x[v]).all() or not np.isfinite(iv[v]).all() or np.any(iv[v]<=0):
        raise ValueError("Invalid stellar pixel")
    A=W[:,v]
    return A@(x[v]-sky),(A/iv[v])@A.T


def f9f_self_test():
    import numpy as np
    W=np.array([[.5,0.,0.],[1.,1.,0.]])
    F,C=f9f_flux(W,[1.,5.,1e12],[4.,1.,0.],[True,True,False],2.)
    np.testing.assert_allclose(F,[-.5,2.])
    np.testing.assert_allclose(C,[[.0625,.125],[.125,1.25]])
    try:f9f_flux(np.ones((1,3)),[1.,5.,1e12],[4.,1.,0.],[True,True,False],2.)
    except ValueError:pass
    else:raise AssertionError("Masked aperture accepted")


def f9f_star_stamp(hdus,w,star,zpt,shape):
    import numpy as np
    from lsbpipe.geometry import sky_fractional_aperture_weights
    ra,dec=star["ra_deg"],star["dec_deg"]
    px,py=map(float,w.all_world2pix(ra,dec,0))
    if not np.isfinite([px,py]).all():return dict(status="HOLD_NONFINITE_POSITION")
    # Fixed native stamp radius, with separate angular guard below.
    ix,iy=int(np.floor(px+.5)),int(np.floor(py+.5))
    x0,x1,y0,y1=ix-52,ix+53,iy-52,iy+53
    if x0<0 or y0<0 or x1>shape[1] or y1>shape[0]:
        return dict(status="HOLD_DETECTOR_EDGE",catalog_xy_pix=[px,py])
    yy,xx=np.mgrid[y0:y1,x0:x1]
    def offsets(x,y):
        a,b=w.all_pix2world(x,y,0)
        return ((a-ra+180.)%360.-180.)*np.cos(np.deg2rad(dec))*3600.,(b-dec)*3600.
    e,n=offsets(xx,yy);rho=np.hypot(e,n)
    if not np.isfinite(rho).all() or any(np.min(v)<=19. for v in (rho[0],rho[-1],rho[:,0],rho[:,-1])):
        return dict(status="HOLD_STAMP_ANGULAR_GUARD")
    image,ivar,valid,scale=bok_provisional_nanomaggies(
        *[np.asarray(h.section[y0:y1,x0:x1]) for h in hdus],zpt)
    sky_support=(rho>=12.)&(rho<18.)
    sv=sky_support&valid
    if sv.sum()<.8*sky_support.sum() or sv.sum()<100:
        return dict(status="HOLD_LOCAL_SKY_SUPPORT")
    sky=float(np.median(image[sv]))
    sig=float(1.4826*np.median(abs(image[sv]-sky)))
    s1=sv&(rho<15.);s2=sv&(rho>=15.)
    if min(s1.sum(),s2.sum())<50:return dict(status="HOLD_SKY_SPLIT_SUPPORT")
    sky_split=[float(np.median(image[s])) for s in (s1,s2)]
    core=rho<2.5
    if not np.all(valid[core]):return dict(status="HOLD_CORE_MASK")
    P=np.maximum(image[core]-sky,0.)
    if P.sum()<=0:return dict(status="HOLD_CENTROID")
    de=float(P@e[core]/P.sum());dn=float(P@n[core]/P.sum())
    if np.hypot(de,dn)>1.2:return dict(status="HOLD_CENTROID_OFFSET",centroid_offset_arcsec=[de,dn])
    des=sky_fractional_aperture_weights(xx,yy,e,n,[de,dn,1.,0.],[0.,*F9F_RADII],offsets,subpixels=(8,))
    ids=des["flat_indices"];W=des["weights"]["8"]
    if np.any(W[:,~valid.ravel()[ids]]>0):return dict(status="HOLD_APERTURE_MASK")
    F,C=f9f_flux(W,image.ravel()[ids],ivar.ravel()[ids],valid.ravel()[ids],sky)
    sd=np.sqrt(np.diag(C))
    evidence=dict(catalog_xy_pix=[px,py],centroid_offset_arcsec=[de,dn],
        sky_nMgy_pix=sky,sky_mad_sigma_nMgy_pix=sig,sky_pixels=int(sv.sum()),
        split_sky_nMgy_pix=sky_split,flux_nMgy=F.tolist(),white_covariance_nMgy2=C.tolist(),
        sky_split_flux_difference_nMgy=((sky_split[0]-sky_split[1])*W.sum(axis=1)).tolist(),
        aperture_area_arcsec2=(W@des["pixel_area_arcsec2"]).tolist())
    if not np.isfinite(F).all() or np.any(sd<=0) or F[-1]<=0 or F[-1]/sd[-1]<30:
        return dict(status="HOLD_LOW_FINITE_APERTURE_SNR",**evidence)
    return dict(status="CONDITIONAL_STAR_MEASUREMENT",finite_growth_fraction=(F/F[-1]).tolist(),
        snr8_white_only=float(F[-1]/sd[-1]),**evidence)


def f9f_main():
    import numpy as np
    from contextlib import ExitStack
    from scipy.spatial import cKDTree
    from astropy.io import fits
    from astropy.wcs import WCS
    from benchmark_bk5n_ccd_lineage import TARGET,BRICKS,REGION
    from lsbpipe.photometry.native_fits import load_native_legacy_quartet
    from lsbpipe.photometry.psf_tractor_gaia import (
        read_native_tractor_gaia,MASK_REJECT_BITS,FIT_REJECT_BITS,SATURATION_BITS)
    p=argparse.ArgumentParser(description="CCD-F9f: native paired stellar finite-aperture diagnostics")
    for name in ("directory","ccd-f9e-report","ccd-f9d-report","download-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    parents={"ccd_f9e":(a.ccd_f9e_report,F9E_SHA),"ccd_f9d":(a.ccd_f9d_report,F9D_SHA),
             "download":(a.download_report,DOWNLOAD_SHA)}
    data={k:frozen(pth,sha) for k,(pth,sha) in parents.items()}
    old=data["ccd_f9e"];d=data["ccd_f9d"]
    if (old["git_commit"]!="9b08f5d924441d1ec110e42a0d552e6578e383f2"
        or old["git_dirty"] or old["science_adopted"] or not old["self_test_pass"]
        or not old["originals_unchanged"] or old["calibration_adopted"] or old["psf_adopted"]
        or old["parent_sha256"]!={"ccd_f9d":F9D_SHA,"ccd_f9a":F9A_SHA,"download":DOWNLOAD_SHA}
        or not d["all_archive_bytes_verified"]):
        raise ValueError("Unexpected F9e parent")
    rr={(r["expnum"],r["role"]):r for r in d["results"]}
    pre={r["expnum"]:r for r in old["rows"]}
    originals={v["relative_path"]:v for v in data["download"]["results"]}
    if len(rr)!=12 or len(pre)!=4 or set(pre)!=set(F9C_PILOT) or len(originals)!=22:
        raise ValueError("Frozen input census differs")
    def verify():
        for rel,v in originals.items():
            f=root/rel
            if f.is_symlink() or v["state"]!="DOWNLOADED" or f.stat().st_size!=v["size_bytes"] or digest(f)!=v["sha256"]:
                raise ValueError("Original differs: "+rel)
        for v in rr.values():
            path=root/v["relative_path"]
            if path.is_symlink() or not v["md5_verified"] or digest(path)!=v["sha256"] or digest(path,"md5")!=v["expected_md5"]:
                raise ValueError("Pilot bytes differ")
    verify();f9f_self_test()
    catalog=[];cat_hashes={}
    for brick in BRICKS:
        f=load_native_legacy_quartet(root,release="dr11",region=REGION,brick=brick,band="g")
        m=read_native_tractor_gaia(root,release="dr11",region=REGION,brick=brick,frame=f,include_nonprimary=False)
        rel=Path(m.source_path).relative_to(root).as_posix()
        if m.source_sha256!=originals[rel]["sha256"]:raise ValueError("Catalogue bytes differ")
        cat_hashes[rel]=m.source_sha256
        ny,nx=f.image_nMgy.shape
        # The candidate is well inside its parent catalogue brick. Nearby
        # catalogued sources from both bricks are considered for isolation.
        for r,(x,y) in zip(m.rows,m.pixel_positions):
            catalog.append(dict(r,brick=brick,catalog_edge_guard=bool(100<x<nx-101 and 100<y<ny-101)))
        del f,m
    ra0,dec0=TARGET
    loc=np.array([[((s["ra_deg"]-ra0+180)%360-180)*np.cos(np.deg2rad(dec0))*3600.,
                   (s["dec_deg"]-dec0)*3600.] for s in catalog])
    tree=cKDTree(loc)
    counts={}
    for s in catalog:
        if s["ref_cat"]=="G3" and s["ref_id"]>0:counts[s["ref_id"]]=counts.get(s["ref_id"],0)+1
    selected={};selection_census={}
    for band in ("g","r"):
        rows=[];census={}
        def count(reason):census[reason]=census.get(reason,0)+1
        for i,s in enumerate(catalog):
            rad=float(np.linalg.norm(loc[i]))
            if not 120<=rad<=600:count("OUTSIDE_STELLAR_FIELD");continue
            if s["type"]!="PSF" or s["ref_cat"]!="G3" or s["ref_id"]<=0 or counts[s["ref_id"]]!=1 or s["gaia_duplicated_source"]:
                count("IDENTITY");continue
            if not s["catalog_edge_guard"] or s["fitbits"]&FIT_REJECT_BITS or s["maskbits"]&(MASK_REJECT_BITS|sum(1<<b for b in SATURATION_BITS[band])):
                count("CATALOG_GUARD_OR_MASK");continue
            flux=s["model_fluxes_nMgy"][band];iv=s["model_flux_ivars"][band]
            if flux is None or iv is None or flux<=0 or iv<=0 or flux*np.sqrt(iv)<50:
                count("CATALOG_SNR");continue
            mag=22.5-2.5*np.log10(flux)
            if not 15<=mag<=20:count("CATALOG_MAG");continue
            contam=False
            for j in tree.query_ball_point(loc[i],20.):
                if j==i:continue
                t=catalog[j];tf=t["model_fluxes_nMgy"][band];ti=t["model_flux_ivars"][band]
                if tf is None or ti is None or ti<=0 or (tf>.02*flux and tf*np.sqrt(ti)>=5):
                    contam=True;break
            if contam:count("CATALOG_NEIGHBOR");continue
            rows.append(dict(gaia_id=str(s["ref_id"]),ra_deg=s["ra_deg"],dec_deg=s["dec_deg"],
                brick=s["brick"],objid=s["objid"],tractor_flux_nMgy=flux,tractor_mag=float(mag),
                target_distance_arcsec=rad))
            count("SELECTED")
        selected[band]=rows;selection_census[band]=census
    results=[]
    for exp,(band,ccd,hdu) in F9C_PILOT.items():
        p0=pre[exp]
        if (p0["band"],p0["ccdname"],p0["hdu"])!=(band,ccd,hdu):raise ValueError("F9e identity differs")
        with ExitStack() as stack:
            hdus=[];ws=[];headers=[]
            for role in ("ooi","oow","ood"):
                item=rr[exp,role];hdul=stack.enter_context(fits.open(root/item["relative_path"],mode="readonly",memmap=True))
                hdul.verify("exception");h=hdul[hdu];bok_header_identity(hdul[0].header,h.header,item)
                if tuple(h.shape)!=(4096,4032):raise ValueError("Pilot shape differs")
                w=WCS(h.header,relax=True).celestial
                hdus.append(h);ws.append(w);headers.append(dict(w.to_header(relax=True)))
            if any(h!=headers[0] for h in headers[1:]):raise ValueError("Triplet WCS differs")
            stars=[]
            for s in selected[band]:
                try:measurement=f9f_star_stamp(hdus,ws[0],s,p0["ccdzpt"],hdus[0].shape)
                except (ValueError,RuntimeError,AssertionError) as exc:
                    measurement=dict(status="HOLD_NUMERICAL",error=str(exc))
                stars.append(dict(**s,**measurement))
            results.append(dict(expnum=exp,band=band,stars=stars,
                accepted=sum(s["status"]=="CONDITIONAL_STAR_MEASUREMENT" for s in stars)))
            print("CCD-F9f",exp,band,results[-1]["accepted"],"/",len(stars),flush=True)
    pairs={}
    for band in ("g","r"):
        a0,a1=[q for q in results if q["band"]==band]
        aa={s["gaia_id"]:s for s in a0["stars"] if s["status"]=="CONDITIONAL_STAR_MEASUREMENT"}
        bb={s["gaia_id"]:s for s in a1["stars"] if s["status"]=="CONDITIONAL_STAR_MEASUREMENT"}
        same=[]
        for k in sorted(aa.keys()&bb.keys()):
            x,y=aa[k],bb[k];F=np.array(x["flux_nMgy"]);G=np.array(y["flux_nMgy"])
            ok=(F>0)&(G>0);delta=[float(-2.5*np.log10(g/f)) if good else None for f,g,good in zip(F,G,ok)]
            same.append(dict(gaia_id=k,delta_mag_second_minus_first=delta,
                centroid_offset_difference_arcsec=(np.array(y["centroid_offset_arcsec"])-x["centroid_offset_arcsec"]).tolist()))
        stats=[]
        for i,r in enumerate(F9F_RADII):
            v=np.array([s["delta_mag_second_minus_first"][i] for s in same if s["delta_mag_second_minus_first"][i] is not None])
            stats.append(dict(radius_arcsec=r,count=len(v),median=float(np.median(v)) if len(v) else None,
                mad_sigma=float(1.4826*np.median(abs(v-np.median(v)))) if len(v) else None))
        pairs[band]=dict(first=a0["expnum"],second=a1["expnum"],stars=same,statistics=stats,
            status="CONDITIONAL_PAIR_DIAGNOSTIC" if len(same)>=5 else "HOLD_TOO_FEW_COMMON_STARS")
    verify()
    for name,(pth,sha) in parents.items():
        if digest(pth)!=sha:raise RuntimeError("Parent changed: "+name)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out=dict(stage="CCD-F9f",git_commit=commit,git_dirty=False,science_adopted=False,
        originals_unchanged=True,calibration_adopted=False,psf_adopted=False,
        independent_validation=False,physical_wings_validated=False,self_test_pass=True,
        static_mask_applied=False,shotnoise_correction_applied=False,amp_correction_applied=False,
        astrometric_correction_applied=False,parent_sha256={k:v[1] for k,v in parents.items()},
        catalog_hashes=cat_hashes,selection_census=selection_census,radii_arcsec=F9F_RADII,
        exposures=results,pairs=pairs,
        policy="Fixed Gaia DR3/Tractor primary PSF selection in local 120-600 arcsec field, finite catalogue isolation, no external query or ratio-based clipping. Native strict CP-zero support, 8x8 aperture midpoint weights, finite growth to 8 arcsec after local 12-18 arcsec median sky. Conditional input white covariance excludes sky/shotnoise/calibration uncertainty; split-sky stress only. Same-band paired finite flux ratios not absolute zeropoint or PSF wing calibration. No source-specific masking beyond isolation and CP, no static/amp/astrometric corrections. No galaxy fit or science adoption.")
    dest=root/("ccd-f9f-90prime-stellar-pairs-"+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")+".json")
    with dest.open("x",encoding="utf-8") as f:json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0


F9F_SHA="18bdb749438312b4402f9e2b3664137bb09165fba287684093cbcf828ce35ccb"
F9G_TOTAL_SHA="82e303ff375228c8e91a6bde8de4f5e17a6f17a9cb681ac8070b8b76ab50cd41"
F9G_SCENE_SHA="425c258cb6ffb25b4260d56678d3e65260f274269bb36acf91b09a4bf6df5396"
F9G_EDGES=(0.,5.,10.,20.,30.,40.,50.,60.,75.)


def f9g_sky(image,area,keep,e,n,*,min_cell_area=200.):
    import numpy as np
    from scipy.optimize import least_squares
    keys=np.column_stack((np.floor(e[keep]/20.),np.floor(n[keep]/20.))).astype(int)
    if not len(keys):return dict(status="HOLD_SKY_COVERAGE",blocks=[],models={})
    k,j=np.unique(keys,axis=0,return_inverse=True)
    A=np.bincount(j,weights=area[keep])
    y=np.bincount(j,weights=image[keep])/A
    E=np.bincount(j,weights=e[keep]*area[keep])/A
    N=np.bincount(j,weights=n[keep]*area[keep])/A
    C=np.bincount(j);ok=A>=min_cell_area
    k,A,y,E,N,C=[a[ok] for a in (k,A,y,E,N,C)]
    q=(k[:,0]>=0).astype(int)+2*(k[:,1]>=0).astype(int)
    counts=[int(np.count_nonzero(q==i)) for i in range(4)]
    blocks=[dict(cell=a.tolist(),area_arcsec2=float(b),count=int(c),mean_SB=float(d),
                 east=float(x),north=float(z),quadrant=int(v)) for a,b,c,d,x,z,v in zip(k,A,C,y,E,N,q)]
    if len(y)<12 or min(counts)<2:
        return dict(status="HOLD_SKY_COVERAGE",blocks=blocks,quadrant_counts=counts,models={})
    models={}
    for fold in ("full","0","1","2","3"):
        train=np.ones(len(y),bool) if fold=="full" else q!=int(fold)
        test=~train
        for fam,m in (("constant",1),("plane",3)):
            X=np.column_stack((np.ones(len(y)),E/100.,N/100.))[:,:m]
            tag=fold+":"+fam
            if train.sum()<8 or np.linalg.matrix_rank(X[train])!=m:
                models[tag]=dict(status="HOLD_SKY_RANK");continue
            med=float(np.median(y[train]));sd=max(1e-10,float(1.4826*np.median(abs(y[train]-med))))
            f=least_squares(lambda p:X[train]@p-(y[train]-med)/sd,np.zeros(m),loss="soft_l1",f_scale=2.)
            coef=f.x*sd;coef[0]+=med;r=y-X@coef
            models[tag]=dict(status="CONDITIONAL_SKY" if f.success else "HOLD_SKY_FIT",
                coefficients_SB=coef.tolist(),scale_SB=sd,n_train=int(train.sum()),n_test=int(test.sum()),
                train_mae_SB=float(np.mean(abs(r[train]))),
                test_mae_SB=float(np.mean(abs(r[test]))) if test.any() else None,
                test_signed_mean_SB=float(np.mean(r[test])) if test.any() else None)
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",blocks=blocks,quadrant_counts=counts,models=models)


def f9g_ring(W,area,image,ivar,keep,bg):
    import numpy as np
    R=W[:,keep];A=R@area[keep]
    F=R@(image[keep]-bg[keep]*area[keep]);C=(R/ivar[keep])@R.T
    return dict(signed_ring_flux_nMgy=F.tolist(),retained_ring_area_arcsec2=A.tolist(),
        mean_ring_SB_nMgy_arcsec2=[float(f/a) if a>0 else None for f,a in zip(F,A)],
        white_ring_covariance_nMgy2=C.tolist(),signed_cumulative_flux_nMgy=np.cumsum(F).tolist())


def f9g_self_test():
    import numpy as np
    p=f9g_ring(np.array([[1.,.5,0.],[0.,.5,1.]]),np.array([1.,2.,1.]),
        np.array([1.,5.,999.]),np.array([4.,1.,0.]),np.array([True,True,False]),np.full(3,2.))
    np.testing.assert_allclose(p["signed_ring_flux_nMgy"],[-.5,.5])
    np.testing.assert_allclose(p["retained_ring_area_arcsec2"],[2.,1.])
    np.testing.assert_allclose(p["white_ring_covariance_nMgy2"],[[.5,.25],[.25,.25]])
    e,n=np.meshgrid(np.arange(-190.,191.),np.arange(-190.,191.))
    y=4.+.02*e/100.-.03*n/100.;area=np.ones_like(y)
    sky=f9g_sky(y,area,np.ones_like(y,bool),e,n)
    for k,v in sky["models"].items():
        if k.endswith(":plane"):np.testing.assert_allclose(v["coefficients_SB"],[4.,.02,-.03],atol=1e-8)
    return True


def f9g_window(w,shape,target):
    import numpy as np
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    p=SkyCoord(*target,unit="deg")
    r=p.directional_offset_by(np.arange(720)*u.deg/2,210*u.arcsec)
    x,y=w.world_to_pixel(r);tx,ty=w.world_to_pixel(p)
    if not np.isfinite([x,y]).all() or not np.isfinite([tx,ty]).all():raise ValueError("Nonfinite crop")
    ny,nx=shape
    return (max(0,int(np.floor(min(x.min(),tx)))-8),max(0,int(np.floor(min(y.min(),ty)))-8),
            min(nx,int(np.ceil(max(x.max(),tx)))+9),min(ny,int(np.ceil(max(y.max(),ty)))+9))


def f9g_grid(w,win,shape,target,node,image,ivar,valid,cat,scale,*,capture=False):
    import numpy as np
    from lsbpipe.geometry import sky_fractional_aperture_weights
    x0,y0,x1,y1=win;yy,xx=np.mgrid[y0:y1,x0:x1]
    ra0,dec0=target
    def offsets(x,y):
        a,b=w.all_pix2world(x,y,0)
        return ((a-ra0+180.)%360.-180.)*np.cos(np.deg2rad(dec0))*3600.,(b-dec0)*3600.
    e,n=offsets(xx,yy);rho=np.hypot(e,n)
    for edge,physical in ((rho[0],y0==0),(rho[-1],y1==shape[0]),(rho[:,0],x0==0),(rho[:,-1],x1==shape[1])):
        if not physical and edge.min()<210.:raise ValueError("Artificial crop clips sky")
    cy,cx=np.mgrid[y0:y1+1,x0:x1+1];ce,cn=offsets(cx-.5,cy-.5)
    a,b,c,d=[(ce[s],cn[s]) for s in (np.s_[:-1,:-1],np.s_[:-1,1:],np.s_[1:,1:],np.s_[1:,:-1])]
    def cross(u,v):return u[0]*v[1]-u[1]*v[0]
    def delta(u,v):return u[0]-v[0],u[1]-v[1]
    area=.5*abs(cross(delta(b,a),delta(c,a))+cross(delta(c,a),delta(d,a)))
    if not np.isfinite(area).all() or np.any(area<=0):raise ValueError("Invalid area")
    geo=sky_fractional_aperture_weights(xx,yy,e,n,node,F9G_EDGES,offsets,subpixels=(8,))
    ids=geo["flat_indices"];W=np.diff(geo["weights"]["8"],axis=0,prepend=0.)
    np.testing.assert_allclose(area.ravel()[ids],geo["pixel_area_arcsec2"],rtol=1e-8,atol=1e-10)
    p=np.deg2rad(node[3]);de=e-node[0];dn=n-node[1]
    rad=np.hypot(de*np.sin(p)+dn*np.cos(p),(de*np.cos(p)-dn*np.sin(p))/node[2])
    if not (image.shape==ivar.shape==valid.shape==area.shape):raise ValueError("Grid shape differs")
    valid=valid&np.isfinite(image)&np.isfinite(ivar)&(ivar>0)
    geom=np.pi*node[2]*np.diff(np.array(F9G_EDGES)**2)
    result=dict(window=list(win),pixel_area_range_arcsec2=[float(area.min()),float(area.max())],
        geometric_ring_area_arcsec2=geom.tolist(),imaged_ring_area_arcsec2=(W@area.ravel()[ids]).tolist(),cases={})
    paired={};target_masks={};sky_masks={}
    for guard in (4.5,9.):
        veto=np.zeros(e.shape,bool);sky_veto=veto.copy()
        for s in cat:
            x=((s["ra_deg"]-ra0+180)%360-180)*np.cos(np.deg2rad(dec0))*3600.
            y=(s["dec_deg"]-dec0)*3600.
            r=max(guard,3.*max(0.,float(s["shape_r_arcsec"] or 0.)))
            if np.hypot(x,y)>210.+r+1.:continue
            m=(e-x)**2+(n-y)**2<r*r;sky_veto|=m
            if not (s["source_brick"]=="1508p682" and int(s["objid"])==3540):veto|=m
        keep=valid&~veto;v=keep.ravel()[ids]
        if capture:
            target_masks[guard]=keep;sky_masks[guard]=valid&~sky_veto
        for inner in (120.,150.):
            key=str(guard)+":"+str(inner)
            sk=valid&~sky_veto&(rho>=inner)&(rho<=210.)
            fit=f9g_sky(image,area,sk,e,n);row=dict(sky_pixels=int(sk.sum()),sky=fit,profiles={})
            result["cases"][key]=row
            for tag,m in fit["models"].items():
                if m["status"]!="CONDITIONAL_SKY":continue
                c=m["coefficients_SB"];bg=np.full(e.shape,c[0])
                if len(c)==3:bg+=c[1]*e/100.+c[2]*n/100.
                p=f9g_ring(W,area.ravel()[ids],image.ravel()[ids],ivar.ravel()[ids],v,bg.ravel()[ids])
                p["retained_fraction_of_geometric_ring"]=(np.array(p["retained_ring_area_arcsec2"])/geom).tolist()
                p["hypothetical_scale"]=scale
                p["scaled_signed_ring_flux_nMgy"]=(np.array(p["signed_ring_flux_nMgy"])*scale).tolist()
                row["profiles"][tag]=p
                if tag.startswith("full:"):paired[key+":"+tag]=(keep,(image-bg*area)/area)
    out=dict(w=w,win=win,rho=rho,rad=rad,profiles=result,paired=paired)
    if capture:out.update(raw_SB=image/area,area=area,east=e,north=n,target_masks=target_masks,sky_masks=sky_masks,raw_image=image,ivar=ivar)
    return out


def f9g_pair(a,b,sa,sb):
    import numpy as np
    from benchmark_bk5n_ccd_matched import pair_geometry
    try:yy,xx,iy,ix,dist=pair_geometry(a["w"],b["w"],a["win"],b["win"],a["rho"],b["rho"])
    except ValueError as exc:return dict(status="HOLD_PAIR_GEOMETRY",reason=str(exc),cases={})
    out={}
    for tag in sorted(set(a["paired"])&set(b["paired"])):
        ma,fa=a["paired"][tag];mb,fb=b["paired"][tag]
        good=ma[iy,ix]&mb[yy,xx];ra=a["rad"][iy,ix];rb=b["rad"][yy,xx]
        va=fa[iy,ix];vb=fb[yy,xx];rings=[]
        for lo,hi in zip(F9G_EDGES[:-1],F9G_EDGES[1:]):
            m=good&(ra>=lo)&(ra<hi)&(rb>=lo)&(rb<hi)
            n=int(m.sum());row=dict(lo_arcsec=lo,hi_arcsec=hi,pairs=n)
            if n:
                A=float(va[m].mean());B=float(vb[m].mean())
                row.update(first_mean_SB=A,second_mean_SB=B,second_minus_first_SB=B-A,
                           scaled_second_minus_first_SB=sb*B-sa*A,max_separation_arcsec=float(dist[m].max()))
            rings.append(row)
        out[tag]=rings
    return dict(status="DIAGNOSTIC_NOT_ADOPTED" if out else "HOLD_NO_COMMON_SKY_CASE",cases=out)


F9G_SHA="7df3389542746eb1326254a31638588a2eb4959ed45b951f2cc220dfd2245ca4"


def f9h_replay(a,b,path="root"):
    """Frozen F9g result must survive the optional additional diagnostic."""
    import numpy as np
    if isinstance(a,dict):
        if not isinstance(b,dict) or set(a)!=set(b):raise ValueError("Replay keys "+path)
        for k in a:f9h_replay(a[k],b[k],path+"/"+str(k))
    elif isinstance(a,(tuple,list)):
        if not isinstance(b,(tuple,list)) or len(a)!=len(b):raise ValueError("Replay length "+path)
        for i,(x,y) in enumerate(zip(a,b)):f9h_replay(x,y,path+"/"+str(i))
    elif isinstance(a,float):
        if isinstance(b,bool) or not isinstance(b,(float,int)) or not np.isclose(a,b,rtol=1e-8,atol=1e-9):
            raise ValueError("Replay float "+path)
    elif a!=b:raise ValueError("Replay value "+path)


def f9h_rings(delta,background,good,ra,rb):
    import numpy as np
    out=[]
    for lo,hi in zip(F9G_EDGES[:-1],F9G_EDGES[1:]):
        m=good&(ra>=lo)&(ra<hi)&(rb>=lo)&(rb<hi)
        count=int(m.sum())
        row=dict(lo_arcsec=lo,hi_arcsec=hi,pairs=count)
        if count:
            D=float(delta[m].mean());S=float(background[m].mean());R=float((delta[m]-background[m]).mean())
            np.testing.assert_allclose(R,D-S,rtol=1e-9,atol=1e-11)
            row.update(raw_difference_SB=D,predicted_differential_sky_SB=S,residual_difference_SB=R)
        out.append(row)
    return out


def f9h_self_test():
    import numpy as np
    e,n=np.meshgrid(np.arange(-190.,191.),np.arange(-190.,191.))
    e=e.ravel();n=n.ravel();A=np.full(len(e),.5)
    delta=2.+.03*e/100.-.02*n/100.
    # Known affine field with sky-only training and a disjoint signed signal.
    r=np.hypot(e,n);sky=(r>=120.)&(r<=210.);target=r<75.
    delta=delta.copy();delta[target]-=.004
    f=f9g_sky(delta*A,A,sky,e,n,min_cell_area=100.)
    assert f["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    for tag,m in f["models"].items():
        if tag.endswith(":plane"):
            assert m["status"]=="CONDITIONAL_SKY"
            np.testing.assert_allclose(m["coefficients_SB"],[2.,.03,-.02],atol=1e-8)
            c=m["coefficients_SB"];bg=c[0]+c[1]*e/100.+c[2]*n/100.
            rings=f9h_rings(delta,bg,target,r,r)
            for row in rings:
                assert row["pairs"]>0
                np.testing.assert_allclose(row["residual_difference_SB"],-.004,atol=1e-8)
    return True


def f9h_pair(a,b,scale,baseline):
    """External common-center differential field; no absolute sky solution."""
    import numpy as np
    from benchmark_bk5n_ccd_matched import pair_geometry
    try:yy,xx,iy,ix,dist=pair_geometry(a["w"],b["w"],a["win"],b["win"],a["rho"],b["rho"])
    except ValueError as exc:return dict(status="HOLD_PAIR_GEOMETRY",reason=str(exc),cases={})
    ea,na=a["east"][iy,ix],a["north"][iy,ix]
    eb,nb=b["east"][yy,xx],b["north"][yy,xx]
    e=(ea+eb)/2.;n=(na+nb)/2.
    A=np.minimum(a["area"][iy,ix],b["area"][yy,xx])
    ca,cb=a["rho"][iy,ix],b["rho"][yy,xx]
    ra,rb=a["rad"][iy,ix],b["rad"][yy,xx]
    va,vb=a["raw_SB"][iy,ix],b["raw_SB"][yy,xx]
    cases={}
    for guard in (4.5,9.):
        good=a["target_masks"][guard][iy,ix]&b["target_masks"][guard][yy,xx]
        safe=a["sky_masks"][guard][iy,ix]&b["sky_masks"][guard][yy,xx]
        for inner in (120.,150.):
            key=str(guard)+":"+str(inner)
            sky=safe&(ca>=inner)&(cb>=inner)&(ca<=210.)&(cb<=210.)
            assert not np.any(sky&good&(ra<75.)&(rb<75.))
            row=dict(common_sky_pairs=int(sky.sum()),sky_sampling_area_proxy_arcsec2=float(A[sky].sum()),
                     sky_max_separation_arcsec=float(dist[sky].max()) if sky.any() else None,hypotheses={})
            cases[key]=row
            for label,s in (("original",1.),("stellar_relative",scale)):
                delta=s*vb-va
                f=f9g_sky(delta*A,A,sky,e,n,min_cell_area=100.)
                rec=dict(second_scale=s,sky=f,profiles={})
                row["hypotheses"][label]=rec
                for tag,m in f["models"].items():
                    if m["status"]!="CONDITIONAL_SKY":continue
                    c=m["coefficients_SB"];bg=np.full(e.shape,c[0])
                    if len(c)==3:bg+=c[1]*e/100.+c[2]*n/100.
                    rings=f9h_rings(delta,bg,good,ra,rb)
                    prior=baseline["cases"].get(key+":"+tag)
                    if prior is not None:
                        for r,p in zip(rings,prior):
                            if r["pairs"]!=p["pairs"]:raise ValueError("F9g target pair census differs")
                            if r["pairs"]:
                                r["separate_sky_residual_difference_SB"]=p["second_minus_first_SB" if label=="original" else "scaled_second_minus_first_SB"]
                    rec["profiles"][tag]=rings
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",reciprocal_pairs=int(len(dist)),
                max_separation_arcsec=float(dist.max()),cases=cases)


F9H_SHA="4eb19b963ea6932a417ddb34996e678197397cc28f8b0bc986544b2d58e57bf4"


def f9i_inputs(grid,target):
    """Crop around the entire target aperture with ample local WCS guard."""
    import numpy as np
    yy,xx=np.nonzero(grid["rad"]<=80.)
    if not len(xx):raise ValueError("No aperture pixels")
    shape=grid["rad"].shape
    x0=max(0,int(xx.min())-8);x1=min(shape[1],int(xx.max())+9)
    y0=max(0,int(yy.min())-8);y1=min(shape[0],int(yy.max())+9)
    sl=np.s_[y0:y1,x0:x1]
    ox=grid["win"][0]+x0;oy=grid["win"][1]+y0
    w=grid["w"];ra0,dec0=target;factor=np.cos(np.deg2rad(dec0))*3600.
    def forward(x,y):
        ra,dec=w.all_pix2world(x+ox,y+oy,0)
        return ((ra-ra0+180.)%360.-180.)*factor,(dec-dec0)*3600.
    def inverse(e,n):
        x,y=w.all_world2pix((ra0+e/factor)%360.,dec0+n/3600.,0)
        return x-ox,y-oy
    case=grid["profiles"]["cases"]["4.5:120.0"]
    fit=case["sky"]["models"].get("full:plane")
    if fit is None or fit["status"]!="CONDITIONAL_SKY":raise ValueError("No frozen plane")
    c=fit["coefficients_SB"]
    bg=c[0]+c[1]*grid["east"][sl]/100.+c[2]*grid["north"][sl]/100.
    image=grid["raw_image"][sl]-bg*grid["area"][sl]
    return dict(corrected=image,valid=grid["target_masks"][4.5][sl],
                inverse_variance=grid["ivar"][sl],pixel_to_offsets=forward,offsets_to_pixel=inverse)


def f9i_common(grids,target,node,scales):
    import numpy as np
    from lsbpipe.profiles import measure_common_native_apertures
    inputs={name:f9i_inputs(grid,target) for name,grid in grids.items()}
    cases={}
    for n in (8,16):
        z=measure_common_native_apertures(inputs,node,F9G_EDGES,subpixels=n,common_area_rtol=.01)
        for name,entry in z["bands"].items():
            if n==8:
                p=grids[name]["profiles"]["cases"]["4.5:120.0"]["profiles"]["full:plane"]
                for a,b in (("ring_flux_nMgy","signed_ring_flux_nMgy"),
                            ("ring_area_arcsec2","retained_ring_area_arcsec2"),
                            ("ring_white_covariance_nMgy2","white_ring_covariance_nMgy2")):
                    np.testing.assert_allclose(entry["independent"][a],p[b],atol=1e-8,rtol=1e-8)
            for rec in entry.values():
                flux=rec["ring_flux_nMgy"];area=rec["ring_area_arcsec2"]
                rec["signed_mean_ring_SB"]=[float(f/a) if a>0 else None for f,a in zip(flux,area)]
                rec["hypothetical_scale"]=scales.get(name,1.)
        cases[str(n)]=z
    # Gate common-area agreement independently from quadrature convergence.
    a,b=cases["8"],cases["16"]
    convergence={}
    for name in inputs:
        r,s=a["bands"][name]["common"],b["bands"][name]["common"]
        convergence[name]=dict(delta_ring_flux_nMgy=s["ring_flux_nMgy"]-r["ring_flux_nMgy"],
              delta_ring_area_arcsec2=s["ring_area_arcsec2"]-r["ring_area_arcsec2"])
    def plain(obj):
        if isinstance(obj,np.ndarray):return obj.tolist()
        if isinstance(obj,np.generic):return obj.item()
        if isinstance(obj,dict):return {k:plain(v) for k,v in obj.items()}
        if isinstance(obj,(tuple,list)):return [plain(v) for v in obj]
        return obj
    return plain(dict(status="DIAGNOSTIC_NOT_ADOPTED",own_q8_replay_pass=True,
                      cases=cases,convergence=convergence))


F9I_SHA="a370de51a1452c934946637a57b956fa3008013a3b51225d92ce69860cf55670"


def f9j_density(r2,w,beta):
    import numpy as np
    a=w/(2*np.sqrt(np.expm1(np.log(2.)/beta)))
    return (beta-1)/(np.pi*a*a)*np.exp(-beta*np.log1p(r2/(a*a)))


def f9j_star(hdus,w,star,zpt):
    """Pixel-integrated circular Moffat, fixed F9f center and sky."""
    import numpy as np
    from scipy.optimize import least_squares
    from lsbpipe.geometry import sky_fractional_aperture_weights
    replay=f9f_star_stamp(hdus,w,star,zpt,hdus[0].shape)
    if replay["status"]!="CONDITIONAL_STAR_MEASUREMENT":raise ValueError("F9f star no longer admitted")
    for k in ("catalog_xy_pix","centroid_offset_arcsec","sky_nMgy_pix","flux_nMgy","white_covariance_nMgy2"):
        np.testing.assert_allclose(replay[k],star[k],rtol=1e-8,atol=1e-9)
    px,py=star["catalog_xy_pix"];ix,iy=int(np.floor(px+.5)),int(np.floor(py+.5))
    x0,x1,y0,y1=ix-52,ix+53,iy-52,iy+53
    yy,xx=np.mgrid[y0:y1,x0:x1];ra,dec=star["ra_deg"],star["dec_deg"]
    de,dn=star["centroid_offset_arcsec"]
    def offset(x,y):
        a,b=w.all_pix2world(x,y,0)
        return ((a-ra+180.)%360.-180.)*np.cos(np.deg2rad(dec))*3600.,(b-dec)*3600.
    e,n=offset(xx,yy)
    des=sky_fractional_aperture_weights(xx,yy,e,n,[de,dn,1.,0.],[0.,*F9F_RADII],offset,subpixels=(8,))
    ids=des["flat_indices"];W=des["weights"]["8"];A=des["pixel_area_arcsec2"]
    im,iv,v,_=bok_provisional_nanomaggies(*[np.asarray(h.section[y0:y1,x0:x1]) for h in hdus],zpt)
    keep=(W[-1]>0)&v.ravel()[ids]
    if not np.array_equal(keep,W[-1]>0):raise ValueError("Frozen star support differs")
    ids=ids[keep];A=A[keep];W=W[:,keep]
    x=xx.ravel()[ids];y=yy.ravel()[ids];D=im.ravel()[ids]-star["sky_nMgy_pix"]
    weight=iv.ravel()[ids];sw=np.sqrt(weight)
    r2={}
    for q in (4,8):
        u=(np.arange(q)+.5)/q-.5
        r2[q]=np.array([(a-de)**2+(b-dn)**2 for dy in u for dx in u for a,b in [offset(x+dx,y+dy)]])
    def prediction(p,q):
        return A*f9j_density(r2[q],*p).mean(axis=0)
    def evaluate(p,q):
        t=prediction(p,q);amp=max(0.,float((t*weight)@D/((t*weight)@t)))
        m=t*amp;F=W@m
        return dict(amplitude_infinite_model_nMgy=amp,finite_growth=(F/F[-1]).tolist(),
                    conditional_weighted_rms=float(np.sqrt(np.mean((sw*(D-m))**2)))) if amp>0 and F[-1]>0 else None
    fits={}
    for q in (4,8):
        def residual(p):
            t=prediction(p,q);amp=max(0.,float((t*weight)@D/((t*weight)@t)))
            return sw*(amp*t-D)
        fit=least_squares(residual,[1.5,3.],bounds=([.3,1.05],[5.,15.]),
                         loss="linear",max_nfev=120,ftol=1e-9,xtol=1e-9,gtol=1e-9)
        p=fit.x
        ok=fit.success and not np.any(fit.active_mask) and np.all(p>[.3001,1.0501]) and np.all(p<[4.9999,14.9999])
        result=evaluate(p,q)
        fits[str(q)]=dict(status="CONDITIONAL_PIXEL_FIT" if ok and result is not None else "HOLD_PIXEL_FIT",
                          parameters=p.tolist(),nfev=int(fit.nfev),diagnostics=result)
    return fits,evaluate


def f9j_stars(hdus,w,cohort,zpt,target):
    import numpy as np
    rows=[];predict={}
    for star in cohort:
        if star["status"]!="CONDITIONAL_STAR_MEASUREMENT":continue
        key=star["gaia_id"]
        fits,ev=f9j_star(hdus,w,star,zpt)
        rows.append(dict(gaia_id=key,ra_deg=star["ra_deg"],dec_deg=star["dec_deg"],
                         measured_growth=star["finite_growth_fraction"],fits=fits))
        # Retain only the small per-star predictor closure, never a FITS handle.
        predict[key]=ev
    good=[r for r in rows if r["fits"]["8"]["status"]=="CONDITIONAL_PIXEL_FIT"]
    ra,dec=target
    loc=np.array([[((r["ra_deg"]-ra+180)%360-180)*np.cos(np.deg2rad(dec))*3600.,
                   (r["dec_deg"]-dec)*3600.] for r in good]).reshape(-1,2)
    params=np.array([r["fits"]["8"]["parameters"] for r in good]).reshape(-1,2)
    if len(good)<9:return dict(status="HOLD_TOO_FEW_PIXEL_FITS",stars=rows)
    loo=[]
    for i,r in enumerate(good):
        d=np.linalg.norm(loc-loc[i],axis=1);d[i]=np.inf
        idx=np.argsort(d,kind="stable")[:8];p=np.median(params[idx],axis=0)
        v=predict[r["gaia_id"]](p,8)
        if v is None:raise ValueError("Held-out amplitude not positive")
        truth=np.array(r["measured_growth"]);emp=np.median([good[j]["measured_growth"] for j in idx],axis=0)
        loo.append(dict(gaia_id=r["gaia_id"],training_ids=[good[j]["gaia_id"] for j in idx],
            parameters=p.tolist(),prediction=v,mean_abs_growth_error=float(np.mean(abs(np.array(v["finite_growth"])[:5]-truth[:5]))),
            empirical_mean_abs_growth_error=float(np.mean(abs(emp[:5]-truth[:5])))))
    idx=np.argsort(np.linalg.norm(loc,axis=1),kind="stable")[:8]
    p=np.median(params[idx],axis=0)
    med=float(np.median([r["mean_abs_growth_error"] for r in loo]))
    # Exploratory predeclared gate, not physical PSF certification.
    return dict(status="CONDITIONAL_FINITE_CORE" if med<=.015 else "HOLD_GROWTH_PREDICTION",
        stars=rows,held_out=loo,median_loo_growth_error=med,
        target_parameters=p.tolist(),target_training_ids=[good[j]["gaia_id"] for j in idx],
        target_training_distances_arcsec=np.linalg.norm(loc[idx],axis=1).tolist())


def f9j_render(item,node,pars,psf,step):
    """Render ONLY a smooth model; no observed-image interpolation."""
    import numpy as np
    from scipy.special import gammaincinv,gamma
    from scipy.signal import fftconvolve
    from scipy.interpolate import RegularGridInterpolator
    F,re,n=map(float,pars);E,N,q,pa=map(float,node);pa=np.deg2rad(pa)
    b=gammaincinv(2*n,.5);norm=F*b**(2*n)/(2*np.pi*q*re*re*n*gamma(2*n))
    def sb(e,y):
        de=e-E;dn=y-N
        R=np.hypot(de*np.sin(pa)+dn*np.cos(pa),(de*np.cos(pa)-dn*np.sin(pa))/q)
        return norm*np.exp(-b*(R/re)**(1/n))
    yy,xx=np.indices(item["corrected"].shape,dtype=float)
    forward=item["pixel_to_offsets"];e,y=forward(xx,yy)
    # Explicit padding outside every native crop, for finite 8 arcsec support.
    L=int(np.ceil((max(np.max(abs(e)),np.max(abs(y)))+12.)/step))
    axis=np.arange(-L,L+1)*step;X,Y=np.meshgrid(axis,axis)
    field=sb(X,Y)
    if psf is not None:
        K=int(np.ceil(8./step));t=np.arange(-K,K+1)*step
        U,V=np.meshgrid(t,t);r2=U*U+V*V
        kernel=np.where(r2<=64.,f9j_density(r2,*psf),0.)
        kernel/=kernel.sum()
        field=fftconvolve(field,kernel,mode="same")
    interp=RegularGridInterpolator((axis,axis),field,bounds_error=True)
    # Corner quadrilateral area, same local chart as the aperture operator.
    cy,cx=np.indices((yy.shape[0]+1,yy.shape[1]+1),dtype=float);ce,cn=forward(cx-.5,cy-.5)
    a,b,c,d=[(ce[z],cn[z]) for z in (np.s_[:-1,:-1],np.s_[:-1,1:],np.s_[1:,1:],np.s_[1:,:-1])]
    def cross(u,v):return u[0]*v[1]-u[1]*v[0]
    def diff(u,v):return u[0]-v[0],u[1]-v[1]
    A=.5*abs(cross(diff(b,a),diff(c,a))+cross(diff(c,a),diff(d,a)))
    if not np.isfinite(A).all() or np.any(A<=0):raise ValueError("Invalid model pixel area")
    out=np.zeros_like(A);u=(np.arange(4)+.5)/4-.5
    for dy in u:
        for dx in u:
            e,y=forward(xx+dx,yy+dy)
            out+=interp((y,e))
    return A*out/16.


def f9j_forward(grids,target,node,pars,stars,prior,scales):
    import numpy as np
    from lsbpipe.profiles import measure_common_native_apertures
    if any(v["status"]!="CONDITIONAL_FINITE_CORE" for v in stars.values()):
        return dict(status="HOLD_STELLAR_CORE")
    items={k:f9i_inputs(v,target) for k,v in grids.items()}
    def measure(inputs):
        z=measure_common_native_apertures(inputs,node,F9G_EDGES,subpixels=8,common_area_rtol=.01)
        if not np.all(z["common_ring_area_gate"]) or not np.all(z["common_cumulative_area_gate"]):
            raise ValueError("Common support area gate")
        return z["bands"]
    # Reproduce actual observed F9i q8. Coadd is a mask, not a PSF prediction.
    data=measure(items)
    for name,v in data.items():
        for k in ("independent","common"):
            for field,a in v[k].items():
                np.testing.assert_allclose(a,prior["bands"][name][k][field],atol=1e-8,rtol=1e-8)
    models={};convergence={}
    for label in ("intrinsic","finite_core"):
        inp={}
        for name,item in items.items():
            if name=="coadd":im=np.zeros_like(item["corrected"])
            else:
                p=stars[name]["target_parameters"] if label=="finite_core" else None
                im=f9j_render(item,node,pars,p,.1)
                coarse=f9j_render(item,node,pars,p,.2)
                convergence[name+":"+label]=dict(max_abs_pixel_delta_nMgy=float(np.max(abs(im-coarse))),
                    sum_abs_pixel_delta_nMgy=float(np.sum(abs(im-coarse))))
            inp[name]=dict(item,corrected=im)
        out=measure(inp)
        models[label]={k:{"ring_flux_nMgy":out[k]["common"]["ring_flux_nMgy"].tolist(),
                          "ring_area_arcsec2":out[k]["common"]["ring_area_arcsec2"].tolist()}
                       for k in stars}
        for k in stars:np.testing.assert_allclose(out[k]["common"]["ring_area_arcsec2"],data[k]["common"]["ring_area_arcsec2"],atol=1e-8,rtol=1e-8)
    first,second=list(stars)
    def mean(r):return np.array(r["ring_flux_nMgy"])/np.array(r["ring_area_arcsec2"])
    A,B=[mean(data[k]["common"]) for k in (first,second)]
    result={}
    for label,v in models.items():
        a,b=[mean(v[k]) for k in (first,second)]
        result[label]=dict(predicted_first_SB=a.tolist(),predicted_second_SB=b.tolist(),
            predicted_difference_SB=(b-a).tolist(),
            original_residual_difference_SB=((B-A)-(b-a)).tolist(),
            stellar_scaled_residual_difference_SB=((scales[second]*B-A)-(b-a)).tolist())
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",observed_q8_replay_pass=True,
                first=first,second=second,observed_first_SB=A.tolist(),observed_second_SB=B.tolist(),
                model_parameters_total_re_n=pars,models=models,comparisons=result,render_convergence=convergence)


def f9j_self_test():
    import numpy as np
    from scipy.integrate import quad
    for w,b in ((1.4,2.6),(1.,2.4)):
        val=quad(lambda r:2*np.pi*r*f9j_density(r*r,w,b),0,np.inf)[0]
        np.testing.assert_allclose(val,1.,atol=1e-9)
        np.testing.assert_allclose(f9j_density((w/2)**2,w,b)/f9j_density(0.,w,b),.5,atol=1e-12)
    return True


def f9g_main():
    import io,zipfile
    import numpy as np
    from contextlib import ExitStack
    from astropy.io import fits
    from astropy.wcs import WCS
    from benchmark_bk5n_ccd_lineage import TARGET,REGION
    from lsbpipe.photometry.native_fits import load_native_legacy_quartet
    p=argparse.ArgumentParser(description="CCD-F9g / F9h native galaxy annuli and differential sky")
    p.add_argument("--ccd-f9g-report",type=Path)
    p.add_argument("--ccd-f9h-report",type=Path)
    p.add_argument("--ccd-f9i-report",type=Path)
    for name in ("directory","ccd-f9f-report","ccd-f9e-report","ccd-f9d-report",
                 "download-report","scene-report","asymptotic-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();root=a.directory.resolve(strict=True);repo=Path(__file__).resolve().parent.parent
    def git(*args):return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    parents={"ccd_f9f":(a.ccd_f9f_report,F9F_SHA),"ccd_f9e":(a.ccd_f9e_report,F9E_SHA),
             "ccd_f9d":(a.ccd_f9d_report,F9D_SHA),"download":(a.download_report,DOWNLOAD_SHA),
             "scene":(a.scene_report,F9G_SCENE_SHA),"asymptotic":(a.asymptotic_report,F9G_TOTAL_SHA)}
    data={k:frozen(pth,sha) for k,(pth,sha) in parents.items() if k not in ("scene","asymptotic")}
    def read_zip(key,member):
        pth,sha=parents[key];raw=pth.read_bytes()
        if hashlib.sha256(raw).hexdigest()!=sha:raise ValueError("Frozen "+key+" differs")
        with zipfile.ZipFile(io.BytesIO(raw)) as z:return json.loads(z.read(member))
    scene=read_zip("scene","scene-sky-report.json");total=read_zip("asymptotic","joint-scene.json")
    previous=None;common_parent=None;psf_parent=None
    if a.ccd_f9g_report is not None:
        previous=frozen(a.ccd_f9g_report,F9G_SHA)
        if (previous["stage"]!="CCD-F9g" or previous["git_commit"]!="7de3c38fe442a30aec66e4b9b4d80006647d37cb"
            or previous["git_dirty"] or not previous["originals_unchanged"] or not previous["self_test_pass"]
            or any(previous[k] for k in ("science_adopted","calibration_adopted","psf_adopted","sky_adopted","independent_validation","psf_matched","restoration_applied","uncertainty_calibrated"))
            or previous["parent_sha256"]!={k:v[1] for k,v in parents.items()}):raise ValueError("Unexpected F9g receipt")
        parents["ccd_f9g"]=(a.ccd_f9g_report,F9G_SHA)
        assert f9h_self_test()
    if a.ccd_f9h_report is not None:
        if previous is None:raise ValueError("F9i requires F9g and F9h")
        common_parent=frozen(a.ccd_f9h_report,F9H_SHA)
        if (common_parent["stage"]!="CCD-F9h" or common_parent["git_commit"]!="7b6d080f43818eb9fc95769f3a845a543b30d347"
            or common_parent["git_dirty"] or not common_parent["originals_unchanged"] or not common_parent["f9g_replay_pass"] or not common_parent["self_test_pass"]
            or any(common_parent[k] for k in ("science_adopted","calibration_adopted","psf_adopted","sky_adopted","independent_validation","psf_matched","restoration_applied","uncertainty_calibrated"))
            or common_parent["parent_sha256"]!={k:v[1] for k,v in parents.items()}):raise ValueError("Unexpected F9h receipt")
        for key in ("bands","geometry_node","edges_major_axis_arcsec","stellar_scale_sensitivity"):
            f9h_replay(common_parent[key],previous[key],key)
        parents["ccd_f9h"]=(a.ccd_f9h_report,F9H_SHA)
    if a.ccd_f9i_report is not None:
        if common_parent is None:raise ValueError("F9j requires F9g/h/i")
        psf_parent=frozen(a.ccd_f9i_report,F9I_SHA)
        if (psf_parent["stage"]!="CCD-F9i" or psf_parent["git_commit"]!="b6c230a38294f52bb7cc15129be6892ebc097adb"
            or psf_parent["git_dirty"] or not psf_parent["originals_unchanged"] or not psf_parent["self_test_pass"]
            or any(psf_parent[k] for k in ("science_adopted","calibration_adopted","psf_adopted","sky_adopted","independent_validation","psf_matched","restoration_applied","uncertainty_calibrated"))
            or psf_parent["parent_sha256"]!={k:v[1] for k,v in parents.items()}):raise ValueError("Unexpected F9i receipt")
        for key in ("bands","geometry_node","edges_major_axis_arcsec","stellar_scale_sensitivity","differential_sky"):
            f9h_replay(psf_parent[key],common_parent[key],key)
        parents["ccd_f9i"]=(a.ccd_f9i_report,F9I_SHA)
        assert f9j_self_test()
    old=data["ccd_f9f"];d=data["ccd_f9d"];pre={r["expnum"]:r for r in data["ccd_f9e"]["rows"]}
    if (old["git_commit"]!="d9bb043f3d132a5d7add27b3b5344b538db624b9"
        or old["git_dirty"] or old["science_adopted"] or old["calibration_adopted"]
        or not old["self_test_pass"] or not old["originals_unchanged"]
        or old["parent_sha256"]!={"ccd_f9e":F9E_SHA,"ccd_f9d":F9D_SHA,"download":DOWNLOAD_SHA}
        or not d["all_archive_bytes_verified"] or total["science_adopted"] or total["git_dirty"]
        or not total["originals_unchanged"] or total["parent_sha256"]["scene"]!=F9G_SCENE_SHA
        or total["parent_sha256"]["download"]!=DOWNLOAD_SHA or tuple(total["target"])!=TARGET):
        raise ValueError("Unexpected frozen receipt")
    node=total["total10f_fits"]["elliptical_dev:outer_profile:constant"]["geometry_node"]
    if total["brick"]!="1508p682" or tuple(scene["target"])!=TARGET:raise ValueError("Field differs")
    rr={(r["expnum"],r["role"]):r for r in d["results"]}
    originals={v["relative_path"]:v for v in data["download"]["results"]}
    if len(rr)!=12 or set(pre)!=set(F9C_PILOT) or len(originals)!=22:raise ValueError("Input census")
    def verify():
        for rel,v in originals.items():
            f=root/rel
            if f.is_symlink() or v["state"]!="DOWNLOADED" or f.stat().st_size!=v["size_bytes"] or digest(f)!=v["sha256"]:raise ValueError("Original differs: "+rel)
        for v in rr.values():
            path=root/v["relative_path"]
            if path.is_symlink() or not v["md5_verified"] or digest(path)!=v["sha256"] or digest(path,"md5")!=v["expected_md5"]:raise ValueError("Pilot bytes differ")
    verify();assert f9g_self_test()
    scales={};paired_scales={}
    for band in ("g","r"):
        pair=old["pairs"][band]
        if pair["status"]!="CONDITIONAL_PAIR_DIAGNOSTIC" or len(pair["stars"])<5:raise ValueError("Missing stellar pair diagnostic")
        med=float(np.median([s["delta_mag_second_minus_first"][-1] for s in pair["stars"]]))
        np.testing.assert_allclose(med,pair["statistics"][-1]["median"],atol=1e-12)
        scales[pair["first"]]=1.;scales[pair["second"]]=10.**(.4*med)
        paired_scales[band]=dict(first=pair["first"],second=pair["second"],median_delta_mag8=med,
                                hypothetical_second_scale=scales[pair["second"]],common_stars=len(pair["stars"]))
    result={};differential={};common_support={};stellar_cores={};forward_tests={}
    if psf_parent is not None:
        reference=total["total10f_fits"]["elliptical_dev:outer_profile:constant"]["supports"]["outer_complement"]["isophote_then_model"]["fits"]["white_plus_exp33p5_rho0p7:75:single"]
        frozen_pars=reference["parameters_total_re_n"]
        cohort={r["expnum"]:r["stars"] for r in old["exposures"]}
    for band in ("g","r"):
        cat=scene["bands"][band]["near_or_large_sources"];candidate=total["candidate_source"]
        if not any(s["source_brick"]==candidate["source_brick"] and int(s["objid"])==int(candidate["objid"]) for s in cat):cat=cat+[candidate]
        grids={}
        for exp,(b,ccd,hdu) in F9C_PILOT.items():
            if b!=band:continue
            with ExitStack() as stack:
                arrays=[];headers=[];ws=[];selected_hdus=[]
                for role in ("ooi","oow","ood"):
                    item=rr[exp,role];hdul=stack.enter_context(fits.open(root/item["relative_path"],mode="readonly",memmap=True))
                    hdul.verify("exception");h=hdul[hdu];bok_header_identity(hdul[0].header,h.header,item)
                    if tuple(h.shape)!=(4096,4032):raise ValueError("Pilot shape differs")
                    w=WCS(h.header,relax=True).celestial;ws.append(w);headers.append(dict(w.to_header(relax=True)))
                    if not arrays:win=f9g_window(w,h.shape,TARGET)
                    x0,y0,x1,y1=win;arrays.append(np.array(h.section[y0:y1,x0:x1],copy=True));selected_hdus.append(h)
                if any(h!=headers[0] for h in headers[1:]):raise ValueError("Triplet WCS differs")
                if psf_parent is not None:
                    stellar_cores[exp]=f9j_stars(selected_hdus,ws[0],cohort[exp],pre[exp]["ccdzpt"],TARGET)
                    print("CCD-F9j",exp,stellar_cores[exp]["status"],flush=True)
            im,iv,v,_=bok_provisional_nanomaggies(*arrays,pre[exp]["ccdzpt"]);del arrays
            grids[exp]=f9g_grid(ws[0],win,(4096,4032),TARGET,node,im,iv,v,cat,scales[exp],capture=previous is not None)
            print("CCD-F9g",exp,band,flush=True)
        frame=load_native_legacy_quartet(root,release="dr11",region=REGION,brick=total["brick"],band=band)
        cw=frame.wcs;cwin=f9g_window(cw,frame.shape,TARGET);x0,y0,x1,y1=cwin
        sl=np.s_[y0:y1,x0:x1];cshape=frame.shape
        ci=frame.image_nMgy[sl].copy();cv=frame.valid[sl].copy();ciw=frame.invvar_nMgy2[sl].copy();del frame
        grids["coadd"]=f9g_grid(cw,cwin,cshape,TARGET,node,ci,ciw,cv,cat,1.,capture=common_parent is not None)
        first,second=paired_scales[band]["first"],paired_scales[band]["second"]
        pairs={A+":"+B:f9g_pair(grids[A],grids[B],scales.get(A,1.),scales.get(B,1.))
               for A,B in ((first,second),(first,"coadd"),(second,"coadd"))}
        result[band]=dict(profiles={k:v["profiles"] for k,v in grids.items()},paired=pairs,catalogue_source_count=len(cat))
        if previous is not None:
            f9h_replay(result[band],previous["bands"][band],band)
            if common_parent is None:
                differential[band]=f9h_pair(grids[first],grids[second],scales[second],pairs[first+":"+second])
                print("CCD-F9h",band,"differential sky complete",flush=True)
            else:
                if psf_parent is None:
                    common_support[band]=f9i_common(grids,TARGET,node,scales)
                    print("CCD-F9i",band,"common footprint complete",flush=True)
                else:
                    forward_tests[band]=f9j_forward(grids,TARGET,node,frozen_pars[0 if band=="g" else 1],
                        {k:stellar_cores[k] for k in (first,second)},psf_parent["common_support"][band]["cases"]["8"],scales)
                    print("CCD-F9j",band,forward_tests[band]["status"],flush=True)
        del grids,ci,cv,ciw
        print("CCD-F9g",band,"comparison complete",flush=True)
    verify()
    for name,(pth,sha) in parents.items():
        if digest(pth)!=sha:raise RuntimeError("Parent changed: "+name)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out=dict(stage="CCD-F9g",git_commit=commit,git_dirty=False,science_adopted=False,
        originals_unchanged=True,calibration_adopted=False,psf_adopted=False,independent_validation=False,
        psf_matched=False,restoration_applied=False,sky_adopted=False,uncertainty_calibrated=False,
        self_test_pass=True,parent_sha256={k:v[1] for k,v in parents.items()},
        geometry_node=node,edges_major_axis_arcsec=F9G_EDGES,stellar_scale_sensitivity=paired_scales,bands=result,
        policy="Fixed TOTAL-10f reference geometry; signed observed support, 8x8 fractional apertures, projected WCS corner areas. Same angular catalogue veto 4.5/9 arcsec minimum and 3 shape radii; inherited target-only exception 1508p682 objid3540; compact candidate vetoed. 20 arcsec angular sky cells >=200 arcsec2 in 120/150-210 annuli, >=12 and >=2/quadrant; robust constant/plane and quadrant omissions. Fixed-sky white covariance only. Reciprocal native centers same ring membership, not exact common footprints, PSF matching or independent photons. Original CCDZPT and hypothetical second-exposure stellar scaling separately. No infill, compact subtraction, galaxy fit, total flux adoption, z or new acquisition.")
    prefix="ccd-f9g-90prime-galaxy-profiles-"
    if previous is not None:
        f9h_replay(node,previous["geometry_node"],"geometry")
        f9h_replay(paired_scales,previous["stellar_scale_sensitivity"],"scales")
        out.update(stage="CCD-F9h",f9g_replay_pass=True,differential_sky=differential,
                   differential_policy="Native-native only, reciprocal centers <=0.2 arcsec. Both sky masks and both sky radial cuts. Midpoint angular coordinates, min of native pixel areas as sampling proxy, not exact common footprint; equal 20 arcsec cells >=100 arcsec2 proxy, >=12 and >=2 per quadrant. Fit signed B-A and stellar-scaled B-A separately on external sky only, constant/plane and quadrant omissions. Apply predicted difference to common target-center ring residuals; separate-sky baseline preserved. No absolute background gauge, PSF matching, corrected individual fluxes, uncertainty calibration or adoption. Sky differences can include residual sources or PSF wings.")
        prefix="ccd-f9h-90prime-differential-sky-"
    if common_parent is not None:
        out.update(stage="CCD-F9i",differential_sky=common_parent["differential_sky"],
                   differential_policy=common_parent["differential_policy"],
                   f9h_parent_verified=True,f9h_differential_recomputed=False,common_support=common_support,
                   common_support_policy="All three same-band native/native/coadd grids intersect their valid native pixel squares in common angular coordinates using 8 and 16 midpoint samples per axis. Frozen F9g mask 4.5 and 120-210 full plane; no new sky optimization. Independent q8 flux, area and white covariance replay. Per-grid common area agreement gate 1 percent; quadrature differences retained separately. Conditional white covariance per grid only, no cross-image independence or coadd variance calibration. Native piecewise constant SB within pixel, no interpolation, PSF matching, infill, scale or science adoption.")
        prefix="ccd-f9i-90prime-common-support-"
    if psf_parent is not None:
        out.update(stage="CCD-F9j",common_support=psf_parent["common_support"],f9i_parent_verified=True,
                   finite_stellar_cores=stellar_cores,forward_tests=forward_tests,
                   finite_core_policy="Frozen F9f accepted stars, actual native pixel fluxes, fixed measured centroid and median sky; q4/q8 midpoint integration with corner area, circular Moffat, positive profiled amplitude, conditional white weights. Nearest-eight star-held-out shape prediction; held-out amplitude profiled, not used to train shape. At least nine successful q8 fits and median held-out finite growth MAE <= .015 required for exploratory forward test; not calibrated PSF. Fixed TOTAL10f intrinsic single Sersic, finite 8 arcsec circular normalized kernel, model-only angular grid .1 arcsec vs .2 diagnostic; native q4 pixel integration, no data interpolation. F9i q8 observed replay and common footprint; coadd mask only, no coadd PSF or model prediction. Compare signed native SB difference to intrinsic and finite-core predictions, original/stellar-scale sensitivity; no fit to galaxy, no background change or PSF/scale adoption. Missing compact-source wings, spatial variation across galaxy, physical wide-angle PSF, sky and upstream transfer remain unresolved.")
        prefix="ccd-f9j-90prime-finite-core-forward-"
    dest=root/(prefix+datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")+".json")
    with dest.open("x",encoding="utf-8") as f:json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0


def main():
    import sys
    if any(flag in sys.argv[1:] for flag in ("--ccd-f9i-report","--ccd-f9h-report","--ccd-f9g-report","--ccd-f9f-report")):
        return f9g_main()
    if "--ccd-f9e-report" in sys.argv[1:]:
        return f9f_main()
    if "--ccd-f9d-report" in sys.argv[1:]:
        return f9e_main()
    if "--ccd-f9c-report" in sys.argv[1:]:
        return f9d_main()
    if "--ccd-f9b-report" in sys.argv[1:]:
        return f9c_main()
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--lineage-report",type=Path,required=True)
    p.add_argument("--archive-report",type=Path,required=True)
    p.add_argument("--download-report",type=Path,required=True)
    p.add_argument("--download-ls9",action="store_true")
    args=p.parse_args()
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_ccd_archive.py")!="3281ab82b834a2c23cc8dbae35e79cbf93da9885":
        raise ValueError("Archive parser revision differs")
    self_test()
    lineage=frozen(args.lineage_report,LINEAGE_SHA)
    receipt=frozen(args.archive_report,RECEIPT_SHA)
    prior=frozen(args.download_report,DOWNLOAD_SHA)
    if not lineage["metadata_audit_complete"] or not lineage["originals_unchanged"] or lineage["science_adopted"]:
        raise ValueError("Unexpected T05b status")
    originals={v["relative_path"]:v for v in prior["results"]}
    if len(originals)!=22 or len(prior["results"])!=22 or not prior["complete"]:
        raise ValueError("Unexpected original receipt")
    def verify_originals():
        for rel,v in originals.items():
            f=root/rel
            if v["state"]!="DOWNLOADED" or f.stat().st_size!=v["size_bytes"] or digest(f)!=v["sha256"]:
                raise ValueError("Original differs: "+rel)
        for v in lineage["samples"].values():
            if digest(root/v["relative_path"])!=v["sha256"]:raise ValueError("CCD table differs")
    verify_originals()
    items,counts,inventory=manifest(receipt,select(lineage))
    print("OFFLINE_REPLAY_PASS: 9 responses, 40 archive records, 12 ls9 products",flush=True)
    folder=root/"noirlab"
    if folder.is_symlink():raise ValueError("Refuse symlink data directory")
    if args.download_ls9:folder.mkdir(exist_ok=True)
    used=[0]; results=[]
    for item in items:
        path=folder/item["filename"]
        v=dict(**item,relative_path=path.relative_to(root).as_posix(),status="NOT_DOWNLOADED")
        try:
            if path.is_symlink():raise ValueError("Refuse symlink")
            if not path.exists() and args.download_ls9:
                v["transfer"]=acquire(item,path,root,used)
                if not v["transfer"]["md5_match"]:
                    raise ValueError("Archive MD5 mismatch; diagnostic bytes quarantined, not accepted")
            if path.exists():
                if not path.is_file() or digest(path,"md5")!=item["expected_md5"].lower():
                    raise ValueError("Local bytes do not match archive MD5; left unchanged")
                v.update(size_bytes=path.stat().st_size,sha256=digest(path),md5_verified=True)
                v["fits"]=inspect_fits(path,item)
                v["status"]="ARCHIVE_BYTES_VERIFIED"
        except Exception as exc:
            v.update(status="BLOCKED",error=type(exc).__name__,message=str(exc))
        results.append(v)
        print(item["expnum"],item["role"],v["status"],flush=True)
    triplets={}
    for c in select(lineage):
        rows=[v for v in results if v["expnum"]==c["expnum"]]
        complete=all(v["status"]=="ARCHIVE_BYTES_VERIFIED" for v in rows)
        same_shape=complete and len({tuple(v["fits"]["shape"]) for v in rows})==1
        triplets[c["expnum"]]=dict(bytes_verified=complete,same_selected_hdu_shape=same_shape,
            all_header_identities_match=complete and all(v["fits"]["header_identity_status"]=="MATCH" for v in rows))
    verify_originals()
    for v in results:
        if v.get("md5_verified") and digest(root/v["relative_path"])!=v["sha256"]:raise RuntimeError("Downloaded file changed")
        q=v.get("transfer",{}).get("quarantine")
        if q is not None:
            qp=root/q["relative_path"]
            if digest(qp)!=q["sha256"] or digest(qp,"md5")!=q["actual_md5"]:
                raise RuntimeError("Quarantine changed")
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,exact_cp_identity_verified=False,
        parent_sha256=dict(lineage=LINEAGE_SHA,archive=RECEIPT_SHA,download=DOWNLOAD_SHA),
        git_commit=commit,git_dirty=False,offline_replay_pass=True,synthetic_self_test_pass=True,
        queries_replayed=9,query_counts=counts,archive_inventory=inventory,
        download_authorized=args.download_ls9,transfer_bytes=used[0],max_file_bytes=MAX_FILE,
        max_transfer_bytes=MAX_TRANSFER,originals_unchanged=True,results=results,triplets=triplets)
    out["quarantine_count"]=sum("quarantine" in v.get("transfer",{}) for v in results)
    out["all_archive_bytes_verified"]=all(v["bytes_verified"] for v in triplets.values())
    out["all_triplet_shapes_match"]=all(v["same_selected_hdu_shape"] for v in triplets.values())
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-ccd-download-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    if args.download_ls9:return 0 if out["all_archive_bytes_verified"] and out["all_triplet_shapes_match"] else 2
    return 0

if __name__=="__main__":
    raise SystemExit(main())
