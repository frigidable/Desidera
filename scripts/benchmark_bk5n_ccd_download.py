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

def main():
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
