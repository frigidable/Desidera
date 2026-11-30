"""T05c: metadata-only NOIRLab lookup for four z-band exposure candidates.
No FITS retrieval. Archive records are candidates, not verified CP identity.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import hashlib
import json
from pathlib import Path
import re
import subprocess
from urllib.request import Request, urlopen

LINEAGE_SHA="2359b6e2fe6bb7f06dd7c88ff09c1c60d9e88c9d86b118389041ca18c2e02e36"
API="https://astroarchive.noirlab.edu/api/adv_search/find/?rectype=file&limit=100"
EXPECTED={("82106","CCD1"),("101637","CCD2"),("77275","CCD3"),("123206","CCD4")}
FIELDS=["md5sum","archive_filename","original_filename","instrument","proc_type"]
MAX_RESPONSE=2*1024*1024

def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()

def select(lineage):
    sample="dr11/1508p682"
    rows={(str(r["expnum"]),r["ccdname"]):r for r in lineage["samples"][sample]["rows"] if r["filter"]=="z"}
    candidates={(q["identity"][1],q["identity"][2]) for q in lineage["dr11_rectangle_triage"][sample]["rows"]
                if q["identity"][3]=="z" and q["candidate_intersects_75arcsec_circle"]}
    if candidates!=EXPECTED:raise ValueError("Frozen z candidate census differs")
    result=[]
    for k in sorted(candidates):
        row=rows[k]
        name=Path(row["image_filename"]).name
        m=re.fullmatch(r"(k4m_\d{6}_\d{6})_ooi_zd_ls9\.fits\.fz",name)
        if not m:raise ValueError("Unexpected filename: "+name)
        result.append(dict(expnum=k[0],ccdname=k[1],image_hdu=row["image_hdu"],
                           legacy_image_filename=row["image_filename"],prefix=m.group(1)))
    return result

def parse_response(result):
    if (not isinstance(result,list) or not result or not all(isinstance(v,dict) for v in result)
        or not isinstance(result[0].get("HEADER"),dict)):
        raise ValueError("Unexpected archive response schema")
    header=result[0]["HEADER"]
    columns={}
    for field in FIELDS:
        matches=[name for name in (field,"file:"+field) if name in header]
        if len(matches)!=1:
            raise ValueError("Missing or ambiguous archive field: "+field)
        columns[field]=matches[0]
    rows=[{field:r[name] for field,name in columns.items()} for r in result[1:]]
    if any(not isinstance(r.get("md5sum"),str) or not re.fullmatch(r"[a-fA-F0-9]{32}",r["md5sum"]) for r in rows):
        raise ValueError("Invalid archive record identity")
    return rows

def self_test():
    row={f:"example" for f in FIELDS}
    row["md5sum"]="a"*32
    for prefix in ("","file:"):
        fields={prefix+k:v for k,v in row.items()}
        header={"HEADER":{k:"str" for k in fields}}
        assert parse_response([header,fields])==[row]
        assert parse_response([header])==[]
        bad=dict(fields);bad[prefix+"md5sum"]="invalid"
        try:
            parse_response([header,bad])
        except ValueError:
            pass
        else:
            raise AssertionError("Invalid MD5 accepted")

def query(field,prefix):
    spec={"outfields":FIELDS,"search":[[field,prefix,"contains"]]}
    req=Request(API,data=json.dumps(spec).encode(),headers={"Content-Type":"application/json",
                "Accept":"application/json","User-Agent":"Desidera-BK5N-T05c/1.0"},method="POST")
    with urlopen(req,timeout=60) as response:
        if not response.geturl().startswith("https://astroarchive.noirlab.edu/"):
            raise ValueError("Unexpected archive redirect")
        raw=response.read(MAX_RESPONSE+1)
        if len(raw)>MAX_RESPONSE:raise ValueError("Metadata response too large")
    result=json.loads(raw)
    rows=parse_response(result)
    return dict(query=spec,response_metadata=result[0],rows=rows,
                limit_reached=len(rows)>=100,response_sha256=hashlib.sha256(raw).hexdigest())

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--lineage-report",type=Path,required=True)
    p.add_argument("--query-metadata",action="store_true")
    args=p.parse_args()
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    if git("status","--porcelain"):raise ValueError("Require clean checkout")
    commit=git("rev-parse","HEAD")
    if sha(args.lineage_report)!=LINEAGE_SHA:raise ValueError("Frozen T05b receipt differs")
    v=json.loads(args.lineage_report.read_text(encoding="utf-8-sig"))
    if not v["metadata_audit_complete"] or not v["originals_unchanged"] or v["science_adopted"]:
        raise ValueError("Unexpected T05b status")
    selected=select(v)
    self_test()
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,metadata_only=True,
             parent_sha256={"lineage":LINEAGE_SHA},git_commit=commit,git_dirty=False,
             archive_api=API,api_contract="astroquery NOIRLab v7 file find",synthetic_self_test_pass=True,
             queries_authorized=args.query_metadata,exact_cp_identity_verified=False,
             candidates=selected,queries=[],failures=[])
    if args.query_metadata:
        for item in selected:
            for field in ("archive_filename","original_filename"):
                try:
                    res=query(field,item["prefix"])
                    out["queries"].append(dict(expnum=item["expnum"],field=field,**res))
                    print(item["expnum"],field,len(res["rows"]),flush=True)
                except Exception as exc:
                    out["failures"].append(dict(expnum=item["expnum"],field=field,
                                                error=type(exc).__name__,message=str(exc)))
                    print("BLOCKED",item["expnum"],field,exc,flush=True)
    out["queries_complete"]=len(out["queries"])==8 and not out["failures"] and not any(q["limit_reached"] for q in out["queries"])
    if git("status","--porcelain") or git("rev-parse","HEAD")!=commit:raise RuntimeError("Checkout changed")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-ccd-archive-{stamp}.json"
    with dest.open("x",encoding="utf-8") as f:json.dump(out,f,indent=2,allow_nan=False)
    print("Report:",dest,flush=True)
    return 0 if out["queries_complete"] else 2

if __name__=="__main__":
    raise SystemExit(main())
