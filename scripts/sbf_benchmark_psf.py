"""SBF17C: generic DR11 scene inventory and held-out empirical core PSF.

Only explicitly selected native brick; original FITS read-only.
No network, no fitted galaxy, no SBF or adopted PSF.
"""
from __future__ import annotations
import argparse
from collections.abc import Mapping
from dataclasses import asdict
import io
import math
from pathlib import Path
import subprocess
import time
import zipfile
import numpy as np

from sbf_benchmark import ROOT,BANDS,encode,digest,sha,local_path,locked,provenance
from sbf_benchmark_scene import receipt,scan_brick


def clean(value):
    if isinstance(value,np.ndarray):return clean(value.tolist())
    if isinstance(value,np.generic):return clean(value.item())
    if isinstance(value,Mapping):return {str(k):clean(v) for k,v in value.items()}
    if isinstance(value,(tuple,list)):return [clean(v) for v in value]
    if isinstance(value,float) and not math.isfinite(value):return None
    return value


def select_case(plan,report,object_id,brick):
    if plan["settings"]["release"]!="dr11":
        raise ValueError("Strict native Tractor/Gaia PSF requires DR11")
    cases=[c for c in plan["cases"] if c["object"]["id"]==object_id]
    if len(cases)!=1:raise ValueError("Expected one selected development case")
    case=cases[0]
    hits=[h for h in case["manifest"]["bricks"] if h["name"]==brick]
    if len(hits)!=1:raise ValueError("Explicit PSF brick absent from plan")
    prior=[c for c in report["cases"] if c["object"]==case["object"]]
    if len(prior)!=1:raise ValueError("Coverage receipt identity mismatch")
    for band in BANDS:
        rows=[r for r in prior[0]["coverage"] if r["brick"]==brick and r["band"]==band]
        if len(rows)!=1 or "regions" not in rows[0]:
            raise ValueError("Selected brick coverage not evaluated in "+band)
        t=[r for r in rows[0]["regions"] if r["label"]=="target"]
        if len(t)!=1 or t[0]["estimated_footprint_fraction"]<.95 or t[0]["usable_pixels"]<=0:
            raise ValueError("Selected brick lacks preliminary target coverage in "+band)
    return case,hits[0]


def verify_originals(cache,entries,inventory):
    for e in entries:
        r=inventory[e["relative_path"]];p=local_path(cache,e)
        if (r["state"] not in ("DOWNLOADED","REUSED_LOCAL_UNVERIFIED")
                or not p.is_file() or p.stat().st_size!=r["size_bytes"]
                or sha(p)!=r["sha256"]):
            raise ValueError("Missing or changed original: "+e["relative_path"])


def psf_band(cache,hit,target,guard,band,entries,inventory):
    from lsbpipe.photometry.native_fits import load_native_legacy_quartet
    from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
    from lsbpipe.photometry.psf_survey_defaults import _suggest_from_native_tractor_psfsize
    from lsbpipe.photometry.psf_empirical import PSF0Config,build_empirical_coadd_psf
    rel,reg,brick=hit["release"],hit["region"],hit["name"]
    keys={(e["kind"],e["band"]):e["relative_path"] for e in entries
          if (e["release"],e["region"],e["brick"])==(rel,reg,brick)}
    frame=load_native_legacy_quartet(cache,release=rel,region=reg,brick=brick,band=band,
                                    require_explicit_bunit=True,hash_inputs=True)
    expected={k:inventory[keys[k,None if k=="maskbits" else band]]["sha256"]
              for k in ("image","invvar","nexp","maskbits")}
    if dict(frame.source_evidence["local_hashes"])!=expected:
        raise ValueError("Native loader hashes differ from receipt")
    matcher=read_native_tractor_gaia(cache,release=rel,region=reg,brick=brick,frame=frame)
    cat_hash=inventory[keys["tractor",None]]["sha256"]
    if matcher.source_sha256!=cat_hash:raise ValueError("Tractor hash differs")
    # Only the receipt-pinned original Tractor; no implicit use of optional
    # unpinned PSFSIZE maps. A catalogue FWHM is a detection prior, not PSF.
    seeing=_suggest_from_native_tractor_psfsize(frame,target_icrs_deg=target)
    if seeing is None or seeing["source_sha256_local"]!=cat_hash:
        raise ValueError("No receipt-pinned local seeing prior")
    cfg=PSF0Config(guessed_fwhm_pix=seeing["suggested_detection_fwhm_pix"],
                   star_catalog_policy="gaia_strict",reconstruction="moffat_m1")
    result=build_empirical_coadd_psf(frame,target_icrs_deg=target,
        target_protection_arcsec=guard,config=cfg,catalog_matcher=matcher,
        extended_research_qa=False)
    samples={}
    for label,stars in (("train",result.training),("holdout",result.holdout)):
        rows=[]
        for star in stars:
            x,y=int(round(star.x_pix)),int(round(star.y_pix))
            if not (0<=x<frame.shape[1] and 0<=y<frame.shape[0]):
                raise ValueError("PSF star outside native frame")
            rows.append(dict(star_id=star.star_id,ra=star.ra_deg,dec=star.dec_deg,
                x_pix=star.x_pix,y_pix=star.y_pix,nexp_center=int(frame.nexp[y,x])))
        samples[label]=rows
    k=np.asarray(result.kernel)
    if (k.ndim!=2 or k.shape[0]%2!=1 or k.shape[1]%2!=1
            or not np.isfinite(k).all() or np.any(k<0)
            or not np.isclose(k.sum(),1.,rtol=0.,atol=1e-8)):
        raise ValueError("Invalid native Moffat kernel")
    buf=io.BytesIO();np.save(buf,k,allow_pickle=False);raw=buf.getvalue()
    return dict(status="EXPERIMENTAL_CORE_ONLY",seeing_prior=seeing,recipe=asdict(cfg),
                report=result.report(),star_positions=samples,
                kernel_file_sha256=digest(raw),native_grid=frame.native_grid_fingerprint),raw


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","cache","output"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--id",required=True);p.add_argument("--brick",required=True)
    p.add_argument("--target-guard",type=float,required=True)
    a=p.parse_args(argv);start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():p.error("Need unused output and existing parent")
    plan,prior,_,inv=receipt(a.input)
    case,hit=select_case(plan,prior,a.id,a.brick)
    cfg=plan["settings"];obj=case["object"];target=(obj["ra_deg"],obj["dec_deg"])
    if not math.isfinite(a.target_guard) or not cfg["target_radius_arcsec"]<=a.target_guard<=cfg["sky_outer_arcsec"]:
        p.error("Explicit PSF guard must lie between target and outer screening radii")
    tracked=subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip()
    if tracked:p.error("Tracked checkout changes; inspect git status")
    cache=a.cache.resolve(strict=True);entries=case["manifest"]["products"]
    from lsbpipe.photometry.psf_empirical import PSF0QualityError
    rows=[];bands={};kernels={}
    with locked(cache):
        verify_originals(cache,entries,inv)
        for h in case["manifest"]["bricks"]:
            try:row=scan_brick(cache,h,target,cfg,entries,inv)
            except (OSError,ValueError,RuntimeError,ImportError,KeyError) as exc:
                row=dict(brick=h["name"],status="BLOCKED",error=str(exc))
            rows.append(row);print(h["name"],row["status"],flush=True)
        main_scene=next(r for r in rows if r["brick"]==a.brick)
        for b in BANDS:
            try:
                if main_scene["status"]!="SCENE_INVENTORY_NOT_ADOPTED":
                    raise ValueError("Main native scene inventory blocked")
                row,raw=psf_band(cache,hit,target,a.target_guard,b,entries,inv)
                kernels[b+"-kernel.npy"]=raw
            except PSF0QualityError as exc:
                row=dict(status="QUALITY_BLOCKED",reason=str(exc),diagnostics=exc.diagnostics)
            except (OSError,ValueError,RuntimeError,ImportError,KeyError) as exc:
                row=dict(status="BLOCKED",reason=str(exc))
            bands[b]=row;print(b,row["status"],flush=True)
        verify_originals(cache,entries,inv)
    complete=len(kernels)==len(BANDS) and all(r["status"]=="SCENE_INVENTORY_NOT_ADOPTED" for r in rows)
    report=dict(schema="desidera.sbf17.scene-psf/1",status="EXPERIMENTAL_CORE_ONLY" if complete else "PARTIAL_OR_BLOCKED",
        object=obj,settings=cfg,explicit_psf_brick=a.brick,target_guard_arcsec=a.target_guard,
        input_sha256=sha(a.input),plan_sha256=plan["plan_sha256"],
        provenance={**provenance(),"psf_runner_sha256":sha(Path(__file__)),
                    "scene_runner_sha256":sha(Path(__file__).with_name("sbf_benchmark_scene.py"))},
        tracked_checkout_clean=True,originals_unchanged=True,bricks=rows,bands=bands,
        distance_Mpc=None,distance_measured=False,science_adopted=False,psf_adopted=False,
        elapsed_seconds=time.perf_counter()-start,
        limitations=["DR11 native same-release PSF only; no DR9 transfer or independent exposure claim.",
                     "Finite Moffat core, disjoint holdout stars; wings/spatial transfer/noise not validated.",
                     "No galaxy fit, clean sky model, source partition, photometry or SBF estimate.",
                     "All circular geometry is screening only. Explicit brick choice is diagnostic."])
    files={"scene-psf-report.json":encode(clean(report)),**kernels}
    files["manifest.json"]=encode(dict(schema="desidera.sbf17.scene-psf-handoff/1",
        files=[dict(path=k,sha256=digest(v),size_bytes=len(v)) for k,v in files.items()]))
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in files.items():z.writestr(k,v)
    print(a.output,sha(a.output),flush=True)
    return 0 if complete else 2


if __name__=="__main__":
    raise SystemExit(main())
