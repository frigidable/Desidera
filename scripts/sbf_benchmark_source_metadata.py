"""SBF17H: enrich KDG64 source-review evidence from verified local Tractor FITS.

No network, source membership decision, adopted mask or science photometry.
Requires the offline review receipt, generated from SBF17E/F pixel arrays.
"""
from __future__ import annotations

import argparse
import csv
import io
import json
import math
from pathlib import Path
import subprocess
import time
import zipfile

import numpy as np
from astropy.io import fits

from sbf_benchmark import ROOT, encode, digest, sha, locked, provenance, local_path
from sbf_benchmark_scene import receipt
from sbf_benchmark_psf import select_case, verify_originals
from sbf_benchmark_geometry import read_catalogues, partition
from sbf_benchmark_mask_audit import read_previous
from sbf_benchmark_shred_protection import load_audit, separation_arcsec

FIELDS = (
    "FLUX_G","FLUX_R","FLUX_Z","FLUX_IVAR_G","FLUX_IVAR_R","FLUX_IVAR_Z",
    "MW_TRANSMISSION_G","MW_TRANSMISSION_R","MW_TRANSMISSION_Z",
    "FRACFLUX_G","FRACFLUX_R","FRACMASKED_G","FRACMASKED_R","FRACIN_G","FRACIN_R",
    "RCHISQ_G","RCHISQ_R","SHAPE_E1","SHAPE_E2","SHAPE_R_IVAR","SERSIC","SERSIC_IVAR",
    "PARALLAX","PARALLAX_IVAR","PMRA","PMRA_IVAR","PMDEC","PMDEC_IVAR",
    "GAIA_PHOT_G_MEAN_MAG","GAIA_PHOT_BP_MEAN_MAG","GAIA_PHOT_RP_MEAN_MAG",
    "GAIA_ASTROMETRIC_EXCESS_NOISE","GAIA_ASTROMETRIC_PARAMS_SOLVED",
    "MASKBITS","FITBITS","NOBS_G","NOBS_R"
)


def verified_review(path, audit_path, scene_path, audit):
    with zipfile.ZipFile(path) as z:
        names=z.namelist()
        if (len(names)!=len(set(names)) or sum(v.file_size for v in z.infolist())>64*1024**2
                or z.testzip() is not None):
            raise ValueError("Invalid review archive")
        members=json.loads(z.read("manifest.json"))["files"]
        if len(members)!=len(names)-1 or {x["path"] for x in members}!=set(names)-{"manifest.json"}:
            raise ValueError("Invalid review manifest")
        for m in members:
            b=z.read(m["path"])
            if len(b)!=m["size_bytes"] or digest(b)!=m["sha256"]:
                raise ValueError("Review member digest mismatch")
        summary=json.loads(z.read("review-summary.json"))
        rows=list(csv.DictReader(io.StringIO(z.read("source-review.csv").decode("utf-8-sig"))))
    if (summary["schema"]!="desidera.kdg64.source-review-offline/1"
            or summary["science_adopted"] is not False
            or summary["audit_sha256"]!=sha(audit_path)
            or summary["scene_sha256"]!=sha(scene_path)):
        raise ValueError("Review lineage mismatch")
    expected={(x["brick"],x["objid"]):x for x in audit["contributors"]}
    got={(x["brick"],int(x["objid"])):x for x in rows}
    if len(got)!=len(rows) or set(got)!=set(expected):
        raise ValueError("Review contributor IDs differ")
    for key,x in got.items():
        e=expected[key]
        for k in ("ra","dec","mask_radius_arcsec","x_window_pix","y_window_pix"):
            if float(x[k])!=e[k]:
                raise ValueError("Review contributor geometry differs: "+str(key))
        if (x["type"]!=e["type"] or x["ref_cat"]!=e["ref_cat"] or int(x["ref_id"])!=e["ref_id"]
                or x["primary"]!=str(e["primary"])):
            raise ValueError("Review contributor identity differs: "+str(key))
    return got,summary


def finite_scalar(value):
    """Preserve integers, return None for nonfinite/unsupported scalars."""
    a=np.asarray(value)
    if a.ndim or a.dtype.kind not in "biuf":
        return None
    if a.dtype.kind in "biu":
        return int(a)
    v=float(a)
    return v if math.isfinite(v) else None


def significance(value, ivar):
    if value is None or ivar is None or not math.isfinite(value) or not math.isfinite(ivar) or ivar<=0:
        return None
    return abs(value)*math.sqrt(ivar)


def ab_mag(flux, ivar, transmission=1.):
    if (flux is None or ivar is None or transmission is None
            or not all(math.isfinite(x) for x in (flux,ivar,transmission))
            or flux<=0 or ivar<=0 or not 0<transmission<=1):
        return None
    return 22.5-2.5*math.log10(flux/transmission)


def catalogue_metadata(cache, entries, wanted):
    out={}; availability={}
    for entry in entries:
        if entry["kind"]!="tractor":
            continue
        brick=entry["brick"]
        with fits.open(local_path(cache,entry),memmap=True) as hdus:
            tables=[v for v in hdus if isinstance(v,fits.BinTableHDU)]
            if len(tables)!=1:
                raise ValueError("Expected one Tractor table")
            table=tables[0]
            names={n.upper():n for n in table.columns.names}
            available=[k for k in FIELDS if k in names]
            availability[brick]=dict(present=available,missing=[k for k in FIELDS if k not in names],
                units={k:table.columns[names[k]].unit for k in available})
            data=table.data
            for i,objid in enumerate(data[names["OBJID"]]):
                key=(brick,int(objid))
                if key not in wanted:
                    continue
                if key in out:
                    raise ValueError("Duplicate selected FITS row")
                out[key]={k.lower():finite_scalar(data[names[k]][i]) if k in names else None for k in FIELDS}
    if set(out)!=wanted:
        raise ValueError("Not all selected source metadata found")
    return out,availability


def derived(row):
    d={}
    for band in ("g","r","z"):
        f=row["flux_"+band]; v=row["flux_ivar_"+band]
        d["tractor_mag_"+band]=ab_mag(f,v)
        d["tractor_mag0_"+band]=ab_mag(f,v,row["mw_transmission_"+band])
        d["tractor_flux_snr_"+band]=significance(f,v) if f is not None and f>0 else None
    for suffix in ("","0"):
        g=d["tractor_mag"+suffix+"_g"]; r=d["tractor_mag"+suffix+"_r"]
        d["tractor_g_minus_r"+suffix]=g-r if g is not None and r is not None else None
    for k in ("parallax","pmra","pmdec"):
        # Marginal catalogue significance only, not a joint motion probability.
        # Negative parallax is retained in raw metadata and is not foreground evidence.
        d[k+"_abs_sigma"]=significance(row[k],row[k+"_ivar"])
    return d


def csv_bytes(rows):
    if not rows:
        raise ValueError("Empty source table")
    fields=list(dict.fromkeys(k for r in rows for k in r))
    f=io.StringIO()
    w=csv.DictWriter(f,fieldnames=fields)
    w.writeheader();w.writerows(rows)
    return f.getvalue().encode("utf-8-sig")


def figure(rows):
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(10,4.6),layout="constrained")
    try:
        labels=(("unreferenced_psf","Unreferenced PSF"),("unreferenced_extended","Unreferenced extended"),
                ("reference","Referenced"),("not_in_offline_review","Other catalogue rows"))
        for k,label in labels:
            rr=[r for r in rows if r["review_group"]==k and r["tractor_mag_r"] is not None
                and r["tractor_g_minus_r"] is not None]
            if rr:
                ax[0].scatter([r["tractor_g_minus_r"] for r in rr],[r["tractor_mag_r"] for r in rr],
                    s=11,alpha=.65,label=label)
        ax[0].invert_yaxis();ax[0].set_xlabel("Tractor g-r (observed AB)");ax[0].set_ylabel("Tractor r (observed AB)")
        if ax[0].collections:ax[0].legend(fontsize=7)
        for k,label in (("parallax_abs_sigma","Parallax"),("pmra_abs_sigma","PM RA"),("pmdec_abs_sigma","PM Dec")):
            rr=[r for r in rows if r[k] is not None and r["ref_cat"].startswith("G")]
            if rr:ax[1].scatter([r["rho_catalogue_arcsec"] for r in rr],[r[k] for r in rr],s=12,alpha=.7,label=label)
        ax[1].axhline(5,color="0.5",ls="--",lw=.8)
        ax[1].set_xlabel("Separation from target (arcsec)");ax[1].set_ylabel("Marginal |value| / catalogue uncertainty")
        if ax[1].collections:ax[1].legend(fontsize=8)
        else:ax[1].text(.5,.5,"No valid Gaia-linked astrometry in local catalogue",ha="center",va="center",transform=ax[1].transAxes,wrap=True)
        fig.suptitle("KDG 64 | Catalogue evidence only; not membership or calibrated photometry")
        b=io.BytesIO();fig.savefig(b,format="png",dpi=150)
        return b.getvalue()
    finally:
        plt.close(fig)


def run(cache,case,hit,inv,old,audit,review):
    entries=case["manifest"]["products"]
    allrows=read_catalogues(cache,entries)
    central,other,excluded=partition(allrows,hit["name"],old["target_candidate"]["objid"])
    if central!=old["target_candidate"] or excluded!=old["excluded_catalogue_counterparts"]:
        raise ValueError("Target counterpart changed")
    target=(case["object"]["ra_deg"],case["object"]["dec_deg"])
    selected=[]
    for r in other:
        key=(r["brick"],r["objid"]);sep=separation_arcsec(r,target)
        if sep<=old["settings"]["target_radius_arcsec"] or key in review:
            selected.append((key,r,sep))
    keys={k for k,r,sep in selected}
    if len(keys)!=len(selected) or not set(review)<=keys:
        raise ValueError("Selected catalogue identities inconsistent")
    for r in audit["contributors"]:
        key=(r["brick"],r["objid"])
        # Exact identity checks for the original mask contributors.
        match=next(v for k,v,sep in selected if k==key)
        if any(match[k]!=r[k] for k in ("ra","dec","primary","type","ref_id","ref_cat","shape_r_arcsec")):
            raise ValueError("Original source metadata changed")
    metadata,availability=catalogue_metadata(cache,entries,keys)
    rows=[]
    for key,r,sep in selected:
        previous=review.get(key,{})
        enriched=dict(previous,**r,rho_catalogue_arcsec=sep,
            offline_review_available=key in review,
            review_group=previous.get("review_group","not_in_offline_review"))
        # Merge without overwriting raw identity columns by CSV strings.
        enriched.update(metadata[key]);enriched.update(derived(metadata[key]))
        rows.append(enriched)
    rows.sort(key=lambda r:r["rho_catalogue_arcsec"])
    inner=[r for r in rows if r.get("within_seed_Re")=="True" and r["review_group"]=="unreferenced_psf"]
    gaia=[r for r in rows if r["ref_cat"].startswith("G")]
    stats=dict(selected_rows=len(rows),offline_review_rows=len(review),additional_rows=len(rows)-len(review),
        inner_unreferenced_psf=len(inner),inner_with_positive_gr_photometry=sum(
            r["tractor_mag_g"] is not None and r["tractor_mag_r"] is not None for r in inner),
        gaia_linked_rows=len(gaia),gaia_linked_with_valid_parallax=sum(r["parallax_abs_sigma"] is not None for r in gaia),
        gaia_linked_with_valid_pm=sum(r["pmra_abs_sigma"] is not None and r["pmdec_abs_sigma"] is not None for r in gaia),
        field_availability=availability)
    return rows,stats


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","geometry","audit","scene","review","cache","output"):
        p.add_argument("--"+k,type=Path,required=True)
    a=p.parse_args(argv);start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():
        p.error("Need unused output in existing parent")
    old=read_previous(a.geometry)
    if sha(a.input)!=old["input_sha256"]:
        raise ValueError("Acquisition receipt mismatch")
    audit=load_audit(a.audit,old,a.geometry)
    review,summary=verified_review(a.review,a.audit,a.scene,audit)
    plan,prior,_,inv=receipt(a.input)
    case,hit=select_case(plan,prior,old["object"]["id"],old["brick"])
    if case["object"]!=old["object"] or plan["settings"]!=old["settings"]:
        raise ValueError("Acquisition object/settings mismatch")
    def dirty():
        return bool(subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip())
    if dirty():p.error("Tracked checkout changes")
    before=provenance();cache=a.cache.resolve(strict=True)
    with locked(cache):
        verify_originals(cache,case["manifest"]["products"],inv)
        rows,stats=run(cache,case,hit,inv,old,audit,review)
        verify_originals(cache,case["manifest"]["products"],inv)
    after=provenance()
    if dirty() or before["git_commit"]!=after["git_commit"]:
        raise RuntimeError("Checkout changed")
    report=dict(schema="desidera.sbf17.source-review-metadata/1",status="DIAGNOSTIC_NOT_ADOPTED",
        science_adopted=False,photometry_adopted=False,mask_adopted=False,distance_measured=False,
        originals_unchanged=True,tracked_checkout_clean=True,object=old["object"],brick=old["brick"],
        provenance=after,elapsed_seconds=time.perf_counter()-start,
        parents={k+"_sha256":sha(getattr(a,k)) for k in ("input","geometry","audit","scene","review")},
        stats=stats,limitations=[
        "Local Tractor columns only; absent columns remain missing. No Gaia query or crossmatch.",
        "Tractor magnitudes and inverse variances are catalogue diagnostics, not DESIDERA measurements.",
        "Marginal astrometric significances do not determine membership; covariance and systematics not evaluated.",
        "High-pass and mask-shell evidence copied from linked diagnostic review, not contamination probability."])
    members={"source-review-enriched.csv":csv_bytes(rows)}
    try:
        members["source-catalogue-evidence.png"]=figure(rows)
        report["visual_status"]="PNG_WRITTEN"
    except ImportError:
        report["visual_status"]="MATPLOTLIB_UNAVAILABLE"
    members["metadata-report.json"]=encode(report)
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in members.items():z.writestr(k,v)
        z.writestr("manifest.json",encode(dict(files=[dict(path=k,size_bytes=len(v),sha256=digest(v)) for k,v in members.items()])))
    print(json.dumps(stats,indent=2));print(a.output,sha(a.output),flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
