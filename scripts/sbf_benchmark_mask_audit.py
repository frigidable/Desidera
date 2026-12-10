"""SBF17E: reproduce and audit SBF17D masks. Read-only; no refit/adoption.
All relaxed masks are counterfactual support diagnostics, NOT science masks.
"""
from __future__ import annotations
import argparse
from collections import Counter
import io
import json
from pathlib import Path
import subprocess
import time
import zipfile

import numpy as np

from sbf_benchmark import ROOT, BANDS, encode, digest, sha, locked, provenance
from sbf_benchmark_scene import receipt
from sbf_benchmark_psf import clean, select_case, verify_originals
from sbf_benchmark_geometry import (
    psf_receipt, read_catalogues, partition, load_brick, source_mask,
)
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256


def read_previous(path):
    with zipfile.ZipFile(path) as z:
        names = {"sky-geometry-report.json", "manifest.json"}
        if (len(z.namelist()) != 2 or set(z.namelist()) != names
                or sum(x.file_size for x in z.infolist()) > 16*1024**2
                or z.testzip() is not None):
            raise ValueError("Invalid SBF17D receipt")
        raw = z.read("sky-geometry-report.json")
        manifest = json.loads(z.read("manifest.json"))
        if manifest["files"] != [dict(path="sky-geometry-report.json",
                                      sha256=digest(raw), size_bytes=len(raw))]:
            raise ValueError("Geometry receipt member mismatch")
        rep = json.loads(raw)
    if (rep["schema"] != "desidera.sbf17.sky-geometry/1"
            or rep["science_adopted"] is not False
            or rep["photometry_adopted"] is not False
            or rep["tracked_checkout_clean"] is not True
            or rep["originals_unchanged"] is not True):
        raise ValueError("Unexpected geometry receipt")
    return rep


def support_table(rad, east, north, region, stages, outer, scale):
    result = []
    for lo in np.arange(0., outer, 10.):
        hi = min(lo+10., outer)
        ann = (rad >= lo) & (rad < hi)
        use = region & ann
        expected = np.pi*(hi**2-lo**2)/scale**2
        qid = (east >= 0).astype(np.uint8)+2*(north >= 0).astype(np.uint8)
        row = dict(radius_arcsec=[float(lo), float(hi)],
                   geometric_pixels_approx=float(expected),
                   in_window_pixels=int(ann.sum()), region_pixels=int(use.sum()),
                   stages={})
        for name, mask in stages.items():
            kept = use & mask
            n = int(kept.sum())
            row["stages"][name] = dict(pixels=n,
                fraction_of_geometric=float(n/expected),
                quadrants=[int((kept & (qid == q)).sum()) for q in range(4)])
        result.append(row)
    return result


def near_profile_bounds(candidate, bounds, tolerance=1e-3):
    """Dimensionless distance to bounds in the fitted log parameter space."""
    lo, hi = np.log(np.asarray(bounds, dtype=float))
    v = np.asarray(candidate["log_profile_parameters"], dtype=float)
    if v.shape != lo.shape or lo.shape != hi.shape or np.any(hi <= lo):
        raise ValueError("Invalid profile bound shapes")
    frac = (v-lo)/(hi-lo)
    return [dict(band=b, parameter=name, fraction_from_lower=float(frac[i,j]),
                 side="lower" if frac[i,j] <= tolerance else "upper")
            for i,b in enumerate(BANDS) for j,name in enumerate(("I0","Re","n"))
            if frac[i,j] <= tolerance or frac[i,j] >= 1-tolerance]


def group(row):
    if not row["primary"]:
        return "nonprimary"
    if row["ref_cat"].startswith("G"):
        return "primary_G_reference"
    if row["type"] == "PSF":
        return "primary_other_PSF"
    return "primary_other_nonPSF"


def source_contributors(wcs, box, rows, seeing, scale, common, rad):
    """Individual disk overlaps, not additive and not membership evidence."""
    x0,y0,x1,y1 = box
    x,y = wcs.all_world2pix([s["ra"] for s in rows], [s["dec"] for s in rows], 0)
    if not np.isfinite(x).all() or not np.isfinite(y).all():
        raise ValueError("Invalid source projection")
    out = []
    ny,nx = rad.shape
    for s,xx,yy in zip(rows,x-x0,y-y0):
        radius = min(30.,max(3*seeing,3*(s["shape_r_arcsec"] or 0.)))
        rr = radius/scale
        l,r = max(0,int(np.floor(xx-rr))),min(nx,int(np.ceil(xx+rr))+1)
        b,t = max(0,int(np.floor(yy-rr))),min(ny,int(np.ceil(yy+rr))+1)
        if l>=r or b>=t:
            continue
        sl = np.s_[b:t,l:r]
        gy,gx = np.ogrid[b:t,l:r]
        inside = ((gx-xx)**2+(gy-yy)**2 <= rr**2) & common[sl]
        counts = [int((inside & (rad[sl]<a)).sum()) for a in (10.,30.,50.,100.,150.)]
        if counts[-1]:
            out.append(dict(s, group=group(s), mask_radius_arcsec=radius,
                            x_window_pix=float(xx),y_window_pix=float(yy),
                            overlaps_common_pixels=counts))
    return sorted(out,key=lambda s:tuple(s["overlaps_common_pixels"]),reverse=True)


def run(cache,case,hit,inv,psf,old):
    cfg = old["settings"]
    target = (case["object"]["ra_deg"],case["object"]["dec_deg"])
    rows = read_catalogues(cache,case["manifest"]["products"])
    central,other,excluded = partition(rows,hit["name"],old["target_candidate"]["objid"])
    if (central != old["target_candidate"] or excluded != old["excluded_catalogue_counterparts"]
            or len(rows) != old["catalogue_rows"]):
        raise ValueError("Catalogue lineage mismatch")
    seeing = max(psf["bands"][b]["seeing_prior"]["psfsize_arcsec"] for b in BANDS)
    outer = cfg["target_radius_arcsec"]
    w,scale,box,e,n,rad,data = load_brick(cache,hit,case["manifest"]["products"],
                                        inv,target,outer+15.)
    region = rad <= outer
    pad = 15
    region[:pad]=region[-pad:]=False
    region[:,:pad]=region[:,-pad:]=False
    valid = np.logical_and.reduce([data[b]["valid"] for b in BANDS])
    primary = np.logical_and.reduce([data[b]["primary"] for b in BANDS])
    bright = np.logical_or.reduce([data[b]["bright_veto"] for b in BANDS])
    common = valid & primary & ~bright
    all_mask = source_mask(w,box,other,seeing,scale,cap=30.)
    final = common & ~all_mask
    reproduced = dict(common_primary_flag_clear=int((common&region).sum()),
                      retained_pixels=int((final&region).sum()),
                      valid_sha256=native_boolean_mask_sha256(final),
                      region_sha256=native_boolean_mask_sha256(region))
    if (reproduced != old["fit_support"] or list(box) != old["native_window_xyxy"]
            or not np.isclose(scale,old["pixel_scale_arcsec"],rtol=0,atol=1e-12)):
        raise ValueError("SBF17D mask not exactly reproduced")
    groups = {name:[s for s in other if group(s)==name] for name in
              ("nonprimary","primary_G_reference","primary_other_PSF","primary_other_nonPSF")}
    unions = {name:source_mask(w,box,rr,seeing,scale,cap=30.) if rr
              else np.zeros_like(common) for name,rr in groups.items()}
    if not np.array_equal(all_mask,np.logical_or.reduce(list(unions.values()))):
        raise RuntimeError("Group mask union closure failed")
    stages = {"region_only":np.ones_like(region),"native_valid_g":data["g"]["valid"],
              "native_valid_r":data["r"]["valid"],"both_native_valid":valid,
              "native_valid_and_primary":valid&primary,
              "native_valid_primary_bright_clear":common,
              "old_final":final,
              "counterfactual_primary_catalogue_only":common&~np.logical_or.reduce(
                  [v for k,v in unions.items() if k!="nonprimary"]),
              "counterfactual_G_reference_only":common&~unions["primary_G_reference"]}
    for name,mask in unions.items():
        stages["counterfactual_omit_"+name] = common&~np.logical_or.reduce(
            [v for k,v in unions.items() if k!=name])
        stages["counterfactual_only_"+name] = common&~mask
    # Native bit decomposition: exact optical HDU, no WISE extensions.
    from astropy.io import fits
    from lsbpipe.survey import named_bit
    from sbf_benchmark import local_path
    entry = next(v for v in case["manifest"]["products"]
                 if v["brick"]==hit["name"] and v["kind"]=="maskbits")
    x0,y0,x1,y1 = box
    with fits.open(local_path(cache,entry),memmap=True) as hdus:
        bits = np.asarray(hdus[1].data[y0:y1,x0:x1]).copy()
    for flag in ("BRIGHT","MEDIUM","BAILOUT","GALAXY","CLUSTER","NPRIMARY"):
        stages["native_bit_"+flag+"_set"] = named_bit(bits,flag)
    table = support_table(rad,e,n,region,stages,outer,scale)
    for trial in old["trials"].values():
        if trial["status"]=="EVALUATED_NOT_ADOPTED":
            if [r["pixels"] for r in trial["signed_circular_rings"]] != [
                    r["stages"]["old_final"]["pixels"] for r in table]:
                raise ValueError("SBF17D radial counts not reproduced")
    contributors = source_contributors(w,box,other,seeing,scale,common&region,rad)
    near = {m:{k:dict(scipy_boundary=c["boundary"],
                       near_profile_bounds=near_profile_bounds(c,t["result"]["configuration"]["profile_bounds"]))
               for k,c in t["result"]["candidates"].items()}
            for m,t in old["trials"].items() if t["status"]=="EVALUATED_NOT_ADOPTED"}
    # Compact pixel-aligned boolean masks: diagnostic only. The native
    # window, WCS reference brick, and shape remain in the JSON receipt.
    buf=io.BytesIO()
    np.savez_compressed(buf,region=region,common=common,old_final=final,
                        catalogue_mask=all_mask,**{"source_"+k:v for k,v in unions.items()},
                        **{"stage_"+k:v for k,v in stages.items() if k.startswith("native_bit_")})
    report=dict(reproduced_fit_support=reproduced,mask_reproduction_exact=True,
                native_window_xyxy=list(box),native_window_shape=list(rad.shape),
                pixel_scale_arcsec=float(scale),target_candidate=central,
                excluded_catalogue_counterparts=excluded,
                source_groups={k:len(v) for k,v in groups.items()},
                group_union_overlap_not_additive=True,
                contributor_radius_arcsec=[10.,30.,50.,100.,150.],
                contributor_count=len(contributors),contributors=contributors,
                ring_support=table,near_bound_tolerance_log_fraction=.001,
                profile_bound_audit=near,
                counterfactual_masks_adopted=False)
    return report,buf.getvalue()


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for key in ("input","psf","geometry","cache","output"):
        p.add_argument("--"+key,type=Path,required=True)
    a=p.parse_args(argv)
    start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():
        p.error("Need unused output and existing parent")
    old=read_previous(a.geometry)
    if old["input_sha256"]!=sha(a.input) or old["psf_sha256"]!=sha(a.psf):
        raise ValueError("Parent receipt SHA256 mismatch")
    plan,prior,_,inv=receipt(a.input)
    case,hit=select_case(plan,prior,old["object"]["id"],old["brick"])
    if case["object"]!=old["object"] or plan["settings"]!=old["settings"]:
        raise ValueError("Parent object/settings mismatch")
    psf,_=psf_receipt(a.psf,a.input,plan,inv,case,old["brick"])
    cache=a.cache.resolve(strict=True)
    before=provenance()
    def tracked_dirty():
        return bool(subprocess.check_output(
            ["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],
            text=True).strip())
    if tracked_dirty():
        p.error("Tracked checkout changes")
    with locked(cache):
        verify_originals(cache,case["manifest"]["products"],inv)
        result,masks=run(cache,case,hit,inv,psf,old)
        verify_originals(cache,case["manifest"]["products"],inv)
    after=provenance()
    if before["git_commit"]!=after["git_commit"] or tracked_dirty():
        raise RuntimeError("Checkout changed during audit")
    report=dict(schema="desidera.sbf17.mask-audit/1",status="DIAGNOSTIC_NOT_ADOPTED",
                object=old["object"],brick=old["brick"],settings=old["settings"],
                input_sha256=sha(a.input),psf_sha256=sha(a.psf),
                geometry_sha256=sha(a.geometry),provenance=after,
                tracked_checkout_clean=True,originals_unchanged=True,
                elapsed_seconds=time.perf_counter()-start,science_adopted=False,
                photometry_adopted=False,distance_measured=False,
                limitations=["Counterfactual masks only; no source membership, subtraction or fit.",
                 "Individual disk overlaps double count shared pixels; group unions are exact.",
                 "Circular radial support, not calibrated ellipse coverage or independent samples.",
                 "Native flag counts overlap and are not additive."],**result)
    members={"mask-audit-report.json":encode(clean(report)),"mask-audit.npz":masks}
    manifest=dict(files=[dict(path=k,sha256=digest(v),size_bytes=len(v)) for k,v in members.items()])
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        for k,v in members.items():
            z.writestr(k,v)
        z.writestr("manifest.json",encode(manifest))
    print(a.output,sha(a.output),flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
