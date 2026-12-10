"""Opt-in TOTAL-10a/b native FITS core parity, using frozen driver and parents.

Original driver verifies native data and historical parent receipts. Adapters
compare new measurements and raw overlap operators with the frozen algorithm,
then propagate all four covariance alternatives using the archived linearized
score influence. No new estimator, fit, PSF, mask, or calibrated covariance.
"""
from __future__ import annotations

import argparse
from hashlib import sha256
import json
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch
import zipfile

import numpy as np

from lsbpipe.photometry.radial_models import observed_native_apertures
from lsbpipe.photometry.block_covariance import native_aperture_group_overlap
from lsbpipe.photometry.uncertainty_budget import conditional_aperture_correction_covariance
from replay_total10b_core import ARCHIVE_SHA, FIT_KEYS, SUPPORTS

DRIVER_BLOB = "916a985f89e41038b03dc9306b548036e01ad2c7"
RTOL, ATOL = 1e-10, 1e-12
# Frozen driver's exact argument names and corresponding constant names.
PARENTS = {
    "download-report":"DOWNLOAD_SHA", "scene-report":"SCENE_SHA",
    "aperture-report":"AP_SHA", "moffat-report":"MOFFAT_SHA",
    "geometry-report":"GEO_SHA", "target-report":"P4_SHA",
    "injection-report":"P5_SHA", "central-report":"P6_SHA",
    "scene-morphology-report":"SCENE_MORPHOLOGY_SHA",
    "scene-baseline-report":"STRESS_PARENT_SHA",
    "target-scene-report":"TARGET_SCENE_SHA", "joint-sky-report":"JOINT_SKY_PARENT_SHA",
    "sky-recovery-report":"SKY_RECOVERY_PARENT_SHA",
    "free-geometry-report":"GEOM08A_SHA", "geometry-recovery-report":"GEOM08B_SHA",
    "joint-geometry-report":"GEOM08C_SHA", "radial-model-report":"STRUCT09A_SHA",
    "isophote-report":"STRUCT09B_SHA", "flexible-profile-report":"FLEXIBLE09_SHA",
    "native-aperture-report":"TOTAL10A_SHA",
}


def file_sha(path):
    h = sha256()
    with path.open("rb") as stream:
        for block in iter(lambda: stream.read(1024*1024), b""):
            h.update(block)
    return h.hexdigest()


def resolve_parents(root, required):
    """Only top-level original ZIP/JSON files; never substitute by filename."""
    matches = {}
    wanted = set(required.values())
    for path in sorted(root.iterdir()):
        if path.is_file() and path.suffix.lower() in (".zip",".json"):
            digest = file_sha(path)
            if digest in wanted:
                matches.setdefault(digest,path)
    missing = {name:d for name,d in required.items() if d not in matches}
    if missing:
        raise ValueError("Missing exact frozen parents: "+json.dumps(missing))
    return {name:matches[d] for name,d in required.items()}


def compare_arrays(got, expected, label, errors):
    a,b = np.asarray(got),np.asarray(expected)
    if a.shape != b.shape or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Shape or finite-value mismatch: "+label)
    np.testing.assert_allclose(a,b,rtol=RTOL,atol=ATOL,err_msg=label)
    errors[label] = max(errors.get(label,0.),float(np.max(np.abs(a-b))) if a.size else 0.)


def difference_audit(got, expected, *, rtol, atol):
    """Report finite numeric differences without changing the comparison gate."""
    a,b = np.asarray(got,float),np.asarray(expected,float)
    if a.shape!=b.shape or not a.size or not np.isfinite(a).all() or not np.isfinite(b).all():
        raise ValueError("Invalid numerical audit inputs")
    delta = np.abs(a-b)
    normalized = delta/(atol+rtol*np.abs(b))
    if not np.isfinite(normalized).all():
        raise ValueError("Nonfinite normalized discrepancy")
    worst = np.unravel_index(np.argmax(normalized),a.shape)
    return dict(n=int(a.size),violations=int(np.count_nonzero(normalized>1)),
                max_abs=float(delta.max()),max_tolerance_ratio=float(normalized.max()),
                worst_index=[int(i) for i in worst],
                current=float(a[worst]),historical=float(b[worst]))


def compare_measurement(got, ref):
    for key,value in ref.items():
        if isinstance(value,dict):
            for b,v in value.items():
                np.testing.assert_array_equal(got[key][b],v,err_msg=key+":"+b)
        else:
            np.testing.assert_array_equal(got[key],value,err_msg=key)
    return {k:got[k] for k in ref}


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--preflight-only",action="store_true")
    p.add_argument("--fixed-score-audit",action="store_true",
                   help="Diagnose covariance parity conditional on archived influence; preserve strict score HOLD")
    a = p.parse_args()
    root = a.directory.resolve(strict=True)
    if file_sha(a.receipt)!=ARCHIVE_SHA:
        raise ValueError("Unexpected TOTAL-10b historical archive")
    with zipfile.ZipFile(a.receipt) as z:
        if z.testzip() is not None:
            raise ValueError("Historical archive CRC failure")
        historical = json.loads(z.read("joint-scene.json"))
    if (historical["science_adopted"] or historical["covariance_calibrated"]
            or historical["git_dirty"] or not historical["originals_unchanged"]
            or set(historical["total10b_fits"])!=set(FIT_KEYS)):
        raise ValueError("Inadmissible historical receipt")
    repo = Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB:
        raise ValueError("Frozen joint-scene driver changed")
    import benchmark_bk5n_joint_scene as driver
    paths = resolve_parents(root,{k:getattr(driver,v) for k,v in PARENTS.items()})
    print("TOTAL10AB_PREFLIGHT_PASS",json.dumps({k:str(v) for k,v in paths.items()}),flush=True)
    if a.preflight_only:
        return 0

    old_run = driver.run_total10b
    old_apertures = driver.observed_aperture_sums
    old_cov = driver.aperture_covariance_propagation
    old_score = driver.total_score_response
    bands = tuple(driver.FIT_BANDS)
    edges = driver.TOTAL_EDGES
    if bands!=("g","r") or len(edges)!=9:
        raise ValueError("Unexpected frozen band or radius order")
    counter = dict(apertures=0,score_responses=0,overlap_cases=0,covariance_matrices=0)
    errors = {}
    score_audits, fresh_influence, sensitivity = {}, {}, {}

    def run(out,receipt,isophotes,scene,root,sc,entries,groups,counts,core,node,area,east,north,rad,
            use,union,fine,images,ivars,kernels,source,xy,jac,data,formal,scales,noise):
        masks = {"all":use,"outer_complement":use&~(union&~fine),"catalogue_complement":use&~union}
        nt = len(counts)
        ext = {b:np.asarray(isophotes["sky07_external"][b]["variance"],float) for b in bands}
        overlaps = {s:native_aperture_group_overlap(rad,m,groups,counts,ivars,edges,
                          band_order=bands,grid_id="frozen-bk5n-native",
                          external_variances=ext) for s,m in masks.items()}
        for s,o in overlaps.items():
            compare_arrays(o["group_variance"],historical["total10b_data_variance_white"],"v",errors)

        def aperture(r,m,im,iv,pa):
            ref = old_apertures(r,m,im,iv,pa)
            got = observed_native_apertures(r,m,im,iv,edges,pixel_area_arcsec2=pa,
                        band_order=bands,grid_id="frozen-bk5n-native")
            result = compare_measurement(got,ref)
            counter["apertures"] += 1
            return result

        def score(*args,**kwargs):
            # The historical score derivative is explicitly held fixed.
            # Recompute frozen derivative for a compatibility check, but
            # do not substitute its round-off differences in covariance.
            i = counter["score_responses"]
            key = FIT_KEYS[i]
            ref = old_score(*args,**kwargs)
            old = historical["total10b_fits"][key]["score_response"]
            if (ref["status"]!="CONDITIONAL_SCORE_RESPONSE" or old["status"]!=ref["status"]
                    or ref["active_switch_count"]!=0 or old["active_switch_count"]!=0):
                raise RuntimeError("Score response gate blocked: "+key)
            np.testing.assert_array_equal(ref["active_target_rows"],old["active_target_rows"])
            audit = difference_audit(ref["influence"],old["influence"],rtol=1e-6,atol=1e-8)
            score_audits[key] = audit
            fresh_influence[key] = np.asarray(ref["influence"],float)
            print("TOTAL10AB_SCORE_AUDIT",json.dumps(dict(fit=key,**audit),allow_nan=False),flush=True)
            if audit["violations"] and not a.fixed_score_audit:
                raise RuntimeError("Strict historical score HOLD: "+key)
            np.testing.assert_allclose(ref["sky_units_nMgy_pix"],old["sky_units_nMgy_pix"],
                                       rtol=RTOL,atol=ATOL)
            counter["score_responses"] += 1
            return {**old,"influence":np.asarray(old["influence"],float),
                    "sky_units_nMgy_pix":np.asarray(old["sky_units_nMgy_pix"],float)}

        def covariance(V,W,v,A,B,M,coherent):
            i = counter["overlap_cases"]
            key,s = FIT_KEYS[i//len(SUPPORTS)],SUPPORTS[i%len(SUPPORTS)]
            o = overlaps[s]
            old = historical["total10b_fits"][key]["supports"][s]
            for label,x,y in (("V",o["raw_white"],V),("W",o["raw_group_cross_white"],W),
                             ("v",o["group_variance"],v),("M",o["raw_group_response"],M),
                             ("archived_W",W,old["raw_fitdata_cross_white"]),
                             ("archived_M",M,old["aperture_group_counts"]),
                             ("archived_B",B,old["correction_parameter_jacobian"])):
                compare_arrays(x,y,label,errors)
            ref = old_cov(V,W,v,A,B,M,coherent)
            got = conditional_aperture_correction_covariance(
                o["raw_white"],o["raw_group_cross_white"],o["group_variance"],
                A,B,o["raw_group_response"],coherent_hypotheses=coherent)
            result = {k:got[k] for k in ("raw_white","fitted_correction_white",
                                        "raw_correction_cross_white","corrected_white")}
            result.update(got["coherent_hypotheses"])
            if set(result)!=set(ref) or set(result)!=set(old["covariance_nMgy2"]):
                raise RuntimeError("Unexpected covariance census")
            for term,value in result.items():
                compare_arrays(value,ref[term],"current:"+term,errors)
                compare_arrays(value,old["covariance_nMgy2"][term],"archive:"+term,errors)
                counter["covariance_matrices"] += 1
            if a.fixed_score_audit:
                # Separate sensitivity calculation, never replace the
                # archived A in the conditional parity receipt.
                fresh = old_cov(V,W,v,fresh_influence[key],B,M,coherent)
                case = {}
                for term in ("corrected_white",*coherent):
                    if np.any(np.diag(fresh[term])<0) or np.any(np.diag(result[term])<0):
                        raise RuntimeError("Negative covariance diagonal: "+term)
                    sd_new = np.sqrt(np.diag(fresh[term]))
                    sd_old = np.sqrt(np.diag(result[term]))
                    case[term] = dict(
                        covariance=difference_audit(fresh[term],result[term],rtol=RTOL,atol=ATOL),
                        flux_sd=difference_audit(sd_new,sd_old,rtol=RTOL,atol=ATOL))
                sensitivity[key+"/"+s] = case
            counter["overlap_cases"] += 1
            return result

        # Frozen self-test invokes the same covariance function with a
        # different synthetic shape. Leave that invocation untouched.
        def route_cov(V,W,v,A,B,M,coherent):
            if np.shape(V)==(16,16):
                return covariance(V,W,v,A,B,M,coherent)
            return old_cov(V,W,v,A,B,M,coherent)

        with patch.object(driver,"observed_aperture_sums",aperture), \
             patch.object(driver,"total_score_response",score), \
             patch.object(driver,"aperture_covariance_propagation",route_cov):
            old_run(out,receipt,isophotes,scene,root,sc,entries,groups,counts,core,node,area,east,north,rad,
                    use,union,fine,images,ivars,kernels,source,xy,jac,data,formal,scales,noise)
        if counter!=dict(apertures=3,score_responses=2,overlap_cases=6,covariance_matrices=42):
            raise RuntimeError("Unexpected replay census: "+str(counter))
        score_hold = any(q["violations"] for q in score_audits.values())
        out["native_core_replay"] = dict(
              status="FIXED_SCORE_PARITY_SCORE_HOLD" if score_hold else "CONDITIONAL_PARITY_NOT_ADOPTED",
              strict_score_status="HOLD" if score_hold else "PASS",
              fixed_score_audit=a.fixed_score_audit,
              score_audits=score_audits,fresh_score_sensitivity=sensitivity,
              counts=dict(counter),max_abs_discrepancies=dict(errors),
              historical_sha256=ARCHIVE_SHA,rtol=RTOL,atol=ATOL,
              archived_score_influence_used=True,score_compatibility_rtol=1e-6,
              score_compatibility_atol=1e-8,covariance_calibrated=False,science_adopted=False)

    args = [str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in paths.items():
        args.extend(["--"+name,str(path)])
    with patch.object(driver,"run_total10b",run),patch.object(sys,"argv",args):
        code = driver.main()
    if code!=0 or counter["overlap_cases"]!=6:
        raise RuntimeError("Incomplete native core replay")
    score_hold = any(q["violations"] for q in score_audits.values())
    summary = dict(counts=counter,max_abs_discrepancies=errors,
          strict_score_status="HOLD" if score_hold else "PASS",
          score_audits=score_audits,fresh_score_sensitivity=sensitivity,
          science_adopted=False,covariance_calibrated=False,
          archived_score_influence_used=True)
    print("TOTAL10AB_FIXED_SCORE_PARITY_PASS" if score_hold else "TOTAL10AB_NATIVE_CORE_PARITY_PASS",
          json.dumps(summary,allow_nan=False),flush=True)
    return 2 if score_hold else 0


if __name__=="__main__":
    raise SystemExit(main())
