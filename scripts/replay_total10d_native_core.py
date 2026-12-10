"""TOTAL-10d native retained-only recovery regression, no science adoption."""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch
import zipfile

import numpy as np

from lsbpipe.photometry.spatial_inference import fit_retained_sersic_blocks
from lsbpipe.photometry.radial_models import (
    EllipseNode, native_restoration_geometry, conditional_mask_restoration,
    recovery_truth_metrics)
from replay_total10ab_native_core import DRIVER_BLOB, PARENTS, file_sha, resolve_parents
from replay_total10c_native_core import compare_tree

ARCHIVE_SHA = "6c2f43b4e7bc7872a55eeeb13cd2c44417d59303c45a22ee301466503bf16552"
RTOL, ATOL = 1e-10, 1e-12
METHODS = {"model","isophote_then_model","symmetry_then_model"}
EXPECTED = dict(geometries=2, fits=48, restorations=48, methods=144, metrics=336)


def audit_history(got, expected, path, stats, fields):
    """Audit every numeric leaf at fixed tolerance; discrete/schema vetoes."""
    if isinstance(got,np.ndarray):
        got = got.tolist()
    if isinstance(expected,np.ndarray):
        expected = expected.tolist()
    if isinstance(got,np.generic):
        got = got.item()
    if isinstance(expected,np.generic):
        expected = expected.item()
    if isinstance(expected,dict):
        if not isinstance(got,dict) or set(got)!=set(expected):
            raise ValueError("Historical field census mismatch: "+path)
        for key in expected:
            audit_history(got[key],expected[key],path+"/"+key,stats,fields)
    elif isinstance(expected,(list,tuple)):
        if not isinstance(got,(list,tuple)) or len(got)!=len(expected):
            raise ValueError("Historical sequence mismatch: "+path)
        for i,(a,b) in enumerate(zip(got,expected)):
            audit_history(a,b,path+"/"+str(i),stats,fields)
    elif isinstance(expected,float):
        if (isinstance(got,bool) or not isinstance(got,(float,int))
                or not np.isfinite(got) or not np.isfinite(expected)):
            raise ValueError("Invalid historical numeric leaf: "+path)
        delta = abs(got-expected)
        ratio = delta/(ATOL+RTOL*abs(expected))
        if not np.isfinite(delta) or not np.isfinite(ratio):
            raise ValueError("Nonfinite historical difference: "+path)
        parts = path.split("/")
        field = next(p for p in reversed(parts) if not p.isdigit())
        # Keep units/parameter families separate; no mixed-unit max claim.
        entry = fields.setdefault(field,dict(n=0,violations=0,max_abs=0.,
                    max_tolerance_ratio=0.,worst_path=None))
        stats["float_values"] += 1
        entry["n"] += 1
        if ratio>1:
            stats["violations"] += 1
            entry["violations"] += 1
        entry["max_abs"] = max(entry["max_abs"],delta)
        if ratio>entry["max_tolerance_ratio"]:
            entry["max_tolerance_ratio"] = ratio
            entry["worst_path"] = path
    else:
        if type(got)!=type(expected) or got!=expected:
            raise AssertionError("Historical discrete mismatch: "+path)
        stats["discrete_values"] += 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--preflight-only",action="store_true")
    a = p.parse_args()
    root = a.directory.resolve(strict=True)
    if file_sha(a.receipt)!=ARCHIVE_SHA:
        raise ValueError("Unexpected immutable TOTAL-10d archive")
    with zipfile.ZipFile(a.receipt) as z:
        if z.testzip() is not None:
            raise ValueError("Historical archive CRC failure")
        historical = json.loads(z.read("joint-scene.json"))
    if (historical["total10d_status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or historical["science_adopted"] or historical["covariance_calibrated"]
            or historical["masked_flux_reconstructed"] or historical["git_dirty"]
            or not historical["originals_unchanged"]
            or not historical["total10d_self_test_pass"]
            or historical["n_total10d_attempts"]!=48
            or historical["total10d_status_counts"]!={"DIAGNOSTIC_NOT_ADOPTED":48}):
        raise ValueError("Inadmissible historical recovery receipt")
    repo = Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB:
        raise ValueError("Frozen joint-scene driver changed")
    import benchmark_bk5n_joint_scene as driver
    required = {**PARENTS,"aperture-covariance-report":"TOTAL10B_SHA",
                "mask-restoration-report":"TOTAL10C_SHA"}
    parents = resolve_parents(root,{k:getattr(driver,v) for k,v in required.items()})
    print("TOTAL10D_PREFLIGHT_PASS",json.dumps({k:str(v) for k,v in parents.items()}),flush=True)
    if a.preflight_only:
        return 0
    bands,edges = tuple(driver.FIT_BANDS),driver.TOTAL_EDGES
    if bands!=("g","r") or len(edges)!=9:
        raise ValueError("Unexpected frozen band/radius order")
    old_run,old_fit = driver.run_mask_recovery,driver.mask_recovery_fit
    old_geo,old_restore = driver.restoration_geometry,driver.restore_aperture
    old_metrics,old_test = driver.recovery_truth_metrics,driver.mask_recovery_self_test
    counts = dict.fromkeys(EXPECTED,0)
    same = dict(float_values=0,discrete_values=0,max_abs=0.)
    archive = dict(float_values=0,discrete_values=0,violations=0)
    fields = {}
    gates = dict(grid_id="frozen-bk5n-native",edges_arcsec=edges,
                 minimum_donors=32,minimum_coverage=.30,minimum_octants=4)

    def geometry(rad,east,north,node,area):
        ref = old_geo(rad,east,north,node,area)
        got = native_restoration_geometry(rad,east,north,EllipseNode(*node),edges,
                pixel_area_arcsec2=area,bin_width_arcsec=driver.RESTORATION_BIN_ARCSEC,
                reflection_max_pixel_fraction=.8,grid_id=gates["grid_id"])
        for key in ref:
            np.testing.assert_array_equal(got[key],ref[key],err_msg=key)
        counts["geometries"] += 1
        return {k:got[k] for k in ref}

    def fit(data,design,sigma):
        ref = old_fit(data,design,sigma)
        got = fit_retained_sersic_blocks(data,design,sigma,band_order=bands,
                starts=[[.015,25.,.7],[.03,45.,1.2]],
                bounds=([.0001,5.,.35],[2.,120.,4.]),f_scale=2.,
                max_nfev=250,tolerance=1e-9,boundary_margin=1e-5)
        result = {k:got[k] for k in ref}
        compare_tree(result,ref,"fit",same,exact=True)
        counts["fits"] += 1
        return result

    def restore(geometry,keep,original_use,corrected,model,archived):
        if not np.isnan(corrected[~keep]).all():
            raise ValueError("Nontraining donor values are exposed")
        ref = old_restore(geometry,keep,original_use,corrected,model,archived)
        got = conditional_mask_restoration(geometry,keep,original_use,corrected,model,
                band_order=bands,bin_width_arcsec=driver.RESTORATION_BIN_ARCSEC,**gates)
        result = {k:got[k] for k in ref}
        compare_tree(result,ref,"restoration",same,exact=True)
        if set(result["methods"])!=METHODS:
            raise ValueError("Unexpected method census")
        counts["restorations"] += 1
        counts["methods"] += len(METHODS)
        return result

    def metrics(estimate,truth,reference):
        ref = old_metrics(estimate,truth,reference)
        got = recovery_truth_metrics(estimate,truth,reference,band_order=bands)
        result = {k:got[k] for k in ref}
        compare_tree(result,ref,"metrics",same,exact=True)
        counts["metrics"] += 1
        return result

    def self_test():
        with patch.object(driver,"mask_recovery_fit",old_fit):
            return old_test()

    def run(out,*args,**kwargs):
        with patch.object(driver,"restoration_geometry",geometry), \
             patch.object(driver,"mask_recovery_fit",fit), \
             patch.object(driver,"restore_aperture",restore), \
             patch.object(driver,"recovery_truth_metrics",metrics), \
             patch.object(driver,"mask_recovery_self_test",self_test):
            old_run(out,*args,**kwargs)
        if counts!=EXPECTED or out["n_total10d_attempts"]!=48:
            raise RuntimeError("Unexpected recovery census: "+str(counts))
        if out["total10d_status_counts"]!=historical["total10d_status_counts"]:
            raise RuntimeError("Recovery status census changed")
        print("TOTAL10D_CURRENT_CORE_PARITY_PASS",json.dumps(dict(
            counts=counts,same_run=same),allow_nan=False),flush=True)
        audit_history(out["total10d_recovery"],historical["total10d_recovery"],
                      "recovery",archive,fields)
        audit_history(out["parent_sha256"],historical["parent_sha256"],
                      "parent_sha256",archive,fields)
        for name,path in parents.items():
            if file_sha(path)!=getattr(driver,required[name]):
                raise RuntimeError("Parent changed: "+name)
        if file_sha(a.receipt)!=ARCHIVE_SHA:
            raise RuntimeError("Historical archive changed")
        out["native_recovery_core_replay"] = dict(
            status="HISTORICAL_NUMERIC_HOLD" if archive["violations"] else "PARITY_NOT_ADOPTED",
            counts=dict(counts),same_run=dict(same),archive=dict(archive),fields=fields,
            historical_sha256=ARCHIVE_SHA,rtol=RTOL,atol=ATOL,
            science_adopted=False,covariance_calibrated=False,independent_validation=False)

    args = [str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        args.extend(["--"+name,str(path)])
    with patch.object(driver,"run_mask_recovery",run),patch.object(sys,"argv",args):
        code = driver.main()
    if code!=0 or counts!=EXPECTED:
        raise RuntimeError("Incomplete native recovery replay")
    hold = bool(archive["violations"])
    print("TOTAL10D_CORE_PARITY_HISTORICAL_HOLD" if hold else "TOTAL10D_NATIVE_CORE_PARITY_PASS",
          json.dumps(dict(counts=counts,same_run=same,archive=archive,fields=fields,
                  historical_status="HOLD" if hold else "PASS",
                  historical_sha256=ARCHIVE_SHA,rtol=RTOL,atol=ATOL,
                  science_adopted=False,covariance_calibrated=False,
                  independent_validation=False),allow_nan=False),flush=True)
    return 2 if hold else 0


if __name__=="__main__":
    raise SystemExit(main())
