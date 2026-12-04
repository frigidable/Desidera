"""Native TOTAL-10c parity with frozen models, geometry and input receipts.

No new fits, no acquisition, no adoption. Original driver verifies all
parents and original FITS. Core maps and restored sums are checked against
same-run frozen functions and historical TOTAL-10c restoration output.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch
import zipfile

import numpy as np

from lsbpipe.photometry.radial_models import (
    EllipseNode, native_restoration_geometry, conditional_mask_restoration)
from replay_total10ab_native_core import DRIVER_BLOB, PARENTS, file_sha, resolve_parents

ARCHIVE_SHA = "b53b23634a7beae7589f63ff1ef9d82f12dcab228ff5c81b2378d15efeefc55e"
RTOL, ATOL = 1e-10, 1e-12
METHODS = {"model","isophote_then_model","symmetry_then_model"}
SUPPORTS = {"all","outer_complement","catalogue_complement"}


def compare_tree(got, expected, path, stats, *, exact=False):
    """Compare every field, retaining types, None, shape and discrete counts."""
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
            raise ValueError("Field census mismatch: "+path)
        for key in expected:
            compare_tree(got[key],expected[key],path+"/"+key,stats,exact=exact)
    elif isinstance(expected,(list,tuple)):
        if not isinstance(got,(list,tuple)) or len(got)!=len(expected):
            raise ValueError("Sequence census mismatch: "+path)
        for i,(a,b) in enumerate(zip(got,expected)):
            compare_tree(a,b,path+"/"+str(i),stats,exact=exact)
    elif isinstance(expected,float):
        if isinstance(got,bool) or not isinstance(got,(int,float)):
            raise ValueError("Numeric type mismatch: "+path)
        if not np.isfinite(got) or not np.isfinite(expected):
            raise ValueError("Nonfinite restoration result: "+path)
        delta = abs(got-expected)
        if exact and delta!=0 or not exact and delta>ATOL+RTOL*abs(expected):
            raise AssertionError(f"Restoration parity mismatch: {path}: {got} vs {expected}")
        stats["float_values"] += 1
        stats["max_abs"] = max(stats["max_abs"],delta)
    else:
        if type(got)!=type(expected) or got!=expected:
            raise AssertionError(f"Discrete mismatch: {path}: {got} vs {expected}")
        stats["discrete_values"] += 1


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--preflight-only",action="store_true")
    a = p.parse_args()
    root = a.directory.resolve(strict=True)
    if file_sha(a.receipt)!=ARCHIVE_SHA:
        raise ValueError("Unexpected immutable TOTAL-10c archive")
    with zipfile.ZipFile(a.receipt) as z:
        if z.testzip() is not None:
            raise ValueError("Historical archive CRC failure")
        historical = json.loads(z.read("joint-scene.json"))
    if (historical["total10c_status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or historical["science_adopted"] or historical["covariance_calibrated"]
            or historical["masked_flux_reconstructed"] or historical["git_dirty"]
            or not historical["originals_unchanged"]
            or not historical["total10c_aperture_replay_pass"]
            or not historical["total10c_self_test_pass"]
            or historical["n_total10c_models"]!=14):
        raise ValueError("Inadmissible historical restoration receipt")
    repo = Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB:
        raise ValueError("Frozen joint-scene driver changed")
    import benchmark_bk5n_joint_scene as driver
    required = {**PARENTS,"aperture-covariance-report":"TOTAL10B_SHA"}
    parents = resolve_parents(root,{k:getattr(driver,v) for k,v in required.items()})
    print("TOTAL10C_PREFLIGHT_PASS",json.dumps({k:str(v) for k,v in parents.items()}),flush=True)
    if a.preflight_only:
        return 0
    old_run,old_geo,old_restore = driver.run_total10a,driver.restoration_geometry,driver.restore_aperture
    old_test = driver.total10c_self_test
    bands,edges = tuple(driver.FIT_BANDS),driver.TOTAL_EDGES
    if bands!=("g","r") or len(edges)!=9:
        raise ValueError("Unexpected frozen band/radius order")
    counts = dict(geometries=0,supports=0,methods=0)
    current = dict(float_values=0,discrete_values=0,max_abs=0.)
    archive = dict(float_values=0,discrete_values=0,max_abs=0.)

    def geo(rad,east,north,node,area):
        ref = old_geo(rad,east,north,node,area)
        got = native_restoration_geometry(rad,east,north,EllipseNode(*node),edges,
                    pixel_area_arcsec2=area,bin_width_arcsec=driver.RESTORATION_BIN_ARCSEC,
                    reflection_max_pixel_fraction=.8,grid_id="frozen-bk5n-native")
        for key in ref:
            np.testing.assert_array_equal(got[key],ref[key],err_msg=key)
        counts["geometries"] += 1
        return {k:got[k] for k in ref}

    def restore(geometry,keep,original_use,corrected,model,archived):
        ref = old_restore(geometry,keep,original_use,corrected,model,archived)
        got = conditional_mask_restoration(geometry,keep,original_use,corrected,model,
                    edges_arcsec=edges,band_order=bands,grid_id="frozen-bk5n-native",
                    bin_width_arcsec=driver.RESTORATION_BIN_ARCSEC,minimum_donors=32,
                    minimum_coverage=.30,minimum_octants=4)
        result = {k:got[k] for k in ref}
        compare_tree(result,ref,"same_run",current,exact=True)
        if set(result["methods"])!=METHODS:
            raise ValueError("Unexpected restoration method census")
        counts["supports"] += 1
        counts["methods"] += len(METHODS)
        return result

    def self_test():
        # Keep synthetic controls separate from the observed target counts.
        with patch.object(driver,"restoration_geometry",old_geo), \
             patch.object(driver,"restore_aperture",old_restore):
            return old_test()

    def run(out,*args,**kwargs):
        if not kwargs.get("restore"):
            raise RuntimeError("Not a native TOTAL-10c run")
        with patch.object(driver,"restoration_geometry",geo), \
             patch.object(driver,"restore_aperture",restore), \
             patch.object(driver,"total10c_self_test",self_test):
            old_run(out,*args,**kwargs)
        restoration = out["total10c_restoration"]
        if sum(map(len,restoration.values()))!=14:
            raise RuntimeError("Unexpected restoration model census")
        for models in restoration.values():
            for case in models.values():
                if case["status"]!="DIAGNOSTIC_NOT_ADOPTED" or set(case["supports"])!=SUPPORTS:
                    raise RuntimeError("Incomplete restoration support")
        if counts!=dict(geometries=2,supports=42,methods=126):
            raise RuntimeError("Unexpected native restoration census: "+str(counts))
        compare_tree(restoration,historical["total10c_restoration"],"historical",archive)
        out["native_restoration_core_replay"] = dict(
            status="CONDITIONAL_RESTORATION_PARITY_NOT_ADOPTED",
            historical_sha256=ARCHIVE_SHA,counts=dict(counts),
            same_run=dict(current),archive=dict(archive),rtol=RTOL,atol=ATOL,
            science_adopted=False,covariance_calibrated=False,
            masked_flux_reconstructed=False)

    args = [str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        args.extend(["--"+name,str(path)])
    with patch.object(driver,"run_total10a",run),patch.object(sys,"argv",args):
        code = driver.main()
    if code!=0 or counts["methods"]!=126:
        raise RuntimeError("Incomplete restoration replay")
    print("TOTAL10C_NATIVE_CORE_PARITY_PASS",json.dumps(dict(
          counts=counts,same_run=current,archive=archive,
          science_adopted=False,covariance_calibrated=False,
          masked_flux_reconstructed=False),allow_nan=False),flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
