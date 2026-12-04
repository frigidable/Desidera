"""Native TOTAL-10e replay: fixed donor weights, diffuse derivatives and covariance.

The frozen driver verifies all original FITS and parent receipts. Archived
score influence is retained. The generic operators replace covariance
operands only after comparison with the same-run frozen calculation.
Historical numeric HOLD is separate from same-run operator parity.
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
    EllipseNode, native_restoration_geometry, native_restoration_weights,
    native_sersic_log_derivatives)
from lsbpipe.photometry.block_covariance import native_restored_aperture_operands
from lsbpipe.photometry.uncertainty_budget import conditional_aperture_correction_covariance
from replay_total10ab_native_core import DRIVER_BLOB, PARENTS, file_sha, resolve_parents, compare_arrays
from replay_total10b_core import FIT_KEYS, SUPPORTS
from replay_total10d_native_core import audit_history

ARCHIVE_SHA = "37e654067f59d46a423f2e10cfbd5ae96492ed0691ecdedf26841454b919e0d8"
RTOL, ATOL = 1e-10, 1e-12
METHODS = ("model","isophote_then_model","symmetry_then_model")
CASES = tuple((k,s,m) for k in FIT_KEYS for s in SUPPORTS for m in METHODS)


def case_at(index):
    if not 0<=index<len(CASES):
        raise ValueError("Unexpected TOTAL-10e covariance case index")
    return CASES[index]


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory",type=Path,required=True)
    parser.add_argument("--receipt",type=Path,required=True)
    parser.add_argument("--preflight-only",action="store_true")
    args = parser.parse_args()
    root = args.directory.resolve(strict=True)
    if file_sha(args.receipt)!=ARCHIVE_SHA:
        raise ValueError("Unexpected immutable TOTAL-10e archive")
    with zipfile.ZipFile(args.receipt) as z:
        if z.testzip() is not None:
            raise ValueError("Historical archive CRC failure")
        historical = json.loads(z.read("joint-scene.json"))
    if (historical["total10e_status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or historical["science_adopted"] or historical["geometry_adopted"]
            or historical["covariance_calibrated"] or historical["masked_flux_reconstructed"]
            or historical["git_dirty"] or not historical["originals_unchanged"]
            or not historical["total10e_self_test_pass"] or historical["n_total10e_cases"]!=18):
        raise ValueError("Inadmissible historical restored covariance receipt")
    repo = Path(__file__).resolve().parent.parent

    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()

    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB:
        raise ValueError("Frozen joint-scene driver changed")
    import benchmark_bk5n_joint_scene as driver
    required = {**PARENTS,"aperture-covariance-report":"TOTAL10B_SHA",
                "mask-restoration-report":"TOTAL10C_SHA","mask-recovery-report":"TOTAL10D_SHA"}
    parents = resolve_parents(root,{k:getattr(driver,v) for k,v in required.items()})
    print("TOTAL10E_PREFLIGHT_PASS",json.dumps({k:str(v) for k,v in parents.items()}),flush=True)
    if args.preflight_only:
        return 0
    bands,edges = tuple(driver.FIT_BANDS),driver.TOTAL_EDGES
    if bands!=("g","r") or len(edges)!=9 or tuple(driver.RESTORATION_METHODS)!=METHODS:
        raise ValueError("Unexpected frozen band/radius/method order")
    old_run,old_weights = driver.run_total10e,driver.restoration_weights
    old_cov,old_test = driver.aperture_covariance_propagation,driver.total10e_self_test
    old_template = driver.finite_elliptical_template
    counts = dict(geometries=0,derivative_models=0,weights=0,cases=0,matrices=0)
    errors,fields = {},{}
    archive = dict(float_values=0,discrete_values=0,violations=0)

    def run(out,recovery,receipt,covariance,isophotes,groups,group_counts,area,east,north,rad,
            use,union,fine,images,ivars,kernels,source,xy,jac,noise):
        ext = {b:np.asarray(isophotes["sky07_external"][b]["variance"]) for b in bands}
        support = {"all":use,"outer_complement":use&~(union&~fine),"catalogue_complement":use&~union}
        model_data,operands = {},{}
        current_templates = None

        def template(*a,**kw):
            nonlocal current_templates
            result = old_template(*a,**kw)
            current_templates = result[1]
            return result

        def weights(geometry,keep,method):
            key,s,m = case_at(counts["weights"])
            if m!=method or not np.array_equal(keep,support[s]):
                raise RuntimeError("Unexpected native restoration case order")
            if key not in model_data:
                ar = isophotes["isophote09_fits"][key]["constant"]
                fit = ar["fits"]["full"]
                node = ar["inner_node"]
                checked = native_restoration_geometry(rad,east,north,EllipseNode(*node),edges,
                          pixel_area_arcsec2=area,bin_width_arcsec=driver.RESTORATION_BIN_ARCSEC,
                          reflection_max_pixel_fraction=.8,grid_id="frozen-bk5n-native")
                for name,val in geometry.items():
                    np.testing.assert_array_equal(checked[name],val,err_msg=name)
                counts["geometries"] += 1
                rr,_ = driver.ellipse(east,north,np.asarray(node))
                nodes = np.arange(0,np.ceil(rr.max()*4)/4+.251,.25)
                diffuse = native_sersic_log_derivatives(rr,nodes,fit["parameters"],kernels,
                              band_order=bands,grid_id="frozen-bk5n-native",log_step=1e-5)
                counts["derivative_models"] += 1
                if current_templates is None:
                    raise RuntimeError("No frozen compact templates")
                templates = dict(zip(bands,current_templates))
                info = covariance["total10b_fits"][key]["score_response"]
                model_data[key] = (diffuse,templates,info)
                for b in bands:
                    j = bands.index(b)
                    compare_arrays(driver.group_mean(diffuse["model_nMgy_pix"][b],groups,group_counts),
                                   np.asarray(fit["inner_mean_nMgy_pix"])[:,j],"diffuse_group_mean",errors)
            diffuse,templates,info = model_data[key]
            oldL,oldF = old_weights(geometry,keep,method)
            w = native_restoration_weights(geometry,keep,method,edges_arcsec=edges,
                        grid_id="frozen-bk5n-native",minimum_donors=32,minimum_coverage=.30,minimum_octants=4)
            np.testing.assert_array_equal(w["observed_weights"],oldL)
            np.testing.assert_array_equal(w["fallback_masks"],oldF)
            op = native_restored_aperture_operands(w,groups,group_counts,ivars,templates,
                    info["sky_units_nMgy_pix"],diffuse["derivatives"],diffuse["half_step_derivatives"],
                    band_order=bands,grid_id="frozen-bk5n-native",external_variances=ext)
            operands[key,s,m] = op
            counts["weights"] += 1
            return w["observed_weights"],w["fallback_masks"]

        def cov(V,W,v,A,B,M,coherent):
            key,s,m = case_at(counts["cases"])
            if counts["weights"]!=counts["cases"]+1 or (key,s,m) not in operands:
                raise RuntimeError("Restored covariance called before matching weights")
            op = operands[key,s,m]
            np.testing.assert_array_equal(A,model_data[key][2]["influence"])
            for label,new,old in (
                ("V",op["raw_white"],V),("W",op["raw_group_cross_white"],W),
                ("v",op["group_variance"],v),("M",op["raw_group_response"],M),
                ("B-H",op["net_subtraction_jacobian"],B)):
                compare_arrays(new,old,label,errors)
            ref = old_cov(V,W,v,A,B,M,coherent)
            got = conditional_aperture_correction_covariance(
                op["raw_white"],op["raw_group_cross_white"],op["group_variance"],
                A,op["net_subtraction_jacobian"],op["raw_group_response"],
                coherent_hypotheses=coherent)
            result = {k:got[k] for k in ("raw_white","fitted_correction_white",
                                        "raw_correction_cross_white","corrected_white")}
            result.update(got["coherent_hypotheses"])
            if set(result)!=set(ref) or len(result)!=7:
                raise RuntimeError("Unexpected matrix census")
            for name,value in result.items():
                compare_arrays(value,ref[name],"same_run:"+name,errors)
                counts["matrices"] += 1
            counts["cases"] += 1
            return result

        def self_test():
            # Exclude original synthetic self-test from native case counts.
            with patch.object(driver,"restoration_weights",old_weights), \
                 patch.object(driver,"aperture_covariance_propagation",old_cov):
                return old_test()

        with patch.object(driver,"restoration_weights",weights), \
             patch.object(driver,"aperture_covariance_propagation",cov), \
             patch.object(driver,"finite_elliptical_template",template), \
             patch.object(driver,"total10e_self_test",self_test):
            old_run(out,recovery,receipt,covariance,isophotes,groups,group_counts,area,
                    east,north,rad,use,union,fine,images,ivars,kernels,source,xy,jac,noise)
        if counts!=dict(geometries=2,derivative_models=2,weights=18,cases=18,matrices=126):
            raise RuntimeError("Unexpected TOTAL-10e native census: "+str(counts))
        if out["n_total10e_cases"]!=18:
            raise RuntimeError("Unexpected driver case census")
        for key,s,m in CASES:
            row = out["total10e_fits"][key][s][m]
            op = operands[key,s,m]
            for label in ("subtraction_jacobian","fallback_galaxy_jacobian",
                          "net_subtraction_jacobian","max_derivative_step_change"):
                compare_arrays(op[label],row[label],label,errors)
        print("TOTAL10E_CURRENT_CORE_PARITY_PASS",json.dumps(dict(
            counts=counts,max_abs_discrepancies=errors),allow_nan=False),flush=True)
        for label in ("total10e_fits","total10e_data_variance_white","parent_sha256"):
            audit_history(out[label],historical[label],label,archive,fields)
        for name,path in parents.items():
            if file_sha(path)!=getattr(driver,required[name]):
                raise RuntimeError("Parent changed: "+name)
        if file_sha(args.receipt)!=ARCHIVE_SHA:
            raise RuntimeError("Historical archive changed")
        out["native_restored_covariance_core_replay"] = dict(
            status="HISTORICAL_NUMERIC_HOLD" if archive["violations"] else "PARITY_NOT_ADOPTED",
            counts=dict(counts),max_abs_discrepancies=dict(errors),archive=dict(archive),fields=fields,
            historical_sha256=ARCHIVE_SHA,rtol=RTOL,atol=ATOL,
            archived_score_influence_used=True,science_adopted=False,covariance_calibrated=False)

    argv = [str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        argv.extend(["--"+name,str(path)])
    with patch.object(driver,"run_total10e",run),patch.object(sys,"argv",argv):
        code = driver.main()
    if code!=0 or counts["cases"]!=18:
        raise RuntimeError("Incomplete native restored covariance replay")
    hold = bool(archive["violations"])
    print("TOTAL10E_CORE_PARITY_HISTORICAL_HOLD" if hold else "TOTAL10E_NATIVE_CORE_PARITY_PASS",
          json.dumps(dict(counts=counts,max_abs_discrepancies=errors,archive=archive,fields=fields,
                          historical_status="HOLD" if hold else "PASS",
                          historical_sha256=ARCHIVE_SHA,rtol=RTOL,atol=ATOL,
                          archived_score_influence_used=True,science_adopted=False,
                          covariance_calibrated=False),allow_nan=False),flush=True)
    return 2 if hold else 0


if __name__=="__main__":
    raise SystemExit(main())
