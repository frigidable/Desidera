"""Replay the 144 frozen TOTAL-10f conditional GLS diagnostics on native responses.

The original driver reconstructs native aperture operators, verifies FITS and
immutable parents, and retains the original restored flux and covariance.
No new model choice, uncertainty calibration or physical halo inference.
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
from scipy.signal import fftconvolve
from lsbpipe.photometry.annular_inference import native_cumulative_aperture_response
from lsbpipe.photometry.radial_models import sersic_intensity

from lsbpipe.photometry.radial_models import fit_conditional_growth_curve_gls
from replay_total10ab_native_core import DRIVER_BLOB,PARENTS,file_sha,resolve_parents
from replay_total10c_native_core import compare_tree
from replay_total10d_native_core import audit_history

ARCHIVE_SHA="82e303ff375228c8e91a6bde8de4f5e17a6f17a9cb681ac8070b8b76ab50cd41"
RTOL,ATOL=1e-10,1e-12


class ResponseAuditComplete(Exception):
    """Stop before any GLS fits or frozen driver receipt in response-only mode."""


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory",type=Path,required=True)
    parser.add_argument("--receipt",type=Path,required=True)
    parser.add_argument("--preflight-only",action="store_true")
    parser.add_argument("--response-only",action="store_true")
    args=parser.parse_args()
    root=args.directory.resolve(strict=True)
    if file_sha(args.receipt)!=ARCHIVE_SHA:
        raise ValueError("Unexpected immutable TOTAL-10f archive")
    with zipfile.ZipFile(args.receipt) as z:
        if z.testzip() is not None:
            raise ValueError("Historical archive CRC failure")
        historical=json.loads(z.read("joint-scene.json"))
    if (historical["total10f_status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or historical["science_adopted"] or historical["geometry_adopted"]
            or historical["covariance_calibrated"] or historical["masked_flux_reconstructed"]
            or historical["git_dirty"] or not historical["originals_unchanged"]
            or not historical["total10f_self_test_pass"]
            or historical["n_total10f_attempts"]!=144
            or historical["total10f_status_counts"]!={"DIAGNOSTIC_NOT_ADOPTED":144}):
        raise ValueError("Inadmissible historical GLS receipt")
    repo=Path(__file__).resolve().parent.parent

    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()

    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB:
        raise ValueError("Frozen joint-scene driver changed")
    import benchmark_bk5n_joint_scene as driver
    required={**PARENTS,"aperture-covariance-report":"TOTAL10B_SHA",
              "mask-restoration-report":"TOTAL10C_SHA","mask-recovery-report":"TOTAL10D_SHA",
              "restored-covariance-report":"TOTAL10E_SHA"}
    parents=resolve_parents(root,{k:getattr(driver,v) for k,v in required.items()})
    print("TOTAL10F_PREFLIGHT_PASS",json.dumps({k:str(v) for k,v in parents.items()}),flush=True)
    if args.preflight_only:
        return 0
    bands=tuple(driver.FIT_BANDS)
    radii=driver.TOTAL_EDGES[1:]
    if bands!=("g","r") or len(radii)!=8:
        raise ValueError("Unexpected frozen band/radius order")
    head=git("rev-parse","HEAD")
    response_audit={}
    def response_only(out,previous,restored,isophotes,groups,counts,area,east,north,rad,
                      use,union,fine,kernels):
        for old in (previous,restored,isophotes):
            for key in ("support_sha256","candidate_source","group_keys","counts"):
                np.testing.assert_equal(out[key],old[key])
            for key in ("raw_mean_nMgy_pix","formal_mean_variance","scales","skies"):
                np.testing.assert_equal(driver.clean(out[key]),old[key])
        np.testing.assert_equal(out["parent_sha256"],historical["parent_sha256"])
        geom=rad<radii[-1]
        labels=np.where(geom,np.searchsorted(driver.TOTAL_EDGES,rad,side="right")-1,-1)
        gc=np.bincount(labels[geom],minlength=len(radii))
        np.testing.assert_array_equal(gc,restored["total10a_measurements"]["all"]["geometric_ring_counts"])
        ops={b:driver.native_geometry_adjoint(labels,gc,kernels[b],east,north) for b in bands}
        for name in ("elliptical_exp","elliptical_dev"):
            key=name+":outer_profile:constant"
            ar=isophotes["isophote09_fits"][key]["constant"]
            node=np.asarray(ar["inner_node"])
            rr,_=driver.ellipse(east,north,node)
            p=np.asarray(ar["fits"]["full"]["parameters"])
            for j,b in enumerate(bands):
                nodes,R=driver.radialize_adjoint(ops[b],node)
                C=np.cumsum(R*gc[:,None],axis=0)
                got=native_cumulative_aperture_response(rad,rr,driver.TOTAL_EDGES,kernels[b],
                    radial_step_arcsec=.25,grid_id="frozen-bk5n-native",
                    model_grid_id="frozen-bk5n-native")
                for label,a,z in (("nodes",got["radial_nodes_arcsec"],nodes),
                                  ("ring_mean",got["ring_mean_response"],R),
                                  ("cumulative",got["cumulative_flux_response"],C),
                                  ("counts",got["geometric_ring_counts"],gc)):
                    np.testing.assert_array_equal(a,z,err_msg=label)
                profile=sersic_intensity(nodes,*p[j])
                pred=C@profile
                direct=fftconvolve(np.interp(rr,nodes,profile),kernels[b],mode="same")
                sums=np.cumsum(np.bincount(labels[geom],weights=direct[geom],minlength=len(radii)))
                np.testing.assert_allclose(pred,sums,rtol=RTOL,atol=1e-9)
                archived=np.asarray(historical["total10f_fits"][key]["supports"]
                                    ["outer_complement"]["model"]["reference_model_cumulative_flux_nMgy"])[:,j]
                np.testing.assert_allclose(pred,archived,rtol=RTOL,atol=1e-9)
                response_audit[name+"/"+b]=dict(nodes=len(nodes),rings=len(gc),
                    same_run_exact=True,direct_max_abs_nMgy=float(np.max(abs(pred-sums))),
                    historical_max_abs_nMgy=float(np.max(abs(pred-archived))))
        raise ResponseAuditComplete()

    old_fit,old_run=driver.growth_curve_gls,driver.run_total10f
    old_test=driver.total10f_self_test
    same=dict(float_values=0,discrete_values=0,max_abs=0.)
    archive=dict(float_values=0,discrete_values=0,violations=0)
    fields={}
    counts=dict(fits=0,conditional_covariance=0,blocked_covariance=0)
    history_status="NOT_RUN"
    history_error=None

    def fit(flux,covariance,response,q,area,limit,outer_re,initial):
        ref=old_fit(flux,covariance,response,q,area,limit,outer_re,initial)
        got=fit_conditional_growth_curve_gls(flux,covariance,response,
            radii_arcsec=radii,band_order=bands,grid_id="frozen-bk5n-native",
            axis_ratio=q,pixel_area_arcsec2=area,limit_arcsec=limit,
            outer_re_arcsec=outer_re,initial=initial,alternate_re_arcsec=[20.,35.])
        result={k:got[k] for k in ref}
        compare_tree(result,ref,"fit/"+str(counts["fits"]),same,exact=True)
        counts["fits"]+=1
        if result.get("conditional_linear_covariance_status")=="CONDITIONAL_NOT_CALIBRATED":
            counts["conditional_covariance"]+=1
        else:
            counts["blocked_covariance"]+=1
        return result

    def self_test():
        with patch.object(driver,"growth_curve_gls",old_fit):
            return old_test()

    def run(out,*a,**kw):
        nonlocal history_status,history_error
        with patch.object(driver,"growth_curve_gls",fit), \
             patch.object(driver,"total10f_self_test",self_test):
            old_run(out,*a,**kw)
        if counts["fits"]!=144 or out["n_total10f_attempts"]!=144:
            raise RuntimeError("Unexpected TOTAL-10f census")
        print("TOTAL10F_CURRENT_CORE_PARITY_PASS",json.dumps(dict(
            counts=counts,same_run=same,status_counts=out["total10f_status_counts"]),
            allow_nan=False),flush=True)
        # Exact schema and discrete comparisons are never relaxed. Report
        # a distinct incomplete historical audit if optimizer gates differ.
        try:
            audit_history(out["total10f_fits"],historical["total10f_fits"],
                          "fits",archive,fields)
            audit_history(out["total10f_status_counts"],historical["total10f_status_counts"],
                          "status_counts",archive,fields)
        except (AssertionError,ValueError) as exc:
            history_status="HOLD_INCOMPLETE"
            history_error=str(exc)
        else:
            history_status="HOLD_NUMERIC" if archive["violations"] else "PASS"
        audit_history(out["parent_sha256"],historical["parent_sha256"],
                      "parent_sha256",archive,fields)
        for name,path in parents.items():
            if file_sha(path)!=getattr(driver,required[name]):
                raise RuntimeError("Parent changed: "+name)
        if file_sha(args.receipt)!=ARCHIVE_SHA:
            raise RuntimeError("Historical archive changed")
        out["native_growth_gls_core_replay"]=dict(
            status="PARITY_NOT_ADOPTED" if history_status=="PASS" else "HISTORICAL_HOLD",
            historical_status=history_status,historical_error=history_error,
            counts=counts,same_run=same,archive=archive,fields=fields,
            historical_sha256=ARCHIVE_SHA,rtol=RTOL,atol=ATOL,
            science_adopted=False,covariance_calibrated=False,independent_validation=False)

    argv=[str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        argv.extend(["--"+name,str(path)])
    if args.response_only:
        try:
            with patch.object(driver,"run_total10f",response_only),patch.object(sys,"argv",argv):
                driver.main()
        except ResponseAuditComplete:
            if len(response_audit)!=4:
                raise RuntimeError("Incomplete native response audit")
            download=json.loads(parents["download-report"].read_text(encoding="utf-8-sig"))
            entries=download["results"]
            if len(entries)!=22 or len({e["relative_path"] for e in entries})!=22:
                raise RuntimeError("Unexpected original census")
            for entry in entries:
                if entry["state"]!="DOWNLOADED" or file_sha(root/entry["relative_path"])!=entry["sha256"]:
                    raise RuntimeError("Original changed: "+entry["relative_path"])
            for name,path in parents.items():
                if file_sha(path)!=getattr(driver,required[name]):
                    raise RuntimeError("Parent changed: "+name)
            if file_sha(args.receipt)!=ARCHIVE_SHA or git("status","--porcelain") or git("rev-parse","HEAD")!=head:
                raise RuntimeError("Historical archive or checkout changed")
            print("TOTAL10F_NATIVE_RESPONSE_PARITY_PASS",json.dumps(dict(
                cases=response_audit,originals_unchanged=True,gls_fits_recomputed=0,
                frozen_driver_receipt_created=False,git_commit=head,
                science_adopted=False,covariance_calibrated=False),allow_nan=False),flush=True)
            return 0
        raise RuntimeError("Response-only audit did not reach expected stop")
    with patch.object(driver,"run_total10f",run),patch.object(sys,"argv",argv):
        code=driver.main()
    if code!=0 or counts["fits"]!=144 or history_status=="NOT_RUN":
        raise RuntimeError("Incomplete native GLS replay")
    hold=history_status!="PASS"
    print("TOTAL10F_CORE_PARITY_HISTORICAL_HOLD" if hold else "TOTAL10F_NATIVE_CORE_PARITY_PASS",
          json.dumps(dict(counts=counts,same_run=same,archive=archive,fields=fields,
              historical_status=history_status,historical_error=history_error,
              historical_sha256=ARCHIVE_SHA,rtol=RTOL,atol=ATOL,
              science_adopted=False,covariance_calibrated=False,independent_validation=False),
              allow_nan=False),flush=True)
    return 2 if hold else 0


if __name__=="__main__":
    raise SystemExit(main())
