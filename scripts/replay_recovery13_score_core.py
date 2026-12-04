"""Native RECOVERY-13f/h score replay at immutable archived optima.

Run one frozen mode at a time; original driver verifies native data and
lineage. Compare extracted score operators exactly to frozen same-run
operators. Audit historical differences separately. No science refits,
new site selection or calibration. Embedded synthetic self-tests remain.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import subprocess
import sys
from unittest.mock import patch

import numpy as np

from lsbpipe.photometry.spatial_inference import conditional_profiled_score_response
from lsbpipe.photometry.annular_inference import conditional_gls_score_response
from replay_total10ab_native_core import file_sha,resolve_parents
from replay_total10c_native_core import compare_tree
from replay_total10d_native_core import audit_history
from replay_recovery13e_core import load

DRIVER_BLOB="d17fd48dbda196f9ca4c7f8efd8d360dd85e8866"
JOINT_BLOB="916a985f89e41038b03dc9306b548036e01ad2c7"
COMMON={
    "download-report":"DOWNLOAD_SHA","scene-report":"SCENE_SHA",
    "aperture-report":"AP_SHA","moffat-report":"MOFFAT_SHA",
    "geometry-report":"GEO_SHA","target-report":"P4_SHA",
    "injection-report":"P5_SHA","weight-report":"WEIGHT_SHA",
    "holdout-report":"HOLDOUT_SHA","z-diagnostic-report":"Z12_SHA",
    "asymptotic-report":"TOTAL13_PARENT_SHA",
    **{"recovery13"+c+"-report":"RECOVERY13"+c.upper()+"_SHA" for c in "abcde"}
}
EXTRA={ "recovery13f-report":"RECOVERY13F_SHA","recovery13g-report":"RECOVERY13G_SHA" }
CONFIG={
    "f":dict(archive="RECOVERY13F_SHA",parent="recovery13e-report",
             parent_key="recovery13e",record="full_fit_response",calls=26,
             statuses={"CONDITIONAL_SCORE_RESPONSE":25,"BLOCKED_SCORE_HESSIAN":1}),
    "h":dict(archive="RECOVERY13H_SHA",parent="recovery13g-report",
             parent_key="recovery13g",record="geometry_gls_response",calls=195,
             statuses={"CONDITIONAL_GLS_RESPONSE":195})
}


def site_signature(recovery):
    return tuple((label,case["status"],case.get("training_sha256"))
                 for label,case in sorted(recovery.items()))


def site_index(receipt):
    result={}
    for pos in receipt["positions"]:
        cases=pos.get("recovery13")
        if not cases:
            continue
        sig=site_signature(cases)
        if sig in result:
            raise ValueError("Nonunique recovery site signature")
        result[sig]=(pos["brick"],*pos["center_xy_pix"]),cases
    if len(result)!=9 or sum(len(cases) for _,cases in result.values())!=27:
        raise ValueError("Unexpected nine-site recovery census")
    return result


def memoized_prediction(fn):
    # The frozen predictors are pure functions of parameter coordinates.
    # Cache only within one score comparison to avoid duplicate convolution
    # or radialization. Never cache across scenes or observed data.
    cache={}
    def evaluate(*args):
        key=tuple((a.shape,a.dtype.str,a.tobytes()) for a in map(np.asarray,args))
        if key not in cache:
            cache[key]=np.asarray(fn(*args)).copy()
        return cache[key].copy()
    return evaluate


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--stage",choices=("f","h"),required=True)
    p.add_argument("--receipt",type=Path,required=True)
    p.add_argument("--preflight-only",action="store_true")
    args=p.parse_args()
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parents[1]
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    head=git("rev-parse","HEAD")
    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    for path,digest in (("benchmark_bk5n_robust_scale.py",DRIVER_BLOB),
                        ("benchmark_bk5n_joint_scene.py",JOINT_BLOB)):
        if git("rev-parse","HEAD:scripts/"+path)!=digest:
            raise ValueError("Frozen driver changed: "+path)
    import benchmark_bk5n_robust_scale as driver
    stage=args.stage
    cfg=CONFIG[stage]
    required=COMMON if stage=="f" else {**COMMON,**EXTRA}
    digests={k:getattr(driver,v) for k,v in required.items()}
    parents=resolve_parents(root,digests)
    digest=getattr(driver,cfg["archive"])
    historical=load(args.receipt,digest)
    parent=load(parents[cfg["parent"]],digests[cfg["parent"]])
    if (historical["parent_sha256"]!={**parent["parent_sha256"],
                    cfg["parent_key"]:digests[cfg["parent"]]}
            or not historical["recovery13"+stage+"_self_test_pass"]
            or historical["recovery13"+stage+"_attempts"]!=26
            or historical["nonlinear_refits_performed"]):
        raise ValueError("Historical response lineage or census mismatch")
    old_sites=site_index(parent)
    hist_sites=site_index(historical)
    if set(old_sites)!=set(hist_sites):
        raise ValueError("Historical site signatures differ")
    print("RECOVERY13"+stage.upper()+"_SCORE_PREFLIGHT_PASS",
          json.dumps(dict(parents={k:str(v) for k,v in parents.items()},
                          sites=9,planned_cases=27,git_commit=head)),flush=True)
    if args.preflight_only:
        return 0
    same=dict(float_values=0,discrete_values=0,max_abs=0.)
    archive=dict(float_values=0,discrete_values=0,violations=0)
    fields={}
    incomplete=[]
    statuses={}
    seen=set()
    counts=dict(sites=0,eligible=0,blocked_scene=0,score_calls=0)
    old_trials=driver.recovery13_trials
    old_f=driver.recovery13f_score_response
    old_h=driver.recovery13h_gls_response

    def compare_score(got,ref):
        result={k:got[k] for k in ref}
        compare_tree(result,ref,"score/"+str(counts["score_calls"]),same,exact=True)
        status=result["status"]
        statuses[status]=statuses.get(status,0)+1
        counts["score_calls"]+=1
        return result

    def score_f(predict,z,y,sig,profile,linear,steps):
        fn=memoized_prediction(predict)
        operands=(fn,z,y,sig,profile,linear,steps)
        ref=old_f(*operands)
        got=conditional_profiled_score_response(*operands,
                    band_order=tuple(driver.FIT_BANDS),interior_solution=True)
        return compare_score(got,ref)

    def score_h(forward,p,g,y,C,ps,gs):
        fn=memoized_prediction(forward)
        operands=(fn,p,g,y,C,ps,gs)
        ref=old_h(*operands)
        got=conditional_gls_score_response(*operands,
                    band_order=tuple(driver.FIT_BANDS),interior_solution=True)
        return compare_score(got,ref)

    def trials(*a,**kw):
        previous=kw.get("replay")
        if previous is None or not kw.get("fit_cov") or bool(kw.get("geometry_gls"))!=(stage=="h"):
            raise RuntimeError("Unexpected native replay mode")
        sig=site_signature(previous)
        if sig not in old_sites or sig in seen:
            raise RuntimeError("Unexpected or repeated recovery site")
        site,_=old_sites[sig]
        hist_site,expected=hist_sites[sig]
        if site!=hist_site:
            raise RuntimeError("Historical site identity mismatch")
        if stage=="h":
            for case in previous.values():
                for stress in case.get("coherent_stress",{}).get("growth_fits",{}).values():
                    for fit in stress["growth_fits"].values():
                        if fit["status"]=="DIAGNOSTIC_NOT_ADOPTED" and (
                            np.any(fit["active_or_near_bounds"]) or fit["outer_re_arcsec"] is not None):
                            raise RuntimeError("Historical GLS is not an interior single-profile solution")
        # Patch only native scene calls, not the driver's synthetic tests.
        attr="recovery13f_score_response" if stage=="f" else "recovery13h_gls_response"
        fn=score_f if stage=="f" else score_h
        with patch.object(driver,attr,fn):
            result=old_trials(*a,**kw)
        if site_signature(result)!=sig:
            raise RuntimeError("Native scene or support status changed")
        seen.add(sig)
        counts["sites"]+=1
        for label,row in result.items():
            if row["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                counts["blocked_scene"]+=1
                continue
            counts["eligible"]+=1
            path="/".join(map(str,(*site,label,cfg["record"])))
            # Historical discrete/schema differences are distinct HOLDs,
            # never passed off as complete numeric comparison.
            try:
                audit_history(row[cfg["record"]],expected[label][cfg["record"]],
                              path,archive,fields)
            except (AssertionError,ValueError) as exc:
                incomplete.append(dict(path=path,error=str(exc)))
        print("RECOVERY13"+stage.upper()+"_SITE_SCORE_PARITY",
              json.dumps(dict(site=list(site),counts=counts,statuses=statuses)),flush=True)
        return result

    argv=[str(repo/"scripts"/"benchmark_bk5n_robust_scale.py"),"--directory",str(root)]
    for name,path in parents.items():
        argv.extend(["--"+name,str(path)])
    with patch.object(driver,"recovery13_trials",trials),patch.object(sys,"argv",argv):
        code=driver.main()
    if code!=0 or counts!=dict(sites=9,eligible=26,blocked_scene=1,score_calls=cfg["calls"]):
        raise RuntimeError("Incomplete native response replay: "+str(counts))
    for name,path in parents.items():
        if file_sha(path)!=digests[name]:
            raise RuntimeError("Parent changed: "+name)
    if file_sha(args.receipt)!=digest or git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise RuntimeError("Historical archive or checkout changed")
    status_match=statuses==cfg["statuses"]
    if not status_match:
        incomplete.append(dict(path="score_status_census",error="Historical response gate census differs"))
    hold=bool(incomplete or archive["violations"])
    print("RECOVERY13"+stage.upper()+"_CURRENT_SCORE_PARITY_PASS",
          json.dumps(dict(counts=counts,statuses=statuses,same_run=same),allow_nan=False),flush=True)
    print("RECOVERY13"+stage.upper()+("_SCORE_PARITY_HISTORICAL_HOLD" if hold else "_NATIVE_SCORE_PARITY_PASS"),
          json.dumps(dict(counts=counts,statuses=statuses,archive=archive,fields=fields,
              historical_status="HOLD_INCOMPLETE" if incomplete else "HOLD_NUMERIC" if hold else "PASS",
              incomplete=incomplete,historical_sha256=digest,archived_optima_used=True,
              science_refits_performed=False,science_adopted=False,covariance_calibrated=False,
              independent_validation=False),allow_nan=False),flush=True)
    return 2 if hold else 0


if __name__=="__main__":
    raise SystemExit(main())
