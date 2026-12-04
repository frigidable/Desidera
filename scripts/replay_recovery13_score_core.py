"""Native RECOVERY-13f/h score, 13i donor and 13j local stress replay.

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

from lsbpipe.photometry.spatial_inference import (
    conditional_profiled_score_response,conditional_profiled_local_refit)
from lsbpipe.photometry.annular_inference import conditional_gls_score_response
from lsbpipe.photometry.radial_models import (
    EllipseNode,native_restoration_geometry,native_restoration_weights,
    conditional_donor_switch_response)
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
             statuses={"CONDITIONAL_GLS_RESPONSE":195}),
    "i":dict(archive="RECOVERY13I_SHA",parent="recovery13h-report",
             parent_key="recovery13h",record="restoration_covariance_stress",calls=600,
             statuses={"DIAGNOSTIC_NOT_ADOPTED":600}),
    "j":dict(archive="RECOVERY13J_SHA",parent="recovery13i-report",
             parent_key="recovery13i",record="active_set_stress",calls=52,
             statuses={"LOCAL_SOLVER_SUCCESS":52})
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
    p.add_argument("--stage",choices=("f","h","i","j"),required=True)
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
    if stage in ("i","j"):
        required={**required,"recovery13h-report":"RECOVERY13H_SHA"}
    if stage=="j":
        required={**required,"recovery13i-report":"RECOVERY13I_SHA"}
    digests={k:getattr(driver,v) for k,v in required.items()}
    parents=resolve_parents(root,digests)
    digest=getattr(driver,cfg["archive"])
    historical=load(args.receipt,digest)
    parent=load(parents[cfg["parent"]],digests[cfg["parent"]])
    if (historical["parent_sha256"]!={**parent["parent_sha256"],
                    cfg["parent_key"]:digests[cfg["parent"]]}
            or not historical["recovery13"+stage+"_self_test_pass"]
            or historical["recovery13"+stage+"_attempts"]!=26
            or bool(historical["nonlinear_refits_performed"])!=(stage=="j")):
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
    old_i=driver.recovery13i_switch
    old_scene=driver.recovery13i_scene
    old_j=driver.recovery13j_refit
    stress_counts=dict(scenes=0,trials=0,admitted=0,linear_comparisons=0)
    donor_counts=dict(geometry=0,weights=0,methods=0,perturbations=0,joint_cases=0,blocked_parent=0)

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

    def switch_i(L,F,L1,F1,retained,model0,model1):
        operands=(L,F,L1,F1,retained,model0,model1)
        ref=old_i(*operands)
        got=conditional_donor_switch_response(*operands,
                    band_order=tuple(driver.FIT_BANDS),grid_id="frozen-recovery-native")
        result={k:got[k] for k in ref}
        compare_tree(result,ref,"switch/"+str(counts["score_calls"]),same,exact=True)
        statuses["DIAGNOSTIC_NOT_ADOPTED"]=statuses.get("DIAGNOSTIC_NOT_ADOPTED",0)+1
        counts["score_calls"]+=1
        return result

    def scene_i(*a,**kw):
        import benchmark_bk5n_joint_scene as joint
        old_geometry=joint.restoration_geometry
        old_weights=joint.restoration_weights
        # The frozen scene receives its baseline geometry before this hook.
        # Check the baseline as well as each perturbed native map.
        def geo(rad,e,n,node,area):
            ref=old_geometry(rad,e,n,node,area)
            got=native_restoration_geometry(rad,e,n,EllipseNode(*node),joint.TOTAL_EDGES,
                       pixel_area_arcsec2=area,bin_width_arcsec=joint.RESTORATION_BIN_ARCSEC,
                       reflection_max_pixel_fraction=.8,grid_id="frozen-recovery-native")
            for key,v in ref.items():
                np.testing.assert_array_equal(got[key],v,err_msg=key)
            donor_counts["geometry"]+=1
            return {k:got[k] for k in ref}
        def weights(geometry,keep,method):
            L,F=old_weights(geometry,keep,method)
            got=native_restoration_weights(geometry,keep,method,
                edges_arcsec=joint.TOTAL_EDGES,grid_id="frozen-recovery-native",
                minimum_donors=32,minimum_coverage=.30,minimum_octants=4)
            np.testing.assert_array_equal(got["observed_weights"],L)
            np.testing.assert_array_equal(got["fallback_masks"],F)
            donor_counts["weights"]+=1
            return got["observed_weights"],got["fallback_masks"]
        if a[0]["status"]=="CONDITIONAL_MODEL_WHITE_COVARIANCE":
            # Frozen signature: prior,stress,restoration,rad,e,n,g,p,area,
            # kernels,geometry,keep,...
            base=geo(a[3],a[4],a[5],a[6],a[8])
            for key in base:
                np.testing.assert_array_equal(base[key],a[10][key],err_msg=key)
        with patch.object(joint,"restoration_geometry",geo), \
             patch.object(joint,"restoration_weights",weights), \
             patch.object(driver,"recovery13i_switch",switch_i):
            out=old_scene(*a,**kw)
        if out["status"]=="BLOCKED_PARENT_RESPONSE":
            donor_counts["blocked_parent"]+=1
            return out
        if out["status"]!="CONDITIONAL_RESTORATION_STRESS":
            raise RuntimeError("Unexpected restoration stress status")
        donor_counts["methods"]+=len(out["methods"])
        donor_counts["perturbations"]+=len(out["switches"])
        for method in out["methods"].values():
            if method["status"]!="CONDITIONAL_FIXED_DONOR_RESPONSE":
                raise RuntimeError("Historical fixed donor gate changed")
            for row in method["cases"].values():
                if row["status"]!="CONDITIONAL_APERTURE_COVARIANCE":
                    raise RuntimeError("Historical joint covariance gate changed")
                donor_counts["joint_cases"]+=1
        return out

    def refit_j(predict,z,y,sig,profile,lo,hi):
        fn=memoized_prediction(predict)
        operands=(fn,z,y,sig,profile,lo,hi)
        ref=old_j(*operands)
        got=conditional_profiled_local_refit(*operands,band_order=tuple(driver.FIT_BANDS))
        for key in ref:
            compare_tree(got[key],ref[key],"local_refit/"+str(counts["score_calls"])+"/"+key,
                         same,exact=True)
        status="LOCAL_SOLVER_SUCCESS" if got.success else "LOCAL_SOLVER_FAILED"
        statuses[status]=statuses.get(status,0)+1
        counts["score_calls"]+=1
        return got

    def trials(*a,**kw):
        previous=kw.get("replay")
        if previous is None or not kw.get("fit_cov") or bool(kw.get("geometry_gls"))!=(stage in ("h","i","j")) or bool(kw.get("restoration_cov"))!=(stage in ("i","j")) or bool(kw.get("active_stress"))!=(stage=="j"):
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
        attr={"f":"recovery13f_score_response","h":"recovery13h_gls_response","i":"recovery13i_scene","j":"recovery13j_refit"}[stage]
        fn={"f":score_f,"h":score_h,"i":scene_i,"j":refit_j}[stage]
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
            if stage=="j":
                rec=row["active_set_stress"]
                if rec["status"]!="CONDITIONAL_ACTIVE_SET_STRESS":
                    raise RuntimeError("Historical local stress eligibility changed")
                stress_counts["scenes"]+=1
                stress_counts["trials"]+=len(rec["trials"])
                stress_counts["admitted"]+=sum(v["status"]=="DIAGNOSTIC_NOT_ADOPTED" for v in rec["trials"])
                stress_counts["linear_comparisons"]+=sum("linear_parameter_delta" in v for v in rec["trials"])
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
    if stage=="i" and donor_counts!=dict(geometry=225,weights=675,methods=75,
                perturbations=200,joint_cases=300,blocked_parent=1):
        raise RuntimeError("Incomplete donor operator census: "+str(donor_counts))
    if stage=="j" and stress_counts!=dict(scenes=26,trials=52,admitted=52,linear_comparisons=50):
        raise RuntimeError("Incomplete local stress census: "+str(stress_counts))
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
          json.dumps(dict(counts=counts,statuses=statuses,same_run=same,donor_counts=donor_counts,stress_counts=stress_counts),allow_nan=False),flush=True)
    print("RECOVERY13"+stage.upper()+("_SCORE_PARITY_HISTORICAL_HOLD" if hold else "_NATIVE_SCORE_PARITY_PASS"),
          json.dumps(dict(counts=counts,statuses=statuses,archive=archive,fields=fields,donor_counts=donor_counts,stress_counts=stress_counts,
              historical_status="HOLD_INCOMPLETE" if incomplete else "HOLD_NUMERIC" if hold else "PASS",
              incomplete=incomplete,historical_sha256=digest,archived_optima_used=True,
              science_refits_performed=False,local_stress_refits_performed=stage=="j",
              science_adopted=False,covariance_calibrated=False,
              independent_validation=False),allow_nan=False),flush=True)
    return 2 if hold else 0


if __name__=="__main__":
    raise SystemExit(main())
