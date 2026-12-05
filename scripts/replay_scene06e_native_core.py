"""Native SCENE-06e parity of hybrid groups, templates and fixed-scene fits.

The original driver verifies frozen input lineage, native FITS and support.
Compare extracted operators to frozen operators on identical current inputs;
audit the historical receipt separately. No new scene hypotheses or data.
The freshly generated receipt is diagnostic, not a replacement frozen parent.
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

from lsbpipe.photometry.spatial_inference import (
    native_hybrid_scene_groups,native_hybrid_group_means,
    native_hybrid_radial_response,fit_conditional_fixed_scene)
from lsbpipe.photometry.radial_models import native_finite_elliptical_template
from replay_total10ab_native_core import DRIVER_BLOB,PARENTS,file_sha,resolve_parents
from replay_total10c_native_core import compare_tree
from replay_total10d_native_core import audit_history

ARCHIVE_SHA="82f0f8be1f9305823f48456606c13bfea2a77e155cae4445806ccbeacf70f467"
PARENT_NAMES=("download-report","scene-report","aperture-report","moffat-report",
              "geometry-report","target-report","injection-report","central-report",
              "scene-morphology-report","scene-baseline-report")
HISTORY_FIELDS=("support_sha256","observed_pixels","candidate_source","group_keys",
                "counts","formal_mean_variance","raw_mean_nMgy_pix","compact_response",
                "n_core_groups","n_outer_groups","n_core_pixels","scales","skies",
                "morphology","profile_group_indices","target_fits","core_holdout",
                "n_target_fits","n_core_holdout_attempts","n_baseline_replays",
                "baseline_replay_pass","scene06e_self_test_pass","scene06e_status")


def read_zip(path,member):
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:
            raise ValueError("Archive CRC failure: "+str(path))
        return json.loads(z.read(member))


def audit_complete(got,expected,path,stats,fields,issues):
    """Continue across discrete differences; never silently skip a leaf."""
    if isinstance(got,np.ndarray):
        got=got.tolist()
    if isinstance(expected,np.ndarray):
        expected=expected.tolist()
    if isinstance(got,np.generic):
        got=got.item()
    if isinstance(expected,np.generic):
        expected=expected.item()
    if isinstance(expected,dict):
        if not isinstance(got,dict) or set(got)!=set(expected):
            issues.append(dict(path=path,reason="field census mismatch"))
            return
        for key in expected:
            audit_complete(got[key],expected[key],path+"/"+key,stats,fields,issues)
    elif isinstance(expected,(list,tuple)):
        if not isinstance(got,(list,tuple)) or len(got)!=len(expected):
            issues.append(dict(path=path,reason="sequence census mismatch"))
            return
        for i,(a,b) in enumerate(zip(got,expected)):
            audit_complete(a,b,path+"/"+str(i),stats,fields,issues)
    else:
        try:
            audit_history(got,expected,path,stats,fields)
        except (ValueError,AssertionError) as exc:
            issues.append(dict(path=path,reason=str(exc)))


def main():
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--directory",type=Path,required=True)
    parser.add_argument("--receipt",type=Path,required=True)
    parser.add_argument("--preflight-only",action="store_true")
    args=parser.parse_args()
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parents[1]
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    head=git("rev-parse","HEAD")
    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    if git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB:
        raise ValueError("Frozen driver changed")
    if file_sha(args.receipt)!=ARCHIVE_SHA:
        raise ValueError("Unexpected immutable SCENE-06e receipt")
    hist=read_zip(args.receipt,"joint-scene.json")
    import benchmark_bk5n_joint_scene as driver
    digests={k:getattr(driver,PARENTS[k]) for k in PARENT_NAMES}
    parents=resolve_parents(root,digests)
    lineage={k:digests[k+"-report"] for k in ("download","scene","aperture",
                    "moffat","geometry","target","injection","central")}
    lineage.update(joint_scene=digests["scene-baseline-report"],
                   scene_morphology=digests["scene-morphology-report"])
    if (hist["parent_sha256"]!=lineage or hist["git_dirty"]
            or not hist["originals_unchanged"] or hist["science_adopted"]
            or hist["covariance_calibrated"] or hist["geometry_adopted"]
            or hist["masked_flux_reconstructed"] or hist["independent_validation"]
            or not hist["baseline_replay_pass"] or not hist["scene06e_self_test_pass"]
            or hist["n_target_fits"]!=60 or hist["n_core_holdout_attempts"]!=40
            or hist["n_baseline_replays"]!=18 or hist["observed_pixels"]!=171884
            or hist["n_core_groups"]!=439 or hist["n_core_pixels"]!=6598
            or tuple(hist["target"])!=driver.TARGET
            or (hist["release"],hist["region"],hist["brick"])!=(driver.RELEASE,driver.REGION,driver.BRICK)):
        raise ValueError("Inadmissible historical SCENE-06e")
    ap=read_zip(parents["aperture-report"],"aperture-report.json")
    x0,y0,x1,y1=ap["window_xyxy"]
    grid=ap["native_grid"]
    bands=tuple(driver.FIT_BANDS)
    print("SCENE06E_PREFLIGHT_PASS",json.dumps(dict(parents={k:str(v) for k,v in parents.items()},
                target_fits=60,holdout_fits=40,git_commit=head)),flush=True)
    if args.preflight_only:
        return 0
    same=dict(float_values=0,discrete_values=0,max_abs=0.)
    archive=dict(float_values=0,discrete_values=0,violations=0)
    fields,issues={},[]
    counts=dict(groupings=0,radial_responses=0,image_statistics=0,
                finite_templates=0,compact_mean_responses=0,
                fits=0,target_fits=0,holdout_fits=0)
    grouping=None
    captured={}
    templates={}
    old_load=driver.load_native_legacy_quartet
    old_group=driver.make_groups
    old_response=driver.response_matrix
    old_group_test=driver.group_self_test
    old_compact=driver.compact_templates
    old_finite=driver.finite_elliptical_template
    old_fit=driver.fit_scene
    old_scene_test=driver.scene06e_self_test
    old_run=driver.run_scene06e

    def load(*a,**kw):
        frame=old_load(*a,**kw)
        b=kw["band"]
        if b in bands:
            if b in captured or frame.native_grid_fingerprint!=grid:
                raise RuntimeError("Repeated or mismatched native frame")
            sl=np.s_[y0:y1,x0:x1]
            captured[b]=(frame.image_nMgy[sl].copy(),frame.invvar_nMgy2[sl].copy())
        return frame

    def groups(use,fine,union,origin):
        nonlocal grouping
        if grouping is not None:
            raise RuntimeError("Unexpected repeated real grouping")
        ref=old_group(use,fine,union,origin)
        grouping=native_hybrid_scene_groups(use,fine,union,origin=origin,
                    fine_tile_size=4,coarse_tile_size=driver.TILE,grid_id=grid)
        for key,val in zip(("group_keys","groups","counts"),ref):
            np.testing.assert_array_equal(grouping[key],val,err_msg=key)
        counts["groupings"]+=1
        return tuple(grouping[k] for k in ("group_keys","groups","counts"))

    def response(rad,nodes,g,n,k):
        if grouping is None:
            raise RuntimeError("Missing real grouping")
        j=counts["radial_responses"]
        if j>=len(bands):
            raise RuntimeError("Unexpected radial response count")
        np.testing.assert_array_equal(g,grouping["groups"])
        np.testing.assert_array_equal(n,grouping["counts"])
        ref=old_response(rad,nodes,g,n,k)
        b=bands[j]
        got=native_hybrid_radial_response(grouping,rad,nodes,{b:k},
                        band_order=(b,),grid_id=grid)["response"][0]
        np.testing.assert_array_equal(got,ref)
        counts["radial_responses"]+=1
        return got

    def group_test():
        with patch.object(driver,"make_groups",old_group),patch.object(driver,"response_matrix",old_response):
            return old_group_test()

    def compact(*a,**kw):
        result=old_compact(*a,**kw)
        templates.update(result)
        return result

    def finite(shape,cx,cy,jac,source,n,kernels):
        ref,images=old_finite(shape,cx,cy,jac,source,n,kernels)
        got,rendered=native_finite_elliptical_template(shape,cx,cy,jac,source,n,kernels,
                                                      band_order=bands,grid_id=grid)
        compare_tree({k:got[k] for k in ref},ref,"finite/"+str(n),same,exact=True)
        if images is None or rendered is None:
            raise RuntimeError("Historical compact template eligibility changed")
        for a,b in zip(rendered,images):
            np.testing.assert_array_equal(a,b)
        name={1.:"elliptical_exp",4.:"elliptical_dev"}[n]
        templates[name]=rendered
        counts["finite_templates"]+=1
        return {k:got[k] for k in ref},rendered

    def fit(data,sigma,response,nodes,template,start,n,core,node,area,*,profile_rows=None):
        a=(data,sigma,response,nodes,template,start,n,core)
        ref=old_fit(*a,node,area,profile_rows=profile_rows)
        got=fit_conditional_fixed_scene(*a,band_order=bands,grid_id=grid,
                        axis_ratio=node[2],pixel_area_arcsec2=area,profile_rows=profile_rows)
        val={k:got[k] for k in ref}
        compare_tree(val,ref,"fit/"+str(counts["fits"]),same,exact=True)
        if val["status"]!="DIAGNOSTIC_NOT_ADOPTED":
            raise RuntimeError("Historical fixed-scene fit eligibility changed")
        counts["fits"]+=1
        return val

    def scene_test():
        with patch.object(driver,"finite_elliptical_template",old_finite),patch.object(driver,"fit_scene",old_fit):
            return old_scene_test()

    def run(out,previous,source,g,n,core,nodes,response,models,data,formal,scales,skies,start,node,area,xy,jac,kernels):
        np.testing.assert_array_equal(g,grouping["groups"])
        np.testing.assert_array_equal(n,grouping["counts"])
        np.testing.assert_array_equal(core,grouping["core"])
        if set(captured)!=set(bands):
            raise RuntimeError("Missing native frame capture")
        st=native_hybrid_group_means(grouping,{b:captured[b][0] for b in bands},
                    ivars={b:captured[b][1] for b in bands},band_order=bands,grid_id=grid)
        np.testing.assert_array_equal(st["mean"],data)
        np.testing.assert_array_equal(st["formal_mean_variance"],formal)
        captured.clear()
        counts["image_statistics"]+=1
        with patch.object(driver,"finite_elliptical_template",finite), \
             patch.object(driver,"fit_scene",fit),patch.object(driver,"scene06e_self_test",scene_test):
            old_run(out,previous,source,g,n,core,nodes,response,models,st["mean"],
                        st["formal_mean_variance"],scales,skies,start,node,area,xy,jac,kernels)
        for name,ims in templates.items():
            got=native_hybrid_group_means(grouping,dict(zip(bands,ims)),
                                        band_order=bands,grid_id=grid)
            np.testing.assert_array_equal(got["mean"],out["compact_response"][name])
            counts["compact_mean_responses"]+=1
        counts["target_fits"]=len(out["target_fits"])
        rows=[row for v in out["core_holdout"].values() for row in v]
        counts["holdout_fits"]=sum(row["status"]=="DIAGNOSTIC_NOT_ADOPTED" and "fit" in row for row in rows)
        if len(rows)!=40:
            raise RuntimeError("Historical holdout census differs")
        for key in HISTORY_FIELDS:
            audit_complete(out[key],hist[key],key,archive,fields,issues)

    argv=[str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        argv.extend(["--"+name,str(path)])
    with patch.object(driver,"load_native_legacy_quartet",load), \
         patch.object(driver,"make_groups",groups),patch.object(driver,"response_matrix",response), \
         patch.object(driver,"group_self_test",group_test),patch.object(driver,"compact_templates",compact), \
         patch.object(driver,"run_scene06e",run),patch.object(sys,"argv",argv):
        code=driver.main()
    expected=dict(groupings=1,radial_responses=2,image_statistics=1,finite_templates=2,
                  compact_mean_responses=4,fits=100,target_fits=60,holdout_fits=40)
    if code!=0 or counts!=expected:
        raise RuntimeError("Incomplete native scene replay: "+str(counts))
    for k,path in parents.items():
        if file_sha(path)!=digests[k]:
            raise RuntimeError("Parent changed: "+k)
    if file_sha(args.receipt)!=ARCHIVE_SHA or git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise RuntimeError("Historical archive or checkout changed")
    print("SCENE06E_CURRENT_CORE_PARITY_PASS",json.dumps(dict(counts=counts,same_run=same),
                                                      allow_nan=False),flush=True)
    hold=bool(archive["violations"] or issues)
    print("SCENE06E_HISTORICAL_HOLD" if hold else "SCENE06E_NATIVE_CORE_PARITY_PASS",
          json.dumps(dict(counts=counts,archive=archive,fields=fields,issues=issues,
                          historical_status="HOLD_INCOMPLETE" if issues else "HOLD_NUMERIC" if hold else "PASS",
                          historical_sha256=ARCHIVE_SHA,science_adopted=False,
                          covariance_calibrated=False,independent_validation=False),
                     allow_nan=False),flush=True)
    return 2 if hold else 0


if __name__=="__main__":
    raise SystemExit(main())
