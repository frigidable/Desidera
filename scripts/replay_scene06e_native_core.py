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
    mode=parser.add_mutually_exclusive_group()
    mode.add_argument("--sky07",action="store_true",help="Replay frozen SKY-07a instead of SCENE-06e")
    mode.add_argument("--geom08a",action="store_true",help="Replay frozen GEOM-08a instead of SCENE-06e")
    mode.add_argument("--geom08c",action="store_true",help="Replay frozen GEOM-08c instead of SCENE-06e")
    mode.add_argument("--core03d",action="store_true",help="Replay frozen CORE-03d artificial PSF stress")
    args=parser.parse_args()
    if args.sky07:
        return replay_sky07(args)
    if args.geom08a:
        return replay_geom08a(args)
    if args.geom08c:
        return replay_geom08c(args)
    if args.core03d:
        return replay_core03d(args)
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


SKY_ARCHIVE_SHA="29961788bdc3cf7f4bcb7b698a7914bf56e16e4b1b95ec57e31ad4c1e606dd0a"
SKY_PARENT_NAMES=PARENT_NAMES+("target-scene-report",)
SKY_HISTORY_FIELDS=("parent_sha256","support_sha256","observed_pixels","candidate_source",
                    "group_keys","counts","formal_mean_variance","raw_mean_nMgy_pix",
                    "compact_response","scales","skies","sky07_external","sky07_target_design",
                    "sky07_fits","sky07_self_test_pass","sky07_external_replay_pass",
                    "sky07_status","n_sky07_attempts")


def replay_sky07(args):
    """Reconstruct external native support and pair only SKY-07a fits."""
    from lsbpipe.photometry.spatial_inference import (
        native_external_sky_groups,fit_conditional_joint_sky)
    import benchmark_bk5n_joint_scene as driver
    import benchmark_bk5n_scene_sky as screening
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parents[1]
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    head=git("rev-parse","HEAD")
    if (git("status","--porcelain") or
            git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB or
            git("rev-parse","HEAD:scripts/benchmark_bk5n_scene_sky.py")!="630848079afb694f834e47ba7bf36266b0ed804f"):
        raise ValueError("Clean checkout and frozen drivers required")
    if file_sha(args.receipt)!=SKY_ARCHIVE_SHA:
        raise ValueError("Unexpected immutable SKY-07a receipt")
    hist=read_zip(args.receipt,"joint-scene.json")
    digests={k:getattr(driver,PARENTS[k]) for k in SKY_PARENT_NAMES}
    parents=resolve_parents(root,digests)
    lineage={k:digests[k+"-report"] for k in ("download","scene","aperture",
               "moffat","geometry","target","injection","central","target-scene")
               if k!="target-scene"}
    lineage.update(joint_scene=digests["scene-baseline-report"],
                   scene_morphology=digests["scene-morphology-report"],
                   target_scene=digests["target-scene-report"])
    if (hist["parent_sha256"]!=lineage or hist["git_dirty"] or not hist["originals_unchanged"]
            or hist["git_commit"]!="f0133d647a4668eea061ba090aff5465e2fa486f"
            or hist["science_adopted"] or hist["covariance_calibrated"]
            or hist["geometry_adopted"] or hist["masked_flux_reconstructed"]
            or hist["independent_validation"] or not hist["sky07_self_test_pass"]
            or not hist["sky07_external_replay_pass"] or hist["sky07_status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or hist["n_sky07_attempts"]!=40 or hist["observed_pixels"]!=171884
            or tuple(hist["target"])!=driver.TARGET
            or (hist["release"],hist["region"],hist["brick"])!=(driver.RELEASE,driver.REGION,driver.BRICK)):
        raise ValueError("Inadmissible historical SKY-07a")
    bands=tuple(driver.FIT_BANDS)
    if bands!=("g","r") or tuple(screening.BRICKS)!=("1508p682","1515p682"):
        raise ValueError("Unexpected band or brick order")
    grid=read_zip(parents["aperture-report"],"aperture-report.json")["native_grid"]
    print("SKY07A_PREFLIGHT_PASS",json.dumps(dict(parents={k:str(v) for k,v in parents.items()},
             joint_fits=40,git_commit=head)),flush=True)
    if args.preflight_only:
        return 0
    same=dict(float_values=0,discrete_values=0,max_abs=0.)
    archive=dict(float_values=0,discrete_values=0,violations=0)
    fields,issues={},[]
    counts=dict(external_crops=0,nonempty_crops=0,external_responses=0,
                external_statistics=0,external_blocks=0,external_pixels=0,
                fits=0,full_fits=0,holdout_fits=0)
    seen=set()
    last={}
    pieces={b:[] for b in bands}
    old_sky,old_fit,old_run=driver.sky_native_blocks,driver.joint_sky_fit,driver.run_sky07
    old_test,old_load,old_response=driver.sky07_self_test,driver.load_native_legacy_quartet,driver.response_matrix
    old_blocks=screening.blocks

    def external(root,sc,kernels,node,entries,**kw):
        if kw:
            raise RuntimeError("Unexpected free-geometry sky mode")

        def load(*a,**k):
            frame=old_load(*a,**k)
            last.clear()
            last.update(frame=frame,band=k["band"],brick=k["brick"])
            return frame

        def blocks(data,safe,east,north,brick):
            frame,b=last["frame"],last["band"]
            if last["brick"]!=brick or (b,brick) in seen:
                raise RuntimeError("External crop identity or census mismatch")
            seen.add((b,brick))
            br=sc["bands"][b]["bricks"][brick]
            gid=frame.native_grid_fingerprint
            if gid!=br["native_grid"]:
                raise RuntimeError("External grid mismatch")
            x0,y0,x1,y1=br["window_xyxy"]
            got=native_external_sky_groups(data,safe,east,north,brick=brick,
                                            tile_size=screening.TILE,grid_id=gid)
            ref=old_blocks(data,safe,east,north,brick)
            compare_tree(got["records"],ref,"blocks/"+b+"/"+brick,same,exact=True)
            counts["external_crops"]+=1
            counts["external_blocks"]+=len(ref)
            counts["external_pixels"]+=int(got["counts"].sum())
            last["grouping"]=got
            if ref:
                st=native_hybrid_group_means(got,{b:data},
                    ivars={b:frame.invvar_nMgy2[y0:y1,x0:x1]},band_order=(b,),grid_id=gid)
                counts["nonempty_crops"]+=1
                counts["external_statistics"]+=1
                pieces[b].append(dict(mean=st["mean"][:,0],variance=st["formal_mean_variance"][:,0],
                                      records=got["records"]))
            return got["records"]

        def response(rad,nodes,groups,n,kernel):
            got=last.pop("grouping")
            dy,dx=np.asarray(groups.shape)-np.asarray(got["groups"].shape)
            if dy<0 or dx<0 or dy%2 or dx%2:
                raise RuntimeError("Unexpected analytic padding")
            padded=np.pad(got["groups"],((dy//2,dy//2),(dx//2,dx//2)),constant_values=-1)
            np.testing.assert_array_equal(padded,groups)
            np.testing.assert_array_equal(got["counts"],n)
            b=last["band"]
            native=native_hybrid_radial_response(dict(got,groups=padded),rad,nodes,{b:kernel},
                                    band_order=(b,),grid_id=got["grid_id"])["response"][0]
            ref=old_response(rad,nodes,groups,n,kernel)
            np.testing.assert_array_equal(native,ref)
            pieces[b][-1].update(nodes=nodes,response=native)
            counts["external_responses"]+=1
            return native

        with patch.object(screening,"blocks",blocks),patch.object(driver,"load_native_legacy_quartet",load), \
             patch.object(driver,"response_matrix",response):
            result=old_sky(root,sc,kernels,node,entries)
        last.clear()
        if seen!={(b,brick) for b in bands for brick in screening.BRICKS}:
            raise RuntimeError("Incomplete external brick/band coverage")
        for b,t in result.items():
            pp=pieces[b]
            expected=np.concatenate([p["variance"] for p in pp])
            np.testing.assert_array_equal(expected,t["variance"])
            # Native record mean uses NumPy mean in original pixel precision;
            # the group-mean cross-check uses double accumulation, as P2.0.
            np.testing.assert_allclose(np.concatenate([p["mean"] for p in pp]),t["data"],
                                       rtol=1e-10,atol=1e-12)
            nodes=max((p["nodes"] for p in pp),key=len)
            for p in pp:
                np.testing.assert_array_equal(nodes[:len(p["nodes"])],p["nodes"])
            np.testing.assert_array_equal(nodes,t["nodes"])
            merged=np.concatenate([np.pad(p["response"],((0,0),(0,len(nodes)-len(p["nodes"])))) for p in pp])
            np.testing.assert_array_equal(merged,t["response"])
        return result

    def fit(data,sigma,response,nodes,template,start,n,core,node,area,X,sky,noise,degree,profile,omit=None,**kw):
        if kw:
            raise RuntimeError("Unexpected SKY-07a fit mode")
        ref=old_fit(data,sigma,response,nodes,template,start,n,core,node,area,
                    X,sky,noise,degree,profile,omit=omit)
        got=fit_conditional_joint_sky(data,sigma,response,nodes,template,start,n,core,
                    X,sky,noise,degree,profile,band_order=bands,grid_id=grid,
                    axis_ratio=node[2],pixel_area_arcsec2=area,omit=omit)
        val={k:got[k] for k in ref}
        compare_tree(val,ref,"fit/"+str(counts["fits"]),same,exact=True)
        if val["status"]!="DIAGNOSTIC_NOT_ADOPTED":
            raise RuntimeError("Historical joint sky fit eligibility changed")
        counts["fits"]+=1
        counts["full_fits" if omit is None else "holdout_fits"]+=1
        return val

    def self_test():
        with patch.object(driver,"joint_sky_fit",old_fit):
            return old_test()

    def run(out,*a,**kw):
        with patch.object(driver,"sky_native_blocks",external),patch.object(driver,"joint_sky_fit",fit), \
             patch.object(driver,"sky07_self_test",self_test):
            old_run(out,*a,**kw)
        if (counts["external_crops"]!=4 or counts["external_responses"]!=counts["nonempty_crops"]
                or counts["external_statistics"]!=counts["nonempty_crops"]
                or counts["external_blocks"]!=492 or counts["external_pixels"]!=1542077
                or counts["fits"]!=40 or counts["full_fits"]!=8 or counts["holdout_fits"]!=32
                or out["n_sky07_attempts"]!=40):
            raise RuntimeError("Incomplete SKY-07a native replay: "+str(counts))
        for b,nb,npix,qc in (("g",226,681275,[48,63,55,60]),("r",266,860802,[60,73,65,68])):
            t=out["sky07_external"][b]
            if (len(t["records"])!=nb or sum(v["n"] for v in t["records"])!=npix
                    or not t["full_target_hull"]
                    or np.bincount(t["quadrant"],minlength=4).tolist()!=qc):
                raise RuntimeError("Historical external support census changed: "+b)
        for key in SKY_HISTORY_FIELDS:
            audit_complete(out[key],hist[key],key,archive,fields,issues)

    argv=[str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        argv.extend(["--"+name,str(path)])
    with patch.object(driver,"run_sky07",run),patch.object(sys,"argv",argv):
        code=driver.main()
    if code!=0 or counts["fits"]!=40:
        raise RuntimeError("Incomplete frozen SKY-07a driver")
    for k,path in parents.items():
        if file_sha(path)!=digests[k]:
            raise RuntimeError("Parent changed: "+k)
    if file_sha(args.receipt)!=SKY_ARCHIVE_SHA or git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise RuntimeError("Historical archive or checkout changed")
    print("SKY07A_CURRENT_CORE_PARITY_PASS",json.dumps(dict(counts=counts,same_run=same),
                                                       allow_nan=False),flush=True)
    hold=bool(archive["violations"] or issues)
    print("SKY07A_HISTORICAL_HOLD" if hold else "SKY07A_NATIVE_CORE_PARITY_PASS",
          json.dumps(dict(counts=counts,archive=archive,fields=fields,issues=issues,
                          historical_status="HOLD_INCOMPLETE" if issues else "HOLD_NUMERIC" if hold else "PASS",
                          historical_sha256=SKY_ARCHIVE_SHA,science_adopted=False,
                          covariance_calibrated=False,independent_validation=False),
                     allow_nan=False),flush=True)
    return 2 if hold else 0


GEOM08A_ARCHIVE_SHA="b6c1fef87188d3095c743cf5f4a2d6635d3cdc6a27e3b88dad072160c1ff23c8"
GEOM08A_PARENT_NAMES=SKY_PARENT_NAMES+("joint-sky-report","sky-recovery-report")
GEOM08A_HISTORY_FIELDS=("parent_sha256","support_sha256","observed_pixels","candidate_source",
                         "group_keys","counts","formal_mean_variance","raw_mean_nMgy_pix",
                         "compact_response","scales","skies","geom08_self_test_pass",
                         "geom08_status","geom08_baseline_response_pass","geom08_max_forward_error",
                         "geom08_reference_node","geom08_adjoint","geom08_fits","n_geom08_attempts")


def compare_geometry_adjoint(got,ref):
    """Compare sparse storage without materializing dense matrices."""
    A,e,n=ref
    B=got["matrix"]
    if A.shape!=B.shape:
        raise ValueError("Geometry adjoint shape mismatch")
    for a,b in ((B.data,A.data),(B.indices,A.indices),(B.indptr,A.indptr),
                (got["east_arcsec"],e),(got["north_arcsec"],n)):
        np.testing.assert_array_equal(a,b)
    return dict(n_active_model_pixels=int(B.shape[1]),nnz=int(B.nnz))


def replay_geom08a(args):
    """Pair target-only fixed/free geometry fits, using original sky parents."""
    from lsbpipe.photometry.spatial_inference import (
        build_native_geometry_adjoint,native_variable_geometry_prediction,
        fit_conditional_variable_geometry)
    from lsbpipe.photometry.uncertainty_budget import STATUS
    import benchmark_bk5n_joint_scene as driver
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parents[1]
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    head=git("rev-parse","HEAD")
    if (git("status","--porcelain") or
            git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB):
        raise ValueError("Clean checkout and frozen driver required")
    if file_sha(args.receipt)!=GEOM08A_ARCHIVE_SHA:
        raise ValueError("Unexpected immutable GEOM-08a receipt")
    hist=read_zip(args.receipt,"joint-scene.json")
    digests={k:getattr(driver,PARENTS[k]) for k in GEOM08A_PARENT_NAMES}
    parents=resolve_parents(root,digests)
    lineage={k:digests[k+"-report"] for k in ("download","scene","aperture",
                  "moffat","geometry","target","injection","central")}
    lineage.update(joint_scene=digests["scene-baseline-report"],
                   scene_morphology=digests["scene-morphology-report"],
                   target_scene=digests["target-scene-report"],
                   joint_sky=digests["joint-sky-report"],
                   sky_recovery=digests["sky-recovery-report"])
    if (hist["parent_sha256"]!=lineage or hist["git_dirty"] or not hist["originals_unchanged"]
            or hist["git_commit"]!="a6e393f8e6634cc40e27e454d25e3b9df2dc3958"
            or hist["science_adopted"] or hist["covariance_calibrated"]
            or hist["geometry_adopted"] or hist["masked_flux_reconstructed"]
            or hist["independent_validation"] or not hist["geom08_self_test_pass"]
            or not hist["geom08_baseline_response_pass"] or hist["geom08_status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or hist["n_geom08_attempts"]!=16 or hist["observed_pixels"]!=171884
            or tuple(hist["target"])!=driver.TARGET
            or (hist["release"],hist["region"],hist["brick"])!=(driver.RELEASE,driver.REGION,driver.BRICK)):
        raise ValueError("Inadmissible historical GEOM-08a")
    if len(hist["geom08_fits"])!=8 or any(
            rows[mode]["status"]!="DIAGNOSTIC_NOT_ADOPTED"
            for rows in hist["geom08_fits"].values() for mode in ("fixed","free")):
        raise ValueError("Historical geometry fit census differs")
    bands=tuple(driver.FIT_BANDS)
    if bands!=("g","r"):
        raise ValueError("Unexpected band order")
    grid=read_zip(parents["aperture-report"],"aperture-report.json")["native_grid"]
    print("GEOM08A_PREFLIGHT_PASS",json.dumps(dict(parents={k:str(v) for k,v in parents.items()},
             fits=16,git_commit=head)),flush=True)
    if args.preflight_only:
        return 0
    same=dict(float_values=0,discrete_values=0,max_abs=0.)
    archive=dict(float_values=0,discrete_values=0,violations=0)
    fields,issues={},[]
    counts=dict(adjoints=0,reference_predictions=0,fits=0,fixed_fits=0,free_fits=0)
    matrices=[]
    operators={}
    old_adj,old_predict,old_fit=driver.native_geometry_adjoint,driver.variable_geometry_prediction,driver.fit_variable_geometry
    old_run,old_test=driver.run_geom08,driver.geom08_self_test

    def run(out,previous,scene,groups,n,core,nodes,response,data,formal,scales,node,area,east,north,kernels):
        grouping=dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                      grid_id=grid,groups=groups,counts=n)

        def adj(g,ng,k,e,nn):
            np.testing.assert_array_equal(g,groups)
            np.testing.assert_array_equal(ng,n)
            j=counts["adjoints"]
            if j>=2:
                raise RuntimeError("Unexpected geometry adjoint call")
            ref=old_adj(g,ng,k,e,nn)
            got=build_native_geometry_adjoint(grouping,k,e,nn,grid_id=grid)
            matrices.append(compare_geometry_adjoint(got,ref))
            counts["adjoints"]+=1
            tup=(got["matrix"],got["east_arcsec"],got["north_arcsec"])
            operators[id(tup[0])]=got
            return tup

        def predict(op,p,g):
            ref=old_predict(op,p,g)
            got=native_variable_geometry_prediction(operators[id(op[0])],p,g,grid_id=grid)
            np.testing.assert_array_equal(got,ref)
            counts["reference_predictions"]+=1
            return got

        def fit(d,s,ops,t,start,g,ng,profile,pixel_area,free,**kw):
            if kw:
                raise RuntimeError("Unexpected target geometry fit mode")
            # Avoid patching the inner frozen predictor: both optimizers
            # evaluate their own implementations on the same sparse inputs.
            with patch.object(driver,"variable_geometry_prediction",old_predict):
                ref=old_fit(d,s,ops,t,start,g,ng,profile,pixel_area,free)
            got=fit_conditional_variable_geometry(d,s,{b:operators[id(op[0])]
                    for b,op in zip(bands,ops)},t,start,g,ng,core,profile,
                    band_order=bands,grid_id=grid,pixel_area_arcsec2=pixel_area,free=free)
            val={k:got[k] for k in ref}
            compare_tree(val,ref,"fit/"+str(counts["fits"]),same,exact=True)
            if val["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                raise RuntimeError("Historical geometry fit eligibility changed")
            counts["fits"]+=1
            counts["free_fits" if free else "fixed_fits"]+=1
            return val

        def self_test():
            with patch.object(driver,"native_geometry_adjoint",old_adj), \
                 patch.object(driver,"variable_geometry_prediction",old_predict), \
                 patch.object(driver,"fit_variable_geometry",old_fit):
                return old_test()

        with patch.object(driver,"native_geometry_adjoint",adj), \
             patch.object(driver,"variable_geometry_prediction",predict), \
             patch.object(driver,"fit_variable_geometry",fit), \
             patch.object(driver,"geom08_self_test",self_test):
            old_run(out,previous,scene,groups,n,core,nodes,response,data,formal,scales,node,area,east,north,kernels)
        expected=dict(adjoints=2,reference_predictions=16,fits=16,fixed_fits=8,free_fits=8)
        if counts!=expected or out["n_geom08_attempts"]!=16 or matrices!=out["geom08_adjoint"]:
            raise RuntimeError("Incomplete GEOM-08a native replay: "+str(counts))
        for key in GEOM08A_HISTORY_FIELDS:
            audit_complete(out[key],hist[key],key,archive,fields,issues)

    argv=[str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        argv.extend(["--"+name,str(path)])
    with patch.object(driver,"run_geom08",run),patch.object(sys,"argv",argv):
        code=driver.main()
    if code!=0 or counts["fits"]!=16:
        raise RuntimeError("Incomplete frozen GEOM-08a driver")
    for k,path in parents.items():
        if file_sha(path)!=digests[k]:
            raise RuntimeError("Parent changed: "+k)
    if file_sha(args.receipt)!=GEOM08A_ARCHIVE_SHA or git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise RuntimeError("Historical archive or checkout changed")
    print("GEOM08A_CURRENT_CORE_PARITY_PASS",json.dumps(dict(counts=counts,adjoint=matrices,
                      same_run=same),allow_nan=False),flush=True)
    hold=bool(archive["violations"] or issues)
    print("GEOM08A_HISTORICAL_HOLD" if hold else "GEOM08A_NATIVE_CORE_PARITY_PASS",
          json.dumps(dict(counts=counts,archive=archive,fields=fields,issues=issues,
                          historical_status="HOLD_INCOMPLETE" if issues else "HOLD_NUMERIC" if hold else "PASS",
                          historical_sha256=GEOM08A_ARCHIVE_SHA,science_adopted=False,
                          covariance_calibrated=False,independent_validation=False),
                     allow_nan=False),flush=True)
    return 2 if hold else 0


GEOM08C_ARCHIVE_SHA="a4d35acfa24e6f4ac2f2849a580be80c07f52fcb13db9d0471843bd66503fb11"
GEOM08C_PARENT_NAMES=GEOM08A_PARENT_NAMES+("free-geometry-report","geometry-recovery-report")
GEOM08C_HISTORY_FIELDS=("parent_sha256","support_sha256","observed_pixels","candidate_source",
                         "group_keys","counts","formal_mean_variance","raw_mean_nMgy_pix",
                         "compact_response","scales","skies","sky07_external","sky07_target_design",
                         "geom08c_self_test_pass","geom08c_response_replay_pass","geom08c_status",
                         "geom08c_reference_node","geom08c_fits","n_geom08c_attempts")


def replay_geom08c(args):
    """Pair original joint geometry/sky recipes on native target and sky grids."""
    from lsbpipe.photometry.spatial_inference import (
        build_native_geometry_adjoint,native_variable_geometry_prediction,
        fit_conditional_joint_sky)
    from lsbpipe.photometry.uncertainty_budget import STATUS
    import benchmark_bk5n_joint_scene as driver
    import benchmark_bk5n_scene_sky as screening
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parents[1]
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    head=git("rev-parse","HEAD")
    if (git("status","--porcelain") or
            git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB or
            git("rev-parse","HEAD:scripts/benchmark_bk5n_scene_sky.py")!="630848079afb694f834e47ba7bf36266b0ed804f"):
        raise ValueError("Clean checkout and frozen drivers required")
    if file_sha(args.receipt)!=GEOM08C_ARCHIVE_SHA:
        raise ValueError("Unexpected immutable GEOM-08c receipt")
    hist=read_zip(args.receipt,"joint-scene.json")
    digests={k:getattr(driver,PARENTS[k]) for k in GEOM08C_PARENT_NAMES}
    parents=resolve_parents(root,digests)
    lineage={k:digests[k+"-report"] for k in ("download","scene","aperture",
                  "moffat","geometry","target","injection","central")}
    lineage.update(joint_scene=digests["scene-baseline-report"],
                   scene_morphology=digests["scene-morphology-report"],
                   target_scene=digests["target-scene-report"],
                   joint_sky=digests["joint-sky-report"],
                   sky_recovery=digests["sky-recovery-report"],
                   free_geometry=digests["free-geometry-report"],
                   geometry_recovery=digests["geometry-recovery-report"])
    if (hist["parent_sha256"]!=lineage or hist["git_dirty"] or not hist["originals_unchanged"]
            or hist["git_commit"]!="1354a400567adad4b21f10b39fa0779cd8b54eaf"
            or hist["science_adopted"] or hist["covariance_calibrated"]
            or hist["geometry_adopted"] or hist["masked_flux_reconstructed"]
            or hist["independent_validation"] or not hist["geom08c_self_test_pass"]
            or not hist["geom08c_response_replay_pass"] or hist["geom08c_status"]!="DIAGNOSTIC_NOT_ADOPTED"
            or hist["n_geom08c_attempts"]!=16 or hist["observed_pixels"]!=171884
            or tuple(hist["target"])!=driver.TARGET
            or (hist["release"],hist["region"],hist["brick"])!=(driver.RELEASE,driver.REGION,driver.BRICK)):
        raise ValueError("Inadmissible historical GEOM-08c")
    recipes=hist["geom08c_fits"]
    expected_recipes={name+":"+profile+":"+degree:
                     {"full","0","1","2","3"} if name=="elliptical_dev" and profile=="outer_profile" else {"full"}
                     for name in ("elliptical_exp","elliptical_dev")
                     for profile in ("symmetric","outer_profile") for degree in ("constant","plane")}
    if ({key:set(rows) for key,rows in recipes.items()}!=expected_recipes or any(
            row["fit"]["status"]!="DIAGNOSTIC_NOT_ADOPTED"
            for rows in recipes.values() for row in rows.values())):
        raise ValueError("Historical joint geometry recipe census differs")
    bands=tuple(driver.FIT_BANDS)
    bricks=tuple(screening.BRICKS)
    if bands!=("g","r") or bricks!=("1508p682","1515p682"):
        raise ValueError("Unexpected band or brick order")
    grid=read_zip(parents["aperture-report"],"aperture-report.json")["native_grid"]
    print("GEOM08C_PREFLIGHT_PASS",json.dumps(dict(parents={k:str(v) for k,v in parents.items()},
             fits=16,git_commit=head)),flush=True)
    if args.preflight_only:
        return 0
    same=dict(float_values=0,discrete_values=0,max_abs=0.)
    archive=dict(float_values=0,discrete_values=0,violations=0)
    fields,issues={},[]
    counts=dict(target_adjoints=0,external_adjoints=0,reference_predictions=0,
                external_blocks=0,external_pixels=0,fits=0,full_fits=0,holdout_fits=0)
    matrices={}
    operators={}
    old_adj,old_predict,old_fit=driver.native_geometry_adjoint,driver.variable_geometry_prediction,driver.joint_sky_fit
    old_run,old_test=driver.run_geom08c,driver.geom08c_self_test
    old_external,old_load=driver.sky_native_blocks,driver.load_native_legacy_quartet

    def run(out,previous,geom,scene,root,sc,kernels,node,entries,groups,n,core,nodes,response,
            data,formal,scales,area,east,north,noise):
        in_external=False
        last={}
        def load(*a,**kw):
            frame=old_load(*a,**kw)
            last.update(band=kw["band"],brick=kw["brick"],grid=frame.native_grid_fingerprint)
            return frame

        def adj(g,ng,k,e,nn):
            if in_external:
                b,brick,gid=last["band"],last["brick"],last["grid"]
                if b not in bands or brick not in bricks or gid!=sc["bands"][b]["bricks"][brick]["native_grid"]:
                    raise RuntimeError("External adjoint native grid mismatch")
                label="external/"+b+"/"+brick
                counter="external_adjoints"
            else:
                j=counts["target_adjoints"]
                if j>=2:
                    raise RuntimeError("Unexpected target adjoint call")
                np.testing.assert_array_equal(g,groups)
                np.testing.assert_array_equal(ng,n)
                gid=grid
                label="target/"+bands[j]
                counter="target_adjoints"
            if label in matrices:
                raise RuntimeError("Duplicate geometry operator: "+label)
            grouping=dict(status=STATUS,science_adopted=False,covariance_calibrated=False,
                          grid_id=gid,groups=g,counts=ng)
            ref=old_adj(g,ng,k,e,nn)
            got=build_native_geometry_adjoint(grouping,k,e,nn,grid_id=gid)
            matrices[label]=compare_geometry_adjoint(got,ref)
            counts[counter]+=1
            tup=(got["matrix"],got["east_arcsec"],got["north_arcsec"])
            operators[id(tup[0])]=got
            return tup

        def predict(op,p,g):
            ref=old_predict(op,p,g)
            obj=operators[id(op[0])]
            got=native_variable_geometry_prediction(obj,p,g,grid_id=obj["grid_id"])
            np.testing.assert_array_equal(got,ref)
            counts["reference_predictions"]+=1
            return got

        def external(root,sc,kernels,node,entries,*,geometry_operators=False):
            nonlocal in_external
            if geometry_operators is not True:
                raise RuntimeError("Missing external geometry operators")
            in_external=True
            try:
                with patch.object(driver,"load_native_legacy_quartet",load):
                    result=old_external(root,sc,kernels,node,entries,geometry_operators=True)
            finally:
                in_external=False
                last.clear()
            for b,nb,npix,qc in (("g",226,681275,[48,63,55,60]),("r",266,860802,[60,73,65,68])):
                t=result[b]
                if (len(t["records"])!=nb or sum(v["n"] for v in t["records"])!=npix
                        or not t["full_target_hull"]
                        or np.bincount(t["quadrant"],minlength=4).tolist()!=qc
                        or len(t["geometry_operators"])!=2):
                    raise RuntimeError("External geometry support census changed: "+b)
                cursor=0
                for brick,op in zip(bricks,t["geometry_operators"]):
                    obj=operators[id(op[0])]
                    rows=[v for v in t["records"] if v["brick"]==brick]
                    end=cursor+len(rows)
                    if t["records"][cursor:end]!=rows:
                        raise RuntimeError("External row ordering differs")
                    np.testing.assert_array_equal(obj["counts"],[v["n"] for v in rows])
                    cursor=end
                if cursor!=nb:
                    raise RuntimeError("External row census incomplete")
                counts["external_blocks"]+=nb
                counts["external_pixels"]+=npix
            return result

        def fit(d,s,R,x,t,start,ng,c,g,pixel_area,X,sky,noise,degree,profile,omit=None,*,
                geometry_operators=None,geometry_start=None):
            if geometry_operators is None or (omit is not None and geometry_start is not None):
                raise RuntimeError("Unexpected joint geometry mode or holdout start")
            ext={b:dict(sky[b],geometry_operators=[operators[id(op[0])]
                       for op in sky[b]["geometry_operators"]]) for b in bands}
            ops={b:operators[id(op[0])] for b,op in zip(bands,geometry_operators)}
            with patch.object(driver,"variable_geometry_prediction",old_predict):
                ref=old_fit(d,s,R,x,t,start,ng,c,g,pixel_area,X,sky,noise,degree,profile,
                            omit=omit,geometry_operators=geometry_operators,geometry_start=geometry_start)
            got=fit_conditional_joint_sky(d,s,R,x,t,start,ng,c,X,ext,noise,degree,profile,
                        band_order=bands,grid_id=grid,axis_ratio=g[2],pixel_area_arcsec2=pixel_area,
                        omit=omit,geometry_operators=ops,reference_node=g,geometry_start=geometry_start)
            val={k:got[k] for k in ref}
            compare_tree(val,ref,"fit/"+str(counts["fits"]),same,exact=True)
            if val["status"]!="DIAGNOSTIC_NOT_ADOPTED":
                raise RuntimeError("Historical joint geometry fit eligibility changed")
            counts["fits"]+=1
            counts["full_fits" if omit is None else "holdout_fits"]+=1
            return val

        def self_test():
            with patch.object(driver,"native_geometry_adjoint",old_adj), \
                 patch.object(driver,"variable_geometry_prediction",old_predict), \
                 patch.object(driver,"joint_sky_fit",old_fit):
                return old_test()

        with patch.object(driver,"native_geometry_adjoint",adj), \
             patch.object(driver,"variable_geometry_prediction",predict), \
             patch.object(driver,"joint_sky_fit",fit), \
             patch.object(driver,"sky_native_blocks",external), \
             patch.object(driver,"geom08c_self_test",self_test):
            old_run(out,previous,geom,scene,root,sc,kernels,node,entries,groups,n,core,nodes,response,
                    data,formal,scales,area,east,north,noise)
        expected=dict(target_adjoints=2,external_adjoints=4,reference_predictions=100,
                      external_blocks=492,external_pixels=1542077,fits=16,full_fits=8,holdout_fits=8)
        if counts!=expected or out["n_geom08c_attempts"]!=16 or len(matrices)!=6:
            raise RuntimeError("Incomplete GEOM-08c native replay: "+str(counts))
        for key in GEOM08C_HISTORY_FIELDS:
            audit_complete(out[key],hist[key],key,archive,fields,issues)

    argv=[str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        argv.extend(["--"+name,str(path)])
    with patch.object(driver,"run_geom08c",run),patch.object(sys,"argv",argv):
        code=driver.main()
    if code!=0 or counts["fits"]!=16:
        raise RuntimeError("Incomplete frozen GEOM-08c driver")
    for k,path in parents.items():
        if file_sha(path)!=digests[k]:
            raise RuntimeError("Parent changed: "+k)
    if file_sha(args.receipt)!=GEOM08C_ARCHIVE_SHA or git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise RuntimeError("Historical archive or checkout changed")
    print("GEOM08C_CURRENT_CORE_PARITY_PASS",json.dumps(dict(counts=counts,adjoint=matrices,
                      same_run=same),allow_nan=False),flush=True)
    hold=bool(archive["violations"] or issues)
    print("GEOM08C_HISTORICAL_HOLD" if hold else "GEOM08C_NATIVE_CORE_PARITY_PASS",
          json.dumps(dict(counts=counts,archive=archive,fields=fields,issues=issues,
                          historical_status="HOLD_INCOMPLETE" if issues else "HOLD_NUMERIC" if hold else "PASS",
                          historical_sha256=GEOM08C_ARCHIVE_SHA,science_adopted=False,
                          covariance_calibrated=False,independent_validation=False),
                     allow_nan=False),flush=True)
    return 2 if hold else 0


CORE03D_ARCHIVE_SHA="ff849e3ade614cac66c3c55f7105f06e70db97effde9cc303b56a2fd0f274c49"
CORE03D_PARENT_NAMES=PARENT_NAMES[:8]+("psf-stress-parent","finite-bridge-report")
CORE03D_HISTORY_FIELDS=("parent_sha256","support_sha256","observed_pixels","candidate_source",
                        "group_keys","counts","formal_mean_variance","raw_mean_nMgy_pix",
                        "compact_response","scales","skies","core03d_status","wings_validated",
                        "spatial_transfer_validated","noise_covariance_calibrated","core_only",
                        "baseline_replay_pass","stress_self_test_pass","fwhm_pix","analytic_padding_pix",
                        "band_order","n_baseline_fits","n_stress_fits","target_fits","stress_cases")


def core03d_instrumented_source(source):
    """Insert one QA-only hook after the original mixture, before the fit.

    Called only after the exact frozen driver blob check. Fail closed on
    changed source; never edit the file or change the baseline arithmetic.
    """
    anchor="        fits=fit_grid(resp,mod,extended_nodes)"
    if source.count(anchor)!=1:
        raise ValueError("Frozen CORE-03d mixture hook not unique")
    return source.replace(anchor,
        "        resp,mod=_compare_mixture(label,fractions,response,wing_response[ring],models,\n"
        "                                   wing_templates[ring],nodes,extended_nodes,counts,resp,mod)\n"
        +anchor)


def replay_core03d(args):
    """Pair original stress operators and 162 fixed-scene optimizations."""
    import inspect
    from lsbpipe.photometry.psf_core_wings_validation import (
        artificial_native_psf_annulus,mix_artificial_psf_responses)
    import benchmark_bk5n_joint_scene as driver
    root=args.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parents[1]
    def git(*a):
        return subprocess.check_output(["git","-C",str(repo),*a],text=True).strip()
    head=git("rev-parse","HEAD")
    if (git("status","--porcelain") or
            git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB):
        raise ValueError("Clean checkout and frozen driver required")
    if file_sha(args.receipt)!=CORE03D_ARCHIVE_SHA:
        raise ValueError("Unexpected immutable CORE-03d receipt")
    hist=read_zip(args.receipt,"joint-scene.json")
    digests={k:getattr(driver,PARENTS[k]) for k in CORE03D_PARENT_NAMES[:8]}
    digests.update({"psf-stress-parent":driver.STRESS_PARENT_SHA,
                    "finite-bridge-report":driver.BRIDGE_SHA})
    parents=resolve_parents(root,digests)
    lineage={k:digests[k+"-report"] for k in ("download","scene","aperture",
                 "moffat","geometry","target","injection","central")}
    lineage.update(joint_scene=digests["psf-stress-parent"],finite_bridge=digests["finite-bridge-report"])
    if (hist["parent_sha256"]!=lineage or hist["git_dirty"] or not hist["originals_unchanged"]
            or hist["git_commit"]!="1a23d15532e007942245614224659b934ea17c48"
            or hist["science_adopted"] or hist["covariance_calibrated"] or hist["geometry_adopted"]
            or hist["masked_flux_reconstructed"] or hist["wings_validated"]
            or hist["spatial_transfer_validated"] or hist["noise_covariance_calibrated"]
            or not hist["core_only"] or not hist["baseline_replay_pass"] or not hist["stress_self_test_pass"]
            or hist["core03d_status"]!="ARTIFICIAL_PSF_STRESS_NOT_ADOPTED"
            or hist["n_baseline_fits"]!=18 or hist["n_stress_fits"]!=144
            or hist["observed_pixels"]!=171884 or len(hist["counts"])!=546
            or tuple(hist["target"])!=driver.TARGET
            or (hist["release"],hist["region"],hist["brick"])!=(driver.RELEASE,driver.REGION,driver.BRICK)):
        raise ValueError("Inadmissible historical CORE-03d")
    bands=tuple(driver.FIT_BANDS)
    if bands!=("g","r") or tuple(hist["band_order"])!=bands:
        raise ValueError("Unexpected band order")
    baseline=hist["target_fits"]
    cases=hist["stress_cases"]
    if (len(baseline)!=18 or set(cases)!={v[0] for v in driver.STRESS_CASES}
            or any(v["status"]!="DIAGNOSTIC_NOT_ADOPTED" for v in baseline.values())
            or any(set(t["fits"])!=set(baseline) or set(t["paired_deltas"])!=set(baseline)
                   or any(v["status"]!="DIAGNOSTIC_NOT_ADOPTED" for v in t["fits"].values())
                   for t in cases.values())):
        raise ValueError("Historical stress recipe census differs")
    grid=read_zip(parents["aperture-report"],"aperture-report.json")["native_grid"]
    print("CORE03D_PREFLIGHT_PASS",json.dumps(dict(parents={k:str(v) for k,v in parents.items()},
                baseline_fits=18,stress_fits=144,git_commit=head)),flush=True)
    if args.preflight_only:
        return 0
    same=dict(float_values=0,discrete_values=0,max_abs=0.)
    archive=dict(float_values=0,discrete_values=0,violations=0)
    fields,issues={},[]
    counts=dict(annular_kernels=0,mixtures=0,diffuse_responses=0,compact_responses=0,
                fits=0,baseline_fits=0,stress_fits=0)
    labels=[]
    old_ring,old_fit,old_run=driver.stress_ring_kernel,driver.fit_scene,driver.run_psf_stress

    def ring(fwhm,lo,hi):
        ref=old_ring(fwhm,lo,hi)
        got=artificial_native_psf_annulus(fwhm,lo,hi)
        np.testing.assert_array_equal(got,ref)
        counts["annular_kernels"]+=1
        return got

    def mixture(label,fractions,R,W,C,D,x,z,n,ref_resp,ref_mod):
        if label in labels:
            raise RuntimeError("Repeated stress mixture")
        if set(C)!={"galaxy_only","point","gaussian"} or set(D)!={"point","gaussian"}:
            raise RuntimeError("Unexpected compact response inventory")
        got=mix_artificial_psf_responses(R,W,{k:C[k] for k in D},D,x,z,n,
                    band_order=bands,fractions_by_band=dict(zip(bands,fractions)),grid_id=grid)
        for j,v in enumerate(ref_resp):
            np.testing.assert_array_equal(got["response"][j],v)
            counts["diffuse_responses"]+=1
        for k,v in got["compact_response"].items():
            np.testing.assert_array_equal(v,ref_mod[k])
            counts["compact_responses"]+=1
        labels.append(label)
        counts["mixtures"]+=1
        return list(got["response"]),dict(galaxy_only=None,**got["compact_response"])

    def fit(d,s,R,x,t,start,n,c,g,area,*,profile_rows=None):
        a=(d,s,R,x,t,start,n,c)
        ref=old_fit(*a,g,area,profile_rows=profile_rows)
        got=fit_conditional_fixed_scene(*a,band_order=bands,grid_id=grid,
                      axis_ratio=g[2],pixel_area_arcsec2=area,profile_rows=profile_rows)
        val={k:got[k] for k in ref}
        compare_tree(val,ref,"fit/"+str(counts["fits"]),same,exact=True)
        if val["status"]!="DIAGNOSTIC_NOT_ADOPTED":
            raise RuntimeError("Historical stress fit eligibility changed")
        counts["fits"]+=1
        counts["stress_fits" if labels else "baseline_fits"]+=1
        return val

    # The source is frozen; only the hook passes the original mixture and
    # operands to a paired comparison. Frozen self-tests keep their own
    # unchanged module globals, so real-data counts exclude synthetic cases.
    ns=dict(vars(driver),stress_ring_kernel=ring,fit_scene=fit,_compare_mixture=mixture)
    source=core03d_instrumented_source(inspect.getsource(old_run))
    exec(compile(source,"<frozen CORE-03d QA adapter>","exec"),ns)
    instrumented=ns["run_psf_stress"]
    def run(*a,**kw):
        instrumented(*a,**kw)
        out=a[0]
        expected=dict(annular_kernels=4,mixtures=8,diffuse_responses=16,compact_responses=16,
                      fits=162,baseline_fits=18,stress_fits=144)
        if (counts!=expected or labels!=[v[0] for v in driver.STRESS_CASES]
                or out["n_baseline_fits"]!=18 or out["n_stress_fits"]!=144):
            raise RuntimeError("Incomplete CORE-03d native replay: "+str(counts))
        for key in CORE03D_HISTORY_FIELDS:
            audit_complete(out[key],hist[key],key,archive,fields,issues)

    argv=[str(repo/"scripts"/"benchmark_bk5n_joint_scene.py"),"--directory",str(root)]
    for name,path in parents.items():
        argv.extend(["--"+name,str(path)])
    with patch.object(driver,"run_psf_stress",run),patch.object(sys,"argv",argv):
        code=driver.main()
    if code!=0 or counts["fits"]!=162:
        raise RuntimeError("Incomplete frozen CORE-03d driver")
    for k,path in parents.items():
        if file_sha(path)!=digests[k]:
            raise RuntimeError("Parent changed: "+k)
    if file_sha(args.receipt)!=CORE03D_ARCHIVE_SHA or git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise RuntimeError("Historical archive or checkout changed")
    print("CORE03D_CURRENT_CORE_PARITY_PASS",json.dumps(dict(counts=counts,same_run=same),
                      allow_nan=False),flush=True)
    hold=bool(archive["violations"] or issues)
    print("CORE03D_HISTORICAL_HOLD" if hold else "CORE03D_NATIVE_CORE_PARITY_PASS",
          json.dumps(dict(counts=counts,archive=archive,fields=fields,issues=issues,
                          historical_status="HOLD_INCOMPLETE" if issues else "HOLD_NUMERIC" if hold else "PASS",
                          historical_sha256=CORE03D_ARCHIVE_SHA,science_adopted=False,wings_validated=False,
                          spatial_transfer_validated=False,covariance_calibrated=False,independent_validation=False),
                     allow_nan=False),flush=True)
    return 2 if hold else 0


if __name__=="__main__":
    raise SystemExit(main())
