"""PIPELINE-14g.6a/b: native BK5N integrated diagnostics, no downloads.

Use frozen P4 reference geometry, significant-Gaia mask, catalogue strata,
point-source position, finite core kernels, constant sky and coherent fit
scales. This is a new reviewed-workflow recipe, not a frozen numerical replay.
The historical g/r/z common mask is retained and the current ownership and
hard validity gates can only remove additional pixels. Optional joint-sky
mode replays frozen P2.0 two-brick sky masks and fits shared-free geometry.
Neighbor-brick PSF is the explicit historical transferred-core hypothesis,
not a measured spatial PSF. No auto adoption.
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from datetime import datetime, timezone
from pathlib import Path
import subprocess
import zipfile

import numpy as np

from lsbpipe.photometry.contracts import NativeBandFrame, PSFDescription
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.native_annular_diagnostic import NativeCorrection
from lsbpipe.photometry.native_workflow import (ReviewedJointSceneInputs, ReviewedExternalSkyPiece,
                                               run_reviewed_fixed_scene)
from lsbpipe.photometry.radial_models import EllipseNode
from lsbpipe.photometry.annular_export import export_reviewed_scene_diagnostic
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.scene import SceneState, MaskLayer, LayerKind
from replay_total10ab_native_core import DRIVER_BLOB, PARENTS, file_sha, resolve_parents

PARENT_NAMES=("download-report","scene-report","aperture-report","moffat-report",
              "geometry-report","target-report","injection-report","central-report")



BASELINE_NAME="bk5n-14g6a-native-workflow-20261206T185341030202Z.zip"
BASELINE_SHA="674a87aeffe2df2840d795108d832b0239dcfef27b4f7c960309691c3fe2d1a8"
BASELINE_RECIPE="17569d06204461af5249922c2137f2ffcac38568ba9bcd3323be95472704e85c"
# Explicit resource ceilings for four sky crops and the target; these are
# entry/coordinate counts, not a claim of bounded process RSS.
JOINT_MAX_PIXELS=12_000_000
JOINT_MAX_ENTRIES=20_000_000


def prepare_sky_pieces(root,sc,entries,digests,inp,kernels):
    """Replay frozen P2.0 requested sky masks on the original native crops.

    Historical linear-coordinate screening is reproduced exactly. The
    current workflow then constructs spherical-coordinate groups, so the
    final block census can differ at quadrant boundaries. No mask repair.
    """
    import benchmark_bk5n_joint_scene as d
    from benchmark_bk5n_scene_sky import BRICKS,BOUNDS,OUTER,TILE,blocks as archived_blocks
    from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
    from lsbpipe.survey import named_bit
    pieces=[];metadata=[];work=inp.region.size
    for b in inp.band_order:
        row=sc["bands"][b]
        if row["status"]!="SCREENING_COMPLETE_NOT_ADOPTED":
            raise ValueError("Frozen sky screening incomplete")
        fwhm=float(row["reference_fwhm_arcsec"])
        catalog=[]
        for brick in BRICKS:
            f=load_native_legacy_quartet(root,release=d.RELEASE,region=d.REGION,brick=brick,band=b)
            cat=read_native_tractor_gaia(root,release=d.RELEASE,region=d.REGION,brick=brick,
                                        frame=f,include_nonprimary=True)
            rel=Path(cat.source_path).relative_to(root).as_posix()
            if cat.source_sha256!=entries[rel]["sha256"]:
                raise ValueError("Sky catalogue identity differs")
            catalog.extend(cat.rows)
            del f,cat
        cra=np.array([v["ra_deg"] for v in catalog]);cdec=np.array([v["dec_deg"] for v in catalog])
        sizes=np.array([max(0.,float(v["shape_r_arcsec"] or 0.)) for v in catalog])
        records=[]
        for brick in BRICKS:
            f=load_native_legacy_quartet(root,release=d.RELEASE,region=d.REGION,brick=brick,band=b)
            for k,digest in f.source_evidence["local_hashes"].items():
                rel=Path(f.source_evidence["files"][k]).relative_to(root).as_posix()
                if digest!=entries[rel]["sha256"]:
                    raise ValueError("Sky quartet identity differs")
            br=row["bricks"][brick]
            if f.native_grid_fingerprint!=br["native_grid"]:
                raise ValueError("Sky native grid differs")
            x0,y0,x1,y1=br["window_xyxy"];sl=np.s_[y0:y1,x0:x1]
            pad=int(max(np.asarray(kernels[b].kernel.shape)//2))+2
            work+=(y1-y0+2*pad)*(x1-x0+2*pad)
            if work>JOINT_MAX_PIXELS:
                raise ValueError("Combined sky crop work exceeds explicit joint coordinate budget")
            w=f.wcs;scale=float(np.sqrt(f.local_pixel_area_arcsec2))
            yy,xx=np.mgrid[y0:y1,x0:x1]
            ra,dec=w.all_pix2world(xx,yy,0);e,n=d.offsets(ra,dec)
            r=np.hypot(e,n)
            lo,hi=BOUNDS[brick]
            safe=f.valid[sl]&~f.mask_reasons["NPRIMARY"][sl]&(ra>=lo)&(ra<hi)&(dec>=68.125)&(dec<68.375)
            for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                safe &= ~named_bit(f.maskbits[sl],flag)
            cx,cy=w.all_world2pix(cra,cdec,0)
            safe &= ~d.circle_union(safe.shape,np.column_stack((cx-x0,cy-y0)),
                                     np.maximum(3*fwhm,3*sizes)/scale)
            safe &= (r>=120.)&(r<=OUTER)
            old=next(t for t in br["trials"] if t["mask_fwhm"]==3 and t["guard_arcsec"]==120.)
            if native_boolean_mask_sha256(safe)!=old["safe_sha256"] or int(safe.sum())!=old["safe_pixels"]:
                raise ValueError("Frozen sky mask differs")
            rr=archived_blocks(f.image_nMgy[sl],safe,e,n,brick)
            if len(rr)!=old["n_blocks"]:
                raise ValueError("Frozen sky block census differs")
            records.extend(rr)
            cw=w.slice(sl)
            crop=NativeBandFrame(f.image_nMgy[sl],f.invvar_nMgy2[sl],f.nexp[sl],f.maskbits[sl],cw,
                release=f.release,region=f.region,brick=f.brick,band=b,policy=f.policy,
                source_evidence=dict(parent_native_input_sha256=f.native_input_sha256,
                    parent_grid_id=f.native_grid_fingerprint,window_xyxy=[x0,y0,x1,y1],
                    parent_fits_hashes=dict(f.source_evidence["local_hashes"]),frozen_parent_sha256=digests,
                    frozen_sky_safe_sha256=old["safe_sha256"],frozen_sky_block_count=len(rr),
                    fixed_smoke_parent_sha256=BASELINE_SHA))
            testx=np.array([0.,(x1-x0-1)/2,x1-x0-1.]);testy=np.array([0.,(y1-y0-1)/2,y1-y0-1.])
            np.testing.assert_allclose(cw.all_pix2world(testx,testy,0),
                       w.all_pix2world(testx+x0,testy+y0,0),rtol=0,atol=1e-10)
            np.testing.assert_array_equal(crop.valid,f.valid[sl])
            grid=crop.native_grid_fingerprint
            scene=SceneState(inp.scenes[0].target_id,grid,b,crop.shape,()).with_layer(
                MaskLayer("frozen_p20_sky_train",LayerKind.SKY_TRAIN,safe,grid,b))
            # Same finite core as the frozen SKY-07a driver. Distinguish
            # a transferred kernel on the neighboring observation.
            psf=PSFDescription("EMPIRICAL_KERNEL",kernels[b].kernel,
                dict(kind="FROZEN_EXPERIMENTAL_CORE_ONLY" if brick==d.BRICK else "TRANSFERRED_FROZEN_CORE_HYPOTHESIS",
                    source_brick=d.BRICK,destination_brick=brick,receipt_sha256=d.MOFFAT_SHA,
                    physical_wings_validated=False,spatial_transfer_validated=False))
            piece=ReviewedExternalSkyPiece(crop,scene,psf,(crop.native_input_sha256,grid),
                                           inp.review_sha256,True)
            pieces.append(piece)
            metadata.append(dict(band=b,brick=brick,shape=list(crop.shape),
                historical_safe_pixels=int(safe.sum()),historical_blocks=len(rr),
                historical_safe_sha256=old["safe_sha256"],review_sha256=piece.review_sha256))
            del f,crop,scene,piece,xx,yy,ra,dec,e,n,r,safe
        prior=next(t for t in row["pooled_trials"] if t["mask_fwhm"]==3 and t["guard_arcsec"]==120.)
        if len(records)!=len(prior["blocks"]):
            raise ValueError("Frozen pooled sky block census differs")
        for current,old in zip(records,prior["blocks"]):
            for key in ("brick","tile_x_pix","tile_y_pix","quadrant","n"):
                if current[key]!=old[key]:raise ValueError("Frozen pooled sky block identity differs")
            for key in ("x_pix","y_pix","mean_nMgy_pix","median_nMgy_pix","design"):
                np.testing.assert_allclose(current[key],old[key],rtol=1e-10,atol=1e-12)
    return tuple(pieces),metadata,work


def load_fixed_smoke(root,inp):
    path=root/BASELINE_NAME
    if file_sha(path)!=BASELINE_SHA:raise ValueError("Exact accepted 14g.6a archive required")
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:raise ValueError("Fixed smoke CRC failure")
        manifest=json.loads(z.read("manifest.json"))
        for name,digest in manifest["files_sha256"].items():
            if hashlib.sha256(z.read(name)).hexdigest()!=digest:raise ValueError("Fixed smoke file digest differs")
        summary=json.loads(z.read("result.json"))
        with np.load(io.BytesIO(z.read("arrays.npz")),allow_pickle=False) as a:
            arrays={k:a[k] for k in ("flux_raw_observed_nMgy","flux_conditional_diffuse_observed_nMgy",
                           "model_observed_support_cumulative_nMgy","flux_pure_model_total_nMgy")}
    if (summary["recipe_sha256"]!=BASELINE_RECIPE or summary["input_evidence"]!=inp.evidence()
            or summary["status"]!="DIAGNOSTIC_NOT_ADOPTED" or summary["science_adopted"]
            or summary["covariance_calibrated"] or manifest["recipe_sha256"]!=BASELINE_RECIPE):
        raise ValueError("Fixed smoke target review or status differs")
    return path,summary,arrays


def compare_fixed_smoke(out,summary,arrays):
    g=out["aperture_growth"];t=out["aperture_total"]
    if g["support_sha256"]!=summary["aperture_growth"]["support_sha256"]:
        raise ValueError("Joint smoke aperture support differs from fixed smoke")
    np.testing.assert_array_equal(g["edges_arcsec"],summary["aperture_growth"]["edges_arcsec"])
    np.testing.assert_allclose(g["raw_observed"]["cumulative_flux_nMgy"],
                               arrays["flux_raw_observed_nMgy"],rtol=1e-10,atol=1e-9)
    result=dict(fixed_archive_sha256=BASELINE_SHA,fixed_recipe_sha256=BASELINE_RECIPE,
                same_aperture_support=True,raw_aperture_flux_reproduced=True,
                changes_both_sky_and_geometry=True,independent_validation=False)
    if out["status"]!="DIAGNOSTIC_NOT_ADOPTED":
        return dict(result,status="BLOCKED_JOINT_SCENE")
    totals=np.asarray(out["model_total_nMgy"])
    fixed=arrays["flux_pure_model_total_nMgy"]
    result.update(status="DIAGNOSTIC_NOT_ADOPTED",fixed_model_total_nMgy=fixed.tolist(),
        joint_model_total_nMgy=totals.tolist(),
        delta_model_AB=(-2.5*np.log10(totals/fixed)).tolist(),
        joint_model_AB=(22.5-2.5*np.log10(totals)).tolist(),
        joint_model_gr=float(-2.5*np.log10(totals[0]/totals[1])),
        joint_parameters=np.asarray(out["fit"]["parameters"]).tolist(),
        fitted_geometry_node=np.asarray(out["fitted_geometry_node"]).tolist(),
        joint_sky_coefficients_nMgy_pix=np.asarray(out["fit"]["sky_coefficients_nMgy_pix"]).tolist())
    if t["status"]=="DIAGNOSTIC_NOT_ADOPTED":
        def ring(c):
            return c[-1]-c[-2]
        old_obs=ring(arrays["flux_conditional_diffuse_observed_nMgy"])
        old_model=ring(arrays["model_observed_support_cumulative_nMgy"])
        new_obs=ring(g["conditional_diffuse_observed"]["cumulative_flux_nMgy"])
        new_model=ring(t["model_observed_support_cumulative_nMgy"])
        result.update(outer_ring_arcsec=[50.,60.],fixed_observed_nMgy=old_obs.tolist(),
            fixed_model_nMgy=old_model.tolist(),joint_observed_nMgy=new_obs.tolist(),
            joint_model_nMgy=new_model.tolist(),fixed_residual_nMgy=(old_obs-old_model).tolist(),
            joint_residual_nMgy=(new_obs-new_model).tolist(),
            fixed_deficit_fraction=((old_model-old_obs)/old_model).tolist(),
            joint_deficit_fraction=((new_model-new_obs)/new_model).tolist())
    return result


def main():
    import benchmark_bk5n_joint_scene as d
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--preflight-only",action="store_true")
    p.add_argument("--joint-sky",choices=("constant","plane"),help="14g.6b joint two-brick sky and shared-free geometry")
    p.add_argument("--omit-quadrant",type=int,choices=range(4),help="Exclude one external sky quadrant from fitting")
    p.add_argument("--spatial-audit",action="store_true",help="Export signed native tile/sector and external prediction diagnostics")
    p.add_argument("--radial-holdout",action="store_true",help="14g.6c.2a: split-group radial prediction audit")
    p.add_argument("--radial-family",choices=("SERSIC","TYPE_II","TYPE_III","TRUNCATED_SERSIC","MONOTONE_LOG_SPLINE"),
                   default="SERSIC",help="One alternative family against the frozen radial control")
    p.add_argument("--grouping-audit",action="store_true",help="14g.6d.1 full-support grouping stress audit")
    p.add_argument("--audit-coarse-sizes",type=int,nargs="+",default=[16,32,64,128])
    p.add_argument("--sbf-inputs",action="store_true",help="SBF-01: export reviewed native pixels and spectrum diagnostics")
    a=p.parse_args()
    if a.sbf_inputs and (a.joint_sky!="plane" or a.radial_family!="SERSIC"
            or a.radial_holdout or a.grouping_audit or a.spatial_audit or a.omit_quadrant is not None):
        p.error("SBF inputs require full plane Sersic scene without other audits")
    if a.grouping_audit and (a.radial_holdout or a.spatial_audit or a.omit_quadrant is not None
            or a.joint_sky!="plane" or a.radial_family not in ("SERSIC","TYPE_II")):
        p.error("Grouping audit requires full plane sky and SERSIC or TYPE_II")
    if a.radial_family!="SERSIC" and not (a.radial_holdout or a.grouping_audit):
        p.error("--radial-family requires --radial-holdout")
    if a.radial_holdout and (a.joint_sky!="plane" or a.omit_quadrant is not None or a.spatial_audit):
        p.error("Radial holdout requires full --joint-sky plane without other audit flags")
    if (a.omit_quadrant is not None or a.spatial_audit) and not a.joint_sky:
        p.error("Holdout and spatial audit require --joint-sky")
    root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parents[1]
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    head=git("rev-parse","HEAD")
    if git("status","--porcelain") or git("rev-parse","HEAD:scripts/benchmark_bk5n_joint_scene.py")!=DRIVER_BLOB:
        raise ValueError("Clean checkout and unchanged frozen driver required")
    digests={k:getattr(d,PARENTS[k]) for k in PARENT_NAMES}
    parents=resolve_parents(root,digests)
    ap=d.read(parents["aperture-report"],"aperture-report.json")
    sc=d.read(parents["scene-report"],"scene-sky-report.json")
    ps=d.read(parents["moffat-report"],"psf0-report.json")
    geo=d.read(parents["geometry-report"],"geometry-report.json")
    p4=d.read(parents["target-report"],"spatial-target.json")
    p5=d.read(parents["injection-report"],"spatial-injection.json")
    p6=d.read(parents["central-report"],"central-source.json")
    lineage={k:digests[k+"-report"] for k in ("download","scene","aperture","moffat","geometry")}
    if (p4["parent_sha256"]!=lineage or p5["parent_sha256"]!=dict(lineage,target=d.P4_SHA)
            or p6["parent_sha256"]!=dict(lineage,target=d.P4_SHA,injection=d.P5_SHA)):
        raise ValueError("Frozen parent lineage differs")
    for report in (ap,sc,ps,geo,p4,p5,p6):
        if report["science_adopted"] or report["git_dirty"] or not report["originals_unchanged"]:
            raise ValueError("Inadmissible frozen parent")
    receipt=json.loads(parents["download-report"].read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22:
        raise ValueError("Unexpected original census")
    def verify_originals():
        for rel,e in entries.items():
            if e["state"]!="DOWNLOADED" or file_sha(root/rel)!=e["sha256"]:
                raise ValueError("Original differs: "+rel)
    verify_originals()
    x0,y0,x1,y1=ap["window_xyxy"]
    sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    crops={};validity={};kernels={};primary=None
    for b in d.BANDS:
        f=load_native_legacy_quartet(root,release=d.RELEASE,region=d.REGION,brick=d.BRICK,band=b)
        if f.native_grid_fingerprint!=ap["native_grid"]:
            raise ValueError("Original grid mismatch")
        for k,digest in f.source_evidence["local_hashes"].items():
            rel=Path(f.source_evidence["files"][k]).relative_to(root).as_posix()
            if entries[rel]["sha256"]!=digest:
                raise ValueError("Quartet hash mismatch")
        own=~f.mask_reasons["NPRIMARY"][sl]
        if primary is None:primary=own.copy()
        elif not np.array_equal(primary,own):raise ValueError("Ownership mismatch")
        validity[b]=f.valid[sl].copy()
        if b=="g":
            w=f.wcs;scale=float(np.sqrt(f.local_pixel_area_arcsec2))
            ra,dec=w.all_pix2world(xx,yy,0);east,north=d.offsets(ra,dec)
        if b in d.FIT_BANDS:
            with zipfile.ZipFile(parents["moffat-report"]) as z:raw=z.read(b+"-kernel.npy")
            if (ps["bands"][b]["status"]!="EXPERIMENTAL_CORE_ONLY"
                    or hashlib.sha256(raw).hexdigest()!=ps["bands"][b]["kernel_sha256"]):
                raise ValueError("Frozen finite core mismatch")
            kernels[b]=PSFDescription("EMPIRICAL_KERNEL",np.load(io.BytesIO(raw),allow_pickle=False),
                dict(kind="FROZEN_EXPERIMENTAL_CORE_ONLY",receipt_sha256=d.MOFFAT_SHA,
                     kernel_file_sha256=ps["bands"][b]["kernel_sha256"],physical_wings_validated=False))
            cw=f.wcs.slice(sl)
            crops[b]=NativeBandFrame(f.image_nMgy[sl],f.invvar_nMgy2[sl],f.nexp[sl],
                f.maskbits[sl],cw,release=f.release,region=f.region,brick=f.brick,band=b,
                policy=f.policy,source_evidence=dict(parent_native_input_sha256=f.native_input_sha256,
                     parent_grid_id=f.native_grid_fingerprint,window_xyxy=[x0,y0,x1,y1],
                     parent_fits_hashes=dict(f.source_evidence["local_hashes"]),
                     frozen_parent_sha256=digests))
            # Crop changes WCS reference pixel, not sky coordinates or data.
            testx=np.array([0.,(x1-x0-1)/2,x1-x0-1.])
            testy=np.array([0.,(y1-y0-1)/2,y1-y0-1.])
            np.testing.assert_allclose(cw.all_pix2world(testx,testy,0),
                    f.wcs.all_pix2world(testx+x0,testy+y0,0),rtol=0,atol=1e-10)
            np.testing.assert_array_equal(crops[b].valid,f.valid[sl])
        del f
    common=np.logical_and.reduce([validity[b] for b in d.BANDS])
    if native_boolean_mask_sha256(common)!=ap["common_valid_sha256"]:
        raise ValueError("Historical common validity differs")
    rows=sc["bands"]["g"]["near_or_large_sources"]
    px,py=w.all_world2pix(np.array([s["ra_deg"] for s in rows]),
                          np.array([s["dec_deg"] for s in rows]),0)
    pos=np.column_stack((px-x0,py-y0))
    sig=np.array([s["type"]=="PSF" and d.significant_astrometry(s) for s in rows],bool)
    ordinary=np.array([s["brick_primary"] and d.ident(s)!=d.TARGET_ID for s in rows],bool)
    sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in rows])
    width=ap["reference_common_core_fwhm_arcsec"]
    union=d.circle_union(common.shape,pos[ordinary],np.minimum(30.,np.maximum(3*width,3*sizes[ordinary]))/scale)
    valid=common&~d.circle_union(common.shape,pos[sig],np.full(int(sig.sum()),3*width/scale))
    prior=next(t for t in ap["trials"] if t["center"]=="anchor" and t["mask"]=="gaia_significant")
    if (native_boolean_mask_sha256(union)!=ap["partition_mask_sha256"]
            or native_boolean_mask_sha256(valid)!=prior["support_sha256"]):
        raise ValueError("Historical mask replay differs")
    chosen=np.array([d.ident(s)==d.SOURCE_ID for s in rows],bool)
    if chosen.sum()!=1 or next(s for s in rows if d.ident(s)==d.SOURCE_ID)!=p6["candidate_source"]:
        raise ValueError("Frozen central candidate differs")
    cx,cy=pos[chosen][0]
    node=np.asarray(p4["profiles"]["reference"]["node"],float)
    old=p4["profiles"]["reference"]["domains"]["75:native"]
    rad,_=d.ellipse(east,north,node)
    region=rad<75.
    historical=region&valid
    if (native_boolean_mask_sha256(historical)!=old["support_sha256"]
            or int(historical.sum())!=old["observed_pixels"]):
        raise ValueError("Historical target support differs")
    fine=np.hypot(xx-x0-cx,yy-y0-cy)*scale<12.
    bands=tuple(d.FIT_BANDS)
    frames=tuple(crops[b] for b in bands)
    grid=frames[0].native_grid_fingerprint
    scenes=tuple(SceneState("BK5N",grid,b,common.shape,()).with_layer(
        MaskLayer("frozen_common_and_gaia",LayerKind.MANUAL_EXCLUDE,~valid,grid,b)) for b in bands)
    inp=ReviewedJointSceneInputs(frames,scenes,tuple(kernels[b] for b in bands),
            tuple((f.native_input_sha256,grid) for f in frames),bands,tuple(d.TARGET),
            EllipseNode(*node),region,grid,True,True)
    if np.any(inp.common_support&~historical):
        raise ValueError("Reviewed support enlarged historical target")
    # 60 arcsec lies inside historical a75 region despite the workflow's
    # spherical tangent offset convention differing from historical linear RA.
    edges=[0.,5.,10.,15.,20.,30.,40.,50.,60.]
    start=np.asarray(old["estimators"]["P5.3"]["fits"]["constant_3fwhm_120"]["recovered_parameters"],float)
    floor=np.asarray(p4["coherent_scale_hypothesis"],float)
    sky=np.asarray(p4["skies_nMgy_pix"]["constant_3fwhm_120"],float)
    skies=tuple(NativeCorrection("residual_sky",grid,f.native_input_sha256,
                "Frozen P4 constant_3fwhm_120 "+d.P4_SHA,np.full(f.shape,sky[j]))
                for j,f in enumerate(frames))
    recipe=dict(expected_review_sha256=inp.review_sha256,sky_review_sha256=inp.review_sha256,
                sky_corrections=skies,fine_mask=fine,catalogue_mask=union,mask_grid_id=grid,
                origin=(x0,y0),fine_tile_size=4,coarse_tile_size=64,radial_step_arcsec=.25,
                start=start,coherent_floor_nMgy_pix=floor,profile_outer=False,
                compact=dict(mode="POINT",source_id=str(d.SOURCE_ID),center_xy=(float(cx),float(cy)),
                             grid_id=grid,input_review_sha256=inp.review_sha256),
                aperture_edges_arcsec=edges,model_aperture_correction=True,
                aperture_white_operands=True,score_response=True,photometric_white_covariance=True,
                max_work_pixels=2_000_000,max_response_elements=10_000_000)
    tag="BK5N_14G6B" if a.joint_sky else "BK5N_14G6A"
    if a.joint_sky:
        baseline,base_summary,base_arrays=load_fixed_smoke(root,inp)
        pieces,sky_metadata,coordinate_pixels=prepare_sky_pieces(root,sc,entries,digests,inp,kernels)
        recipe.update(sky_corrections=None,geometry_mode="SHARED_FREE",
            joint_sky=dict(degree=a.joint_sky,tile_size=64,omit_quadrant=a.omit_quadrant),
            external_sky_pieces=pieces,expected_external_sky_sha256=tuple(p.review_sha256 for p in pieces),
            max_work_pixels=JOINT_MAX_PIXELS,max_response_elements=JOINT_MAX_ENTRIES)
        print(tag+"_SKY_PREFLIGHT",json.dumps(dict(pieces=sky_metadata,coordinate_pixels=coordinate_pixels,
            max_work_pixels=JOINT_MAX_PIXELS,max_response_elements=JOINT_MAX_ENTRIES,
            baseline_sha256=BASELINE_SHA,sky_degree=a.joint_sky,
            neighboring_psf="TRANSFERRED_FROZEN_CORE_HYPOTHESIS")),flush=True)
    print(tag+"_PREFLIGHT_PASS",json.dumps(dict(head=head,review_sha256=inp.review_sha256,
            historical_pixels=int(historical.sum()),reviewed_pixels=int(inp.common_support.sum()),
            additional_excluded=int((historical&~inp.common_support).sum()),crop_shape=list(common.shape),
            parents={k:str(v) for k,v in parents.items()},geometry=node.tolist(),
            sky=sky.tolist(),start=start.tolist(),aperture_edges=edges)),flush=True)
    if a.preflight_only:return 0
    out=run_reviewed_fixed_scene(inp,**recipe)
    sbf_inputs=None
    if a.sbf_inputs:
        from lsbpipe.photometry.sbf_diagnostic import build_reviewed_sbf_inputs
        spatial_parent=root/"bk5n-14g6c-plane-full-native-workflow-20261206T214602682929Z.zip"
        spatial_sha="69d4cecb7c98942dfeb8cab9cc50f523bc4d154533795f56ce38f697311e470d"
        if file_sha(spatial_parent)!=spatial_sha:
            raise ValueError("Exact admitted spatial parent required")
        with zipfile.ZipFile(spatial_parent) as z:
            if z.testzip() is not None:raise ValueError("Spatial parent CRC failure")
            prior=json.loads(z.read("result.json"))
        if prior["input_evidence"]!=inp.evidence() or prior["recipe_sha256"]!=out["recipe_sha256"]:
            raise ValueError("SBF parent recipe or target differs")
        np.testing.assert_allclose(out["fit"]["parameters"],prior["fit"]["parameters"],rtol=1e-10,atol=1e-12)
        sbf_inputs=build_reviewed_sbf_inputs(inp,out,pieces,union,expected_review_sha256=inp.review_sha256,
                         expected_recipe_sha256=out["recipe_sha256"])
        if file_sha(spatial_parent)!=spatial_sha:raise ValueError("Spatial parent changed")
        sbf_inputs[0].update(parent_archive_sha256=spatial_sha,git_commit=head)
    radial_audit=None
    radial_parent=None
    grouping_audit=None
    if a.grouping_audit:
        from lsbpipe.photometry.native_workflow import run_reviewed_grouping_audit
        radial_parent=root/"bk5n-14g6c2a-radial-holdout-20261206T222809820565Z.zip"
        parent_sha="3f9d0f4f66f9ed5953f903a16b8f1b4418518dc20e55056429c9fd76c5f60e73"
        if file_sha(radial_parent)!=parent_sha:raise ValueError("Exact radial control required")
        with zipfile.ZipFile(radial_parent) as z:
            if z.testzip() is not None:raise ValueError("Radial control CRC failure")
            prior=json.loads(z.read("result.json"))
        if (prior["input_evidence"]!=inp.evidence() or prior["recipe"]["parent_recipe_sha256"]!=out["recipe_sha256"]):
            raise ValueError("Grouping control differs from reviewed full scene")
        grouping_audit=run_reviewed_grouping_audit(inp,out,expected_review_sha256=inp.review_sha256,
            expected_recipe_sha256=out["recipe_sha256"],fine_mask=fine,catalogue_mask=union,
            coarse_sizes=a.audit_coarse_sizes,boundaries_arcsec=[30.,40.,50.,60.],
            radial_family=a.radial_family,max_response_elements=30_000_000)
        np.testing.assert_array_equal(grouping_audit["evaluation_group_counts"],prior["group_pixel_counts"])
        np.testing.assert_array_equal(grouping_audit["evaluation_raw_mean_nMgy_pix"],prior["group_raw_mean_nMgy_pix"])
        np.testing.assert_array_equal(grouping_audit["evaluation_formal_variance"],prior["group_formal_variance_nMgy_pix2"])
        if grouping_audit["recipe"]["evaluation_group_labels_sha256"]!=prior["recipe"]["group_labels_sha256"]:
            raise ValueError("Common evaluation partition differs")
        if file_sha(radial_parent)!=parent_sha:raise ValueError("Radial control changed")
        grouping_audit.update(parent_archive_sha256=parent_sha,git_commit=head)
    if a.radial_holdout:
        from lsbpipe.photometry.native_workflow import run_reviewed_radial_holdout
        radial_parent=root/"bk5n-14g6c-plane-full-native-workflow-20261206T214602682929Z.zip"
        parent_sha="69d4cecb7c98942dfeb8cab9cc50f523bc4d154533795f56ce38f697311e470d"
        if file_sha(radial_parent)!=parent_sha:
            raise ValueError("Exact accepted spatial audit parent required")
        with zipfile.ZipFile(radial_parent) as z:
            if z.testzip() is not None:raise ValueError("Spatial audit parent CRC failure")
            prior=json.loads(z.read("result.json"))
        if prior["input_evidence"]!=inp.evidence() or prior["recipe_sha256"]!=out["recipe_sha256"]:
            raise ValueError("Radial audit parent recipe or target differs")
        control=None
        if a.radial_family!="SERSIC":
            control_path=root/"bk5n-14g6c2a-radial-holdout-20261206T222809820565Z.zip"
            control_sha="3f9d0f4f66f9ed5953f903a16b8f1b4418518dc20e55056429c9fd76c5f60e73"
            if file_sha(control_path)!=control_sha:raise ValueError("Exact admitted radial control required")
            with zipfile.ZipFile(control_path) as z:
                if z.testzip() is not None:raise ValueError("Radial control CRC failure")
                raw=z.read("result.json");manifest=json.loads(z.read("manifest.json"))
                if hashlib.sha256(raw).hexdigest()!=manifest["result_sha256"]:
                    raise ValueError("Radial control result digest differs")
                control=json.loads(raw)
                if manifest["recipe_sha256"]!=control["recipe_sha256"]:
                    raise ValueError("Radial control recipe digest differs")
        radial_audit=run_reviewed_radial_holdout(inp,out,expected_review_sha256=inp.review_sha256,
            expected_recipe_sha256=out["recipe_sha256"],boundaries_arcsec=[30.,40.,50.,60.],
            omit_intervals=[1,2,3,4],max_response_elements=30_000_000,
            radial_family=a.radial_family,control=control)
        radial_audit.update(parent_archive_sha256=parent_sha,git_commit=head)
        if control is not None:
            if file_sha(control_path)!=control_sha:raise ValueError("Radial control changed")
            radial_audit["control_archive_sha256"]=control_sha
        if file_sha(radial_parent)!=parent_sha:raise ValueError("Spatial audit parent changed")
    comparison=None
    if a.joint_sky:
        comparison=compare_fixed_smoke(out,base_summary,base_arrays)
        if file_sha(baseline)!=BASELINE_SHA:raise ValueError("Fixed smoke parent changed")
    verify_originals()
    for k,path in parents.items():
        if file_sha(path)!=digests[k]:raise ValueError("Parent changed: "+k)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise ValueError("Checkout changed")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    if sbf_inputs is not None:
        summary,arrays=sbf_inputs;summary["originals_unchanged"]=True
        dest=root/f"bk5n-sbf01-native-inputs-{stamp}.zip"
        payload=json.dumps(summary,sort_keys=True,allow_nan=False,separators=(",",":")).encode("utf-8")
        data=io.BytesIO();np.savez_compressed(data,**arrays);raw=data.getvalue()
        hashes={"result.json":hashlib.sha256(payload).hexdigest(),"arrays.npz":hashlib.sha256(raw).hexdigest()}
        manifest=dict(schema="desidera.reviewed-sbf-inputs-manifest/1",status=summary["status"],
                      files_sha256=hashes,parent_recipe_sha256=summary["parent_recipe_sha256"])
        with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_STORED) as z:
            z.writestr("result.json",payload);z.writestr("arrays.npz",raw)
            z.writestr("manifest.json",json.dumps(manifest,sort_keys=True))
        with zipfile.ZipFile(dest) as z:
            if z.testzip() is not None or any(hashlib.sha256(z.read(k)).hexdigest()!=v for k,v in hashes.items()):
                raise ValueError("SBF inputs ZIP integrity failure")
        print("BK5N_SBF01_RESULT",json.dumps(dict(archive=str(dest),sha256=file_sha(dest),
              status=summary["status"],size_bytes=dest.stat().st_size,
              apertures={b:{k:v["pixels"] for k,v in a.items()} for b,a in summary["aperture_spectra"].items()},
              sky_pieces=[dict(band=v["band"],brick=v["brick"],safe=v["requested_safe_pixels"])
                          for v in summary["sky_pieces"]],distance_measured=False,originals_unchanged=True),
              allow_nan=False),flush=True)
        return 0
    if grouping_audit is not None:
        dest=root/f"bk5n-14g6d1-{a.radial_family.lower()}-grouping-audit-{stamp}.zip"
        grouping_audit["originals_unchanged"]=True
        payload=json.dumps(grouping_audit,sort_keys=True,allow_nan=False,separators=(",",":")).encode("utf-8")
        digest=hashlib.sha256(payload).hexdigest()
        manifest=dict(schema="desidera.grouping-audit-manifest/1",result_sha256=digest,
                      recipe_sha256=grouping_audit["recipe_sha256"],status=grouping_audit["status"])
        with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("result.json",payload);z.writestr("manifest.json",json.dumps(manifest,sort_keys=True))
        with zipfile.ZipFile(dest) as z:
            if z.testzip() is not None or hashlib.sha256(z.read("result.json")).hexdigest()!=digest:
                raise ValueError("Grouping audit ZIP integrity failure")
        print("BK5N_14G6D1_RESULT",json.dumps(dict(archive=str(dest),sha256=file_sha(dest),
            status=grouping_audit["status"],recipe_sha256=grouping_audit["recipe_sha256"],
            trials=[{k:v[k] for k in ("kind","coarse_tile_size","origin_shift_xy","weight_policy","status",
               "n_groups","model_AB","common_evaluation_data_loss") if k in v} for v in grouping_audit["trials"]],
            originals_unchanged=True),allow_nan=False),flush=True)
        return 0 if grouping_audit["status"]=="DIAGNOSTIC_NOT_ADOPTED" else 2
    if radial_audit is not None:
        label="14g6c2a" if a.radial_family=="SERSIC" else "14g6c2b-"+a.radial_family.lower()
        dest=root/f"bk5n-{label}-radial-holdout-{stamp}.zip"
        radial_audit["originals_unchanged"]=True
        payload=json.dumps(radial_audit,sort_keys=True,allow_nan=False,separators=(",",":")).encode("utf-8")
        manifest=json.dumps(dict(schema="desidera.radial-holdout-manifest/1",
            result_sha256=hashlib.sha256(payload).hexdigest(),recipe_sha256=radial_audit["recipe_sha256"],
            status=radial_audit["status"]),sort_keys=True).encode("utf-8")
        with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("result.json",payload);z.writestr("manifest.json",manifest)
        with zipfile.ZipFile(dest) as z:
            if z.testzip() is not None or hashlib.sha256(z.read("result.json")).hexdigest()!=hashlib.sha256(payload).hexdigest():
                raise ValueError("Radial audit ZIP integrity failure")
        tag="BK5N_14G6C2A_RESULT" if a.radial_family=="SERSIC" else "BK5N_14G6C2B_RESULT"
        print(tag,json.dumps(dict(archive=str(dest),sha256=file_sha(dest),family=a.radial_family,
            control_comparison=radial_audit.get("control_comparison"),
            status=radial_audit["status"],recipe_sha256=radial_audit["recipe_sha256"],
            folds=[dict(omit=f["omit_interval"],status=f["status"],model_AB=f.get("model_AB"),
                        heldout_ring=None if f["omit_interval"] is None or "rings" not in f else f["rings"][f["omit_interval"]])
                   for f in radial_audit["folds"]],originals_unchanged=True),allow_nan=False),flush=True)
        return 0 if radial_audit["status"]=="DIAGNOSTIC_NOT_ADOPTED" else 2
    label=f"14g6b-{a.joint_sky}" if a.joint_sky else "14g6a"
    if a.spatial_audit or a.omit_quadrant is not None:
        tag="BK5N_14G6C"
        label=f"14g6c-{a.joint_sky}-"+("full" if a.omit_quadrant is None else f"omit{a.omit_quadrant}")
    dest=root/f"bk5n-{label}-native-workflow-{stamp}.zip"
    manifest=export_reviewed_scene_diagnostic(dest,inp,out,expected_review_sha256=inp.review_sha256,
                                               expected_recipe_sha256=out["recipe_sha256"],spatial_audit=a.spatial_audit)
    with zipfile.ZipFile(dest) as z:
        summary=json.loads(z.read("result.json"))
    if a.spatial_audit:
        print(tag+"_SPATIAL_AUDIT",json.dumps(summary["spatial_audit"],allow_nan=False),flush=True)
    if comparison is not None:
        print(tag+"_COMPARISON",json.dumps(comparison,allow_nan=False),flush=True)
    print(tag+"_RESULT",json.dumps(dict(archive=str(dest),sha256=file_sha(dest),
                git_commit=head,originals_unchanged=True,stage_status=summary["stage_status"],
                product_status=manifest["status"],recipe_sha256=out["recipe_sha256"],
                science_adopted=False,covariance_calibrated=False),allow_nan=False),flush=True)
    return 0 if manifest["status"]=="DIAGNOSTIC_NOT_ADOPTED" else 2


if __name__=="__main__":
    raise SystemExit(main())
