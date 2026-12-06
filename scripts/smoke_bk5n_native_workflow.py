"""PIPELINE-14g.6a: one native BK5N integrated diagnostic, no downloads.

Use frozen P4 reference geometry, significant-Gaia mask, catalogue strata,
point-source position, finite core kernels, constant sky and coherent fit
scales. This is a new reviewed-workflow recipe, not a frozen numerical replay.
The historical g/r/z common mask is retained and the current ownership and
hard validity gates can only remove additional pixels. No auto adoption.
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
from lsbpipe.photometry.native_workflow import ReviewedJointSceneInputs, run_reviewed_fixed_scene
from lsbpipe.photometry.radial_models import EllipseNode
from lsbpipe.photometry.annular_export import export_reviewed_scene_diagnostic
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.scene import SceneState, MaskLayer, LayerKind
from replay_total10ab_native_core import DRIVER_BLOB, PARENTS, file_sha, resolve_parents

PARENT_NAMES=("download-report","scene-report","aperture-report","moffat-report",
              "geometry-report","target-report","injection-report","central-report")


def main():
    import benchmark_bk5n_joint_scene as d
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--preflight-only",action="store_true")
    a=p.parse_args()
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
    print("BK5N_14G6A_PREFLIGHT_PASS",json.dumps(dict(head=head,review_sha256=inp.review_sha256,
            historical_pixels=int(historical.sum()),reviewed_pixels=int(inp.common_support.sum()),
            additional_excluded=int((historical&~inp.common_support).sum()),crop_shape=list(common.shape),
            parents={k:str(v) for k,v in parents.items()},geometry=node.tolist(),
            sky=sky.tolist(),start=start.tolist(),aperture_edges=edges)),flush=True)
    if a.preflight_only:return 0
    out=run_reviewed_fixed_scene(inp,**recipe)
    verify_originals()
    for k,path in parents.items():
        if file_sha(path)!=digests[k]:raise ValueError("Parent changed: "+k)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise ValueError("Checkout changed")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"bk5n-14g6a-native-workflow-{stamp}.zip"
    manifest=export_reviewed_scene_diagnostic(dest,inp,out,expected_review_sha256=inp.review_sha256,
                                               expected_recipe_sha256=out["recipe_sha256"])
    with zipfile.ZipFile(dest) as z:
        summary=json.loads(z.read("result.json"))
    print("BK5N_14G6A_RESULT",json.dumps(dict(archive=str(dest),sha256=file_sha(dest),
                git_commit=head,originals_unchanged=True,stage_status=summary["stage_status"],
                product_status=manifest["status"],recipe_sha256=out["recipe_sha256"],
                science_adopted=False,covariance_calibrated=False),allow_nan=False),flush=True)
    return 0 if manifest["status"]=="DIAGNOSTIC_NOT_ADOPTED" else 2


if __name__=="__main__":
    raise SystemExit(main())
