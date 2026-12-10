"""Local-only adapter from the reviewed Scene/PSF-0 contracts to joint GLS."""
from __future__ import annotations

from dataclasses import dataclass
from pathlib import Path
import re

import numpy as np

from lsbpipe.photometry.contracts import NativeBandFrame, PSFDescription
from lsbpipe.photometry.sky_masks import evaluate_mask_draft, native_boolean_mask_sha256
from lsbpipe.photometry.native_annular_diagnostic import common_native_validity
from lsbpipe.scene import SceneState, MaskLayer, LayerKind
from lsbpipe.photometry.uncertainty_budget import STATUS


@dataclass(frozen=True)
class JointNativeInputs:
    project_id: str
    source_triplet: tuple
    anchor_icrs: tuple
    draft_sha256: str
    frames: tuple
    scenes: tuple
    psfs: tuple
    psf_identities: tuple
    evidence: tuple
    status: str = STATUS


def adapt_scene_band(dataset, draft, contamination, saved_psf, *,
                     project_id, source_triplet, anchor_icrs):
    """Construct immutable contracts from one exact native scene snapshot.

    No fresh mask policy, no restored hard pixels, no compact source
    subtraction. Ambiguous overlaps are represented by a sky-only veto.
    """
    from lsbpipe.surveys.dataset_integrity import KINDS
    b=dataset["band"]
    key=tuple(source_triplet)+(b,)
    anchor=tuple(anchor_icrs)
    hashes=dataset.get("original_fits_sha256_local")
    if (dataset.get("status")!="NATIVE_SCENE_CUTOUT_NOT_SCIENCE_ADOPTED"
            or dataset.get("project_id")!=project_id or draft.project_id!=project_id
            or tuple(dataset.get("source_quartet_key",()))!=key
            or tuple(dataset.get("loaded_target_icrs",()))!=anchor
            or dataset.get("original_fits_provenance_status")!="FULL_ORIGINAL_FITS_SHA256_VERIFIED_AT_SCENE_LOAD"
            or dataset.get("image_unit_evidence")!="FITS_IMAGE_BUNIT_NANOMAGGIES_CONFIRMED"
            or not isinstance(hashes,dict) or set(hashes)!=set(KINDS)
            or any(not isinstance(v,str) or not re.fullmatch("[0-9a-f]{64}",v) for v in hashes.values())):
        raise ValueError("Current native Scene with full original FITS hashes required")
    if (contamination.get("status")!="CATALOGUE_CONTAMINATION_MASK_NOT_ADOPTED"
            or contamination.get("project_id")!=project_id
            or contamination.get("band")!=b
            or tuple(contamination.get("source_quartet_key",()))!=key
            or contamination.get("dataset_source")!=dataset["source"]
            or contamination.get("draft_digest")!=draft.digest
            or tuple(contamination.get("anchor_icrs",()))!=anchor):
        raise ValueError("Stale or foreign prepared Scene masks")
    cat=contamination.get("catalog_sha256")
    if not isinstance(cat,str) or not re.fullmatch("[0-9a-f]{64}",cat):
        raise ValueError("Catalogue checksum required")
    if (saved_psf.get("project_id")!=project_id or tuple(saved_psf.get("dataset",()))!=key
            or saved_psf.get("review_band")!=b
            or saved_psf.get("status")!="EXPERIMENTAL_PSF_NOT_ADOPTED"
            or saved_psf.get("restored_from_disk") is not True
            or saved_psf.get("source_hashes")!=hashes):
        raise ValueError("Verified saved PSF-0 does not match original Scene FITS")
    result=saved_psf["result"]
    psf_catalog=(result.metrics.get("catalog_selection_qa") or {}).get("catalog_source_sha256")
    if psf_catalog is not None and psf_catalog!=cat:
        raise ValueError("PSF-0 and Scene catalogue hashes differ")
    data=dataset["data"]
    f=NativeBandFrame(data["image"],data["invvar"],data["nexp"],data["maskbits"],
        dataset["wcs"],release=key[0],region=key[1],brick=key[2],band=b,
        source_evidence={"project_id":project_id,"original_fits_sha256_local":hashes,
            "original_fits_hash_scope":"LOCAL_FULL_BYTES_AT_SCENE_LOAD",
            "scene_draft_sha256":draft.digest,"catalog_sha256":cat,
            "image_unit_evidence":dataset["image_unit_evidence"],
            "invvar_unit_evidence":dataset.get("invvar_unit_evidence")})
    grid=f.native_grid_fingerprint
    if f.shape!=tuple(dataset["pixel_shape"]) or grid!=dataset["grid_fingerprint"]:
        raise ValueError("Native grid fingerprint mismatch")
    hard=np.asarray(dataset["native_hard"])
    if hard.dtype.kind!="b" or not np.array_equal(hard,~f.valid):
        raise ValueError("Native hard validity mismatch")
    def mask(name):
        a=np.asarray(contamination[name])
        if a.dtype.kind!="b" or a.shape!=f.shape:
            raise ValueError("Invalid native mask: "+name)
        return a
    if not np.array_equal(mask("hard"),hard):
        raise ValueError("Prepared hard mask mismatch")
    preview=evaluate_mask_draft(draft,dataset["wcs"],f.shape,b,native_hard=hard,
                               automatic_contaminants=mask("auto_mask"))
    source=np.asarray(preview["effective_auto"])
    manual=np.asarray(preview["manual_exclude"])
    if (preview["draft_sha256"]!=draft.digest
            or native_boolean_mask_sha256(source)!=contamination.get("effective_source_mask_sha256")
            or native_boolean_mask_sha256(manual)!=contamination.get("manual_exclude_mask_sha256")
            or not np.array_equal(source|manual,mask("mask"))):
        raise ValueError("Prepared photometric mask checksum mismatch")
    veto=mask("unresolved_target_overlap_sky_veto_mask")
    if native_boolean_mask_sha256(veto)!=contamination.get("unresolved_target_overlap_sky_veto_sha256"):
        raise ValueError("Sky-only veto checksum mismatch")
    protected=mask("protected")
    layers=tuple(MaskLayer(name,kind,a,grid,b,source=origin)
        for name,kind,a,origin in (
            ("scene_catalogue",LayerKind.NEIGHBOR,source,cat),
            ("scene_manual",LayerKind.MANUAL_EXCLUDE,manual,draft.digest),
            ("scene_target_protection",LayerKind.TARGET_PROTECT,protected,draft.digest),
            ("scene_ambiguous_sky_veto",LayerKind.TARGET_PROTECT,veto,cat)))
    scene=SceneState(project_id,grid,b,f.shape,layers)
    p=PSFDescription("EMPIRICAL_KERNEL",result.kernel,{
        "psf0_lineage_id":result.lineage_id,"recipe_sha256":saved_psf["recipe_sha256"],
        "source_fits_sha256":hashes,"catalog_sha256":psf_catalog,
        "science_accepted":False,"finite_kernel_only":True})
    evidence={"band":b,"dataset_id":f.dataset_id,"native_input_sha256":f.native_input_sha256,
        "grid_id":grid,"original_fits_sha256_local":dict(hashes),"catalog_sha256":cat,
        "draft_sha256":draft.digest,"psf0_lineage_id":result.lineage_id,
        "psf0_recipe_sha256":saved_psf["recipe_sha256"],
        "source_mask_sha256":native_boolean_mask_sha256(source),
        "manual_mask_sha256":native_boolean_mask_sha256(manual),
        "target_protection_sha256":native_boolean_mask_sha256(protected),
        "sky_only_veto_sha256":native_boolean_mask_sha256(veto),
        "n_source_excluded":int(source.sum()),"n_manual_excluded":int(manual.sum()),
        "n_sky_only_veto":int(veto.sum()),"psf_science_accepted":False}
    return f,scene,p,evidence


def load_joint_native_inputs(project_root, dataset, draft, contamination, *,
                             bands, sga_prior=None, max_work_pixels=2_000_000):
    """Explicit worker: reuse current native snapshot, load requested other bands.

    This is local I/O. Additional bands use exactly the same scene cutout
    width and provisional mask policy. The original active Scene is not
    modified. Existing PSF restore verifies current original file bytes.
    """
    from lsbpipe.surveys.object_projects import read_object_project
    from lsbpipe.gui.scene_editor import load_scene_original_cutout
    from lsbpipe.photometry.scene_contaminants import prepare_scene_contamination
    from lsbpipe.photometry.psf_gui_backend import read_saved_psf0_bands
    root=Path(project_root)
    project=read_object_project(root)
    bands=tuple(bands)
    if (project.field is None or project.selected_dataset is None
            or project.data_root is None or project.project_id!=dataset.get("project_id")
            or len(bands)<2 or len(set(bands))!=len(bands) or dataset["band"] not in bands
            or any(b not in ("g","r","i","z") for b in bands)):
        raise ValueError("Select at least two native bands including the current prepared Scene")
    anchor=(project.field.ra_deg,project.field.dec_deg)
    triplet=tuple(project.selected_dataset[:3])
    if triplet[1]=="north" and "i" in bands:
        raise ValueError("North has no native i band")
    if (contamination.get("sga_prior_id")!=(sga_prior.sga_id if sga_prior else None)
            or contamination.get("sga_prior_sha256")!=(sga_prior.source_sha256 if sga_prior else None)
            or contamination.get("target_protection_radius_arcsec")!=project.target_radius_arcsec):
        raise ValueError("Current SGA/protection settings differ from prepared masks")
    if not isinstance(max_work_pixels,int) or max_work_pixels<1:
        raise ValueError("Invalid native work budget")
    width=float(dataset["display_width_arcmin"])
    restored=read_saved_psf0_bands(root)["restored"]
    frames=[];scenes=[];psfs=[];evidence=[]
    for b in bands:
        if b not in restored:
            raise ValueError(f"Band {b}: run and save a verified PSF-0 first")
        if b==dataset["band"]:
            ds,cm=dataset,contamination
        else:
            ds=load_scene_original_cutout(str(root),b,width)
            if np.prod(ds["pixel_shape"])>max_work_pixels:
                raise ValueError("Native cutout exceeds joint work budget")
            cm=prepare_scene_contamination(ds,project,draft,anchor,sga_prior=sga_prior,
                gaia_inner_preview=contamination["gaia_inner_preview_enabled"],
                red_extended_preview=contamination["red_extended_preview_enabled"],
                gaia_inner_skip_objids=contamination.get("gaia_inner_skipped_objids_for_qa",()))
        if np.prod(ds["pixel_shape"])>max_work_pixels:
            raise ValueError("Native cutout exceeds joint work budget")
        if (cm.get("catalog_sha256")!=contamination.get("catalog_sha256")
                or cm.get("source_mask_policy_id")!=contamination.get("source_mask_policy_id")):
            raise ValueError("Catalogue or mask policy changed across bands")
        f,s,p,e=adapt_scene_band(ds,draft,cm,restored[b],project_id=project.project_id,
                                source_triplet=triplet,anchor_icrs=anchor)
        frames.append(f);scenes.append(s);psfs.append(p);evidence.append(e)
    common=common_native_validity(frames,scenes)
    if not common.any():
        raise ValueError("No exact common native support")
    current=read_object_project(root)
    if (current.project_id!=project.project_id or current.data_root!=project.data_root
            or current.selected_dataset is None or tuple(current.selected_dataset[:3])!=triplet
            or current.field!=project.field or current.target_radius_arcsec!=project.target_radius_arcsec):
        raise ValueError("Project context changed during native input preparation")
    return JointNativeInputs(project.project_id,triplet,anchor,draft.digest,tuple(frames),
        tuple(scenes),tuple(psfs),tuple((f.native_input_sha256,f.native_grid_fingerprint)
                                      for f in frames),tuple(evidence))
