"""T04a: unchanged native P16C/D, P17, P18 and P20 feasibility on BK5N.
Anchor radius to frozen P1.1 Moffat finite core; no science adoption.
"""
from __future__ import annotations
import argparse, io, hashlib, json, subprocess, zipfile, platform
from datetime import datetime, timezone
from pathlib import Path
from types import SimpleNamespace
import numpy as np
import scipy, astropy, photutils
from benchmark_bk5n_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, TARGET_GUARD, DOWNLOAD_SHA, sha, clean
from benchmark_bk5n_psf_factorial import read, BASE_SHA, MOFFAT_SHA, NOISE_SHA
from benchmark_bk5n_psf_joint_radius import FACTOR_SHA
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.psf_empirical import _target_exclusion
from lsbpipe.photometry.psf_core_wings_validation import measure_finite_native_psf_core
from lsbpipe.photometry.psf_wing_profile import (
    audit_disjoint_bright_gaia_wing_probes,
    audit_fixed_bright_gaia_neighbor_sky_stress,
    audit_extended_bright_gaia_mask_experiment,
    audit_catalog_shape_neighbor_and_sky_sensitivity)
from lsbpipe.photometry.psf_brick_wings import (audit_brick_joint_wings_sky_spatial,
    audit_finite_core_wing_bridge)

JOINT_SHA="4ebb21eca6476fab265088c995062e4b3b45d071f89d8fa5a44628fa1f5d3c4b"
JOINT_COMMIT="6eec4c4bcd13ec83ab1245a98d30b69c86c5b4d4"
FROZEN_MODULES={
    "psf_wing_profile.py":"3a65d4f48a4145861bc8fe80d313a39a901e6a41",
    "psf_brick_wings.py":"58a908a4a4e4434ee445fd7a3c3ab913d28bd0e4",
    "psf_core_wings_validation.py":"6273a05febd9a27c4dddf4177165d0f32939201b",
    "psf_tractor_gaia.py":"8556b7540c701d8575c1ae1e46d933f934b71714",
    "psf_empirical.py":"7e0d16753b709819315a3cacdc584e1811d02d76",
}

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","baseline-report","moffat-report","noise-report","factorial-report","joint-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--frozen-wings-report",type=Path,
                   help="CORE-03a: exact T04a census replay, partial P18 diagnostic only")
    p.add_argument("--partial-p18-report",type=Path,
                   help="CORE-03b: frozen CORE-03a P18 and partial P20 diagnostics")
    p.add_argument("--partial-p20-report",type=Path,
                   help="CORE-03c: frozen CORE-03b and finite bright-star bridge")
    a=p.parse_args();root=a.directory.resolve(strict=True)
    hashes={k:sha(getattr(a,k+"_report")) for k in ("download","baseline","moffat","noise","factorial","joint")}
    if hashes!={"download":DOWNLOAD_SHA,"baseline":BASE_SHA,"moffat":MOFFAT_SHA,"noise":NOISE_SHA,"factorial":FACTOR_SHA,"joint":JOINT_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    frozen=None
    if a.frozen_wings_report is not None:
        if sha(a.frozen_wings_report)!="f01d7a4f1b00caf5661a4fe440f206e0083748e0c0990fb7f91625a6e4243036":
            raise ValueError("Frozen T04a report differs")
        frozen=read(a.frozen_wings_report,"psf-wings.json")
        if (frozen["parent_sha256"]!=hashes or
                frozen["git_commit"]!="8c9d1381755510d10b105a7847c78d825a83bc28" or
                frozen["git_dirty"] or not frozen["originals_unchanged"] or
                any(frozen[k] is not False for k in ("science_adopted","wings_validated",
                    "spatial_transfer_validated","noise_covariance_calibrated"))):
            raise ValueError("Unexpected frozen T04a lineage")
    partial=None
    if a.partial_p18_report is not None:
        if frozen is None:
            raise ValueError("CORE-03b also requires original frozen T04a")
        if sha(a.partial_p18_report)!="511578d7b89ea4b20dc8bb5f799e067212bdd96a1fde47f9aafd36dbca614a55":
            raise ValueError("Frozen CORE-03a report differs")
        partial=read(a.partial_p18_report,"psf-wings.json")
        if (partial["git_commit"]!="c0a035d51021ab92fab7dd648528a9f623f27a67" or
                partial["parent_sha256"]!=hashes or
                partial["frozen_t04a_sha256"]!=sha(a.frozen_wings_report) or
                partial["git_dirty"] or not partial["originals_unchanged"] or
                any(partial[k] is not False for k in ("science_adopted","wings_validated",
                    "spatial_transfer_validated","noise_covariance_calibrated"))):
            raise ValueError("Unexpected CORE-03a lineage")
    bridge=None
    if a.partial_p20_report is not None:
        if partial is None:
            raise ValueError("CORE-03c requires frozen CORE-03a and T04a")
        if sha(a.partial_p20_report)!="35beebd83b5875e058c1de2be899f1f5dcd810b8225964fb07911abe4c510b03":
            raise ValueError("Frozen CORE-03b report differs")
        bridge=read(a.partial_p20_report,"psf-wings.json")
        if (bridge["git_commit"]!="73928b09d9881f8b403a4fef94ff29113bda518c" or
                bridge["parent_sha256"]!=hashes or
                bridge["frozen_core03a_sha256"]!=sha(a.partial_p18_report) or
                bridge["frozen_t04a_sha256"]!=sha(a.frozen_wings_report) or
                bridge["git_dirty"] or not bridge["originals_unchanged"] or
                any(bridge[k] is not False for k in ("science_adopted","wings_validated",
                    "spatial_transfer_validated","noise_covariance_calibrated"))):
            raise ValueError("Unexpected CORE-03b lineage")
    joint=read(a.joint_report,"psf-joint-radius.json")
    base=read(a.baseline_report,"psf0-report.json")
    moff=read(a.moffat_report,"psf0-report.json")
    if (joint["parent_sha256"]!={k:v for k,v in hashes.items() if k!="joint"}
        or joint["git_commit"]!=JOINT_COMMIT or tuple(joint["target"])!=TARGET or joint["brick"]!=BRICK
        or (joint["release"],joint["region"])!=(RELEASE,REGION) or joint["git_dirty"]
        or joint["science_adopted"] or not joint["originals_unchanged"]
        or not joint["synthetic_nuisance_self_test_pass"]):
        raise ValueError("Unexpected joint lineage")
    versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,astropy=astropy.__version__,photutils=photutils.__version__)
    if versions!=joint["versions"]: raise ValueError("Frozen dependency versions differ")
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    for path,blob in FROZEN_MODULES.items():
        if git("rev-parse","HEAD:src/lsbpipe/photometry/"+path)!=blob:
            raise ValueError("Frozen implementation changed: "+path)
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Original differs: "+rel)
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,core_only=True,
        wings_validated=False,spatial_transfer_validated=False,noise_covariance_calibrated=False,
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,git_commit=git("rev-parse","HEAD"),
        git_dirty=False,parent_sha256=hashes,versions=versions,source_blobs=FROZEN_MODULES,
        anchor_policy="Frozen P1.1 Moffat 31px finite-core measured FWHM, not a physical wing normalization or new T03b selected model. Full original P1 cohort excluded from bright probe selection, including T03b blocked stars.",
        wing_policy="Unchanged P16C 16 prospective, P16D same IDs, P17 first 48, P18 shape-aware masks, P20 joint profile/sky nuisance, blank controls and quadrant predictions. Preserve all incomplete cohort/support statuses. No refills, altered gates or adopted PSF.",
        bands={})
    if frozen is not None:
        out["frozen_t04a_sha256"]=sha(a.frozen_wings_report)
        out["wing_policy"]="CORE-03a: exact archived P16C/D/P17 census, partial P18 diagnostic; original 48-star P20 gate unchanged. No refills or adoption."
    if partial is not None:
        out["frozen_core03a_sha256"]=sha(a.partial_p18_report)
        out["wing_policy"]="CORE-03b: exact archived P16C/D/P17/P18 census; partial P20 conditional fit, blank controls, fixed width sensitivity and retrospective holdouts. No full gate or science adoption."
    if bridge is not None:
        out["frozen_core03b_sha256"]=sha(a.partial_p20_report)
        out["wing_policy"]="CORE-03c: exact frozen P16-P20; finite signed bright-star bridge on original P18 mask and sky. No total normalization, extrapolation or adoption."
    for b in BANDS:
        old=base["bands"][b].get("report",base["bands"][b].get("diagnostics"))
        ref=moff["bands"][b]["report"]
        inventory=[s["star"] for s in joint["bands"][b]["stars"]]
        if inventory!=old["training"]+old["holdout"] or [s["gaia_source_id"] for s in inventory]!=[s["gaia_source_id"] for s in ref["training"]+ref["holdout"]]:
            raise ValueError("Frozen stellar inventory differs")
        stars=[SimpleNamespace(**s) for s in inventory]
        with zipfile.ZipFile(a.moffat_report) as z: raw=z.read(b+"-kernel.npy")
        if hashlib.sha256(raw).hexdigest()!=moff["bands"][b]["kernel_sha256"]:
            raise ValueError("Frozen Moffat kernel differs")
        k=np.load(io.BytesIO(raw),allow_pickle=False)
        geom=measure_finite_native_psf_core(k,guessed_fwhm_pix=joint["bands"][b]["fwhm_prior_pix"])
        if geom["status"]!="FINITE_NATIVE_CORE_GEOMETRY_MEASURED": raise ValueError("Frozen core not measurable")
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b,hash_inputs=True,require_explicit_bunit=True)
        if dict(frame.source_evidence["local_hashes"])!=ref["source_hashes"]: raise ValueError("Quartet differs")
        matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=BRICK,frame=frame,include_nonprimary=True)
        rel=Path(matcher.source_path).relative_to(root).as_posix()
        if matcher.source_sha256!=entries[rel]["sha256"]: raise ValueError("Catalog differs")
        protected=_target_exclusion(frame,TARGET,TARGET_GUARD)
        q=out["bands"][b]=dict(core_geometry=geom,n_excluded_original_stars=len(stars),catalog_sha256=matcher.source_sha256)
        if frozen is None:
            print(b,"P16C",flush=True)
            q["p16c"]=audit_disjoint_bright_gaia_wing_probes(frame,stars,matcher,geom,protected_mask=protected)
            print(b,"P16D",flush=True)
            q["p16d"]=audit_fixed_bright_gaia_neighbor_sky_stress(frame,matcher,q["p16c"],geom,protected_mask=protected)
            print(b,"P17",flush=True)
            q["p17"]=audit_extended_bright_gaia_mask_experiment(frame,stars,matcher,geom,q["p16c"],protected_mask=protected)
        else:
            prior=frozen["bands"][b]
            if (prior["catalog_sha256"]!=matcher.source_sha256 or
                    prior["n_excluded_original_stars"]!=len(stars) or
                    prior["core_geometry"]!=geom):
                raise ValueError("Frozen T04a anchor or catalog differs")
            for tag in ("p16c","p16d","p17"):
                q[tag]=prior[tag]
            if len(q["p17"]["per_star"])!={"g":37,"r":45,"z":43}[b]:
                raise ValueError("Frozen P17 census differs")
            print(b,"P16C/D/P17 archived",flush=True)
        if partial is None:
            print(b,"P18",flush=True)
            q["p18"]=audit_catalog_shape_neighbor_and_sky_sensitivity(
                frame,matcher,geom,q["p17"],protected_mask=protected,
                allow_incomplete_catalog_census=frozen is not None)
        else:
            pband=partial["bands"][b]
            if any(pband[k]!=q[k] for k in ("core_geometry","catalog_sha256",
                    "n_excluded_original_stars","p16c","p16d","p17")):
                raise ValueError("CORE-03a frozen band mismatch")
            q["p18"]=pband["p18"]
            print(b,"P18 archived",flush=True)
        if frozen is not None:
            if (q["p18"]["status"]!="INCOMPLETE_P17_CENSUS_MORPHOLOGY_SKY_DIAGNOSTIC_ONLY" or
                    [s["gaia_source_id"] for s in q["p18"]["per_star"]]!=
                    [s["gaia_source_id"] for s in q["p17"]["per_star"]]):
                raise ValueError("Incomplete P18 census replay failed")
        if bridge is None:
            print(b,"P20",flush=True)
            q["p20"]=audit_brick_joint_wings_sky_spatial(frame,matcher,geom,
                q["p17"],q["p18"],protected_mask=protected,
                allow_incomplete_catalog_census=partial is not None)
        else:
            bb=bridge["bands"][b]
            if any(bb[k]!=q[k] for k in ("core_geometry","catalog_sha256",
                    "n_excluded_original_stars","p16c","p16d","p17","p18")):
                raise ValueError("CORE-03b frozen band mismatch")
            q["p20"]=bb["p20"]
            print(b,"P20 archived; finite bridge",flush=True)
            q["core_wing_bridge"]=audit_finite_core_wing_bridge(frame,matcher,geom,
                q["p17"],q["p18"],protected_mask=protected)
            if q["core_wing_bridge"]["science_adopted"] is not False:
                raise ValueError("Bridge science status changed")
        if partial is not None and q["p20"]["status"]!="PARTIAL_CENSUS_WING_SKY_AND_SPATIAL_FEASIBILITY_ONLY":
            raise ValueError("Partial P20 contract failed: "+q["p20"]["status"])
        for tag in ("p16c","p16d","p17","p18","p20"):
            print(b,tag,q[tag]["status"],flush=True)
            if q[tag].get("science_adopted") is not False:
                raise RuntimeError("Unexpected science status")
        del frame,matcher,protected
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix=("core-03c-finite-bridge" if bridge is not None else
            "core-03b-partial-p20" if partial is not None else
            "core-03a-partial-p18" if frozen is not None else "benchmark-bk5n-psf-wings")
    dest=root/f"{prefix}-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("psf-wings.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
