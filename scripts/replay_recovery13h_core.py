"""RECOVERY-13h archive-only joint flux/geometry covariance replay.

Fixed archived score and GLS influences. No derivatives, fits, FITS or
new calibration. All parent-blocked cases remain in the census.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path

import numpy as np

from lsbpipe.photometry.uncertainty_budget import (
    conditional_group_offset_hypotheses,conditional_joint_aperture_parameter_covariance,
    conditional_joint_gls_covariance)
from replay_recovery13e_core import load
from replay_total10ab_native_core import file_sha
from replay_total10c_native_core import compare_tree

PARENT_SHA="7878856e08fdaddeefd08f93163acf31c3a4de96dde7d9e1a3eef7d19636f2e6"
ARCHIVE_SHA="461451e660500be82672e83cec5ad0f13262a38cc4ca22f2e769a7975f49f5bb"
NAMES=("white_plus_group_independent","white_plus_exp33p5_rho0","white_plus_exp33p5_rho0p7")


def records(receipt):
    out={}
    for position in receipt["positions"]:
        site=(position["brick"],*position["center_xy_pix"])
        for label,case in position.get("recovery13",{}).items():
            key=(*site,label)
            if key in out:
                raise ValueError("Duplicate recovery case")
            out[key]=case
    return out


def replay(parent,historical):
    if historical["parent_sha256"]!={**parent["parent_sha256"],"recovery13g":PARENT_SHA}:
        raise ValueError("RECOVERY-13h parent lineage mismatch")
    if not parent["recovery13g_self_test_pass"] or not historical["recovery13h_self_test_pass"]:
        raise ValueError("Missing historical self-test")
    p,h=records(parent),records(historical)
    if set(p)!=set(h) or len(p)!=27:
        raise ValueError("Recovery case census mismatch")
    counts=dict(planned=27,eligible=0,blocked_scene=0,blocked_fit_response=0,
                joint_matrices=0,gls_covariances=0,blocked_gls=0)
    stats=dict(float_values=0,discrete_values=0,max_abs=0.)
    # Compare each named field independently to avoid mixing units.
    maxima={}
    min_scaled_eig=float("inf")
    def check(a,b,label):
        q=dict(float_values=0,discrete_values=0,max_abs=0.)
        compare_tree(a,b,label,q)
        stats["float_values"]+=q["float_values"]
        stats["discrete_values"]+=q["discrete_values"]
        maxima[label]=max(maxima.get(label,0.),q["max_abs"])
    for key in sorted(p):
        a,b=p[key],h[key]
        if a["status"]!=b["status"]:
            raise ValueError("Recovery scene status mismatch")
        if a["status"]!="DIAGNOSTIC_NOT_ADOPTED":
            counts["blocked_scene"]+=1
            continue
        counts["eligible"]+=1
        prior=a["full_fit_response"]
        stress=a["coherent_stress"]
        hist=b["geometry_gls_response"]
        if stress["status"]!="CONDITIONAL_COHERENT_STRESS":
            if hist["status"]!="BLOCKED_PARENT_RESPONSE":
                raise ValueError("Blocked fit response changed")
            counts["blocked_fit_response"]+=1
            continue
        if hist["status"]!="CONDITIONAL_GEOMETRY_GLS_STRESS":
            raise ValueError("Unexpected historical joint response status")
        K=conditional_group_offset_hypotheses(stress["group_positions_arcsec"],stress["group_band"],
                    stress["noise_floor_nMgy_pix"],correlation_length_arcsec=33.536,cross_band_rho=.7)
        K=dict(zip(NAMES,K.values()))
        got=conditional_joint_aperture_parameter_covariance(
            prior["covariance"]["raw_white"],prior["raw_fit_white_cross"],
            prior["group_formal_variance"],prior["influence"],prior["effective_subtraction_jacobian"],
            stress["raw_group_operator"],parameter_indices=[10,11,12,13],coherent_hypotheses=K)
        check(got["net_group_operator"],stress["net_group_operator"],"net_group_operator")
        if set(got["cases"])!=set(hist["joint"]) or set(got["cases"])!=set(hist["fits"]):
            raise ValueError("Historical hypothesis census mismatch")
        for name,row in got["cases"].items():
            C,X,G=row["aperture_covariance"],row["flux_parameter_cross"],row["selected_parameter_covariance"]
            check(C,stress["covariance"][name],"aperture_covariance_nMgy2")
            check(X,hist["joint"][name]["flux_geometry_cross"],"flux_geometry_cross")
            check(G,hist["joint"][name]["geometry_covariance"],"geometry_covariance")
            check(G,np.asarray(stress["parameter_covariance"][name])[10:14,10:14],"geometry_parameter_block")
            joint=row["joint_covariance"]
            scale=np.sqrt(np.diag(joint))
            if np.any(scale<=0):
                raise ValueError("Unexpected zero joint variance")
            eig=float(np.linalg.eigvalsh(joint/scale[:,None]/scale[None,:]).min())
            if eig<=0:
                raise ValueError("Historical joint covariance must be positive definite")
            min_scaled_eig=min(min_scaled_eig,eig)
            counts["joint_matrices"]+=1
            for cut,f in hist["fits"][name].items():
                if f["status"]!="CONDITIONAL_GEOMETRY_GLS_COVARIANCE":
                    if f["status"]!="BLOCKED_PARENT_GLS":
                        raise ValueError("Unexpected historical GLS status")
                    counts["blocked_gls"]+=1
                    continue
                m=14 if float(cut)==60. else 16
                if float(cut) not in (60.,75.):
                    raise ValueError("Unexpected aperture cutoff")
                # Use verified archived joint operands for this isolated
                # propagation test; numerical derivative recomputation is
                # deliberately outside this archive-only experiment.
                hc=np.asarray(stress["covariance"][name])[:m,:m]
                hx=np.asarray(hist["joint"][name]["flux_geometry_cross"])[:m]
                hg=np.asarray(hist["joint"][name]["geometry_covariance"])
                out=conditional_joint_gls_covariance(f["flux_influence"],f["geometry_influence"],
                            hc,hx,hg,log_total_indices=[0,3])
                for label in ("fixed_geometry_covariance","geometry_term","flux_geometry_cross_term",
                              "parameter_covariance","total_mag_covariance","total_mag_sd","total_color_sd"):
                    check(out[label],f[label],label)
                score=stress["growth_fits"][name]["growth_fits"][cut]["truth_score"]
                inside=np.abs(np.r_[score["delta_mag"],score["delta_color_gr"]])<=np.r_[out["total_mag_sd"],out["total_color_sd"]]
                check(inside,f["inside_sigma"],"inside_sigma")
                counts["gls_covariances"]+=1
    expected=dict(planned=27,eligible=26,blocked_scene=1,blocked_fit_response=1,
                  joint_matrices=100,gls_covariances=195,blocked_gls=5)
    if counts!=expected:
        raise ValueError("Unexpected joint covariance census: "+str(counts))
    return dict(counts=counts,comparison_counts={k:v for k,v in stats.items() if k!="max_abs"},
                max_abs_by_field=maxima,minimum_scaled_joint_eigenvalue=min_scaled_eig,
                archived_influences_used=True,gls_fits_recomputed=0,science_adopted=False,
                covariance_calibrated=False,independent_validation=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parent",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    a=p.parse_args()
    result=replay(load(a.parent,PARENT_SHA),load(a.receipt,ARCHIVE_SHA))
    if file_sha(a.parent)!=PARENT_SHA or file_sha(a.receipt)!=ARCHIVE_SHA:
        raise RuntimeError("Archive changed during replay")
    print("RECOVERY13H_ARCHIVE_CORE_PARITY_PASS",json.dumps(result,allow_nan=False),flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
