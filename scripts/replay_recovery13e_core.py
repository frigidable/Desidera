"""Archive-only replay of RECOVERY-13e leave-site-out error moments.

The immutable RECOVERY-13d error decomposition is an input. No FITS,
new recovery measurements, GLS refits, independent validation or adoption.
"""
from __future__ import annotations

import argparse
import json
from pathlib import Path
import zipfile

import numpy as np

from lsbpipe.photometry.uncertainty_budget import leave_site_out_error_moments
from replay_total10ab_native_core import file_sha
from replay_total10c_native_core import compare_tree

PARENT_SHA="57f1ae473199a46e56e695715e6448f34419d41bfc9f893289b0f4fc858cf6ac"
ARCHIVE_SHA="8805aee2b7626d6679e242fa2b884097f4659d67ee6e1f74a5639be71e09cbec"


def load(path,digest):
    if file_sha(path)!=digest:
        raise ValueError("Unexpected immutable recovery archive: "+str(path))
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None:
            raise ValueError("Recovery archive CRC failure")
        out=json.loads(z.read("robust-scale.json"))
    if (out["git_dirty"] or not out["originals_unchanged"]
            or out["science_adopted"] or out["covariance_calibrated"]
            or out["independent_validation"]):
        raise ValueError("Inadmissible diagnostic receipt")
    return out


def replay(parent,historical):
    expected={**parent["parent_sha256"],"recovery13d":PARENT_SHA}
    if (historical["parent_sha256"]!=expected
            or not parent["recovery13d_self_test_pass"]
            or not historical["recovery13e_self_test_pass"]
            or parent["recovery13d_candidate_count"]!=52
            or historical["recovery13e_attempts"]!=104):
        raise ValueError("Recovery parent lineage or census mismatch")
    sites={}
    for position in parent["positions"]:
        site=(position["brick"],*position["center_xy_pix"])
        if site in sites:
            raise ValueError("Duplicate position")
        sites[site]=position
    errors={}
    n_attempts=0
    for site,v in sites.items():
        for case in v.get("recovery13",{}).values():
            n_attempts+=1
            if case["status"]=="DIAGNOSTIC_NOT_ADOPTED":
                err=case["restoration_scores"]["model"]["error_decomposition"]["error_nMgy"]
                errors.setdefault(site,[]).append(err)
    if len(errors)!=9 or sum(map(len,errors.values()))!=26 or n_attempts!=27:
        raise ValueError("Unexpected empirical error census")
    frozen=historical["recovery13e_training"]
    if len(frozen)!=9:
        raise ValueError("Unexpected historical fold census")
    stats=dict(float_values=0,discrete_values=0,max_abs=0.)
    min_eigenvalue=float("inf")
    matrices=0
    for site,ref in zip(sorted(errors),frozen):
        got=leave_site_out_error_moments(errors,site,band_order=("g","r"),
                                        n_rings=8,shrinkages=(.5,1.))
        if got["held_site"]!=list(site) or len(got["training"])!=8:
            raise ValueError("Invalid held-site fold")
        compare_tree({k:got[k] for k in ("held_site","training","raw_ring_second_moment","candidates")},
                     ref,"fold/"+str(site),stats)
        # Replacing every held morphology with an unreadable sentinel
        # independently confirms that it cannot affect this fold.
        class Withheld:
            def __array__(self,*args,**kwargs):
                raise AssertionError("Held data accessed")
        altered={**errors,site:Withheld()}
        alt=leave_site_out_error_moments(altered,site,band_order=("g","r"),
                                        n_rings=8,shrinkages=(.5,1.))
        np.testing.assert_array_equal(got["raw_ring_second_moment"],alt["raw_ring_second_moment"])
        for v in got["candidates"].values():
            C=v["cumulative_second_moment"]
            eig=float(np.linalg.eigvalsh(C).min())
            if eig<=0:
                raise ValueError("Non-positive-definite cumulative moment")
            min_eigenvalue=min(min_eigenvalue,eig)
            matrices+=1
    return dict(folds=9,planned_cases=27,eligible_cases=26,blocked_cases=1,
                cumulative_matrices=matrices,minimum_eigenvalue_nMgy2=min_eigenvalue,
                historical_comparison=stats,held_site_values_unread=True,
                gls_fits_recomputed=0,science_adopted=False,
                covariance_calibrated=False,independent_validation=False)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--parent",type=Path,required=True)
    p.add_argument("--receipt",type=Path,required=True)
    a=p.parse_args()
    parent=load(a.parent,PARENT_SHA)
    historical=load(a.receipt,ARCHIVE_SHA)
    result=replay(parent,historical)
    if file_sha(a.parent)!=PARENT_SHA or file_sha(a.receipt)!=ARCHIVE_SHA:
        raise RuntimeError("Archive changed during replay")
    print("RECOVERY13E_ARCHIVE_CORE_PARITY_PASS",
          json.dumps(result,allow_nan=False),flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
