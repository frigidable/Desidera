"""CORE-05a: frozen artifact-only background and covariance feasibility.

No native pixel replay, no calibrated covariance, no sky or estimator selection.
Equal-site second moments include bias, residual sources and sky-estimation error.
"""
from __future__ import annotations

import argparse
import hashlib
import json
import platform
from datetime import datetime, timezone
from pathlib import Path
import subprocess
import zipfile

import numpy as np

INPUTS = {
    "weight": ("benchmark-bk5n-weight-audit-20261130T190531298838Z.zip", "weight-audit.json", "fe4e97e2cfc6569b6c4d734dd194c1545da01855caf1691ebfba4da11e532362"),
    "robust": ("benchmark-bk5n-robust-scale-20261130T205032520086Z.zip", "robust-scale.json", "3d833c22235a147a26792b66f7119fa29ac14da959e5b7f8ef679682c8470aa5"),
    "noise": ("benchmark-bk5n-noise-controls-20261130T191210800328Z.zip", "noise-controls.json", "cc9d976fe84f4ac90e2f6a22422a29de50fa8eec1c1a024a11a0ecae98c8fe76"),
}
BLOCK_FIELDS = ("tile_id", "counts", "block_blank_mean_nMgy_pix", "formal_mean_variance")


def site_key(s):
    return (s["brick"], *s["center_xy_pix"])


def second_moment(a):
    return a.T @ a / len(a)


def site_transfer(arrays):
    """Leave one entire site out, no pooling of sites in training weights."""
    arrays = [a for a in arrays if len(a)]
    if not arrays:
        return dict(n_sites=0, status="NO_SUPPORTED_ROWS")
    moments = [second_moment(a) for a in arrays]
    pooled = np.concatenate(arrays)
    result = dict(n_sites=len(arrays), second_moment=np.mean(moments, axis=0).tolist(),
                  pooled_rms=np.sqrt(np.mean(pooled**2, axis=0)).tolist(),
                  pooled_mean=pooled.mean(axis=0).tolist(),
                  site_median_rms=np.median([np.sqrt(np.diag(m)) for m in moments], axis=0).tolist())
    if pooled.shape[1] == 2 and len(pooled)>2 and np.all(pooled.std(axis=0)>0):
        result["pooled_centered_pearson"] = float(np.corrcoef(pooled.T)[0,1])
    if len(arrays) < 6:
        return dict(result, status="TOO_FEW_SITES_FOR_TRANSFER")
    folds = []
    for i, a in enumerate(arrays):
        c = np.mean([m for j,m in enumerate(moments) if j != i], axis=0)
        if np.linalg.eigvalsh(c).min() <= 0:
            return dict(result, status="NONPOSITIVE_TRAINING_MOMENT")
        diag = np.diag(c)
        f = dict(n_test=len(a), train_moment=c.tolist(),
                 formal_fraction_within_1p96=np.mean(abs(a)<=1.96, axis=0).tolist(),
                 scaled_fraction_within_1p96=np.mean(abs(a)/np.sqrt(diag)<=1.96, axis=0).tolist())
        if a.shape[1] == 2:
            q = np.einsum("ij,ji->i", a, np.linalg.solve(c, a.T))
            f.update(joint_fraction_within_nominal_95=float(np.mean(q<=5.991464547)),
                     diagonal_joint_fraction_within_nominal_95=float(np.mean(np.sum(a*a/diag,axis=1)<=5.991464547)))
        folds.append(f)
    result.update(status="RETROSPECTIVE_SITE_TRANSFER_ONLY", folds=folds)
    result["equal_site_coverage"] = {k:np.mean([f[k] for f in folds],axis=0).tolist()
                                    for k in folds[0] if "fraction_within" in k}
    return result


def summarize(w, r, n):
    for d in (w,r,n):
        if (d["science_adopted"] or d["covariance_calibrated"] or d["git_dirty"] or
                not d["originals_unchanged"] or d["target"]!=w["target"] or
                (d["release"],d["region"])!=(w["release"],w["region"])):
            raise ValueError("Unexpected source status or identity")
    for k,v in w["parent_sha256"].items():
        if r["parent_sha256"][k]!=v or (k in n["parent_sha256"] and n["parent_sha256"][k]!=v):
            raise ValueError("Parent mismatch")
    if any(d["parent_sha256"]["weight"]!=INPUTS["weight"][2] for d in (r,n)):
        raise ValueError("Weight parent mismatch")
    if [(site_key(s),s["status"]) for s in w["positions"]]!=[(site_key(s),s["status"]) for s in r["positions"]]:
        raise ValueError("Site inventory mismatch")
    sites=[s for s in w["positions"] if s["status"]=="EVALUATED_NOT_ADOPTED"]
    rs={site_key(s):s for s in r["positions"]}
    ns={site_key(s):s for s in n["sites"]}
    if len(sites)!=9 or len(ns)!=9 or set(ns)!={site_key(s) for s in sites}:
        raise ValueError("Unexpected measured site inventory")
    controls=[]
    for scenario in ("gr:3","z:3","gr:6","z:6"):
        for rad in n["radii_arcsec"]:
            for criterion in ("eligible_80","fully_safe"):
                per_site=[]; arrays=[]
                for s in sites:
                    sc=ns[site_key(s)]["scenarios"][scenario]
                    bands=sc["bands"]
                    rows=[a for a in sc["scales"][str(int(rad))] if a[criterion]]
                    vals=[]
                    for a in rows:
                        if not all(a["flux"][b]["local_corrected_nMgy"] is not None for b in bands):
                            continue
                        var=np.array([a["flux"][b]["formal_variance_nMgy2"] for b in bands])
                        if np.any(var<=0) or not np.isfinite(var).all():
                            raise ValueError("Invalid aperture variance")
                        z=np.array([a["flux"][b]["local_corrected_nMgy"] for b in bands])/np.sqrt(var)
                        if not np.isfinite(z).all():
                            raise ValueError("Invalid aperture variance or residual")
                        vals.append(z)
                    a=np.asarray(vals).reshape(-1,len(bands)); arrays.append(a)
                    per_site.append(dict(site=site_key(s),n_eligible=len(rows),n_corrected=len(a)))
                transfer=site_transfer(arrays)
                if "folds" in transfer:
                    for fold,site in zip(transfer["folds"],[s for s in per_site if s["n_corrected"]]):
                        fold["test_site"]=site["site"]
                controls.append(dict(scenario=scenario,radius_arcsec=rad,criterion=criterion,
                                     sites=per_site,transfer=transfer))
    partitions=[]
    for s in sites:
        ref=s["cases"]["reference"]["estimators"]["P5.3"]
        for d in (s,rs[site_key(s)]):
            for case in d["cases"].values():
                e=case["estimators"]["P5.3"]
                if any(e[k]!=ref[k] for k in BLOCK_FIELDS):
                    raise ValueError("Repeated background block measurements differ")
        sky=np.array([ns[site_key(s)]["scenarios"]["gr:3"]["sky"][b]["offset"] for b in ("g","r")])
        count=np.asarray(ref["counts"],dtype=float)
        means=np.asarray(ref["block_blank_mean_nMgy_pix"])
        var=np.asarray(ref["formal_mean_variance"])
        ids=np.asarray(ref["tile_id"])
        flag=ids[:,2]==1
        if (count.sum()!=s["observed_pixels"] or count[flag].sum()!=s["partition_pixels"] or
                len(np.unique(ids,axis=0))!=len(ids) or not np.isin(ids[:,2],[0,1]).all() or
                np.any(count<=0) or np.any(var<=0) or not all(np.isfinite(v).all() for v in (sky,count,means,var))):
            raise ValueError("Invalid frozen block support")
        regions={}
        for label,use in (("all",np.ones(len(count),bool)),("catalog_union",flag),("complement",~flag)):
            c=count[use]
            regions[label]=dict(n_pixels=int(c.sum()),raw_nMgy=(c@means[use]).tolist(),
                                corrected_nMgy=(c@(means[use]-sky)).tolist(),
                                formal_diagonal_variance_nMgy2=((c*c)@var[use]).tolist())
        for k in ("raw_nMgy","corrected_nMgy","formal_diagonal_variance_nMgy2"):
            np.testing.assert_allclose(regions["all"][k],np.array(regions["catalog_union"][k])+regions["complement"][k],rtol=1e-10,atol=1e-10)
        partitions.append(dict(site=site_key(s),external_sky_offset=sky.tolist(),regions=regions))
    return dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,covariance_calibrated=False,
                depth_calibrated=False,independent_validation=False,band_order=["g","r"],
                scope="Retrospective fixed nine sites. Second moments about zero, not pure noise covariance. Distinct radii and masks correlated. P5.3 target-like sums use external T10a gr:3 sky, not a replay of injected sky; catalogue strata not proven source membership. No extrapolation or mask restoration.",
                parent_sha256={k:v[2] for k,v in INPUTS.items()},controls=controls,target_like_partitions=partitions)


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    a=p.parse_args(); root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    head=git("rev-parse","HEAD")
    if git("status","--porcelain"):
        raise ValueError("Require clean checkout")
    docs={}
    for k,(name,member,digest) in INPUTS.items():
        path=root/name
        if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
            raise ValueError("Frozen archive differs: "+k)
        with zipfile.ZipFile(path) as z:
            if z.testzip() is not None:
                raise ValueError("Corrupt archive: "+k)
            docs[k]=json.loads(z.read(member))
    result=summarize(docs["weight"],docs["robust"],docs["noise"])
    if git("rev-parse","HEAD")!=head or git("status","--porcelain"):
        raise ValueError("Checkout changed")
    result.update(git_commit=head,originals_read_only=True,
                  versions=dict(python=platform.python_version(),numpy=np.__version__))
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"core-05a-noise-transfer-{stamp}.zip"
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("noise-transfer.json",json.dumps(result,indent=2,allow_nan=False))
    print("Report:",dest,flush=True)


if __name__=="__main__":
    main()
