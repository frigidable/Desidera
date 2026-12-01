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


PRIOR_SHA = "9e7f7450b51bc23d8fd1aab248d62cf515984ca986f3a992bc80bf46de14d32a"
PARTITIONS = ("P5.3", "random_1701", "random_1702")


def matched_contrasts(estimators):
    """Same tile and stratum counts; no missing-stratum imputation."""
    base = estimators["P5.2"]
    ids = np.asarray(base["tile_id"], dtype=int)
    counts = np.asarray(base["counts"], dtype=int)
    means = np.asarray(base["block_blank_mean_nMgy_pix"], dtype=float)
    formal = np.asarray(base["formal_mean_variance"], dtype=float)
    if ids.shape != (len(counts),2) or len(set(map(tuple,ids))) != len(ids):
        raise ValueError("Invalid unsplit tile IDs")
    result = {}
    frozen_counts = None
    for name in PARTITIONS:
        e = estimators[name]
        key = np.asarray(e["tile_id"], dtype=int)
        n = np.asarray(e["counts"], dtype=int)
        m = np.asarray(e["block_blank_mean_nMgy_pix"], dtype=float)
        v = np.asarray(e["formal_mean_variance"], dtype=float)
        if (key.shape != (len(n),3) or m.shape != (len(n),2) or v.shape != m.shape or
                len(set(map(tuple,key))) != len(key) or not np.isin(key[:,2],[0,1]).all() or
                np.any(n<=0) or np.any(v<=0) or not np.isfinite(m).all() or not np.isfinite(v).all()):
            raise ValueError("Invalid split blocks")
        lookup = {tuple(k):i for i,k in enumerate(key)}
        cdict = {k:int(n[i]) for k,i in lookup.items()}
        if frozen_counts is None:
            frozen_counts = cdict
        elif cdict != frozen_counts:
            raise ValueError("Random stratum counts differ")
        if set(map(tuple,key[:,:2])) != set(map(tuple,ids)):
            raise ValueError("Tile inventory differs")
        rows = []
        for j,t in enumerate(ids):
            a,b = lookup.get((*t,0)),lookup.get((*t,1))
            ii = [i for i in (a,b) if i is not None]
            if sum(n[ii]) != counts[j]:
                raise ValueError("Tile pixel census differs")
            np.testing.assert_allclose(n[ii]@m[ii],counts[j]*means[j],rtol=1e-10,atol=1e-10)
            np.testing.assert_allclose((n[ii]**2)@v[ii],counts[j]**2*formal[j],rtol=1e-10,atol=1e-12)
            row = dict(tile_id=t.tolist(),n_complement=int(n[a]) if a is not None else 0,
                       n_partition=int(n[b]) if b is not None else 0,contrast_nMgy_pix=None,
                       conditional_excess_nMgy=None)
            if a is not None and b is not None:
                delta = m[b]-m[a]
                row.update(contrast_nMgy_pix=delta.tolist(),conditional_excess_nMgy=(n[b]*delta).tolist())
            rows.append(row)
        valid = [x for x in rows if x["contrast_nMgy_pix"] is not None]
        d = np.asarray([x["contrast_nMgy_pix"] for x in valid])
        result[name] = dict(n_tiles=len(rows),n_paired_tiles=len(valid),
                            n_unpaired_tiles=len(rows)-len(valid),
                            n_partition_pixels_in_paired_tiles=sum(x["n_partition"] for x in valid),
                            median_contrast_nMgy_pix=np.median(d,axis=0).tolist() if len(d) else None,
                            positive_fraction=np.mean(d>0,axis=0).tolist() if len(d) else None,
                            conditional_excess_nMgy=np.sum([x["conditional_excess_nMgy"] for x in valid],axis=0).tolist() if len(d) else None,
                            tiles=rows)
    return result


def contamination_diagnostic(weight):
    sites = []
    for s in weight["positions"]:
        if s["status"] != "EVALUATED_NOT_ADOPTED":
            continue
        estimators = s["cases"]["reference"]["estimators"]
        for case in s["cases"].values():
            for k in ("P5.2",*PARTITIONS):
                if any(case["estimators"][k][f] != estimators[k][f] for f in BLOCK_FIELDS):
                    raise ValueError("Repeated truth background differs")
        sites.append(dict(site=site_key(s),partitions=matched_contrasts(estimators)))
    if len(sites)!=9:
        raise ValueError("Unexpected site count")
    summary = {}
    for k in PARTITIONS:
        a = [s["partitions"][k] for s in sites]
        summary[k] = dict(n_paired_tiles=sum(x["n_paired_tiles"] for x in a),
                          n_unpaired_tiles=sum(x["n_unpaired_tiles"] for x in a),
                          n_sites=len(a),
                          median_site_contrast_nMgy_pix=np.median([x["median_contrast_nMgy_pix"] for x in a],axis=0).tolist(),
                          median_site_conditional_excess_nMgy=np.median([x["conditional_excess_nMgy"] for x in a],axis=0).tolist(),
                          median_site_positive_fraction=np.median([x["positive_fraction"] for x in a],axis=0).tolist())
    return dict(status="CATALOG_ASSOCIATED_CONTRAST_DIAGNOSTIC_ONLY",science_adopted=False,
                covariance_calibrated=False,scope="Fixed nine sites, two archived same-tile count-matched random partitions. Uniform additive sky cancels in paired differences; gradients, source wings, mask topology and IVAR may differ. Conditional excess relative to complement is not a source flux estimate, subtraction prescription, confidence interval or noise covariance. No imputation of single-stratum tiles, no independence or p-value claim.",
                summary=summary,sites=sites)


def verify_replay(expected, actual):
    if isinstance(expected,dict):
        if not isinstance(actual,dict) or expected.keys()!=actual.keys():
            raise ValueError("Replay keys differ")
        for k in expected:
            verify_replay(expected[k],actual[k])
    elif isinstance(expected,(list,tuple)):
        if not isinstance(actual,(list,tuple)) or len(expected)!=len(actual):
            raise ValueError("Replay sequence differs")
        for a,b in zip(expected,actual):
            verify_replay(a,b)
    elif isinstance(expected,float):
        if not isinstance(actual,(float,int)) or not np.isclose(expected,actual,rtol=1e-10,atol=1e-12):
            raise ValueError("Replay number differs")
    elif expected!=actual:
        raise ValueError("Replay value differs")


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--previous-report",type=Path,help="CORE-05b frozen CORE-05a replay")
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
    if a.previous_report is not None:
        if hashlib.sha256(a.previous_report.read_bytes()).hexdigest()!=PRIOR_SHA:
            raise ValueError("Frozen CORE-05a differs")
        with zipfile.ZipFile(a.previous_report) as z:
            if z.testzip() is not None:
                raise ValueError("Corrupt CORE-05a")
            prior=json.loads(z.read("noise-transfer.json"))
        if prior["git_commit"]!="9e73b0188c70b5d1c6bbbccc2f9ac223e6a16e91" or not prior["originals_read_only"]:
            raise ValueError("CORE-05a lineage differs")
        verify_replay(result,{k:prior[k] for k in result})
        result.update(core05a_replay_pass=True,frozen_core05a_sha256=PRIOR_SHA,
                      contamination=contamination_diagnostic(docs["weight"]))
    if git("rev-parse","HEAD")!=head or git("status","--porcelain"):
        raise ValueError("Checkout changed")
    result.update(git_commit=head,originals_read_only=True,
                  versions=dict(python=platform.python_version(),numpy=np.__version__))
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix="core-05b-source-contrast" if a.previous_report is not None else "core-05a-noise-transfer"
    dest=root/f"{prefix}-{stamp}.zip"
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("noise-transfer.json",json.dumps(result,indent=2,allow_nan=False))
    print("Report:",dest,flush=True)


if __name__=="__main__":
    main()
