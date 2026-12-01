"""CORE-05c2: retrospective sky-only spatial covariance hypotheses.
No calibrated noise model, selection, extrapolation or science adoption.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from datetime import datetime, timezone
from pathlib import Path
import platform
import subprocess
import zipfile

import numpy as np
import scipy
from scipy.spatial.distance import cdist
from lsbpipe.photometry.block_covariance import conditional_block_covariance

PARENT = "82f5571c6c66572d75aad90ae99f22454054b0861abdec955a4e6ddf1a511810"
CASES = (("tile_independent", 8.384, 0.), ("exp_8p4", 8.384, 1.),
         ("exp_16p8", 16.768, 1.), ("exp_33p5", 33.536, 1.),
         ("mixed_16p8", 16.768, .5))


def kernel(xy, length, mix):
    return mix*np.exp(-cdist(xy,xy)/length)+(1-mix)*np.eye(len(xy))


def sky_moment(means, var, xy, length, mix):
    """Unweighted within-site centering, exact expected centering loss.

    Conditional model: coherent tile component plus independent formal IVAR.
    No cross-band white covariance; residual sources and sky structure remain.
    """
    n=len(means)
    if n<4 or means.shape!=(n,2) or var.shape!=means.shape or xy.shape!=(n,2):
        raise ValueError("Invalid sky support")
    if not all(np.isfinite(v).all() for v in (means,var,xy)) or np.any(var<=0):
        raise ValueError("Invalid sky measurements")
    k=kernel(xy,length,mix)
    factor=(np.trace(k)-k.sum()/n)/(n-1)
    if factor<=0:
        raise ValueError("Unidentified centered covariance amplitude")
    centered=means-means.mean(axis=0)
    return (centered.T@centered/(n-1)-np.diag(var.mean(axis=0)))/factor


def prepare(q):
    if q["status"]!="LINEAR_NATIVE_BLOCK_OPERATOR_DIAGNOSTIC_ONLY" or q["covariance_calibrated"]:
        raise ValueError("Unexpected frozen block status")
    a=[t for t in q["tiles"] if t["eligible"]]
    ids=[tuple(t["tile_id"]) for t in a]
    if ids!=list(map(tuple,q["active_tile_ids"])) or len(set(ids))!=len(ids):
        raise ValueError("Tile identity mismatch")
    n=np.array([t["n_pixels"] for t in a]); sky=np.array([t["role"]=="sky" for t in a])
    y=np.array([t["mean_nMgy_pix"] for t in a]); v=np.array([t["formal_mean_variance"] for t in a]); xy=np.array(q["nominal_tile_xy_arcsec"])
    b=np.where(sky,n,0.)/n[sky].sum()
    if sky.sum()!=q["n_sky"] or (~sky).sum()!=q["n_test"] or np.any(n<.8*1024):
        raise ValueError("Tile census mismatch")
    np.testing.assert_allclose(b,q["sky_influence"],rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose(b@y,q["sky_mean_nMgy_pix"],rtol=1e-10,atol=1e-12)
    groups={}; lookup={k:i for i,k in enumerate(ids)}
    for side,g in q["groups"].items():
        c=np.zeros((len(g["rows"]),len(a)))
        for j,r in enumerate(g["rows"]):
            ix=[lookup[tuple(t)] for t in r["tile_ids"]]
            if len(set(ix))!=int(side)**2 or sky[ix].any():
                raise ValueError("Group geometry mismatch")
            c[j,ix]=n[ix]
        if np.any(np.count_nonzero(c,axis=0)>1):
            raise ValueError("Group overlap")
        l=c-c.sum(axis=1)[:,None]*b
        raw=c@y; residual=l@y; white=[(l*v[:,j])@l.T for j in range(2)]
        for j,r in enumerate(g["rows"]):
            np.testing.assert_allclose(raw[j],r["raw_nMgy"],rtol=1e-10,atol=1e-10)
            np.testing.assert_allclose(residual[j],r["corrected_nMgy"],rtol=1e-10,atol=1e-10)
            np.testing.assert_allclose([w[j,j] for w in white],r["formal_plus_sky_variance"],rtol=1e-10,atol=1e-12)
        groups[side]=(l,residual,white)
    return sky,y,v,xy,groups


def summarize(d):
    result={}
    for mask in ("gr:3","gr:6"):
        sites=[(s["brick"],*s["center_xy_pix"]) for s in d["sites"]]
        prepared=[prepare(s["scenarios"][mask]["native_covariance_blocks"]) for s in d["sites"]]
        scenarios={}
        for name,length,mix in CASES:
            moments=[sky_moment(y[sky],v[sky],xy[sky],length,mix) for sky,y,v,xy,_ in prepared]
            folds=[]
            for i,(sky,y,v,xy,groups) in enumerate(prepared):
                s=np.mean([m for j,m in enumerate(moments) if j!=i],axis=0)
                fold=dict(test_site=sites[i],n_training_sites=len(moments)-1,coherent_moment=s.tolist(),groups={})
                folds.append(fold)
                if np.linalg.eigvalsh(s).min()<=0:
                    fold["status"]="BLOCKED_NONPOSITIVE_COHERENT_MOMENT"
                    continue
                sig=np.sqrt(np.diag(s)); rho=s/np.outer(sig,sig)
                fold["status"]="RETROSPECTIVE_PREDICTION_ONLY"
                for side,(l,e,white) in groups.items():
                    n=len(e)
                    if not n:
                        fold["groups"][side]=dict(n_groups=0)
                        continue
                    c=conditional_block_covariance(xy,[l,l],sig,rho,white,band_order=("g","r"),length_arcsec=length,mix=mix)["covariance"]
                    sigma=np.sqrt(np.diag(c)).reshape(2,n).T
                    z=e/sigma
                    q=[]
                    for j in range(n):
                        ix=[j,j+n]; q.append(float(e[j]@np.linalg.solve(c[np.ix_(ix,ix)],e[j])))
                    fold["groups"][side]=dict(n_groups=n,rms_standardized=np.sqrt(np.mean(z*z,axis=0)).tolist(),
                        mean_standardized=z.mean(axis=0).tolist(),fraction_within_1p96=np.mean(abs(z)<=1.96,axis=0).tolist(),
                        joint_fraction_within_nominal_95=float(np.mean(np.asarray(q)<=5.991464547)),
                        predictive_sigma_nMgy=sigma.tolist(),standardized_residual=z.tolist())
            summary={}
            for side in ("1","2","4","8"):
                rows=[f["groups"][side] for f in folds if f["status"]=="RETROSPECTIVE_PREDICTION_ONLY" and f["groups"][side]["n_groups"]]
                summary[side]=dict(n_sites=len(rows),n_groups=sum(r["n_groups"] for r in rows),status="TOO_FEW_SITES" if len(rows)<6 else "RETROSPECTIVE_TRANSFER_ONLY")
                if rows:
                    summary[side].update(equal_site_rms=np.sqrt(np.mean([np.square(r["rms_standardized"]) for r in rows],axis=0)).tolist(),
                        equal_site_coverage=np.mean([r["fraction_within_1p96"] for r in rows],axis=0).tolist(),
                        equal_site_joint_coverage=float(np.mean([r["joint_fraction_within_nominal_95"] for r in rows])))
            scenarios[name]=dict(length_arcsec=length,mix=mix,folds=folds,summary=summary)
        result[mask]=scenarios
    return result


def self_test():
    xy=np.array([[0.,0.],[8.,0.],[0.,8.],[8.,8.]])
    y=np.array([[1.,2.],[2.,1.],[-1.,-2.],[-2.,-1.]])
    v=np.full_like(y,.1)
    s=sky_moment(y,v,xy,8.,.5)
    np.testing.assert_allclose(s,sky_moment(y+[20.,-50.],v,xy,8.,.5),atol=1e-12)
    np.testing.assert_allclose(sky_moment(y,v,xy,8.,0.),np.cov(y.T)-np.diag(v.mean(axis=0)))
    l=np.array([[1.,1.,-1.,-1.]])
    sig=np.array([1.,2.]);rho=np.array([[1.,.5],[.5,1.]])
    white=[(l*v[:,j])@l.T for j in range(2)]
    c=conditional_block_covariance(xy,[l,l],sig,rho,white,band_order=("g","r"),length_arcsec=8.,mix=.5)["covariance"]
    np.testing.assert_allclose(c,float((l@kernel(xy,8.,.5)@l.T)[0,0])*rho*np.outer(sig,sig)+np.diag([w[0,0] for w in white]))
    return True


# CORE-05d1: parameter-error diagnostics from fixed real-background injections.
# These are empirical prediction hypotheses, NOT a pixel-to-parameter covariance.
RECOVERY_PARENTS = {
    "weight": ("benchmark-bk5n-weight-audit-20261130T190531298838Z.zip", "weight-audit.json", "fe4e97e2cfc6569b6c4d734dd194c1545da01855caf1691ebfba4da11e532362"),
    "robust": ("benchmark-bk5n-robust-scale-20261130T205032520086Z.zip", "robust-scale.json", "3d833c22235a147a26792b66f7119fa29ac14da959e5b7f8ef679682c8470aa5"),
}
PRIOR_SHA = "086b58d3b843362064b8b038e451f7c53e07f8ecd255b972532d83a05e659153"
ERROR_ORDER = ("delta_g", "delta_r", "delta_gr", "relative_re_g", "relative_re_r", "delta_n_g", "delta_n_r")


def recovery_error(case, fit):
    from scipy.special import gammaincinv, gammaln
    if (fit["recovery_status"] != "INTERIOR_FULL_RANK" or not fit["success"] or
            fit["boundary"] or fit["jacobian_rank"]!=6):
        raise ValueError("Frozen interior fit contract differs")
    p = np.asarray(fit["recovered_parameters"], dtype=float)
    t = np.asarray(case["truth_parameters"], dtype=float)
    if p.shape!=(2,3) or t.shape!=p.shape or not all(np.isfinite(v).all() and np.all(v>0) for v in (p,t)):
        raise ValueError("Invalid Sersic parameters")
    def logflux(x):
        i0,re,n=x.T
        return np.log(i0)+2*np.log(re)+np.log(n)+gammaln(2*n)-2*n*np.log(gammaincinv(2*n,.5))
    # Fixed axis ratio and pixel area cancel exactly in the flux ratio.
    dm=-2.5/np.log(10)*(logflux(p)-logflux(t))
    error=np.r_[dm,dm[0]-dm[1],p[:,1]/t[:,1]-1,p[:,2]-t[:,2]]
    saved=np.r_[fit["delta_magnitude"],fit["delta_color_gr"],fit["relative_re_error"],fit["delta_n"]]
    np.testing.assert_allclose(error,saved,rtol=1e-10,atol=1e-11)
    if fit["conditional_covariance"] is not None:
        raise ValueError("Unexpected fitted covariance; use its own validation contract")
    return error


def empirical_prediction(train, test):
    from scipy.stats import t
    n=len(train)
    if n<3 or train.shape!=(n,7) or test.shape!=(7,) or not np.isfinite(train).all() or not np.isfinite(test).all():
        raise ValueError("Insufficient empirical training errors")
    bias=train.mean(axis=0)
    rms=np.sqrt(np.mean(train**2,axis=0))
    # Centered Gaussian prediction interval with unknown mean/variance.
    # t scaling is explicitly a hypothetical independent-normal reference.
    sd=train.std(axis=0,ddof=1)
    half=t.ppf(.975,n-1)*np.sqrt(1+1/n)*sd
    cov=np.cov(train[:,:2],rowvar=False,ddof=1)
    color_var=np.array([1.,-1.])@cov@np.array([1.,-1.])
    np.testing.assert_allclose(color_var,sd[2]**2,rtol=1e-10,atol=1e-12)
    diagonal_half=t.ppf(.975,n-1)*np.sqrt((1+1/n)*np.trace(cov))
    return dict(n_training_sites=n,training_bias=bias.tolist(),training_rms=rms.tolist(),
                training_mag_covariance=cov.tolist(),centered_nominal95_halfwidth=half.tolist(),
                diagonal_color_nominal95_halfwidth=float(diagonal_half),
                rms_reference_covered=(abs(test)<=1.96*rms).tolist(),
                centered_t_reference_covered=(abs(test-bias)<=half).tolist(),
                diagonal_color_reference_covered=bool(abs(test[2]-bias[2])<=diagonal_half))


def recovery_diagnostic(weight, robust, native):
    for d,commit in ((weight,"f9acbb6b06292b5658902d56a97eea39c1a86504"),
                     (robust,"9e209616512d0a7e331171471b7c98556310eef6")):
        if (d["git_commit"]!=commit or d["git_dirty"] or not d["originals_unchanged"] or
                d["science_adopted"] or d["covariance_calibrated"] or not d["baseline_replay_pass"] or
                d["band_order"]!=["g","r"] or d["target"]!=native["target"] or
                (d["release"],d["region"])!=(native["release"],native["region"])):
            raise ValueError("Unexpected frozen recovery lineage")
    if (robust["parent_sha256"]["weight"]!=RECOVERY_PARENTS["weight"][2] or
            native["parent_sha256"]["weight"]!=RECOVERY_PARENTS["weight"][2] or
            any(robust["parent_sha256"][k]!=v for k,v in weight["parent_sha256"].items())):
        raise ValueError("Recovery parent mismatch")
    def key(s):return (s["brick"],*s["center_xy_pix"])
    if [(key(s),s["status"]) for s in weight["positions"]]!=[(key(s),s["status"]) for s in robust["positions"]]:
        raise ValueError("Recovery site inventory differs")
    sites=[s for s in robust["positions"] if s["status"]=="EVALUATED_NOT_ADOPTED"]
    w={key(s):s for s in weight["positions"] if s["status"]=="EVALUATED_NOT_ADOPTED"}
    ids=[key(s) for s in sites]
    if len(ids)!=9 or len(set(ids))!=9 or set(ids)!={key(s) for s in native["sites"]}:
        raise ValueError("Unexpected recovery site census")
    truths=[t[0] for t in robust["truth_cases"]]
    if truths!=["compact","reference","extended","faint"]:
        raise ValueError("Truth inventory differs")
    configs={}
    for estimator in ("P5.2","P5.3"):
        keys=list(sites[0]["cases"][truths[0]]["estimators"][estimator]["fits"])
        if len(keys)!=25 or sum(k.endswith(":signal_only") for k in keys)!=1:
            raise ValueError("Unexpected fit census")
        configs[estimator]={}
        for name in keys:
            if name.endswith(":signal_only"):
                continue
            configs[estimator][name]={}
            for truth in truths:
                errors=[]
                for s in sites:
                    case=s["cases"][truth]; prior=w[key(s)]["cases"][truth]
                    if any(case[k]!=prior[k] for k in ("truth_parameters","truth_total_nMgy","truth_mags","local_sky")):
                        raise ValueError("Frozen truth or sky differs")
                    e=case["estimators"][estimator]; pe=prior["estimators"][estimator]
                    if (list(e["fits"])!=keys or any(e[k]!=pe[k] for k in
                            ("tile_id","counts","block_blank_mean_nMgy_pix","block_injected_mean_nMgy_pix","formal_mean_variance"))):
                        raise ValueError("Frozen recovery support differs")
                    errors.append(recovery_error(case,e["fits"][name]))
                errors=np.asarray(errors)
                folds={}
                for mode in ("leave_site_out","leave_brick_out"):
                    rows=[]
                    for i,ident in enumerate(ids):
                        train=[j for j,k in enumerate(ids) if j!=i and (mode=="leave_site_out" or k[0]!=ident[0])]
                        row=empirical_prediction(errors[train],errors[i])
                        row.update(test_site=ident,training_sites=[ids[j] for j in train],signed_error=errors[i].tolist())
                        rows.append(row)
                    folds[mode]=dict(rows=rows,summary={
                        k:np.mean([r[k] for r in rows],axis=0).tolist() for k in
                        ("rms_reference_covered","centered_t_reference_covered","diagonal_color_reference_covered")})
                configs[estimator][name][truth]=dict(mean_error=errors.mean(axis=0).tolist(),
                    median_error=np.median(errors,axis=0).tolist(),rms=np.sqrt(np.mean(errors**2,axis=0)).tolist(),
                    median_absolute_error=np.median(abs(errors),axis=0).tolist(),
                    max_absolute_error=abs(errors).max(axis=0).tolist(),folds=folds)
    return dict(status="EMPIRICAL_PARAMETER_ERROR_DIAGNOSTIC_ONLY",science_adopted=False,
                covariance_calibrated=False,independent_validation=False,error_order=list(ERROR_ORDER),
                n_sites=9,n_truths=4,n_real_background_fits=1728,n_configurations=48,
                policy="All 48 real-background robust-scale recipes; same truth only, one site or one entire brick excluded from training. No fit or recipe selection. Symmetric 1.96*RMS and centered Student-t independent-normal prediction references, not calibrated confidence intervals; shared exposures and only 3/6 brick training sites. Error moments include contamination and estimator bias. No transfer of 32px kernel to Sersic parameters, no target covariance or correction.",
                configurations=configs)


def recovery_self_test():
    x=np.arange(1.,9.)
    a=np.column_stack((x,2*x,-x,x/10,x/5,x/20,x/40))
    q=empirical_prediction(a,a[0])
    np.testing.assert_allclose(q["training_bias"],a.mean(axis=0))
    assert q["n_training_sites"]==8
    assert q["centered_nominal95_halfwidth"][2]<q["diagonal_color_nominal95_halfwidth"]
    return True


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--native-block-report",type=Path,required=True)
    p.add_argument("--previous-report",type=Path,help="CORE-05d1 frozen CORE-05c2 replay")
    a=p.parse_args(); root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    head=git("rev-parse","HEAD")
    if git("status","--porcelain") or git("rev-parse","HEAD:src/lsbpipe/photometry/block_covariance.py")!="34f1d5acc3953d526e3f5cb3f892c82b2e9b0bbb":
        raise ValueError("Require clean checkout and frozen covariance module")
    if hashlib.sha256(a.native_block_report.read_bytes()).hexdigest()!=PARENT:
        raise ValueError("Frozen CORE-05c1 differs")
    with zipfile.ZipFile(a.native_block_report) as z:
        if z.testzip() is not None:
            raise ValueError("Corrupt parent archive")
        d=json.loads(z.read("noise-controls.json"))
    if (d["git_commit"]!="983157af886dd8bd98e3096a79eb4b3100305f45" or d["git_dirty"] or
            not d["originals_unchanged"] or not d["native_block_self_test_pass"] or
            any(d[k] for k in ("science_adopted","covariance_calibrated","depth_calibrated")) or len(d["sites"])!=9):
        raise ValueError("Unexpected CORE-05c1 lineage")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,covariance_calibrated=False,depth_calibrated=False,
             independent_validation=False,git_commit=head,parent_sha256=PARENT,self_test_pass=self_test(),
             versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__),
             policy="Five fixed spatial hypotheses, eight other sites' sky tiles only per fold. Equal-site centered moments corrected for formal white variance and kernel centering loss. Retain nonpositive-moment failures, no clipping. Held-out site local sky propagated through exact group operator. Same two bricks, retrospective, residual sources/sky structure not separated, no parameter uncertainty or target-scale extrapolation.",
             scenarios=summarize(d))
    if a.previous_report is not None:
        from validate_bk5n_noise_transfer import verify_replay
        if hashlib.sha256(a.previous_report.read_bytes()).hexdigest()!=PRIOR_SHA:
            raise ValueError("Frozen CORE-05c2 differs")
        with zipfile.ZipFile(a.previous_report) as z:
            if z.testzip() is not None:
                raise ValueError("Corrupt CORE-05c2")
            previous=json.loads(z.read("spatial-covariance.json"))
        if previous["git_commit"]!="12a785460ed2d2f68df372f302787e9593e5fece" or not previous["self_test_pass"]:
            raise ValueError("Unexpected CORE-05c2 lineage")
        verify_replay({k:v for k,v in out.items() if k not in ("git_commit","versions")},
                      {k:previous[k] for k in out if k not in ("git_commit","versions")})
        parents={}
        for k,(name,member,digest) in RECOVERY_PARENTS.items():
            path=root/name
            if hashlib.sha256(path.read_bytes()).hexdigest()!=digest:
                raise ValueError("Frozen recovery archive differs: "+k)
            with zipfile.ZipFile(path) as z:
                if z.testzip() is not None:
                    raise ValueError("Corrupt recovery archive: "+k)
                parents[k]=json.loads(z.read(member))
        out.update(core05c2_replay_pass=True,frozen_core05c2_sha256=PRIOR_SHA,
                   recovery_parent_sha256={k:v[2] for k,v in RECOVERY_PARENTS.items()},
                   recovery_self_test_pass=recovery_self_test(),
                   recovery=recovery_diagnostic(parents["weight"],parents["robust"],d))
    if git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise ValueError("Checkout changed")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix="core-05d1-recovery-errors" if a.previous_report is not None else "core-05c2-spatial-covariance"
    dest=root/f"{prefix}-{stamp}.zip"
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("spatial-covariance.json",json.dumps(out,indent=2,allow_nan=False))
    print("Report:",dest,flush=True)


if __name__=="__main__":
    main()
