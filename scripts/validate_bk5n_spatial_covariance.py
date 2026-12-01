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


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--native-block-report",type=Path,required=True)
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
    if git("status","--porcelain") or git("rev-parse","HEAD")!=head:
        raise ValueError("Checkout changed")
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"core-05c2-spatial-covariance-{stamp}.zip"
    with zipfile.ZipFile(dest,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("spatial-covariance.json",json.dumps(out,indent=2,allow_nan=False))
    print("Report:",dest,flush=True)


if __name__=="__main__":
    main()
