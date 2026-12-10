"""T03b: fixed-cohort, neighbor-masked joint Moffat/sky radius diagnostic.
Not a physical PSF tail, calibrated covariance, or science-adopted kernel.
"""
from __future__ import annotations
import argparse, json, platform, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
import scipy, astropy, photutils
from benchmark_bk5n_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, TARGET_GUARD, DOWNLOAD_SHA, sha, clean
from benchmark_bk5n_psf_factorial import read, BASE_SHA, MOFFAT_SHA, NOISE_SHA
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.psf_empirical import _target_exclusion
from lsbpipe.photometry.psf_moffat import pixel_moffat, fit_joint_moffat
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

FACTOR_SHA="36ed756871797f8b55ce2841cb3a745ed78a1414404946c2d77260601f490242"
FACTOR_COMMIT="3145e360a4eb203cdc23dbbb866d387a26f4c5ce"
WIDTH=81
HALF=WIDTH//2
RINGS=((0.,1.),(1.,2.),(2.,3.),(3.,4.),(4.25,4.75))

def ring_support(rr,theta,valid,fwhm):
    out=[]
    for lo,hi in RINGS:
        m=(rr>=lo*fwhm)&(rr<hi*fwhm)
        good=m&valid
        sectors=[int((good&(theta>=j*np.pi/4)&(theta<(j+1)*np.pi/4)).sum()) for j in range(8)]
        out.append(dict(lo_fwhm=lo,hi_fwhm=hi,n_geom=int(m.sum()),n_valid=int(good.sum()),
            fraction=float(good.sum()/m.sum()) if m.any() else 0.,octants=sectors))
    return out

def predict(shape, cut, fwhm, peak):
    """Fixed DAO center; fit nuisance amp/plane on core and separate outer ring.
    Evaluate 1-4 FWHM annuli not used in that nuisance fit.
    Analytic wings of the Moffat are hypotheses, not measured encircled energy.
    """
    data=cut["image"];w=cut["weights"];valid=w>0
    yy,xx=np.indices(data.shape,dtype=float);cx,cy=cut["center_in_cutout"]
    x=xx-cx;y=yy-cy;rr=np.hypot(x,y)
    template=pixel_moffat(x,y,np.asarray(shape,float))
    design=np.stack((template,np.ones_like(x),x/fwhm,y/fwhm),axis=-1)
    fit=valid&((rr<fwhm)|((rr>=4.25*fwhm)&(rr<4.75*fwhm)))
    mat=design[fit]*w[fit,None];obs=data[fit]*w[fit]
    scale=np.sqrt(np.sum(mat**2,axis=0))
    if np.any(scale<=0) or not np.isfinite(scale).all(): raise ValueError("Degenerate nuisance design")
    coef,_,rank,sing=np.linalg.lstsq(mat/scale,obs,rcond=None);coef/=scale
    if rank!=4 or not np.isfinite(coef).all() or coef[0]<=0: raise ValueError("Invalid holdout nuisance solution")
    plane=coef[1]+coef[2]*x/fwhm+coef[3]*y/fwhm
    model=coef[0]*template;res=data-plane-model
    core=valid&(rr<fwhm)
    core_flux=float((data-plane)[core].sum());core_pred=float(model[core].sum())
    rows=[]
    for lo,hi in RINGS:
        m=valid&(rr>=lo*fwhm)&(rr<hi*fwhm)
        if not m.any(): raise ValueError("Empty declared radial support")
        raw=float((data-plane)[m].sum());pred=float(model[m].sum())
        rows.append(dict(lo_fwhm=lo,hi_fwhm=hi,n=int(m.sum()),
            used_for_nuisance=bool(lo==0 or lo==4.25),
            signed_median_residual_over_peak=float(np.median(res[m])/peak),
            median_abs_residual_over_peak=float(np.median(abs(res[m]))/peak),
            sum_residual_over_model_core=float((raw-pred)/core_pred),
            observed_sky_subtracted_flux_nMgy=raw,model_flux_nMgy=pred))
    return dict(status="PREDICTED_NOT_ADOPTED",analytic_amp_nMgy=coef[0],
        plane_nMgy_pix=[coef[1],coef[2]/fwhm,coef[3]/fwhm],
        nuisance_condition=float(sing[0]/sing[-1]),n_nuisance=int(fit.sum()),
        model_core_nMgy=core_pred,observed_core_nMgy=core_flux,rings=rows)

def self_test():
    yy,xx=np.indices((WIDTH,WIDTH),dtype=float);cx,cy=40.2,39.7;x=xx-cx;y=yy-cy
    shape=np.array([np.log(5.),np.log(5.5),.05,3.2])
    data=13*pixel_moffat(x,y,shape)+.003+.0001*x-.0002*y
    weight=np.ones_like(data)*100.;weight[12:16,15:20]=0
    q=predict(shape,dict(image=np.where(weight>0,data,0.),weights=weight,center_in_cutout=(cx,cy)),6.,float(data.max()))
    np.testing.assert_allclose(q["analytic_amp_nMgy"],13.,rtol=1e-10)
    np.testing.assert_allclose(q["plane_nMgy_pix"],[.003,.0001,-.0002],atol=1e-12)
    np.testing.assert_allclose([r["sum_residual_over_model_core"] for r in q["rings"]],0.,atol=1e-10)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","baseline-report","moffat-report","noise-report","factorial-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();root=a.directory.resolve(strict=True)
    hashes={k:sha(getattr(a,k+"_report")) for k in ("download","baseline","moffat","noise","factorial")}
    if hashes!={"download":DOWNLOAD_SHA,"baseline":BASE_SHA,"moffat":MOFFAT_SHA,"noise":NOISE_SHA,"factorial":FACTOR_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    base=read(a.baseline_report,"psf0-report.json")
    moff=read(a.moffat_report,"psf0-report.json")
    fac=read(a.factorial_report,"psf-factorial.json")
    if (fac["parent_sha256"]!={k:v for k,v in hashes.items() if k!="factorial"}
        or fac["git_commit"]!=FACTOR_COMMIT or tuple(fac["target"])!=TARGET or fac["brick"]!=BRICK
        or (fac["release"],fac["region"])!=(RELEASE,REGION) or fac["git_dirty"]
        or fac["science_adopted"] or not fac["originals_unchanged"]):
        raise ValueError("Unexpected factorial lineage")
    versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,astropy=astropy.__version__,photutils=photutils.__version__)
    if versions!=fac["versions"]: raise ValueError("Frozen dependency versions differ")
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    for path,blob in (("src/lsbpipe/photometry/psf_moffat.py","a0ed3f50f8bd3df9f9610466c21665a325398672"),
                     ("src/lsbpipe/photometry/psf_empirical.py","7e0d16753b709819315a3cacdc584e1811d02d76")):
        if git("rev-parse","HEAD:"+path)!=blob: raise ValueError("Frozen implementation changed: "+path)
    self_test()
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Original differs: "+rel)
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,core_only=True,
        wings_validated=False,spatial_transfer_validated=False,noise_covariance_calibrated=False,
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,git_commit=git("rev-parse","HEAD"),
        git_dirty=False,parent_sha256=hashes,versions=versions,synthetic_nuisance_self_test_pass=True,
        stamp_size_pix=WIDTH,cohort_policy="All P1.0 identities/roles attempted. Fixed common mask-only eligibility for both radius fits and frozen-shape control. No refills or residual-based selection.",
        mask_policy="Native valid, explicit SATUR/ALLMASK, target guard, all other same-brick Tractor rows veto max(2*prior FWHM,3*shape_r/local pixel scale), uncapped. No off-brick catalog guarantee; no proof of decontamination.",
        eligibility="Complete core <1FWHM, >=50% in all other declared rings, >=4 occupied octants each, all 81px stamp inside native brick and 4.75FWHM within stamp. Minimum 10 train/3 holdout. Engineering only.",
        fit_policy="Unchanged joint pixel-integrated M1 training on raw pixels, free per-star plane/flux/centroid; same eligible cohort, radii 15px and 4 prior FWHM. No science kernel export. Frozen P1.1 analytic shape control trained on earlier full cohort.",
        holdout_policy="Fixed DAO centers, free amplitude and plane fit on core <1FWHM and 4.25-4.75FWHM; 1-4FWHM prediction rings disjoint from nuisance fit. Diagonal weights, same raw pixels for all shapes. Unknown true sky, wings and centering.",
        bands={})
    for b in BANDS:
        rec=fac["bands"][b];old=base["bands"][b].get("report",base["bands"][b].get("diagnostics"))
        ref=moff["bands"][b]["report"]
        if not rec["models"]["epsf_10_quartic"]["baseline_replay_pass"]: raise ValueError("Missing factorial replay")
        inventory=[s["star"] for s in rec["stars"]]
        if inventory!=old["training"]+old["holdout"] or [s["gaia_source_id"] for s in inventory]!=[s["gaia_source_id"] for s in ref["training"]+ref["holdout"]]:
            raise ValueError("Frozen stellar inventory differs")
        fwhm=float(rec["fwhm_prior_pix"])
        if not 15.<4*fwhm or 4.75*fwhm>=HALF-.5: raise ValueError("Declared radius unsupported")
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b,hash_inputs=True,require_explicit_bunit=True)
        if dict(frame.source_evidence["local_hashes"])!=ref["source_hashes"]: raise ValueError("Quartet differs")
        matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=BRICK,frame=frame,include_nonprimary=True)
        rel=Path(matcher.source_path).relative_to(root).as_posix()
        if matcher.source_sha256!=entries[rel]["sha256"]: raise ValueError("Catalog differs")
        protected=_target_exclusion(frame,TARGET,TARGET_GUARD)
        positions=np.asarray(matcher.pixel_positions)
        radii=np.maximum(2*fwhm,3*np.array([max(0.,float(row["shape_r_arcsec"] or 0.)) for row in matcher.rows])/np.sqrt(frame.local_pixel_area_arcsec2))
        gid={int(s["gaia_source_id"]):[i for i,row in enumerate(matcher.rows) if row.get("ref_cat")=="G3" and row.get("ref_id")==s["gaia_source_id"]] for s in inventory}
        train=[];held=[];evidence=[];ny,nx=frame.shape
        for star in inventory:
            sid=star["star_id"];x,y=star["x_pix"],star["y_pix"];ix,iy=int(np.rint(x)),int(np.rint(y))
            x0,y0=ix-HALF,iy-HALF
            row=dict(star=star,status="NOT_EVALUATED");evidence.append(row)
            if min(x0,y0)<0 or ix+HALF>=nx or iy+HALF>=ny:
                row["status"]="BLOCKED_EDGE";continue
            matches=gid[int(star["gaia_source_id"])]
            if len(matches)!=1 or np.linalg.norm(positions[matches[0]]-[x,y])>2.5:
                row["status"]="BLOCKED_CATALOG_IDENTITY";continue
            sl=np.s_[y0:iy+HALF+1,x0:ix+HALF+1]
            valid=np.asarray(frame.valid[sl],bool).copy()&~protected[sl]
            for key in (f"SATUR_{b.upper()}",f"ALLMASK_{b.upper()}"):
                if key in frame.mask_reasons: valid &= ~frame.mask_reasons[key][sl]
            nearby=(np.abs(positions[:,0]-ix)<=HALF+radii+1)&(np.abs(positions[:,1]-iy)<=HALF+radii+1)
            nearby[matches[0]]=False
            valid &= ~circle_union(valid.shape,positions[nearby]-[x0,y0],radii[nearby])
            yy,xx=np.indices(valid.shape,dtype=float);cx,cy=x-x0,y-y0
            dx,dy=xx-cx,yy-cy;rr=np.hypot(dx,dy);theta=np.mod(np.arctan2(dy,dx),2*np.pi)
            data=np.asarray(frame.image_nMgy[sl],float);iv=np.asarray(frame.invvar_nMgy2[sl],float)
            valid &= np.isfinite(data)&np.isfinite(iv)&(iv>0)
            support=ring_support(rr,theta,valid,fwhm)
            row.update(ring_support=support,mask_sha256=native_boolean_mask_sha256(valid),n_neighbor_disks=int(nearby.sum()))
            if support[0]["fraction"]!=1. or any(q["fraction"]<.5 or sum(v>0 for v in q["octants"])<4 for q in support[1:]):
                row["status"]="BLOCKED_MASK_SUPPORT";continue
            cut=dict(image=np.where(valid,data,0.),weights=np.sqrt(np.where(valid,iv,0.)),center_in_cutout=(cx,cy))
            row["status"]="ELIGIBLE_FIXED_COHORT"
            (train if star["role"]=="train" else held).append((star,cut))
        del frame,matcher,protected
        br=out["bands"][b]=dict(fwhm_prior_pix=fwhm,stars=evidence,n_train=len(train),n_holdout=len(held),models={})
        print(b,len(train),len(held),flush=True)
        if len(train)<10 or len(held)<3:
            br["status"]="BLOCKED_FIXED_COHORT";continue
        br["status"]="DIAGNOSTIC_NOT_ADOPTED"
        frozen=ref["diagnostic_metrics"]["solver_diagnostics"]["parametric_moffat_m1"]
        for label,radius in (("frozen_shape",None),("joint_15px",15.),("joint_4fwhm",4*fwhm)):
            q=br["models"][label]=dict(status="NOT_EVALUATED",fit_radius_pix=radius)
            try:
                if radius is None:
                    shape=frozen["shape_parameters"]
                else:
                    _,diag=fit_joint_moffat([(s["star_id"],c) for s,c in train],fwhm,WIDTH,radius)
                    shape=diag["shape_parameters"]
                    q["training_diagnostics"]=diag
                    q["any_active_bound"]=bool(np.any(diag["active_bounds"]))
                q["shape_parameters"]=shape
                q["holdout"]=[]
                for star,c in held:
                    try:
                        h=predict(shape,c,fwhm,star["peak_nMgy"])
                    except (ValueError,np.linalg.LinAlgError) as exc:
                        h=dict(status="BLOCKED_NUISANCE",reason=str(exc))
                    q["holdout"].append(dict(star_id=star["star_id"],**h))
                q["status"]="DIAGNOSTIC_NOT_ADOPTED"
            except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                q.update(status="BLOCKED_FIT",reason=str(exc))
            print(b,label,q["status"],flush=True)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-psf-joint-radius-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("psf-joint-radius.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
