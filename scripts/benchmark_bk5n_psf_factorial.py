"""T03a fixed-cohort PSF sky-annulus / smoothing experiment.
Native 31px grid only. All candidates diagnostic, never science PSFs.
"""
from __future__ import annotations
import argparse, hashlib, io, json, platform, subprocess, zipfile
from pathlib import Path
from datetime import datetime, timezone
import numpy as np
import scipy, astropy, photutils
from photutils.psf import EPSFBuilder, EPSFStar, EPSFStars
from benchmark_bk5n_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, TARGET_GUARD, DOWNLOAD_SHA, sha, clean
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_empirical import PSF0Config, _target_exclusion, _star_cutout
from lsbpipe.photometry.psf_signed_qa import signed_psf_qa
from lsbpipe.photometry.psf_holdout_qa import (
    heldout_signed_residual, heldout_final_kernel_residual,
    summarize_signed_holdouts, summarize_core_normalized_growth)

BASE_SHA="a1f9acaa8698587dd53778b06e651edafc8c63d5f4724120d4904371166f6c80"
MOFFAT_SHA="3e43fe334eb82db9ff582bcf7611e085e99a3b5c56844ae6ed094818a6868903"
NOISE_SHA="cc9d976fe84f4ac90e2f6a22422a29de50fa8eec1c1a024a11a0ecae98c8fe76"
INNERS=(8.,10.,12.)
SMOOTH=("quartic","quadratic")

def read(path,member):
    with zipfile.ZipFile(path) as z:
        if z.testzip() is not None: raise ValueError("Corrupt archive")
        return json.loads(z.read(member))

def alternative_cut(raw,base,inner):
    """Same original valid pixels and same four clipping iterations as baseline.
    No alternative gradient/contrast selection: fixed cohort sensitivity only.
    """
    yy,xx=np.indices(raw.shape,dtype=float)
    cx,cy=base["center_in_cutout"];dx=xx-cx;dy=yy-cy
    rr=np.hypot(dx,dy);valid=base["valid"]
    ann=valid&(rr>=inner)&(rr<15.)
    design=np.column_stack((np.ones(int(ann.sum())),dx[ann],dy[ann]))
    obs=raw[ann]
    if len(obs)<35: raise ValueError("Insufficient alternative sky pixels")
    keep=np.ones(len(obs),bool)
    for _ in range(4):
        if keep.sum()<25: raise ValueError("Insufficient clipped sky")
        c,_,rank,_=np.linalg.lstsq(design[keep],obs[keep],rcond=None)
        if rank!=3: raise ValueError("Rank deficient sky")
        res=obs-design@c
        med=np.median(res[keep]);scale=1.4826*np.median(abs(res[keep]-med))
        if not np.isfinite(scale) or scale<=0: scale=np.std(res[keep])
        if not np.isfinite(scale) or scale<=0: raise ValueError("Invalid sky scale")
        keep=abs(res-med)<3.5*scale
    if keep.sum()<25: raise ValueError("Insufficient clipped sky")
    c,_,rank,_=np.linalg.lstsq(design[keep],obs[keep],rcond=None)
    if rank!=3: raise ValueError("Rank deficient sky")
    residual=raw-(c[0]+c[1]*dx+c[2]*dy)
    core=valid&(rr<=base["core_radius"])
    peak=float(np.max(residual[core]))
    if peak<=0 or not np.isfinite(peak): raise ValueError("Nonpositive alternative core")
    return dict(base,image=np.where(valid,residual,0.),sky_nMgy=float(c[0]),
        rms_nMgy=float(scale),peak_nMgy=peak,gradient_sigma_span=float(np.hypot(c[1],c[2])*30/scale),
        annulus_pixels=int(ann.sum()),retained_pixels=int(keep.sum()))

def holdout(stars,cuts,kernel,fwhm,final=False):
    details=[];failures=[]
    for star in stars:
        sid=star["star_id"];c=cuts[sid]
        if c is None:
            failures.append(dict(star_id=sid,reason="ALTERNATIVE_SKY_UNAVAILABLE"));continue
        args=dict(source_id=sid,image=c["image"],sqrt_ivar=c["weights"],
            local_center_xy=c["center_in_cutout"],guessed_fwhm_pix=fwhm,
            measured_peak=c["peak_nMgy"],local_sky_rms_nMgy_pix=c["rms_nMgy"])
        try:
            row=heldout_final_kernel_residual(final_kernel=kernel,**args) if final else heldout_signed_residual(signed_kernel=kernel,**args)
            details.append(row)
        except ValueError as exc:
            failures.append(dict(star_id=sid,reason=str(exc)))
    return dict(details=details,failures=failures,expected=len(stars),
        summary=summarize_signed_holdouts(details) if details else None,
        growth=summarize_core_normalized_growth(details) if details else None)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","baseline-report","moffat-report","noise-report"):
        p.add_argument("--"+name,type=Path,required=True)
    a=p.parse_args();root=a.directory.resolve(strict=True)
    paths={k:getattr(a,k+"_report") for k in ("download","baseline","moffat","noise")}
    hashes={k:sha(v) for k,v in paths.items()}
    if hashes!={"download":DOWNLOAD_SHA,"baseline":BASE_SHA,"moffat":MOFFAT_SHA,"noise":NOISE_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    base=read(a.baseline_report,"psf0-report.json")
    moff=read(a.moffat_report,"psf0-report.json")
    noise=read(a.noise_report,"noise-controls.json")
    for v in (base,moff,noise):
        if tuple(v["target"])!=TARGET or (v["release"],v["region"])!=(RELEASE,REGION) or v["science_adopted"] or v["git_dirty"] or not v["originals_unchanged"]:
            raise ValueError("Unexpected parent identity")
    if base["brick"]!=BRICK or moff["brick"]!=BRICK or base["download_report_sha256"]!=DOWNLOAD_SHA or moff["download_report_sha256"]!=DOWNLOAD_SHA or noise["parent_sha256"]["moffat"]!=MOFFAT_SHA:
        raise ValueError("Unexpected parent lineage")
    versions=dict(python=platform.python_version(),numpy=np.__version__,scipy=scipy.__version__,astropy=astropy.__version__,photutils=photutils.__version__)
    for name in ("numpy","scipy","astropy","photutils"):
        if versions[name]!=moff["bands"]["g"]["report"]["algorithm_versions"][name]:
            raise ValueError("Baseline dependency differs: "+name)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    if git("rev-parse","HEAD:src/lsbpipe/photometry/psf_empirical.py")!="7e0d16753b709819315a3cacdc584e1811d02d76":
        raise ValueError("Frozen PSF implementation changed")
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Original differs: "+rel)
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,core_only=True,
        wings_validated=False,spatial_transfer_validated=False,noise_covariance_calibrated=False,
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,git_commit=git("rev-parse","HEAD"),git_dirty=False,
        parent_sha256=hashes,versions=versions,inner_radii_pix=INNERS,outer_radius_pix=15.,
        smoothing=SMOOTH,cohort_policy="Frozen P1.0 Gaia identities, exact centers/order/roles. Alternative plane uses same valid pixels; no new membership.",
        holdout_policy="All models evaluated on same baseline annulus-subtracted holdouts, alternative sky cuts as sensitivity. Not independent sky truth.",
        convergence_policy="Explicit false blocks. Unknown retained as unknown. Signed kernels diagnostic only; 2.5% screen unchanged.",bands={})
    arrays={}
    for b in BANDS:
        row=base["bands"][b];old=row.get("report",row.get("diagnostics"));m=moff["bands"][b]["report"]
        train=old["training"];held=old["holdout"]
        for role,stars in (("training",train),("holdout",held)):
            if [x["gaia_source_id"] for x in stars]!=[x["gaia_source_id"] for x in m[role]]:
                raise ValueError("Baseline/Moffat cohort differs")
        ids=[s["gaia_source_id"] for s in train+held]
        if None in ids or len(ids)!=len(set(ids)) or len(train)!=75: raise ValueError("Invalid frozen Gaia split")
        cfg=PSF0Config(guessed_fwhm_pix=row["recipe"]["guessed_fwhm_pix"],star_catalog_policy="gaia_strict")
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b,hash_inputs=True,require_explicit_bunit=True)
        if dict(frame.source_evidence["local_hashes"])!=m["source_hashes"]: raise ValueError("Frozen quartet mismatch")
        protected=_target_exclusion(frame,TARGET,TARGET_GUARD)
        cuts={v:{} for v in INNERS};diagnostics=[]
        for star in train+held:
            sid=star["star_id"];x,y=star["x_pix"],star["y_pix"]
            c,cause=_star_cutout(frame,x,y,cfg,protected)
            if cause: raise ValueError("Frozen star no longer eligible: "+sid+" "+cause)
            np.testing.assert_allclose([c["sky_nMgy"],c["rms_nMgy"],c["peak_nMgy"]],
                [star["cutout_sky_nMgy"],star["cutout_rms_nMgy"],star["peak_nMgy"]],rtol=1e-8,atol=1e-12)
            c["core_radius"]=max(2.5,cfg.guessed_fwhm_pix)
            ix,iy=int(np.rint(x)),int(np.rint(y))
            raw=np.asarray(frame.image_nMgy[iy-15:iy+16,ix-15:ix+16],float)
            d=dict(star=star,alternatives={})
            for inner in INNERS:
                try:
                    alt=alternative_cut(raw,c,inner)
                    if inner==10.:
                        np.testing.assert_allclose(alt["image"],c["image"],rtol=1e-8,atol=1e-12)
                        alt=dict(c,annulus_pixels=alt["annulus_pixels"],retained_pixels=alt["retained_pixels"])
                    cuts[inner][sid]=alt
                    d["alternatives"][str(inner)]={k:alt[k] for k in ("sky_nMgy","rms_nMgy","peak_nMgy","gradient_sigma_span","annulus_pixels","retained_pixels")}
                except ValueError as exc:
                    if inner==10.: raise
                    cuts[inner][sid]=None;d["alternatives"][str(inner)]=dict(error=str(exc))
            diagnostics.append(d)
        del frame,protected
        result=out["bands"][b]=dict(fwhm_prior_pix=cfg.guessed_fwhm_pix,stars=diagnostics,models={})
        for inner in INNERS:
            for smooth in SMOOTH:
                label=f"epsf_{int(inner)}_{smooth}";print(b,label,flush=True)
                q=result["models"][label]=dict(status="NOT_EVALUATED")
                missing=[s["star_id"] for s in train if cuts[inner][s["star_id"]] is None]
                if missing:
                    q.update(status="BLOCKED_FIXED_COHORT",missing_training=missing);continue
                try:
                    stars=EPSFStars([EPSFStar(cuts[inner][s["star_id"]]["image"].copy(),
                        weights=cuts[inner][s["star_id"]]["weights"].copy(),
                        cutout_center=cuts[inner][s["star_id"]]["center_in_cutout"],id_label=s["star_id"]) for s in train])
                    builder=EPSFBuilder(oversampling=1,shape=(31,31),maxiters=8,progress_bar=False,smoothing_kernel=smooth)
                    fitted=builder(stars);model=fitted.epsf if hasattr(fitted,"epsf") else fitted[0]
                    raw=np.asarray(model.data,float)
                    if raw.shape!=(31,31) or not np.isfinite(raw).all(): raise ValueError("Unexpected output grid")
                    signed=signed_psf_qa(raw,cfg.guessed_fwhm_pix)
                    neg=signed["negative_absolute_mass_fraction"]
                    convergence=getattr(fitted,"converged",None)
                    if convergence is not None: convergence=bool(convergence)
                    q.update(status="DIAGNOSTIC_NOT_ADOPTED",signed_qa=signed,convergence=convergence,
                        sign_screen_pass=bool(neg<=.025),explicit_nonconvergence=convergence is False)
                    arrays[b+"-"+label+"-signed.npy"]=raw
                    if inner==10. and smooth=="quartic":
                        refneg=old["negative_absolute_mass_fraction"] if b=="g" else old["diagnostic_metrics"]["epsf_negative_mass_fraction_before_clipping"]
                        np.testing.assert_allclose(neg,refneg,rtol=1e-6,atol=1e-9)
                        if b=="g":
                            np.testing.assert_allclose(raw,old["signed_kernel_values_for_qa_only"],rtol=1e-6,atol=1e-9)
                        else:
                            with zipfile.ZipFile(a.baseline_report) as z: oldraw=z.read(b+"-kernel.npy")
                            if hashlib.sha256(oldraw).hexdigest()!=row["kernel_sha256"]: raise ValueError("Frozen kernel hash mismatch")
                            final=np.maximum(raw,0.);final/=final.sum()
                            np.testing.assert_allclose(final,np.load(io.BytesIO(oldraw),allow_pickle=False),rtol=1e-6,atol=1e-9)
                        q["baseline_replay_pass"]=True
                    q["signed_holdout_reference"]=holdout(held,cuts[10.],raw,cfg.guessed_fwhm_pix)
                    q["signed_holdout_matching_sky"]=holdout(held,cuts[inner],raw,cfg.guessed_fwhm_pix)
                    if neg<=.025 and convergence is not False:
                        final=np.maximum(raw,0.);final/=final.sum()
                        q["final_holdout_reference"]=holdout(held,cuts[10.],final,cfg.guessed_fwhm_pix,True)
                except (ValueError,RuntimeError,np.linalg.LinAlgError) as exc:
                    if inner==10. and smooth=="quartic": raise
                    q.update(status="BLOCKED",reason=str(exc))
        with zipfile.ZipFile(a.moffat_report) as z: mr=z.read(b+"-kernel.npy")
        if hashlib.sha256(mr).hexdigest()!=moff["bands"][b]["kernel_sha256"]: raise ValueError("Moffat kernel hash mismatch")
        kernel=np.load(io.BytesIO(mr),allow_pickle=False)
        result["models"]["frozen_moffat"]=dict(status="DIAGNOSTIC_NOT_ADOPTED",reference_holdout=holdout(held,cuts[10.],kernel,cfg.guessed_fwhm_pix,True))
        if not result["models"]["epsf_10_quartic"].get("baseline_replay_pass"): raise RuntimeError("Baseline replay missing")
        del cuts
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed")
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-psf-factorial-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            for name,array in arrays.items():
                buf=io.BytesIO();np.save(buf,array,allow_pickle=False);z.writestr(name,buf.getvalue())
            z.writestr("psf-factorial.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0

if __name__=="__main__":
    raise SystemExit(main())
