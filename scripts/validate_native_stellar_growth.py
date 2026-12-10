"""CORE-02b: replay frozen T03b cohort and measure native fractional growth. No fit or science adoption."""
from __future__ import annotations
import argparse, csv, io, json, platform, subprocess, zipfile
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
from lsbpipe.photometry.psf_growth_qa import measure_native_stellar_growth, ROBUST_SKY_POLICY
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256

FACTOR_SHA="36ed756871797f8b55ce2841cb3a745ed78a1414404946c2d77260601f490242"
FACTOR_COMMIT="3145e360a4eb203cdc23dbbb866d387a26f4c5ce"
PREVIOUS_SHA="86f39c65122d569da4918d89a98aff9ba8b97a90c21c958406e9ec1680e46bde"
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

def compare_replay(actual, expected, path="root"):
    """Strict structure and identities; tolerate only roundoff in float fields."""
    if isinstance(expected,dict):
        if not isinstance(actual,dict) or actual.keys()!=expected.keys():
            raise ValueError("Replay keys differ: "+path)
        for k in expected: compare_replay(actual[k],expected[k],path+"/"+k)
    elif isinstance(expected,list):
        if not isinstance(actual,list) or len(actual)!=len(expected):
            raise ValueError("Replay sequence differs: "+path)
        for i,(a,b) in enumerate(zip(actual,expected)): compare_replay(a,b,path+f"/{i}")
    elif isinstance(expected,float):
        if not isinstance(actual,(float,int)) or not np.isclose(actual,expected,rtol=1e-10,atol=1e-12):
            raise ValueError("Replay numerical mismatch: "+path)
    elif type(actual)!=type(expected) or actual!=expected:
        raise ValueError("Replay value differs: "+path)


def summary_csv(bands):
    """All eligible rows, including missing/negative/failed measurements."""
    buf=io.StringIO(newline="")
    keys=["band","star_id","gaia_source_id","role","scale","model","status","full_support",
          "f1","f2","f3","f1_f3","f2_f3","nonpositive","nonmonotone","sky_center","condition"]
    w=csv.DictWriter(buf,fieldnames=keys);w.writeheader()
    for band,br in bands.items():
        for rec in br["measurements"]:
            for scale,recipe in rec["recipes"].items():
                for name in ("constant","plane","huber_plane","sector_huber_plane"):
                    row=dict(band=band,star_id=rec["star_id"],gaia_source_id=str(rec["gaia_source_id"]),role=rec["role"],scale=scale,model=name,status=recipe["status"])
                    if recipe["status"]=="MEASURED_DIAGNOSTIC":
                        ap=recipe["apertures"]; row["full_support"]=all(a["full_support"] for a in ap)
                        if name in ("constant","plane"):
                            flux=[a["signed_flux"][name] for a in ap]; ratios=recipe["finite_aperture_ratios"][name]
                            row["sky_center"]=recipe["sky"]["median"] if name=="constant" else recipe["sky"]["plane"][0]
                            if name=="plane": row["condition"]=recipe["sky"]["plane_condition"]
                        else:
                            e=recipe["robust_sky"]; fit=e["models"][name];row["status"]=fit["status"]
                            flux=e["aperture_fluxes"][name];ratios=e["finite_aperture_ratios"][name]
                            if "plane" in fit:row["sky_center"]=fit["plane"][0]
                            row["condition"]=fit.get("condition")
                        row.update(zip(("f1","f2","f3"),flux))
                        if all(f is not None for f in flux):
                            row["nonpositive"]=any(f<=0 for f in flux)
                            row["nonmonotone"]=any(b<a for a,b in zip(flux,flux[1:]))
                        if ratios is not None:row.update(zip(("f1_f3","f2_f3"),ratios))
                    w.writerow(row)
    return buf.getvalue()


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","download-report","baseline-report","moffat-report","noise-report","factorial-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--joint-report",type=Path,required=True)
    p.add_argument("--previous-report",type=Path,help="Enable CORE-02c with exact frozen CORE-02b receipt")
    a=p.parse_args();root=a.directory.resolve(strict=True)
    robust=a.previous_report is not None
    if robust:
        if sha(a.previous_report)!=PREVIOUS_SHA:raise ValueError("Frozen CORE-02b differs")
        prior=read(a.previous_report,"native-stellar-growth.json")
        if prior["science_adopted"] or prior["git_dirty"] or not prior["originals_unchanged"]:
            raise ValueError("Unexpected CORE-02b receipt status")
    hashes={k:sha(getattr(a,k+"_report")) for k in ("download","baseline","moffat","noise","factorial")}
    if hashes!={"download":DOWNLOAD_SHA,"baseline":BASE_SHA,"moffat":MOFFAT_SHA,"noise":NOISE_SHA,"factorial":FACTOR_SHA}:
        raise ValueError("Frozen receipt hash mismatch")
    joint_sha="4ebb21eca6476fab265088c995062e4b3b45d071f89d8fa5a44628fa1f5d3c4b"
    if sha(a.joint_report)!=joint_sha:raise ValueError("Frozen T03b differs")
    joint=read(a.joint_report,"psf-joint-radius.json")
    if (joint["parent_sha256"]!=hashes or joint["science_adopted"] or joint["git_dirty"]
        or not joint["originals_unchanged"]):raise ValueError("Unexpected T03b status")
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
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected original census")
    for rel,e in entries.items():
        if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Original differs: "+rel)
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,core_only=True,
        wings_validated=False,spatial_transfer_validated=False,noise_covariance_calibrated=False,
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,git_commit=git("rev-parse","HEAD"),
        git_dirty=False,parent_sha256=dict(hashes,joint=joint_sha),versions=versions,
        stamp_size_pix=WIDTH,cohort_policy="All P1.0 identities/roles attempted. Fixed common mask-only eligibility for both radius fits and frozen-shape control. No refills or residual-based selection.",
        mask_policy="Native valid, explicit SATUR/ALLMASK, target guard, all other same-brick Tractor rows veto max(2*prior FWHM,3*shape_r/local pixel scale), uncapped. No off-brick catalog guarantee; no proof of decontamination.",
        eligibility="Complete core <1FWHM, >=50% in all other declared rings, >=4 occupied octants each, all 81px stamp inside native brick and 4.75FWHM within stamp. Minimum 10 train/3 holdout. Engineering only.",
        measurement_policy="Frozen T03b mask and DAO centroid, no refitting or membership change. Circular fractional native pixel area (midpoint quadrature16). R=1,2,3 times either original prior or geometric mean training-only Moffat axes. Identical sky center pixels 4.25–4.75 prior FWHM for both scales, median versus unweighted plane; no clipping, no adopted sky. Partial signed observed flux retained, normalized ratios only for full support. No model correction, no exact celestial area, no noise calibration.",
        bands={})
    if robust:
        out["parent_sha256"]["core02b"]=PREVIOUS_SHA
        out["robust_sky_policy"]=dict(ROBUST_SKY_POLICY)
        out["robust_sky_scope"]="Exploratory fixed recipes, no threshold tuning, no selection, no scientific adoption. Existing holdout already inspected. Model closure deferred."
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
        previous=joint["bands"][b]
        if (evidence!=previous["stars"] or len(train)!=previous["n_train"]
            or len(held)!=previous["n_holdout"] or fwhm!=previous["fwhm_prior_pix"]):
            raise ValueError("Frozen T03b cohort/mask replay differs "+b)
        br["cohort_replay_pass"]=True
        br["status"]="DIAGNOSTIC_NOT_ADOPTED"
        diag=previous["models"]["joint_4fwhm"]["training_diagnostics"]
        if not diag["training_only"] or previous["models"]["joint_4fwhm"]["any_active_bound"]:
            raise ValueError("Training scale not qualified")
        trained=float(np.sqrt(diag["continuous_fwhm_major_pix"]*diag["continuous_fwhm_minor_pix"]))
        br["training_scale_pix"]=trained
        br["measurements"]=[]
        for star,cut in train+held:
            rec=dict(star_id=star["star_id"],gaia_source_id=star["gaia_source_id"],role=star["role"],recipes={})
            for label,scale in (("prior",fwhm),("training",trained)):
                if 3*scale+np.sqrt(.5)>=4.25*fwhm:
                    rec["recipes"][label]=dict(status="BLOCKED_APERTURE_SKY_OVERLAP")
                else:
                    rec["recipes"][label]=measure_native_stellar_growth(
                        cut["image"],cut["weights"]>0,center_xy=cut["center_in_cutout"],
                        fwhm_pix=scale,radii_fwhm=(1.,2.,3.),sky_inner_pix=4.25*fwhm,
                        sky_outer_pix=4.75*fwhm,quadrature=16,robust_sky=robust)
            if robust and b=="g" and star["star_id"]=="star-0114":
                br["stress_star_native_stamp"]=dict(star_id=star["star_id"],
                    center_xy=list(cut["center_in_cutout"]),image_on_valid_support=cut["image"].tolist(),
                    valid=(cut["weights"]>0).tolist())
            br["measurements"].append(rec)
        if robust:
            # Strip only newly added fields; all original values must replay.
            legacy=dict(br)
            legacy.pop("stress_star_native_stamp",None)
            legacy["measurements"]=[dict(m,recipes={k:{kk:vv for kk,vv in v.items() if kk!="robust_sky"}
                for k,v in m["recipes"].items()}) for m in br["measurements"]]
            compare_replay(clean(legacy),prior["bands"][b],b)
            br["core02b_replay_pass"]=True
        print(b,"replayed",len(evidence),"measured",len(br["measurements"]),flush=True)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original changed: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix="core-02c-robust-sky" if robust else "core-02b-native-stellar-growth"
    dest=root/f"{prefix}-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("native-stellar-growth.json",json.dumps(clean(out),indent=2,allow_nan=False))
            if robust:z.writestr("stellar-growth-paired.csv",summary_csv(out["bands"]))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
