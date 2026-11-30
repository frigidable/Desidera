"""DB01 P5.4 external-field transfer: frozen P5.2/P5.3 paired fits.

No estimator tuning, downloads, scientific adoption or calibrated likelihood.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from scipy.signal import fftconvolve
from benchmark_kdg61_spatial_injection import (
    TARGET, BRICK, RELEASE, REGION, BANDS, TILE, EDGES, NS, MAGS,
    sha, clean, read, ellipse, total, tile_sky, circle_union,
    significant_astrometry, load_native_legacy_quartet, read_native_tractor_gaia,
    native_boolean_mask_sha256, sersic_intensity, annular_support, BrickHit,
    product_for, block_system, verify_partition, fit_blocks, self_test)

FREEZE="baa05c39c8816fc5fc8a52760ab8814415339482"
FIELDS=((144.261250,68.591667),(154.261250,68.591667),
        (149.261250,66.591667),(149.261250,70.591667))
DEVELOPMENT={"1485p685","1488p687","1492p685","1495p687","1498p685"}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","annular-report","aperture-report","moffat-report","gls-report","stratified-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--preflight",type=Path,nargs=4,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"):
        raise ValueError("Clean checkout required")
    frozen="scripts/benchmark_kdg61_spatial_injection.py"
    if git("rev-parse","HEAD:"+frozen)!=git("rev-parse",FREEZE+":"+frozen):
        raise ValueError("Frozen estimator changed")
    # Also refuse uncommitted changes, checked above. Reuse unchanged estimator.
    self_test()
    ann=read(a.annular_report,"annular-report.json")
    ap=read(a.aperture_report,"aperture-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    gls=read(a.gls_report,"annular-gls-report.json")
    dev=read(a.stratified_report,"stratified-injection.json")
    parents={k:sha(v) for k,v in (("annular",a.annular_report),("aperture",a.aperture_report),("psf",a.moffat_report))}
    for x in (ann,ap,ps,gls,dev):
        if (tuple(x["target"])!=TARGET or x["release"]!=RELEASE or x["region"]!=REGION
            or x["git_dirty"] or x["science_adopted"] or not x["originals_unchanged"]):
            raise ValueError("Invalid parent")
    if (gls["parent_sha256"]!=parents or any(dev["parent_sha256"][k]!=v for k,v in parents.items())
        or dev["parent_sha256"]["gls"]!=sha(a.gls_report) or dev["git_commit"]!=FREEZE
        or any(ann["original_hashes_verified"][k]!=v for k,v in dev["original_hashes_verified"][BRICK].items())
        or not np.array_equal(ann["edges_arcsec"],EDGES)):
        raise ValueError("Parent lineage mismatch")
    expected={};entries={};field_by_brick={};receipts={}
    for path in a.preflight:
        pf=json.loads(path.read_text(encoding="utf-8-sig"))
        f=pf["field"];coord=(f["ra_deg"],f["dec_deg"])
        if (coord not in FIELDS or coord in receipts or f["width_arcmin"]!=.1
            or pf["release"]!=RELEASE or pf["region"]!=REGION or tuple(pf["bands"])!=BANDS
            or pf["git_dirty"] or pf["science_adopted"] or not pf["download"]["complete"]):
            raise ValueError("Unexpected external preflight")
        field=f"C{FIELDS.index(coord)+1:02d}"
        receipts[coord]=dict(field=field,sha256=sha(path))
        names=sorted({v["brick"] for v in pf["coverage"]})
        if not names or {(v["brick"],v["band"]) for v in pf["coverage"]}!={(k,b) for k in names for b in BANDS}:
            raise ValueError("Invalid coverage census")
        rr={v["relative_path"]:v for v in pf["download"]["results"]}
        if len(rr)!=8*len(names) or len(rr)!=len(pf["download"]["results"]):
            raise ValueError("Unexpected receipt census")
        for brick in names:
            if brick in DEVELOPMENT:
                raise ValueError("Development brick overlap")
            hit=BrickHit(RELEASE,REGION,brick,0.,0.,0.,0.,{b:1 for b in BANDS})
            hashes={}
            for kind in ("image","invvar","nexp","maskbits","tractor"):
                for b in ((None,) if kind in ("maskbits","tractor") else BANDS):
                    rel=product_for(hit,kind,b).relative_path
                    item=rr[rel]
                    if item["state"] not in ("DOWNLOADED","REUSED_LOCAL_UNVERIFIED") or sha(root/rel)!=item["sha256"]:
                        raise ValueError("Original hash mismatch: "+rel)
                    hashes[f"{kind}:{b}"]=item["sha256"]
                    entries[rel]=item
            if brick in expected and hashes!=expected[brick]:
                raise ValueError("Inconsistent duplicate brick")
            expected[brick]=hashes
            field_by_brick.setdefault(brick,[]).append(field)
    if set(receipts)!=set(FIELDS):
        raise ValueError("Missing prespecified field")
    bricks=tuple(sorted(expected))
    edges=np.r_[EDGES,np.arange(120.,181.,10.)];nr=len(edges)-1
    grid_centers=(810,2790)
    med=np.array(ann["profiles"]["median_free"]["node"],float);med[:2]=0.
    truths=(("extended",57.,1.,med),("subaru_shape",81.6,.4,np.array([0.,0.,.72,53.1])))
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=git("rev-parse","HEAD"),
        git_dirty=False,frozen_estimator_commit=FREEZE,frozen_estimator_blob=git("rev-parse",FREEZE+":"+frozen),
        target=TARGET,release=RELEASE,region=REGION,band_order=BANDS,
        parent_sha256=dict(parents,gls=sha(a.gls_report),stratified=sha(a.stratified_report)),
        field_receipts=list(receipts.values()),field_by_brick=field_by_brick,
        original_hashes_verified=expected,native_grids={},positions=[],truth_cases=truths,truth_mags=MAGS,
        grid_centers_pix=grid_centers,edges_arcsec=edges,coverage_thresholds=ann["coverage_thresholds"],
        design="All four predeclared fields; unique bricks; four fixed native centers each; no replacements. Same 210 arcsec crop half-width, 318 arcsec target guard and coverage gates.",
        estimator_policy="Frozen block_system, verify_partition and fit_blocks joint_soft_l1 c=2. Same common gr Gaia support; P5.2 unpartitioned and P5.3 ordinary local catalog disks capped at 30 arcsec. No parameter tuning.",
        sky_policy="Frozen zero/local constant from paired 64px tiles in circular 185–205 arcsec annulus.",
        limitations="Synthetic main-brick PSF and conditional scales transferred unchanged; no local PSF measurement, source Poisson, upstream CCD recovery, calibrated covariance or exposure independence proof. No masked flux reconstruction.",
        covariance_calibrated=False,masked_flux_reconstructed=False)
    kernels={}
    for b in BANDS:
        with zipfile.ZipFile(a.moffat_report) as z:
            data=z.read(b+"-kernel.npy")
        br=ps["bands"][b]
        if br["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(data).hexdigest()!=br["kernel_sha256"]:
            raise ValueError("Frozen core mismatch")
        kernels[b]=np.load(io.BytesIO(data),allow_pickle=False)
    noise=gls["noise"]["split"]
    truthflux=10**((22.5-np.array(MAGS))/2.5)
    target=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
    for brick in bricks:
        print(brick,flush=True)
        frames=[load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b,
            hash_inputs=True,require_explicit_bunit=True) for b in BANDS]
        for b,f in zip(BANDS,frames):
            if (dict(f.source_evidence["local_hashes"])!={k:expected[brick][f"{k}:{None if k=='maskbits' else b}"]
                for k in ("image","invvar","nexp","maskbits")}):
                raise ValueError("Native frame mismatch")
        g,r=frames
        primary=~g.mask_reasons["NPRIMARY"]
        if g.native_grid_fingerprint!=r.native_grid_fingerprint or not np.array_equal(primary,~r.mask_reasons["NPRIMARY"]):
            raise ValueError("Common gr identity mismatch")
        out["native_grids"][brick]=dict(grid_id=g.native_grid_fingerprint,primary_sha256=native_boolean_mask_sha256(primary))
        grid=g.native_grid_fingerprint;wcs=g.wcs
        area=float(g.local_pixel_area_arcsec2);scale=np.sqrt(area);ny,nx=g.shape
        pad=int(np.ceil(210./scale))
        if 2*pad+1>=min(np.diff(grid_centers)):
            raise ValueError("Within-brick crop overlap")
        matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=g,
                                       include_nonprimary=True)
        if matcher.source_sha256!=expected[brick]["tractor:None"]:
            raise ValueError("Tractor mismatch")
        pos=np.asarray(matcher.pixel_positions).copy()
        sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale for s in matcher.rows])
        ast=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in matcher.rows])
        ordinary=np.array([not(s["ref_cat"]=="L4" and s["ref_id"] in (5022052,5054042)) for s in matcher.rows])
        width=float(ap["mask_fwhm_reference_pix"]*ap["pixel_scale_arcsec"]/scale)
        del matcher
        tx,ty=map(float,wcs.all_world2pix(*TARGET,0))
        for cohort,positions in (("external",[(x,y) for y in grid_centers for x in grid_centers]),):
            for cx,cy in positions:
                t=dict(brick=brick,center_xy_pix=[cx,cy],cohort=cohort,status="NOT_EVALUATED",cases={})
                out["positions"].append(t)
                x0,x1=cx-pad,cx+pad+1;y0,y1=cy-pad,cy+pad+1
                if min(x0,y0)<0 or x1>nx or y1>ny:
                    t["status"]="BLOCKED_EDGE"
                    continue
                if np.hypot(max(x0-tx,tx-(x1-1),0.),max(y0-ty,ty-(y1-1),0.))*scale<318.:
                    t["status"]="BLOCKED_TARGET_PROXIMITY"
                    continue
                print(f"  {cx},{cy}",flush=True)
                sl=np.s_[y0:y1,x0:x1];yy,xx=np.mgrid[y0:y1,x0:x1]
                anchor=wcs.pixel_to_world(cx,cy).icrs;world=wcs.pixel_to_world(xx,yy).icrs
                sep=anchor.separation(world).arcsec;pa=anchor.position_angle(world).rad
                east,north=sep*np.sin(pa),sep*np.cos(pa)
                t["center_icrs_deg"]=[float(anchor.ra.deg),float(anchor.dec.deg)]
                t["window_xyxy"]=[x0,y0,x1,y1]
                t["separation_from_kdg61_deg"]=float(anchor.separation(target).deg)
                t["field"]=field_by_brick[brick]
                hard=g.valid[sl]&r.valid[sl]&primary[sl]
                lp=pos-[x0,y0]
                base=hard&~circle_union(hard.shape,lp[ast],np.full(int(ast.sum()),3*width))
                sky=hard.copy()
                for f in frames:
                    for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                        if flag in f.mask_reasons:
                            sky&=~f.mask_reasons[flag][sl]
                sky&=~circle_union(hard.shape,lp[ordinary],np.maximum(3*width,3*sizes[ordinary]))
                sky&=(sep>=185.)&(sep<=205.)
                partition=circle_union(hard.shape,lp[ordinary],np.minimum(30./scale,np.maximum(3*width,3*sizes[ordinary])))
                if partition is not None: t["source_partition_sha256"]=native_boolean_mask_sha256(partition)
                backgrounds=[f.image_nMgy[sl] for f in frames]
                t["blank_sky"]=[tile_sky(v,sky,xx,yy,east,north) for v in backgrounds]
                for label,re,n,node in truths:
                    rad,sector=ellipse(east,north,node)
                    rings=np.searchsorted(edges,rad,side="right")-1
                    rings[(rings<0)|(rings>=nr)]=-1
                    pars=np.array([[f/total(1.,re,n,node[2],area),re,n] for f in truthflux])
                    injected=[fftconvolve(sersic_intensity(rad,*p),kernels[b],mode="same") for b,p in zip(BANDS,pars)]
                    local=[tile_sky(v+im,sky,xx,yy,east,north) for v,im in zip(backgrounds,injected)]
                    c=t["cases"][label]=dict(truth_parameters=pars,truth_total_nMgy=truthflux,node=node,
                        local_sky=local,masks={})
                    inside=rings>=0
                    def ring_sums(im,use):
                        return np.bincount(rings[use],weights=im[use],minlength=nr)
                    full=np.array([ring_sums(im,inside) for im in injected])
                    c["unmasked_model_ring_flux_nMgy"]=full
                    cover=annular_support(rings,sector,base,n_rings=nr,n_sectors=NS,**out["coverage_thresholds"])
                    support=inside&base
                    signal=np.array([ring_sums(im,support) for im in injected])
                    blank=np.array([ring_sums(im,support) for im in backgrounds])
                    mt=c["masks"]["gaia_astrometric"]=dict(coverage=cover,
                        observed_injected_ring_flux_nMgy=signal,blank_ring_flux_nMgy=blank,
                        support_sha256=native_boolean_mask_sha256(support),fits={})
                    for limit in (110,180):
                        k=int(np.flatnonzero(edges[1:]==limit)[0])+1
                        if not np.all(np.asarray(cover["eligible"])[:k]):
                            mt["fits"][str(limit)]=dict(status="BLOCKED_COVERAGE")
                            continue
                        print(f"    {label} {limit} arcsec",flush=True)
                        use=support&(rings<k)
                        nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
                        receipt=mt["fits"][str(limit)]=dict(status="EVALUATED_NOT_ADOPTED",estimators={})
                        comparator=None
                        for estimator,part in (("P5.2",None),("P5.3",partition)):
                            blocks=block_system(rad,nodes,use,backgrounds,injected,
                                [f.invvar_nMgy2[sl] for f in frames],kernels,(x0,y0),partition=part)
                            pred=blocks["response"];direct=blocks["signal"]
                            test=np.column_stack([pred[j]@sersic_intensity(nodes,*pars[j]) for j in range(2)])
                            if not np.allclose(test,direct,rtol=.003,atol=2e-6):
                                raise ValueError("Block finite PSF response mismatch")
                            if (blocks["counts"].sum()!=use.sum() or
                                not np.allclose((blocks["blank"]*blocks["counts"][:,None]).sum(axis=0),
                                    blank[:,:k].sum(axis=1),rtol=1e-10,atol=1e-9)):
                                raise ValueError("Block flux conservation failure")
                            er=receipt["estimators"][estimator]=dict(
                                tile_id=blocks["keys"],counts=blocks["counts"],
                                block_blank_mean_nMgy_pix=blocks["blank"],block_injected_mean_nMgy_pix=direct,
                                formal_mean_variance=blocks["formal"],recipes={},
                                max_forward_mean_error=float(np.max(abs(test-direct))))
                            if estimator=="P5.2":
                                comparator=er
                            else:
                                verify_partition(blocks,comparator)
                            sigma=np.sqrt(np.asarray(noise["coherent_scales"])[None,:]**2+blocks["formal"])
                            sigma/=np.sqrt(blocks["counts"][:,None]/TILE**2)
                            for mode in ("signal_only","zero","local_constant"):
                                if mode=="local_constant" and any(v is None for v in local):
                                    er["recipes"][mode]=dict(recovery_status="BLOCKED_LOCAL_SKY")
                                    continue
                                offsets=np.array([v["offset"] for v in local]) if mode=="local_constant" else np.zeros(2)
                                data=direct+(0. if mode=="signal_only" else blocks["blank"])-offsets
                                try:
                                    fit=fit_blocks(data,sigma,pred,nodes,"joint_soft_l1")
                                except (ValueError,np.linalg.LinAlgError) as exc:
                                    er["recipes"][mode]=dict(recovery_status="BLOCKED_NUMERICAL",reason=str(exc));continue
                                fit["sky_offsets_nMgy_pix"]=offsets
                                if fit["recovery_status"]=="INTERIOR_FULL_RANK":
                                    params=fit["recovered_parameters"]
                                    recovered=np.array([total(*v,node[2],area) for v in params])
                                    dm=-2.5*np.log10(recovered/truthflux)
                                    fit.update(recovered_model_total_nMgy=recovered,delta_magnitude=dm,
                                        delta_color_gr=float(dm[0]-dm[1]),relative_re_error=params[:,1]/re-1,
                                        delta_n=params[:,2]-n)
                                    fit["joint_engineering_pass"]=bool(np.all(abs(dm)<=.10) and abs(dm[0]-dm[1])<=.05
                                        and np.all(abs(params[:,1]/re-1)<=.10) and np.all(abs(params[:,2]-n)<=.15))
                                er["recipes"][mode]=fit
                            del blocks,pred,sigma
                t["status"]="EVALUATED_NOT_ADOPTED"
        del frames,g,r,primary

    if len(out["positions"])!=4*len(bricks):
        raise ValueError("Position census mismatch")
    out["position_counts"]={k:sum(t["status"]==k for t in out["positions"]) for k in sorted({t["status"] for t in out["positions"]})}
    for rel,item in entries.items():
        if sha(root/rel)!=item["sha256"]:
            raise RuntimeError("Original changed: "+rel)
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-external-transfer-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("external-transfer.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)
    return 0


if __name__=="__main__":
    raise SystemExit(main())
