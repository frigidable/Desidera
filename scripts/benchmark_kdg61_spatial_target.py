"""DB01 fixed-support target-only P5.2/P5.3 comparison after P5.4.

Conditional Sersic model totals only. No scientific adoption or bias correction.
"""
from __future__ import annotations
import argparse, hashlib, io, json, subprocess, zipfile
from datetime import datetime, timezone
from pathlib import Path
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from scipy.signal import fftconvolve
from scipy.special import gammainc,gammaincinv
from benchmark_kdg61_spatial_injection import (
    TARGET,BRICK,RELEASE,REGION,BANDS,TILE,EDGES,N,NS,sha,clean,read,
    ellipse,total,circle_union,significant_astrometry,load_native_legacy_quartet,
    read_native_tractor_gaia,native_boolean_mask_sha256,sersic_intensity,
    annular_support,BrickHit,product_for,block_system,verify_partition,fit_blocks,self_test)

FREEZE="baa05c39c8816fc5fc8a52760ab8814415339482"
TRANSFER_SHA="6a7424b53d3f035447a3812882d3bf45ffdc89febf05268bf83c3896aaa7c162"


def main():
    p=argparse.ArgumentParser(description=__doc__)
    for name in ("directory","annular-report","aperture-report","moffat-report","gls-report",
                 "environment-report","external-report"):
        p.add_argument("--"+name,type=Path,required=True)
    p.add_argument("--partition-audit-parent",type=Path,
                   help="Audit frozen target catalogue partition; no target fits")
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
    self_test()
    ann=read(a.annular_report,"annular-report.json")
    ap=read(a.aperture_report,"aperture-report.json")
    ps=read(a.moffat_report,"psf0-report.json")
    gls=read(a.gls_report,"annular-gls-report.json")
    env=read(a.environment_report,"widefield-environment.json")
    ext=read(a.external_report,"external-transfer.json")
    expected=ann["original_hashes_verified"]
    for r in (ann,ap,ps,gls,env,ext):
        if (tuple(r["target"])!=TARGET or r["release"]!=RELEASE or r["region"]!=REGION
            or r["git_dirty"] or r["science_adopted"] or not r["originals_unchanged"]):
            raise ValueError("Invalid parent")
    parents={k:sha(v) for k,v in (("annular",a.annular_report),("aperture",a.aperture_report),("psf",a.moffat_report))}
    if (sha(a.external_report)!=TRANSFER_SHA or ext["frozen_estimator_commit"]!=FREEZE
        or ext["frozen_estimator_blob"]!=git("rev-parse",FREEZE+":"+frozen)
        or gls["parent_sha256"]!=parents
        or any(ext["parent_sha256"][k]!=v for k,v in parents.items())
        or ext["parent_sha256"]["gls"]!=sha(a.gls_report)
        or ann["parent_sha256"]["aperture"]!=parents["aperture"]
        or ann["parent_sha256"]["psf"]!=parents["psf"]
        or env["parent_sha256"]["aperture"]!=parents["aperture"]
        or any(r["original_hashes_verified"]!=expected for r in (ap,ps,gls))
        or any(expected[k]!=v for k,v in env["original_hashes_verified"][BRICK].items())
        or not np.array_equal(ann["edges_arcsec"],EDGES)):
        raise ValueError("Parent lineage mismatch")
    hit=BrickHit(RELEASE,REGION,BRICK,0.,0.,0.,0.,{b:1 for b in ("g","r","z")})
    entries={}
    for key,digest in expected.items():
        kind,b=key.split(":")
        rel=product_for(hit,kind,None if b=="None" else b).relative_path
        if sha(root/rel)!=digest: raise ValueError("Original hash mismatch: "+rel)
        entries[rel]=digest
    x0,y0,x1,y1=ap["window_xyxy"];sl=np.s_[y0:y1,x0:x1]
    yy,xx=np.mgrid[y0:y1,x0:x1]
    anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
    images={};ivars={};valid={};kernels={};primary=None
    for b in BANDS:
        frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=BRICK,band=b,
            hash_inputs=True,require_explicit_bunit=True)
        got=dict(frame.source_evidence["local_hashes"])
        if (got!={k:expected[f"{k}:{None if k=='maskbits' else b}"] for k in ("image","invvar","nexp","maskbits")}
            or frame.native_grid_fingerprint!=ann["native_grid_id"]
            or frame.native_grid_fingerprint!=env["bricks"][BRICK]["bands"][b]["grid_id"]):
            raise ValueError("Native frame mismatch")
        own=~frame.mask_reasons["NPRIMARY"]
        if native_boolean_mask_sha256(own)!=env["bricks"][BRICK]["primary_sha256"]:
            raise ValueError("Ownership receipt mismatch")
        if primary is None: primary=own[sl].copy()
        elif not np.array_equal(primary,own[sl]): raise ValueError("Common gr ownership mismatch")
        if b=="g":
            c=frame.wcs.pixel_to_world(xx,yy).icrs
            sep=anchor.separation(c).arcsec;ang=anchor.position_angle(c).rad
            east,north=sep*np.sin(ang),sep*np.cos(ang)
            area=float(frame.local_pixel_area_arcsec2);scale=np.sqrt(area)
            m=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=BRICK,frame=frame,include_nonprimary=True)
            if m.source_sha256!=expected["tractor:None"]: raise ValueError("Tractor mismatch")
            pos=np.asarray(m.pixel_positions)-[x0,y0]
            sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale for s in m.rows])
            ast=np.array([s["type"]=="PSF" and significant_astrometry(s) for s in m.rows])
            stress=np.array([s["objid"] in (2419,2245) for s in m.rows])
            if stress.sum()!=2: raise ValueError("Expected scene stress identities")
            ordinary=np.array([not(s["ref_cat"]=="L4" and s["ref_id"] in (5022052,5054042)) for s in m.rows])
            width=ap["mask_fwhm_reference_pix"]
            astmask=circle_union(sep.shape,pos[ast],np.full(int(ast.sum()),3*width))
            stressmask=circle_union(sep.shape,pos[stress],np.maximum(3*width,3*sizes[stress]))
            partition=circle_union(sep.shape,pos[ordinary],np.minimum(30./scale,np.maximum(3*width,3*sizes[ordinary])))
            catalog=list(m.rows)
            del m
        images[b]=frame.image_nMgy[sl].copy()
        ivars[b]=frame.invvar_nMgy2[sl].copy()
        valid[b]=frame.valid[sl].copy()
        del frame,own
        with zipfile.ZipFile(a.moffat_report) as z: raw=z.read(b+"-kernel.npy")
        if ps["bands"][b]["status"]!="EXPERIMENTAL_CORE_ONLY" or hashlib.sha256(raw).hexdigest()!=ps["bands"][b]["kernel_sha256"]:
            raise ValueError("Finite PSF receipt mismatch")
        kernels[b]=np.load(io.BytesIO(raw),allow_pickle=False)
    common=valid["g"]&valid["r"]
    original_masks={"gaia_astrometric":common&~astmask,"two_source_stress":common&~astmask&~stressmask}
    for key,mask in original_masks.items():
        if native_boolean_mask_sha256(mask)!=ann["mask_sha256"][key]:
            raise ValueError("Annular mask replay mismatch")
    skies={"zero":np.zeros(2)}
    for key in ("sky_environment_3","sky_environment_6"):
        ctrl=env["environment_controls"][key]["full_outer_fit"]
        if ctrl["status"]!="DIAGNOSTIC_NOT_ADOPTED" or ctrl["target_center_hull_clearance_arcsec"]<120:
            raise ValueError("Invalid sky control")
        co=np.asarray(ctrl["models"]["constant"]["coefficients"],float)
        if co.shape!=(3,2) or not np.all(np.isfinite(co)) or np.any(co[1:]!=0):
            raise ValueError("Expected constant sky")
        skies[key+"_constant"]=co[0]*area
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        target=TARGET,brick=BRICK,release=RELEASE,region=REGION,band_order=BANDS,
        git_commit=git("rev-parse","HEAD"),git_dirty=False,frozen_estimator_commit=FREEZE,
        parent_sha256=dict(parents,gls=sha(a.gls_report),environment=sha(a.environment_report),external=sha(a.external_report)),
        original_hashes_verified=expected,z_status=ann["z_status"],window_xyxy=[x0,y0,x1,y1],
        pixel_area_arcsec2=area,edges_arcsec=EDGES,coverage_thresholds=ann["coverage_thresholds"],
        skies_nMgy_pix=skies,partition_sha256=native_boolean_mask_sha256(partition),
        scope="Fixed 110 arcsec limit; frozen median/fixed geometry; exact annular mask replay then explicit native primary ownership intersection; two-source stress is not membership evidence. No target-specific tuning.",
        estimator_policy="Frozen P5.2 and P5.3 joint soft-L1; native block responses, no masked flux filling; P5.3 partitions ordinary local Tractor source disks excluding target and M81.",
        sky_policy="Zero and two frozen widefield constant alternatives; no new fit or uncertainty propagation.",
        limitations="Conditional finite core, diagonal scale hypothesis, fixed geometry, no calibrated covariance, no bias correction, no extinction correction, no independent integrated-light validation. Model total is extrapolated, not an observed asymptote.",
        covariance_calibrated=False,masked_flux_reconstructed=False,profiles={})
    if a.partition_audit_parent is not None:
        audit_partition(a,root,out,entries,ann,catalog,pos,sizes,ordinary,width,scale,
                        east,north,images,original_masks,primary,partition)
        return 0
    noise=np.asarray(gls["noise"]["split"]["coherent_scales"],float)
    backgrounds=[images[b] for b in BANDS]
    for name in ("median_free","fixed_seed"):
        g=ann["profiles"][name];node=np.asarray(g["node"],float)
        pars=np.asarray(g["profile_reference"],float)
        rad,sector=ellipse(east,north,node)
        rings=np.searchsorted(EDGES,rad,side="right")-1
        rings[(rings<0)|(rings>=N)]=-1
        domain=rings>=0
        nodes=np.arange(0,np.ceil(rad.max()*4)/4+.251,.25)
        # Numerical response control only; the target fit uses actual images.
        synthetic=[fftconvolve(sersic_intensity(rad,*p),kernels[b],mode="same") for b,p in zip(BANDS,pars)]
        rec=out["profiles"][name]=dict(node=node,masks={})
        for maskname,mask in original_masks.items():
            prior=g["masks"][maskname]
            before=domain&mask
            if native_boolean_mask_sha256(before)!=prior["support_sha256"]:
                raise ValueError("Annular support replay")
            rr=rings[before]
            for b in BANDS:
                v=np.bincount(rr,weights=images[b][before],minlength=N)
                if not np.allclose(v,prior["bands"][b]["sky"]["zero"]["signed_ring_flux_nMgy"],rtol=1e-10,atol=1e-9):
                    raise ValueError("Annular flux replay")
            use=before&primary
            cov=annular_support(rings,sector,mask&primary,n_rings=N,n_sectors=NS,**out["coverage_thresholds"])
            mr=rec["masks"][maskname]=dict(status="NOT_EVALUATED",coverage=cov,
                original_support_sha256=prior["support_sha256"],support_sha256=native_boolean_mask_sha256(use),
                primary_removed_pixels=int(before.sum()-use.sum()),observed_pixels=int(use.sum()),estimators={})
            if not np.all(cov["eligible"]):
                mr["status"]="BLOCKED_COVERAGE";continue
            print(name,maskname,flush=True)
            observed=np.array([v[use].sum() for v in backgrounds])
            mr["observed_signed_flux_nMgy"]={k:observed-off*use.sum() for k,off in skies.items()}
            comparator=None
            for estimator,part in (("P5.2",None),("P5.3",partition)):
                blocks=block_system(rad,nodes,use,backgrounds,synthetic,[ivars[b] for b in BANDS],
                                    kernels,(x0,y0),partition=part)
                response=blocks["response"]
                prediction=np.column_stack([response[j]@sersic_intensity(nodes,*p) for j,p in enumerate(pars)])
                if not np.allclose(prediction,blocks["signal"],rtol=.003,atol=2e-6):
                    raise ValueError("Finite response replay")
                counts=blocks["counts"]
                if counts.sum()!=use.sum() or not np.allclose((blocks["blank"]*counts[:,None]).sum(axis=0),observed,rtol=1e-10,atol=1e-9):
                    raise ValueError("Spatial flux conservation")
                er=mr["estimators"][estimator]=dict(tile_id=blocks["keys"],counts=counts,
                    block_blank_mean_nMgy_pix=blocks["blank"],block_injected_mean_nMgy_pix=blocks["signal"],
                    formal_mean_variance=blocks["formal"],fits={})
                if estimator=="P5.2": comparator=er
                else: verify_partition(blocks,comparator)
                sigma=np.sqrt(noise[None,:]**2+blocks["formal"])/np.sqrt(counts[:,None]/TILE**2)
                for key,off in skies.items():
                    data=blocks["blank"]-off
                    try: fit=fit_blocks(data,sigma,response,nodes,"joint_soft_l1")
                    except (ValueError,np.linalg.LinAlgError) as exc:
                        er["fits"][key]=dict(recovery_status="BLOCKED_NUMERICAL",reason=str(exc));continue
                    if fit["recovery_status"]=="INTERIOR_FULL_RANK":
                        params=fit["recovered_parameters"]
                        flux=np.array([total(*p,node[2],area) for p in params])
                        mag=22.5-2.5*np.log10(flux)
                        pred=np.column_stack([response[j]@sersic_intensity(nodes,*p) for j,p in enumerate(params)])
                        tail=np.array([1-gammainc(2*p[2],gammaincinv(2*p[2],.5)*(110./p[1])**(1/p[2])) for p in params])
                        fit.update(model_total_nMgy=flux,model_total_AB=mag,model_color_gr=float(mag[0]-mag[1]),
                            model_fraction_outside_110=tail,model_observed_support_flux_nMgy=(pred*counts[:,None]).sum(axis=0),
                            observed_minus_model_support_flux_nMgy=((data-pred)*counts[:,None]).sum(axis=0))
                    er["fits"][key]=fit
            mr["status"]="EVALUATED_NOT_ADOPTED"
    for rel,digest in entries.items():
        if sha(root/rel)!=digest: raise RuntimeError("Original changed: "+rel)
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-spatial-target-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("spatial-target.json",json.dumps(clean(out),indent=2,allow_nan=False))
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)
    return 0


def audit_partition(a,root,out,entries,ann,catalog,pos,sizes,ordinary,width,scale,
                    east,north,images,original_masks,primary,partition):
    """Attribute existing partition to catalogue footprints without changing it."""
    path=a.partition_audit_parent
    if sha(path)!="effc2e7991d6ae0dc4e663c493ec82806cfd508c00c1a3167389c9de80f0c12a":
        raise ValueError("Unexpected frozen spatial target archive")
    parent=read(path,"spatial-target.json")
    if (parent["parent_sha256"]!=out["parent_sha256"] or parent["original_hashes_verified"]!=out["original_hashes_verified"]
        or parent["partition_sha256"]!=out["partition_sha256"] or parent["git_dirty"]
        or parent["science_adopted"] or not parent["originals_unchanged"]):
        raise ValueError("Partition audit lineage mismatch")
    node=np.asarray(ann["profiles"]["median_free"]["node"],float)
    rad,sector=ellipse(east,north,node)
    rings=np.searchsorted(EDGES,rad,side="right")-1
    domain=(rings>=0)&(rings<N)
    use=domain&original_masks["gaia_astrometric"]&primary
    prior=parent["profiles"]["median_free"]["masks"]["gaia_astrometric"]
    if native_boolean_mask_sha256(use)!=prior["support_sha256"] or use.sum()!=prior["observed_pixels"]:
        raise ValueError("Frozen target support mismatch")
    observed=np.array([images[b][use].sum() for b in BANDS])
    if not np.allclose(observed,prior["observed_signed_flux_nMgy"]["zero"],rtol=1e-10,atol=1e-9):
        raise ValueError("Frozen target flux mismatch")
    radii=np.minimum(30./scale,np.maximum(3*width,3*sizes))
    nx=use.shape[1];ny=use.shape[0]
    multiplicity=np.zeros(use.shape,np.int32)
    groups={}
    group_members={}
    footprints=[]
    # Groups are catalogue descriptors, not membership determinations.
    coords=SkyCoord([q["ra_deg"] for q in catalog],[q["dec_deg"] for q in catalog],unit=u.deg,frame="icrs")
    anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
    sep=anchor.separation(coords).arcsec;pa=anchor.position_angle(coords).rad
    cr,_=ellipse(sep*np.sin(pa),sep*np.cos(pa),node)
    for i in np.flatnonzero(ordinary):
        x,y=pos[i];radius=radii[i]
        lx,hx=max(0,int(np.floor(x-radius))),min(nx,int(np.ceil(x+radius))+1)
        ly,hy=max(0,int(np.floor(y-radius))),min(ny,int(np.ceil(y+radius))+1)
        if hx<=lx or hy<=ly: continue
        yy,xx=np.ogrid[ly:hy,lx:hx]
        disk=(xx-x)**2+(yy-y)**2<=radius**2
        sl=np.s_[ly:hy,lx:hx]
        keep=disk&use[sl]
        count=int(keep.sum())
        if not count: continue
        q=catalog[i];typ=str(q["type"]);ref=str(q["ref_cat"])
        multiplicity[sl]+=keep
        labels=("type:"+typ,"ref_cat:"+ref,
            "centroid_inside_110" if cr[i]<110 else "centroid_outside_110",
            "cap30" if radius*scale>=30.-1e-9 else "uncapped",
            "shape_r_ge10" if sizes[i]*scale>=10 else "shape_r_lt10")
        for label in labels:
            if label not in groups: groups[label]=np.zeros(use.shape,bool);group_members[label]=0
            groups[label][sl]|=keep;group_members[label]+=1
        footprints.append((i,sl,keep,dict(objid=int(q["objid"]),ref_cat=ref,ref_id=q["ref_id"],type=typ,
            ra_deg=q["ra_deg"],dec_deg=q["dec_deg"],shape_r_arcsec=float(sizes[i]*scale),
            mask_radius_arcsec=float(radius*scale),center_semimajor_arcsec=float(cr[i]),
            center_offset_arcsec=float(sep[i]),observed_intersection_pixels=count)))
    if not np.array_equal(multiplicity>0,partition&use):
        raise ValueError("Catalogue footprint union failed replay")
    sources=[]
    for i,sl,keep,row in footprints:
        unique=keep&(multiplicity[sl]==1)
        row["unique_pixels"]=int(unique.sum())
        row["intersection_fraction_of_support"]=float(keep.sum()/use.sum())
        row["unique_fraction_of_support"]=float(unique.sum()/use.sum())
        row["intersection_signed_flux_nMgy"]=[float(images[b][sl][keep].sum()) for b in BANDS]
        sources.append(row)
    sources.sort(key=lambda q:q["observed_intersection_pixels"],reverse=True)
    def summary(mask):
        n=np.bincount(rings[mask],minlength=N)
        return dict(n=int(mask.sum()),fraction_of_support=float(mask.sum()/use.sum()),ring_counts=n,
            signed_flux_nMgy=[float(images[b][mask].sum()) for b in BANDS],
            signed_ring_flux_nMgy=[np.bincount(rings[mask],weights=images[b][mask],minlength=N) for b in BANDS])
    out.update(status="DIAGNOSTIC_NOT_ADOPTED",scope="Frozen P5.3 target partition attribution only; no new fit or membership decisions.",
        target_parent_sha256=sha(path),support_sha256=prior["support_sha256"],node=node,
        partition_replay_pass=True,observed_support=summary(use),inside_partition=summary(use&partition),
        outside_partition=summary(use&~partition),multiplicity_histogram=np.bincount(multiplicity[use]),
        catalogue_rows_total=len(catalog),ordinary_rows_total=int(ordinary.sum()),
        intersecting_sources=sources,
        excluded_reference_rows=[dict(objid=int(q["objid"]),ref_cat=q["ref_cat"],ref_id=q["ref_id"],
            type=q["type"],shape_r_arcsec=q["shape_r_arcsec"],ra_deg=q["ra_deg"],dec_deg=q["dec_deg"])
            for q,k in zip(catalog,ordinary) if not k],
        groups={label:dict(source_count=group_members[label],**summary(mask)) for label,mask in groups.items()},
        audit_note="Group unions overlap across labels; per-source intersections are not additive or source flux estimates. Unique pixels mean covered by one disk only, not physically isolated light.")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,3,figsize=(14,5),constrained_layout=True)
    for j,b in enumerate(BANDS):
        v=images[b];lim=max(float(np.percentile(abs(v[use]),95)),1e-8)
        ax[j].imshow(np.arcsinh(v/(lim/8)),origin="lower",cmap="gray",
            vmin=-np.arcsinh(2),vmax=np.arcsinh(8))
        ax[j].contour(rad,levels=[110],colors=["cyan"],linewidths=.7)
        ax[j].contour(partition&use,levels=[.5],colors=["orange"],linewidths=.35)
        ax[j].set_title(b+" / frozen partition")
    m=ax[2].imshow(np.ma.masked_where(~use,multiplicity),origin="lower",cmap="viridis")
    fig.colorbar(m,ax=ax[2],label="Overlapping catalogue disks")
    ax[2].set_title("Native support multiplicity")
    for axes in ax: axes.set(xlabel="Crop x (pixel)",ylabel="Crop y (pixel)")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    for rel,digest in entries.items():
        if sha(root/rel)!=digest: raise RuntimeError("Original changed: "+rel)
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-target-partition-audit-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("target-partition-audit.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("target-partition.png",buf.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    raise SystemExit(main())
