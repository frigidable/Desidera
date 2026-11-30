"""DB01 extended gr observed photometry on native primary pixels.

No mosaic, PSF correction, sky adoption, missing-light replacement or total
extrapolation. Cross-brick source masks are geometric sensitivity controls.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import io
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from astropy.coordinates import SkyCoord
from astropy import units as u
from benchmark_kdg61_psf0 import TARGET, BRICK, RELEASE, REGION, sha, clean
from benchmark_kdg61_annular import ellipse, read, NS
from benchmark_kdg61_aperture import significant_astrometry
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.surveys.legacy import BrickHit, product_for

BANDS=("g","r")
BRICKS=("1485p685","1488p687","1492p685","1495p687","1498p685")
EDGES=np.r_[np.arange(0.,111.,5.),np.arange(120.,301.,10.)]
N=len(EDGES)-1
MASKS=("hard","gaia_astrometric","all_gaia","two_source_stress")


def aggregate(values,labels,keep):
    return np.bincount(labels[keep],weights=None if values is None else values[keep],
                       minlength=N*NS).reshape(N,NS)


def fractions(area,nominal,thresholds):
    ring=area.sum(axis=1)/nominal.sum(axis=1)
    cumulative=area.sum(axis=1).cumsum()/nominal.sum(axis=1).cumsum()
    sectors=area/nominal
    good=(ring>=thresholds["ring_min"])&(cumulative>=thresholds["cumulative_min"])&(
        sectors.min(axis=1)>=thresholds["sector_min"])
    return dict(ring_fraction=ring,cumulative_fraction=cumulative,sector_fraction=sectors,
                eligible=np.logical_and.accumulate(good))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--wide-preflight",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    p.add_argument("--annular-report",type=Path,required=True)
    p.add_argument("--environment-report",type=Path,required=True)
    p.add_argument("--scene-parent",type=Path,help="Explicit outer catalogue footprint stress test on frozen median geometry")
    a=p.parse_args()
    mask_names=MASKS+("outer_catalog_3","outer_catalog_6") if a.scene_parent else MASKS
    root=a.directory.resolve(strict=True)
    pf=json.loads(a.wide_preflight.read_text(encoding="utf-8-sig"))
    ap=read(a.aperture_report,"aperture-report.json")
    ann=read(a.annular_report,"annular-report.json")
    env=read(a.environment_report,"widefield-environment.json")
    expected=env["original_hashes_verified"]
    for r in (ap,ann,env):
        if (tuple(r["target"])!=TARGET or r["release"]!=RELEASE or r["region"]!=REGION
            or r["git_dirty"] or r["science_adopted"] or not r["originals_unchanged"]):
            raise ValueError("Unexpected parent identity")
    if (env["parent_sha256"]!={"preflight":sha(a.wide_preflight),"aperture":sha(a.aperture_report)}
        or ann["parent_sha256"]["aperture"]!=sha(a.aperture_report)
        or ap["original_hashes_verified"]!=ann["original_hashes_verified"]
        or any(ap["original_hashes_verified"][k]!=v for k,v in expected[BRICK].items())
        or set(expected)!=set(BRICKS) or not pf["download"]["complete"]):
        raise ValueError("Parent lineage mismatch")
    parent=None
    if a.scene_parent:
        parent=read(a.scene_parent,"extended-aperture.json")
        if (parent["science_adopted"] or parent["git_dirty"] or not parent["originals_unchanged"]
            or parent["original_hashes_verified"]!=expected
            or parent["parent_sha256"]!={k:sha(v) for k,v in (("preflight",a.wide_preflight),
                ("aperture",a.aperture_report),("annular",a.annular_report),("environment",a.environment_report))}
            or not np.array_equal(parent["edges_arcsec"],EDGES)):
            raise ValueError("Unexpected extended aperture parent")
    entries={r["relative_path"]:r for r in pf["download"]["results"]}
    if len(entries)!=40 or len(pf["download"]["results"])!=40:
        raise ValueError("Unexpected widefield file census")
    for brick in BRICKS:
        h=BrickHit(RELEASE,REGION,brick,0.,0.,0.,0.,{b:1 for b in BANDS})
        for key,digest in expected[brick].items():
            kind,b=key.split(":")
            rel=product_for(h,kind,None if b=="None" else b).relative_path
            if entries[rel]["sha256"]!=digest or sha(root/rel)!=digest:
                raise ValueError("Original hash mismatch: "+rel)
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,geometry_adopted=False,
        target=TARGET,release=RELEASE,region=REGION,band_order=BANDS,z_status=ann["z_status"],
        git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        parent_sha256={k:sha(v) for k,v in (("preflight",a.wide_preflight),("aperture",a.aperture_report),
            ("annular",a.annular_report),("environment",a.environment_report))},
        original_hashes_verified=expected,
        ownership="NPRIMARY clear in both bands; approximate native pixel areas. No exact spherical union, interpolation or mosaic.",
        masks_note="Union of source coordinates across all five native catalogs, with no cross-matching or membership inference; duplicate disks are Boolean OR. All Gaia and two-source stress are sensitivity cases. Native warning bits other than hard validity and NPRIMARY are not target vetoes.",
        geometry_note="Frozen median and fixed DESIDERA shapes, plus q=.72 PA=53.1 deg literature-inspired shape centered on original target, not a reconstruction of Subaru catalog centroid or light profile.",
        sky_note="Zero and frozen full outer constant/plane fits for both environment recipes. Coefficients in nMgy/arcsec2; no fit or correction adoption here. Sky uncertainties not propagated.",
        variance_note="Formal independent IVAR sums only, no calibrated covariance.",
        coverage_note="Approximate geometric area relative to ideal tangent-plane ellipse, not area-filled flux; contiguous eligibility from existing thresholds. Retain signed observed sums even where coverage is blocked.",
        psf_corrected=False,masked_flux_reconstructed=False,covariance_calibrated=False,
        coverage_thresholds=ann["coverage_thresholds"],edges_arcsec=EDGES,bricks={},profiles={})
    if out["git_dirty"]:
        raise ValueError("Clean checkout required")
    nodes={k:np.asarray(ann["profiles"][k]["node"],float) for k in ("median_free","fixed_seed")}
    nodes["subaru_shape_control"]=np.array([0.,0.,.72,53.1])
    # Keep identical crop extent and original masks for exact replay.
    max_extent=max(np.hypot(*v[:2])+EDGES[-1] for v in nodes.values())
    if parent is not None:
        nodes={"median_free":nodes["median_free"]}
        if not np.array_equal(nodes["median_free"],parent["profiles"]["median_free"]["node"]):
            raise ValueError("Median geometry mismatch")
        out.update(scene_parent_sha256=sha(a.scene_parent),
            outer_scene_policy="Sky-coordinate union of ALL catalog rows with centroid outside median ellipse a=110 arcsec, excluding target SGA and M81 IDs; disks max(3 or 6 reference FWHM,3 shape_r), capped at 30 arcsec as a stress test. Only pixels outside a=110 affected; not membership classification. No warning-bit changes, no flux filling.",
            outer_scene_tile_policy="32x32 crop-aligned native tiles entirely inside one broad elliptical bin and one sector, >=65% eligible common support; paired g/r medians and means, descriptive only.",
            outer_scene_edges_arcsec=[110.,140.,180.,220.,250.,300.])
    skies={"zero":np.zeros((3,2))}
    for key in ("sky_environment_3","sky_environment_6"):
        ctrl=env["environment_controls"][key]["full_outer_fit"]
        if ctrl["status"]!="DIAGNOSTIC_NOT_ADOPTED" or ctrl["target_center_hull_clearance_arcsec"]<max_extent:
            raise ValueError("Extended aperture outside environment hull")
        for mode in ("constant","plane"):
            skies[key+"_"+mode]=np.asarray(ctrl["models"][mode]["coefficients"],float)
    out["sky_coefficients_nMgy_arcsec2"]=skies
    width_arcsec=float(ap["mask_fwhm_reference_pix"]*ap["pixel_scale_arcsec"])
    anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
    def load(brick,b):
        f=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b,
            hash_inputs=True,require_explicit_bunit=True)
        got=dict(f.source_evidence["local_hashes"])
        if got!={k:expected[brick][f"{k}:{None if k=='maskbits' else b}"] for k in ("image","invvar","nexp","maskbits")}:
            raise ValueError("Native quartet hash mismatch")
        if f.native_grid_fingerprint!=env["bricks"][brick]["bands"][b]["grid_id"]:
            raise ValueError("Widefield WCS mismatch")
        return f
    # First collect sky coordinates to propagate masks across brick edges.
    src=[];outer_src=[]
    for brick in BRICKS:
        print(f"{brick}: source mask census",flush=True)
        f=load(brick,"g")
        m=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=f,
                                  include_nonprimary=True)
        if m.source_sha256!=expected[brick]["tractor:None"]:
            raise ValueError("Tractor hash mismatch")
        for s in m.rows:
            gaia=s["type"]=="PSF" and s["ref_cat"]=="G3"
            stress=brick==BRICK and s["objid"] in (2419,2245)
            if parent is not None and not (s["ref_cat"]=="L4" and s["ref_id"] in (5054042,5022052)):
                outer_src.append(dict(brick=brick,objid=s["objid"],ra=s["ra_deg"],dec=s["dec_deg"],
                    type=s["type"],ref_cat=s["ref_cat"],ref_id=s["ref_id"],
                    shape_r_arcsec=max(0.,float(s["shape_r_arcsec"] or 0.))))
            if not (gaia or stress):
                continue
            r=3*width_arcsec
            if stress:
                r=max(r,3*max(0.,float(s["shape_r_arcsec"] or 0.)))
            src.append(dict(brick=brick,objid=s["objid"],ra=s["ra_deg"],dec=s["dec_deg"],
                radius_arcsec=r,gaia=gaia,astrometric=bool(gaia and significant_astrometry(s)),stress=stress))
        del m,f
    if sum(s["stress"] for s in src)!=2:
        raise ValueError("Expected two scene stress identities")
    out["mask_sources"]=src
    coords=SkyCoord([s["ra"] for s in src],[s["dec"] for s in src],unit=u.deg,frame="icrs")
    # Keep every position that could intersect a target aperture, with padding.
    keep=anchor.separation(coords).arcsec<=max_extent+np.array([s["radius_arcsec"] for s in src])+3.
    src=[s for s,k in zip(src,keep) if k]
    coords=coords[keep]
    out["mask_sources_near_target"]=src
    if parent is not None:
        oc=SkyCoord([s["ra"] for s in outer_src],[s["dec"] for s in outer_src],unit=u.deg,frame="icrs")
        dist=anchor.separation(oc).arcsec;angle=anchor.position_angle(oc).rad
        rr,_=ellipse(dist*np.sin(angle),dist*np.cos(angle),nodes["median_free"])
        sel=(rr>=110.)&(dist<=max_extent+33.)
        outer_src=[dict(s,centroid_semimajor_arcsec=float(a0)) for s,a0,k in zip(outer_src,rr,sel) if k]
        oc=oc[sel]
        out["outer_scene_sources"]=outer_src
    shape=(N,NS)
    def empty():
        return dict(area=np.zeros(shape),n=np.zeros(shape,dtype=np.int64),
            basis=np.zeros((3,N,NS)),flux=np.zeros((2,N,NS)),variance=np.zeros((2,N,NS)))
    acc={k:{"primary_area":np.zeros(shape),"masks":{m:empty() for m in mask_names}} for k in nodes}
    for brick in BRICKS:
        print(f"{brick}: measure native annuli",flush=True)
        frames=[load(brick,b) for b in BANDS]
        g,r=frames
        if g.native_grid_fingerprint!=r.native_grid_fingerprint:
            raise ValueError("Common gr grid mismatch")
        primary=~g.mask_reasons["NPRIMARY"]
        if not np.array_equal(primary,~r.mask_reasons["NPRIMARY"]):
            raise ValueError("Common ownership mismatch")
        if native_boolean_mask_sha256(primary)!=env["bricks"][brick]["primary_sha256"]:
            raise ValueError("Ownership receipt mismatch")
        wcs=g.wcs;area=float(g.local_pixel_area_arcsec2)
        ny,nx=g.shape
        # WCS-derived bounding box for a 320 arcsec circle, padded by 8 px.
        # Check membership on the actual native grid in row chunks below.
        tx,ty=map(float,wcs.all_world2pix(*TARGET,0))
        pad=int(np.ceil((max_extent+5.)/np.sqrt(area)))+8
        x0,x1=max(0,int(np.floor(tx))-pad),min(nx,int(np.ceil(tx))+pad+1)
        y0,y1=max(0,int(np.floor(ty))-pad),min(ny,int(np.ceil(ty))+pad+1)
        row=out["bricks"][brick]=dict(window_xyxy=[x0,y0,x1,y1],area_arcsec2=area,profiles={})
        if x1<=x0 or y1<=y0:
            row["status"]="OUTSIDE_BOUNDING_BOX"
            del frames,g,r,primary
            continue
        sl=np.s_[y0:y1,x0:x1]
        hard=(g.valid[sl]&r.valid[sl]&primary[sl])
        xp,yp=wcs.world_to_pixel(coords)
        pos=np.column_stack((xp-x0,yp-y0))
        radii=np.array([s["radius_arcsec"] for s in src])/np.sqrt(area)
        def veto(key):
            sel=np.array([s[key] for s in src],bool)
            return circle_union(hard.shape,pos[sel],radii[sel])
        ast=veto("astrometric")
        masks={"hard":hard,"gaia_astrometric":hard&~ast,
               "all_gaia":hard&~veto("gaia"),"two_source_stress":hard&~ast&~veto("stress")}
        row["mask_sha256"]={k:native_boolean_mask_sha256(v) for k,v in masks.items()}
        if parent is not None:
            if row["mask_sha256"]!=parent["bricks"][brick]["mask_sha256"]:
                raise ValueError("Frozen masks failed replay: "+brick)
            ox,oy=wcs.world_to_pixel(oc)
            op=np.column_stack((ox-x0,oy-y0))
            row["outer_scene_disk_sha256"]={}
            for factor in (3,6):
                radii_outer=np.minimum(30.,np.maximum(factor*width_arcsec,3*np.array([s["shape_r_arcsec"] for s in outer_src])))/np.sqrt(area)
                disk=circle_union(hard.shape,op,radii_outer)
                key=f"outer_catalog_{factor}"
                row["outer_scene_disk_sha256"][key]=native_boolean_mask_sha256(disk)
                masks[key]=masks["gaia_astrometric"]&~disk
            row["outer_scene_tiles"]=[]
        local={k:{"primary_area":np.zeros(shape),"masks":{m:empty() for m in mask_names}} for k in nodes}
        for y in range(y0,y1,128):
            yy,xx=np.mgrid[y:min(y+128,y1),x0:x1]
            c=wcs.pixel_to_world(xx,yy).icrs
            sep=anchor.separation(c).arcsec;pa=anchor.position_angle(c).rad
            east,north=sep*np.sin(pa),sep*np.cos(pa)
            chunk=np.s_[y:min(y+128,y1),x0:x1]
            msl=np.s_[y-y0:min(y+128,y1)-y0,:]
            basis=(np.full(sep.shape,area),east*area/650.,north*area/650.)
            for k,node in nodes.items():
                rad,sector=ellipse(east,north,node)
                ring=np.searchsorted(EDGES,rad,side="right")-1
                inside=(ring>=0)&(ring<N)
                labels=ring*NS+sector
                # A clipped computational boundary inside the frame is not
                # allowed to cut through the requested ellipse.
                if ((x0>0 and np.any(inside[:,0])) or (x1<nx and np.any(inside[:,-1]))
                    or (y==y0 and y0>0 and np.any(inside[0]))
                    or (y+len(yy)==y1 and y1<ny and np.any(inside[-1]))):
                    raise ValueError("Computational window truncates ellipse")
                local[k]["primary_area"]+=aggregate(None,labels,inside&primary[chunk])*area
                for m,mask in masks.items():
                    use=inside&mask[msl]
                    if m.startswith("outer_catalog_"):
                        use|=inside&(rad<110.)&masks["gaia_astrometric"][msl]
                    t=local[k]["masks"][m]
                    n=aggregate(None,labels,use)
                    t["n"]+=n;t["area"]+=n*area
                    for j,v in enumerate(basis):
                        t["basis"][j]+=aggregate(v,labels,use)
                    for j,f in enumerate(frames):
                        t["flux"][j]+=aggregate(f.image_nMgy[chunk],labels,use)
                        # Avoid divide-by-zero outside observed support.
                        variance=np.zeros(use.shape)
                        variance[use]=1/f.invvar_nMgy2[chunk][use]
                        t["variance"][j]+=aggregate(variance,labels,use)
                    if parent is not None and m in ("gaia_astrometric","outer_catalog_3","outer_catalog_6"):
                        edges=np.asarray(out["outer_scene_edges_arcsec"])
                        broad=np.searchsorted(edges,rad,side="right")-1
                        lab=broad*NS+sector
                        for yy0 in range(0,len(yy)-31,32):
                            for xx0 in range(0,rad.shape[1]-31,32):
                                ts=np.s_[yy0:yy0+32,xx0:xx0+32]
                                b0=int(broad[yy0,xx0]);s0=int(sector[yy0,xx0])
                                if not 0<=b0<len(edges)-1 or not np.all(lab[ts]==b0*NS+s0):
                                    continue
                                use1=use[ts];nn=int(use1.sum())
                                if nn<.65*32**2:
                                    continue
                                row["outer_scene_tiles"].append(dict(mask=m,bin=b0,sector=s0,
                                    tile_xy_pix=[x0+xx0,y+yy0],n=nn,
                                    mean=[float(np.mean(f.image_nMgy[chunk][ts][use1])/area) for f in frames],
                                    median=[float(np.median(f.image_nMgy[chunk][ts][use1])/area) for f in frames]))
        row["profiles"]=local
        if parent is not None:
            for m in MASKS:
                v=local["median_free"]["masks"][m]
                old=parent["bricks"][brick]["profiles"]["median_free"]["masks"][m]
                for field in ("n","area","flux","basis","variance"):
                    if not np.allclose(v[field],old[field],rtol=1e-10,atol=1e-10):
                        raise ValueError("Native baseline replay failed: "+brick+"/"+m+"/"+field)
            for m in ("outer_catalog_3","outer_catalog_6"):
                v=local["median_free"]["masks"][m]
                base=local["median_free"]["masks"]["gaia_astrometric"]
                if not np.array_equal(v["n"][:22],base["n"][:22]) or not np.array_equal(v["flux"][:,:22],base["flux"][:,:22]):
                    raise ValueError("Inner 110 arcsec changed by outer mask")
        for k,t in local.items():
            acc[k]["primary_area"]+=t["primary_area"]
            for m,v in t["masks"].items():
                for field,value in v.items():
                    acc[k]["masks"][m][field]+=value
        del frames,g,r,f,primary,hard,masks,ast
    old_i=int(np.flatnonzero(EDGES[1:]==110.)[0])
    for k,node in nodes.items():
        nom=np.broadcast_to((np.pi*node[2]*np.diff(EDGES**2)/NS)[:,None],shape)
        t=out["profiles"][k]=dict(node=node,nominal_sector_area_arcsec2=nom,
            primary_area_arcsec2=acc[k]["primary_area"],masks={})
        for m,v in acc[k]["masks"].items():
            cov=fractions(v["area"],nom,out["coverage_thresholds"])
            a1=v["area"].sum(axis=1)
            t1=t["masks"][m]=dict(coverage=cov,**v,sky={})
            for name,co in skies.items():
                corr=v["flux"]-np.einsum("ib,irs->brs",co,v["basis"])
                flux=corr.sum(axis=2);cum=flux.cumsum(axis=1)
                mean=np.divide(flux,a1,out=np.full_like(flux,np.nan),where=a1>0)
                color=np.full(N,np.nan)
                ok=(cum[0]>0)&(cum[1]>0)
                color[ok]=-2.5*np.log10(cum[0,ok]/cum[1,ok])
                t1["sky"][name]=dict(signed_sector_flux_nMgy=corr,
                    signed_ring_flux_nMgy=flux,signed_ring_mean_nMgy_arcsec2=mean,
                    signed_cumulative_observed_flux_nMgy=cum,observed_color_gr=color)
            if k in ann["profiles"] and m in ann["profiles"][k]["masks"]:
                prior=np.array([ann["profiles"][k]["masks"][m]["bands"][b]["sky"]["zero"]
                    ["signed_cumulative_observed_flux_nMgy"][-1] for b in BANDS])
                now=t1["sky"]["zero"]["signed_cumulative_observed_flux_nMgy"][:,old_i]
                t1["comparison_110_arcsec"]=dict(prior=prior,new=now,delta=now-prior,
                    note="Different source-mask census and primary ownership; not exact replay.")
    if parent is not None:
        baseline=out["profiles"]["median_free"]["masks"]["gaia_astrometric"]
        out["outer_scene_accounting"]={}
        for m in ("outer_catalog_3","outer_catalog_6"):
            v=out["profiles"]["median_free"]["masks"][m]
            out["outer_scene_accounting"][m]=dict(
                removed_observed_area_arcsec2=baseline["area"]-v["area"],
                removed_observed_signed_flux_nMgy=baseline["flux"]-v["flux"],
                note="Same frozen geometry and sky-independent observed support decomposition, not source-model flux or membership evidence.")
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
    mid=(EDGES[:-1]+EDGES[1:])/2
    for j,b in enumerate(BANDS):
        for name in (("gaia_astrometric","outer_catalog_3","outer_catalog_6") if parent is not None else ("zero","sky_environment_3_constant","sky_environment_6_constant")):
            t=(out["profiles"]["median_free"]["masks"][name]["sky"]["zero"] if parent is not None else out["profiles"]["median_free"]["masks"]["gaia_astrometric"]["sky"][name])
            ax[0,j].plot(mid,t["signed_ring_mean_nMgy_arcsec2"][j],label=name)
            ax[1,j].plot(EDGES[1:],t["signed_cumulative_observed_flux_nMgy"][j],label=name)
        ax[0,j].set_yscale("symlog",linthresh=.002)
        ax[0,j].axhline(0,color="gray",lw=.7)
        ax[0,j].set(ylabel="Signed nMgy / arcsec²",title=b)
        ax[1,j].set_ylabel("Signed observed nMgy")
        for axes in ax[:,j]:
            axes.set_xlabel("Semi-major axis (arcsec)")
            axes.axvline(110,color="gray",ls="--",lw=.7)
        ax[0,j].legend(fontsize=7)
    fig.suptitle("KDG 61 extended native observed light — not an asymptotic measurement")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    for rel,r in entries.items():
        if sha(root/rel)!=r["sha256"]:
            raise RuntimeError("Original changed: "+rel)
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix="benchmark-outer-scene" if parent is not None else "benchmark-extended-aperture"
    member="outer-scene.json" if parent is not None else "extended-aperture.json"
    dest=root/f"{prefix}-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr(member,json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("extended-profiles.png",buf.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
