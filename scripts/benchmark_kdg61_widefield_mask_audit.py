"""DB01 widefield mask-attribution audit. No sky adoption or source removal.

Replays frozen hard and sky masks before testing geometric alternatives.
Radius caps are stress tests only, not validated background selections.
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
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.surveys.legacy import BrickHit, product_for

BANDS=("g","r")
BRICKS=("1485p685","1488p687","1492p685","1495p687","1498p685")
EDGES=np.array([0.,110.,140.,180.,300.,350.,450.,550.,650.])
N=len(EDGES)-1
NS=8
TILE=64
ENV_RECIPES=("sky_environment_3","sky_environment_6")
M81_ID=5022052
M81_ICRS=(148.888208333333,69.0653055555556)

FLAGS=("BRIGHT","MEDIUM","GALAXY","CLUSTER")
RECIPES=("hard","sky_flags_only","catalog_3_only","sky_catalog_3","sky_catalog_6",
         "sky_catalog_3_cap30arcsec","sky_catalog_3_cap60arcsec")


def stats(v):
    if not len(v):
        return dict(n=0,sum=0.,mean=None,median=None,mad_sigma=None)
    med=float(np.median(v))
    return dict(n=int(len(v)),sum=float(v.sum()),mean=float(v.mean()),
                median=med,mad_sigma=float(1.4826*np.median(abs(v-med))))


def environment_controls(out,recipe):
    """Fixed spatial holdouts, descriptive only; no correction is adopted."""
    from scipy.optimize import least_squares
    from scipy.spatial import ConvexHull
    rows=[(brick,t) for brick,row in out["bricks"].items()
          for t in row["recipes"][recipe]["tiles"] if t["ring"]>=3]
    xy=np.array([t["center_east_north_arcsec"] for _,t in rows],float).reshape(-1,2)
    if len(xy)<30:
        return dict(status="BLOCKED_INSUFFICIENT_TILES",n=len(xy))
    y=np.array([[t["bands"][b]["mean"] for b in BANDS] for _,t in rows])
    sector=np.array([t["sector"] for _,t in rows])
    ring=np.array([t["ring"] for _,t in rows])
    brick=np.array([k for k,_ in rows])
    outer=ring>=5
    inner=ring==3
    # Compare zero/constant/plane with complete azimuth-sector or brick holdouts.
    # Whole sector/brick withheld; all fitted data are outside 350 arcsec.
    X=np.column_stack((np.ones(len(xy)),xy/650.))
    def score(res):
        return dict(n=len(res),median=np.median(res,axis=0),
                    mae=np.mean(abs(res),axis=0),rms=np.sqrt(np.mean(res**2,axis=0))) if len(res) else dict(n=0)
    def trial(train,test):
        if train.sum()<24 or test.sum()<1 or np.linalg.matrix_rank(X[train])<3:
            return dict(status="BLOCKED_TRAIN_OR_TEST")
        hull=ConvexHull(xy[train]).equations
        center_clearance=float(np.min(-hull[:,2]/np.linalg.norm(hull[:,:2],axis=1)))
        center=np.median(y[train],axis=0)
        scale=1.4826*np.median(abs(y[train]-center),axis=0)
        if np.any(scale<=0):
            return dict(status="BLOCKED_SCALE")
        out1=dict(status="DIAGNOSTIC_NOT_ADOPTED",train_count=int(train.sum()),
            test_count=int(test.sum()),target_center_hull_clearance_arcsec=center_clearance,
            target_disk_140_inside_hull=bool(center_clearance>=140),models={})
        for name in ("zero","constant","plane"):
            co=np.zeros((3,2))
            if name=="constant":
                co[0]=center
            elif name=="plane":
                for j in range(2):
                    f=least_squares(lambda v:(X[train]@v-y[train,j])/scale[j],
                        [center[j],0.,0.],loss="soft_l1",f_scale=2.)
                    if not f.success:
                        return dict(status="BLOCKED_PLANE_OPTIMIZATION")
                    co[:,j]=f.x
            delta=y-X@co
            out1["models"][name]=dict(coefficients=co,train=score(delta[train]),
                test=score(delta[test]),inner_180_300=score(delta[inner]),
                center_prediction_nMgy_arcsec2=co[0])
        return out1
    result=dict(status="DIAGNOSTIC_NOT_ADOPTED",outer_sector_counts=np.bincount(sector[outer],minlength=NS),
        outer_count=int(outer.sum()),inner_count=int(inner.sum()),
        full_outer_fit=trial(outer,inner),sector_holdouts={},brick_holdouts={})
    # full_outer_fit's test is the inner annulus; it is not independent sky truth.
    for k in range(NS):
        result["sector_holdouts"][str(k)]=trial(outer&(sector!=k),outer&(sector==k))
    for k in BRICKS:
        result["brick_holdouts"][k]=trial(outer&(brick!=k),outer&(brick==k))
    return result


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--wide-preflight",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    p.add_argument("--widefield-report",type=Path,required=True)
    p.add_argument("--environment-parent",type=Path,
                   help="Explicit M81-only catalogue disk exception diagnostic, not sky adoption")
    a=p.parse_args()
    recipes=("hard","sky_catalog_3","sky_catalog_6")+ENV_RECIPES if a.environment_parent else RECIPES
    root=a.directory.resolve(strict=True)
    pf=json.loads(a.wide_preflight.read_text(encoding="utf-8-sig"))
    with zipfile.ZipFile(a.aperture_report) as z:
        ap=json.loads(z.read("aperture-report.json"))
    if (pf["release"]!=RELEASE or pf["region"]!=REGION or
        tuple(pf["bands"])!=BANDS or pf["science_adopted"] or pf["git_dirty"] or
        not pf["download"]["complete"] or pf["field"]["width_arcmin"]!=24 or
        (pf["field"]["ra_deg"],pf["field"]["dec_deg"])!=TARGET or
        len(pf["coverage"])!=2*len(BRICKS) or
        {(c["brick"],c["band"]) for c in pf["coverage"]}!={(k,b) for k in BRICKS for b in BANDS}):
        raise ValueError("Unexpected widefield preflight")
    if (tuple(ap["target"])!=TARGET or ap["brick"]!=BRICK or ap["release"]!=RELEASE
        or ap["region"]!=REGION or ap["science_adopted"] or ap["git_dirty"]
        or not ap["originals_unchanged"]):
        raise ValueError("Unexpected aperture parent")
    entries={r["relative_path"]:r for r in pf["download"]["results"]}
    if len(entries)!=len(pf["download"]["results"]) or len(entries)!=40:
        raise ValueError("Unexpected widefield receipt paths")
    expected={}
    for brick in BRICKS:
        h=BrickHit(RELEASE,REGION,brick,0.,0.,0.,0.,{b:1 for b in BANDS})
        expected[brick]={}
        for kind in ("image","invvar","nexp","maskbits","tractor"):
            for b in ((None,) if kind in ("maskbits","tractor") else BANDS):
                rel=product_for(h,kind,b).relative_path
                r=entries[rel]
                if r["state"] not in ("DOWNLOADED","REUSED_LOCAL_UNVERIFIED") or sha(root/rel)!=r["sha256"]:
                    raise ValueError("Original receipt mismatch: "+rel)
                key=f"{kind}:{b}"
                expected[brick][key]=r["sha256"]
                if brick==BRICK and ap["original_hashes_verified"][key]!=r["sha256"]:
                    raise ValueError("Original main brick differs from aperture parent")
    with zipfile.ZipFile(a.widefield_report) as z:
        old=json.loads(z.read("widefield-report.json"))
    if (old["git_dirty"] or old["science_adopted"] or not old["originals_unchanged"]
        or old["original_hashes_verified"]!=expected
        or old["parent_sha256"]!={"preflight":sha(a.wide_preflight),"aperture":sha(a.aperture_report)}
        or not np.array_equal(old["edges_arcsec"],EDGES)):
        raise ValueError("Unexpected parent widefield receipt")
    env_parent=None
    if a.environment_parent:
        with zipfile.ZipFile(a.environment_parent) as z:
            env_parent=json.loads(z.read("widefield-mask-audit.json"))
        if (env_parent["git_dirty"] or env_parent["science_adopted"] or not env_parent["originals_unchanged"]
            or env_parent["original_hashes_verified"]!=expected
            or env_parent["widefield_report_sha256"]!=sha(a.widefield_report)
            or env_parent["parent_sha256"]!=old["parent_sha256"]):
            raise ValueError("Unexpected environment parent")
    repo=Path(__file__).resolve().parent.parent
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,
        target=TARGET,release=RELEASE,region=REGION,band_order=BANDS,
        git_commit=subprocess.check_output(["git","-C",str(repo),"rev-parse","HEAD"],text=True).strip(),
        git_dirty=bool(subprocess.check_output(["git","-C",str(repo),"status","--porcelain"],text=True).strip()),
        parent_sha256={"preflight":sha(a.wide_preflight),"aperture":sha(a.aperture_report)},
        original_hashes_verified=expected,
        ownership="Native NPRIMARY clear in both bands; survey ownership convention. No exact spherical union or proof of zero boundary discrepancy; areas approximate at local WCS scale.",
        radial_geometry="Circular ICRS angular separation from original benchmark center; PA sectors east of north.",
        mask_policy="hard=primary common gr validity; sky recipes additionally reject BRIGHT/MEDIUM/GALAXY/CLUSTER and all local Tractor disks max(k*reference_FWHM,3*shape_r). Sky-only, not target membership. Neighbor catalogs not merged.",
        widefield_report_sha256=sha(a.widefield_report),
        width_reference_pix=float(ap["mask_fwhm_reference_pix"]),
        cap_policy="30 and 60 arcsec caps on catalogue disk radii only; sky-only sensitivity, not a clean-sky declaration; native warning bits unchanged.",
        tile_policy="Complete 64x64 native tiles, >=65% eligible support, all pixels of the tile inside one radial interval and one sector; no residual-based selection.",
        interpretation="Raw signed intensities. No sky model, no overlap offset fitting, no statistical independence, no cross-brick PSF transfer, no science photometry.",
        edges_arcsec=EDGES,sector_edges_deg=np.arange(NS+1)*360/NS,
        tile_size_pix=TILE,bricks={},aggregate={})
    if env_parent is not None:
        out.update(environment_parent_sha256=sha(a.environment_parent),
            environment_policy="Only L4 REF_ID 5022052 M81 giant circular disk is omitted; all other catalogue disks and native warning flags retained. Returned pixels are environment probes, not clean sky.",
            environment_m81_icrs=M81_ICRS,
            environment_model_policy="Raw native tile means; constant median and robust plane with fixed leave-one-sector/brick holdouts outside 350 arcsec; no correction adoption; inner 180–300 arcsec is descriptive only.")
    if out["git_dirty"]:
        raise ValueError("Clean checkout required")
    anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
    owned_area=np.zeros((N,NS));full_area=np.zeros((N,NS))
    aggregate={k:dict(area=np.zeros((N,NS)),n=np.zeros((N,NS),int),
                      flux={b:np.zeros((N,NS)) for b in BANDS}) for k in recipes}
    plot_tiles=[]
    for brick in BRICKS:
        print(f"{brick}: validating native gr and ownership",flush=True)
        images={};hard=None;sky=None;primary=None;flag_masks={}
        catalog=None
        row=out["bricks"][brick]=dict(bands={},recipes={})
        for b in BANDS:
            frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b,
                hash_inputs=True,require_explicit_bunit=True)
            got=dict(frame.source_evidence["local_hashes"])
            if got!={k:expected[brick][f"{k}:{None if k=='maskbits' else b}"] for k in ("image","invvar","nexp","maskbits")}:
                raise ValueError("Native quartet hash mismatch")
            own=~frame.mask_reasons["NPRIMARY"]
            flags=np.zeros(frame.shape,bool)
            for flag in FLAGS:
                if flag in frame.mask_reasons:
                    bit=frame.mask_reasons[flag]
                    flags|=bit
                    if flag not in flag_masks:
                        flag_masks[flag]=bit.copy()
                    else:
                        flag_masks[flag]|=bit
            if b=="g":
                grid=frame.native_grid_fingerprint;wcs=frame.wcs
                area=float(frame.local_pixel_area_arcsec2);scale=np.sqrt(area)
                primary=own.copy()
                matcher=read_native_tractor_gaia(root,release=RELEASE,region=REGION,
                    brick=brick,frame=frame,include_nonprimary=True)
                if matcher.source_sha256!=expected[brick]["tractor:None"]:
                    raise ValueError("Native Tractor hash mismatch")
                pos=np.asarray(matcher.pixel_positions).copy()
                sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale for s in matcher.rows])
                row["catalog_rows"]=len(matcher.rows)
                catalog=list(matcher.rows)
                del matcher
            elif grid!=frame.native_grid_fingerprint or not np.array_equal(primary,own):
                raise ValueError("Common gr grid/ownership mismatch")
            valid=frame.valid&own
            hard=valid if hard is None else hard&valid
            safe=valid&~flags
            sky=safe if sky is None else sky&safe
            images[b]=frame.image_nMgy
            row["bands"][b]=dict(grid_id=frame.native_grid_fingerprint,hashes=got)
            del frame,own,flags,valid,safe
        ny,nx=primary.shape
        # Chunked sky coordinates; retain only ring-sector integer labels.
        labels=np.full((ny,nx),-1,np.int16)
        for y in range(0,ny,128):
            yy,xx=np.mgrid[y:min(y+128,ny),0:nx]
            c=wcs.pixel_to_world(xx,yy).icrs
            r=anchor.separation(c).arcsec
            pa=anchor.position_angle(c).deg%360
            ir=np.searchsorted(EDGES,r,side="right")-1
            iq=np.floor(pa/(360/NS)).astype(int)%NS
            labels[y:y+len(yy)]=np.where((ir>=0)&(ir<N),ir*NS+iq,-1)
        inside=labels>=0
        def census(mask):
            return np.bincount(labels[inside&mask],minlength=N*NS).reshape(N,NS)
        row["pixel_area_arcsec2"]=area
        row["in_frame_counts"]=census(np.ones(primary.shape,bool))
        row["primary_counts"]=census(primary)
        owned_area+=row["primary_counts"]*area
        full_area+=row["in_frame_counts"]*area
        row["primary_sha256"]=native_boolean_mask_sha256(primary)
        row["warning_bit_excluded_counts"]={k:census(hard&v) for k,v in flag_masks.items()}
        row["all_warning_bits_excluded_counts"]=census(hard&~sky)
        radius3=np.maximum(3*out["width_reference_pix"],3*sizes)
        radius6=np.maximum(6*out["width_reference_pix"],3*sizes)
        disk3=circle_union(primary.shape,pos,radius3)
        disk6=circle_union(primary.shape,pos,radius6)
        row["catalog_disk3_excluded_counts"]=census(hard&disk3)
        row["catalog_disk6_excluded_counts"]=census(hard&disk6)
        # Individually measure large disk footprints, without assigning additive
        # contributions to overlapping masks or assuming source membership.
        row["large_disks"]=[]
        outer=hard&(labels>=5*NS)
        for i in np.flatnonzero(radius3*scale>=30.):
            x,y=pos[i];radius=radius3[i]
            lx,hx=max(0,int(np.floor(x-radius))),min(nx,int(np.ceil(x+radius))+1)
            ly,hy=max(0,int(np.floor(y-radius))),min(ny,int(np.ceil(y+radius))+1)
            count=0;sector_counts=np.zeros(NS,int)
            if hx>lx and hy>ly:
                sy,sx=np.ogrid[ly:hy,lx:hx]
                disk=(sx-x)**2+(sy-y)**2<=radius**2
                cut=np.s_[ly:hy,lx:hx]
                keep=disk&outer[cut]
                count=int(keep.sum())
                sector_counts=np.bincount(labels[cut][keep]%NS,minlength=NS)
            cat=catalog[i]
            row["large_disks"].append(dict(objid=cat["objid"],ref_cat=cat["ref_cat"],
                ref_id=cat["ref_id"],type=cat["type"],ra_deg=cat["ra_deg"],dec_deg=cat["dec_deg"],
                shape_r_arcsec=cat["shape_r_arcsec"],mask_radius_arcsec=float(radius*scale),
                outer_hard_pixels_excluded=count,outer_sector_counts=sector_counts))
        row["large_disks"].sort(key=lambda q:q["outer_hard_pixels_excluded"],reverse=True)
        m81=np.array([q["ref_cat"]=="L4" and q["ref_id"]==M81_ID for q in catalog])
        if env_parent is not None:
            required=int(brick in ("1488p687","1495p687"))
            if int(m81.sum())!=required:
                raise ValueError("Unexpected M81 catalog census: "+brick)
            for q in [cat for cat,k in zip(catalog,m81) if k]:
                if not np.allclose([q["ra_deg"],q["dec_deg"]],M81_ICRS,rtol=0,atol=1e-8) or q["shape_r_arcsec"]!=810.:
                    raise ValueError("M81 identity mismatch")
            row["environment_source_objids"]=[int(q["objid"]) for q,k in zip(catalog,m81) if k]
        for recipe in recipes:
            print(f"  {recipe}",flush=True)
            if recipe=="hard":
                valid=hard
            elif recipe=="sky_flags_only":
                valid=sky
            elif recipe=="catalog_3_only":
                valid=hard&~disk3
            elif recipe=="sky_catalog_3":
                valid=sky&~disk3
            elif recipe=="sky_catalog_6":
                valid=sky&~disk6
            elif recipe in ENV_RECIPES:
                radii=radius3 if recipe.endswith("_3") else radius6
                valid=sky&~circle_union(primary.shape,pos[~m81],radii[~m81])
            else:
                cap=30. if recipe.endswith("cap30arcsec") else 60.
                valid=sky&~circle_union(primary.shape,pos,np.minimum(radius3,cap/scale))
            v=valid&inside
            counts=census(v)
            rr=row["recipes"][recipe]=dict(counts=counts,support_sha256=native_boolean_mask_sha256(v),
                                           by_ring_sector=[],tiles=[])
            if recipe in ("hard","sky_catalog_3","sky_catalog_6"):
                prior=old["bricks"][brick]["recipes"][recipe]
                if rr["support_sha256"]!=prior["support_sha256"] or not np.array_equal(counts,prior["counts"]):
                    raise ValueError("Original mask replay failed: "+brick+"/"+recipe)
                if env_parent is not None and rr["support_sha256"]!=env_parent["bricks"][brick]["recipes"][recipe]["support_sha256"]:
                    raise ValueError("Mask audit parent mismatch")
            if recipe in ENV_RECIPES and not m81.any():
                original=row["recipes"]["sky_catalog_"+recipe[-1]]
                if rr["support_sha256"]!=original["support_sha256"]:
                    raise ValueError("Unexpected support change away from M81 catalog rows")
            acc=aggregate[recipe]
            acc["n"]+=counts;acc["area"]+=counts*area
            for b in BANDS:
                acc["flux"][b]+=np.bincount(labels[v],weights=images[b][v],minlength=N*NS).reshape(N,NS)
            for i in range(N):
                for j in range(NS):
                    sel=v&(labels==i*NS+j)
                    rr["by_ring_sector"].append(dict(ring=i,sector=j,bands={
                        b:stats(images[b][sel]/area) for b in BANDS}))
            for y in range(0,ny-TILE+1,TILE):
                for x in range(0,nx-TILE+1,TILE):
                    sl=np.s_[y:y+TILE,x:x+TILE]
                    lab=labels[sl]
                    k=int(lab[0,0])
                    if k<0 or not np.all(lab==k):
                        continue
                    keep=v[sl];n=int(keep.sum())
                    if n<.65*TILE*TILE:
                        continue
                    t=dict(tile_xy_pix=[x,y],ring=k//NS,sector=k%NS,n=n,
                           bands={b:stats(images[b][sl][keep]/area) for b in BANDS})
                    rr["tiles"].append(t)
            if rr["tiles"]:
                centers=np.asarray([t["tile_xy_pix"] for t in rr["tiles"]],float)+(TILE-1)/2
                c=wcs.pixel_to_world(centers[:,0],centers[:,1]).icrs
                r=anchor.separation(c).arcsec;pa=anchor.position_angle(c).rad
                for t,e,n in zip(rr["tiles"],r*np.sin(pa),r*np.cos(pa)):
                    t["center_east_north_arcsec"]=[float(e),float(n)]
                    if recipe==("sky_environment_3" if env_parent is not None else "sky_catalog_3_cap30arcsec"):
                        plot_tiles.append((brick,t))
            del v,valid
        del images,hard,sky,primary,labels,inside,flag_masks,catalog,disk3,disk6,outer
    nominal=np.pi*np.diff(EDGES**2)/NS
    out["aggregate"]["nominal_ring_sector_area_arcsec2"]=np.broadcast_to(nominal[:,None],(N,NS))
    out["aggregate"]["primary_area_arcsec2"]=owned_area
    out["aggregate"]["in_frame_area_with_overlaps_arcsec2"]=full_area
    out["aggregate"]["approx_primary_fraction"]=owned_area/nominal[:,None]
    for recipe,acc in aggregate.items():
        out["aggregate"][recipe]=dict(area_arcsec2=acc["area"],pixel_count=acc["n"],
            fraction_nominal=acc["area"]/nominal[:,None],
            mean_nMgy_arcsec2={b:np.divide(acc["flux"][b],acc["area"],
                out=np.full((N,NS),np.nan),where=acc["area"]>0) for b in BANDS})
    if env_parent is not None:
        out["environment_controls"]={k:environment_controls(out,k) for k in ENV_RECIPES}
    # Diagnostic visualizations of native tile statistics, not a resampled mosaic.
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,2,figsize=(12,5.5),constrained_layout=True)
    for j,b in enumerate(BANDS):
        if plot_tiles:
            xy=np.array([t["center_east_north_arcsec"] for _,t in plot_tiles])
            val=np.array([t["bands"][b]["mean"] for _,t in plot_tiles])
            lim=max(np.percentile(abs(val),95),1e-12)
            pts=ax[j].scatter(xy[:,0],xy[:,1],c=val,s=13,marker="s",
                              cmap="RdBu_r",vmin=-lim,vmax=lim)
            fig.colorbar(pts,ax=ax[j],label="nMgy / arcsec²")
        for r in (140,180,300,350,450,550,650):
            ax[j].add_patch(plt.Circle((0,0),r,fill=False,color="gray",lw=.5))
        ax[j].set(xlim=(680,-680),ylim=(-680,680),aspect="equal",
                  xlabel="East offset (arcsec)",ylabel="North offset (arcsec)",title=b+(" / M81 disk exception (stress)" if env_parent is not None else " / cap 30 arcsec (stress)"))
    fig.suptitle("KDG 61 widefield native tile means — not a sky model")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    for rel,r in entries.items():
        if sha(root/rel)!=r["sha256"]:
            raise RuntimeError("Original changed during audit: "+rel)
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    prefix="benchmark-widefield-environment" if env_parent is not None else "benchmark-widefield-mask-audit"
    member="widefield-environment.json" if env_parent is not None else "widefield-mask-audit.json"
    dest=root/f"{prefix}-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr(member,json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("mask-stress-tile-means.png",buf.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
