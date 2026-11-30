"""DB01 widefield native primary-area background audit, read-only.

No mosaic, interpolation, sky subtraction, correction adoption or photometry.
All source vetoes below are SKY-ONLY diagnostic masks.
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
RECIPES=("hard","sky_catalog_3","sky_catalog_6")


def stats(v):
    if not len(v):
        return dict(n=0,sum=0.,mean=None,median=None,mad_sigma=None)
    med=float(np.median(v))
    return dict(n=int(len(v)),sum=float(v.sum()),mean=float(v.mean()),
                median=med,mad_sigma=float(1.4826*np.median(abs(v-med))))


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--wide-preflight",type=Path,required=True)
    p.add_argument("--aperture-report",type=Path,required=True)
    a=p.parse_args()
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
        width_reference_pix=float(ap["mask_fwhm_reference_pix"]),
        tile_policy="Complete 64x64 native tiles, >=65% eligible support, all pixels of the tile inside one radial interval and one sector; no residual-based selection.",
        interpretation="Raw signed intensities. No sky model, no overlap offset fitting, no statistical independence, no cross-brick PSF transfer, no science photometry.",
        edges_arcsec=EDGES,sector_edges_deg=np.arange(NS+1)*360/NS,
        tile_size_pix=TILE,bricks={},aggregate={})
    if out["git_dirty"]:
        raise ValueError("Clean checkout required")
    anchor=SkyCoord(*TARGET,unit=u.deg,frame="icrs")
    owned_area=np.zeros((N,NS));full_area=np.zeros((N,NS))
    aggregate={k:dict(area=np.zeros((N,NS)),n=np.zeros((N,NS),int),
                      flux={b:np.zeros((N,NS)) for b in BANDS}) for k in RECIPES}
    plot_tiles=[]
    for brick in BRICKS:
        print(f"{brick}: validating native gr and ownership",flush=True)
        images={};hard=None;sky=None;primary=None
        row=out["bricks"][brick]=dict(bands={},recipes={})
        for b in BANDS:
            frame=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b,
                hash_inputs=True,require_explicit_bunit=True)
            got=dict(frame.source_evidence["local_hashes"])
            if got!={k:expected[brick][f"{k}:{None if k=='maskbits' else b}"] for k in ("image","invvar","nexp","maskbits")}:
                raise ValueError("Native quartet hash mismatch")
            own=~frame.mask_reasons["NPRIMARY"]
            flags=np.zeros(frame.shape,bool)
            for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                if flag in frame.mask_reasons:
                    flags|=frame.mask_reasons[flag]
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
        for recipe in RECIPES:
            print(f"  {recipe}",flush=True)
            if recipe=="hard":
                valid=hard
            else:
                factor=int(recipe[-1])
                valid=sky&~circle_union(primary.shape,pos,np.maximum(factor*out["width_reference_pix"],3*sizes))
            v=valid&inside
            counts=census(v)
            rr=row["recipes"][recipe]=dict(counts=counts,support_sha256=native_boolean_mask_sha256(v),
                                           by_ring_sector=[],tiles=[])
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
            if recipe=="sky_catalog_6" and rr["tiles"]:
                centers=np.asarray([t["tile_xy_pix"] for t in rr["tiles"]],float)+(TILE-1)/2
                c=wcs.pixel_to_world(centers[:,0],centers[:,1]).icrs
                r=anchor.separation(c).arcsec;pa=anchor.position_angle(c).rad
                for t,e,n in zip(rr["tiles"],r*np.sin(pa),r*np.cos(pa)):
                    t["center_east_north_arcsec"]=[float(e),float(n)]
                    plot_tiles.append((brick,t))
            del v,valid
        del images,hard,sky,primary,labels,inside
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
                  xlabel="East offset (arcsec)",ylabel="North offset (arcsec)",title=b+" / sky catalog 6")
    fig.suptitle("KDG 61 widefield native tile means — not a sky model")
    buf=io.BytesIO();fig.savefig(buf,format="png",dpi=140);plt.close(fig)
    for rel,r in entries.items():
        if sha(root/rel)!=r["sha256"]:
            raise RuntimeError("Original changed during audit: "+rel)
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-widefield-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("widefield-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
            z.writestr("native-tile-means.png",buf.getvalue())
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print(f"Report: {dest}",flush=True)


if __name__=="__main__":
    main()
