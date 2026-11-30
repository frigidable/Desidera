"""DB02 P2.0: two-brick native scene, occupancy and residual sky screening.
No PSF adoption, mosaic, source subtraction, network, or photometry.
"""
from __future__ import annotations
import argparse
from datetime import datetime, timezone
import json
from pathlib import Path
import subprocess
import zipfile
import numpy as np
from benchmark_bk5n_psf0 import TARGET, RELEASE, REGION, BANDS, sha, clean, DOWNLOAD_SHA, P0_SHA
from benchmark_kdg61_sky import circle_union
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.residual_sky_diagnostic import candidate, features
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256
from lsbpipe.surveys.legacy import BrickHit, product_for
from lsbpipe.survey import named_bit

BRICKS = ("1508p682", "1515p682")
MOFFAT_SHA = "3e43fe334eb82db9ff582bcf7611e085e99a3b5c56844ae6ed094818a6868903"
GUARDS = (120., 150.)
OUTER = 210.
TILE = 64
# P0 nominal primary rectangles; use only intersection of rectangle and
# native NPRIMARY=0 for pooled sky. Do not repair discrepant ownership.
BOUNDS = {"1508p682": (150.55762081784388, 151.2267657992565),
          "1515p682": (151.22676579925655, 151.89591078066917)}

def offsets(ra, dec):
    return ((ra-TARGET[0])*np.cos(np.deg2rad(TARGET[1]))*3600.,
            (dec-TARGET[1])*3600.)

def blocks(data, safe, east, north, brick):
    out=[]
    ny,nx=data.shape
    for y in range(0,ny-TILE+1,TILE):
        for x in range(0,nx-TILE+1,TILE):
            sl=np.s_[y:y+TILE,x:x+TILE]
            m=safe[sl]
            if m.sum()<TILE*TILE/2: continue
            e,n=east[sl][m],north[sl][m]
            if (e.min()<0<=e.max()) or (n.min()<0<=n.max()): continue
            v=data[sl][m]
            out.append(dict(brick=brick,tile_x_pix=x,tile_y_pix=y,
                x_pix=float(e.mean()),y_pix=float(n.mean()),
                quadrant=int(e.mean()>=0)+2*int(n.mean()>=0),
                n=int(m.sum()),mean_nMgy_pix=float(v.mean()),
                median_nMgy_pix=float(np.median(v)),design=features(e,n).mean(axis=0).tolist()))
    return out

def multiplicity(shape, pos, rad):
    count=np.zeros(shape,dtype=np.int32)
    ny,nx=shape
    for (x,y),r in zip(pos,rad):
        if not np.isfinite([x,y,r]).all() or r<=0: raise ValueError("Invalid source geometry")
        x0,x1=max(0,int(np.floor(x-r))),min(nx,int(np.ceil(x+r))+1)
        y0,y1=max(0,int(np.floor(y-r))),min(ny,int(np.ceil(y+r))+1)
        if x1<=x0 or y1<=y0: continue
        yy,xx=np.ogrid[y0:y1,x0:x1]
        count[y0:y1,x0:x1] += ((xx-x)**2+(yy-y)**2<=r*r)
    return count

def occupancy(count, valid, rad):
    out=[]
    for lo,hi in ((0,25),(25,50),(50,75),(75,100),(0,100)):
        m=valid&(rad>=lo)&(rad<hi)
        n=int(m.sum()); v=count[m]
        out.append(dict(radius_arcsec=[lo,hi],valid_pixels=n,
            covered_pixels=int((v>0).sum()),multiple_pixels=int((v>1).sum()),
            fraction=float((v>0).mean()) if n else None,
            mean_multiplicity=float(v.mean()) if n else None))
    return out

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory",type=Path,required=True)
    p.add_argument("--download-report",type=Path,required=True)
    p.add_argument("--preflight",type=Path,required=True)
    p.add_argument("--moffat-report",type=Path,required=True)
    a=p.parse_args()
    root=a.directory.resolve(strict=True)
    if (sha(a.download_report),sha(a.preflight),sha(a.moffat_report))!=(DOWNLOAD_SHA,P0_SHA,MOFFAT_SHA):
        raise ValueError("Frozen evidence hashes differ")
    receipt=json.loads(a.download_report.read_text(encoding="utf-8-sig"))
    pf=json.loads(a.preflight.read_text(encoding="utf-8-sig"))
    with zipfile.ZipFile(a.moffat_report) as z:
        if z.testzip() is not None: raise ValueError("Corrupt Moffat receipt")
        psf=json.loads(z.read("psf0-report.json"))
    if pf["download"]!=receipt or tuple(psf["target"])!=TARGET or psf["brick"]!=BRICKS[0] or psf["git_dirty"] or psf["science_adopted"] or not psf["originals_unchanged"] or psf["experiment_recipe"]!="moffat-baseline":
        raise ValueError("Unexpected lineage")
    entries={e["relative_path"]:e for e in receipt["results"]}
    if len(entries)!=22 or len(receipt["results"])!=22: raise ValueError("Unexpected census")
    expected={}
    for brick in BRICKS:
        hit=BrickHit(RELEASE,REGION,brick,0.,0.,0.,0.,{b:1 for b in BANDS})
        for kind in ("image","invvar","nexp","maskbits","tractor"):
            for b in ((None,) if kind in ("maskbits","tractor") else BANDS):
                rel=product_for(hit,kind,b).relative_path
                e=entries[rel]
                if e["state"]!="DOWNLOADED" or sha(root/rel)!=e["sha256"]: raise ValueError("Original differs: "+str(rel))
                expected[brick,kind,b]=e["sha256"]
    repo=Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git","-C",str(repo),*args],text=True).strip()
    if git("status","--porcelain"): raise ValueError("Require clean checkout")
    out=dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,git_commit=git("rev-parse","HEAD"),
        git_dirty=False,target=TARGET,release=RELEASE,region=REGION,bricks=BRICKS,
        download_report_sha256=DOWNLOAD_SHA,preflight_sha256=P0_SHA,moffat_report_sha256=MOFFAT_SHA,
        target_membership_unresolved=True,psf_adopted=False,sky_adopted=False,
        outer_arcsec=OUTER,guards_arcsec=GUARDS,tile_pix=TILE,required_hull_arcsec=100.,
        scope="Native primary ownership intersection with nominal P0 rectangle. No mosaic; approximate common tangent offsets from WCS pixel centres; equal native tile weights. No empty aperture calibration in this stage.",
        sky_mask="All catalog rows from both bricks, including nonprimary; uncapped max(k*main finite Moffat core FWHM,3*positive SHAPE_R), native BRIGHT/MEDIUM/GALAXY/CLUSTER sky-only veto. No source subtraction; adjacent FWHM transfer only heuristic.",
        occupancy_mask="Primary catalog rows from both bricks only; capped 30 arcsec max(3*main core FWHM,3*positive SHAPE_R). All rows vs excluding all L* references, neither is an adopted ordinary-source partition. Missing shapes use width floor and are counted. No catalogue membership asserted.",
        bands={})
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    import io
    previews={}
    for b in BANDS:
        row=out["bands"][b]=dict(bricks={},pooled_trials=[])
        try:
            q=psf["bands"][b]
            if q["status"]!="EXPERIMENTAL_CORE_ONLY": raise ValueError("Missing conditional core")
            fwhm=float(q["report"]["diagnostic_metrics"]["core_wings_validation_qa"]["core_geometry"]["measured_core_fwhm_axis_geometric_mean_native_pix"])*0.262
            row["reference_fwhm_arcsec"]=fwhm
            catalog=[]
            # First pass reads each complete native catalogue, no source selection by centre.
            for brick in BRICKS:
                f=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b)
                if dict(f.source_evidence["local_hashes"])!={k:expected[brick,k,None if k=="maskbits" else b] for k in ("image","invvar","nexp","maskbits")}: raise ValueError("Quartet hash mismatch")
                m=read_native_tractor_gaia(root,release=RELEASE,region=REGION,brick=brick,frame=f,include_nonprimary=True)
                if m.source_sha256!=expected[brick,"tractor",None]: raise ValueError("Tractor hash mismatch")
                catalog.extend(dict(s,source_brick=brick) for s in m.rows)
                del f,m
            sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.)) for s in catalog])
            cra=np.array([s["ra_deg"] for s in catalog]); cdec=np.array([s["dec_deg"] for s in catalog])
            ce,cn=offsets(cra,cdec); cr=np.hypot(ce,cn)
            primary=np.array([s["brick_primary"] for s in catalog],dtype=bool)
            ordinary=primary & np.array([not s["ref_cat"].startswith("L") for s in catalog],dtype=bool)
            row["catalog_counts"]=dict(all=len(catalog),primary=int(primary.sum()),missing_shape=sum(s["shape_r_arcsec"] is None for s in catalog))
            row["near_or_large_sources"]=[dict(s,offset_arcsec=float(d)) for s,d,size in zip(catalog,cr,sizes) if d<=OUTER or d<=OUTER+3*size+6*fwhm]
            pools={(k,g):[] for k in (3,6) for g in GUARDS}
            for brick in BRICKS:
                f=load_native_legacy_quartet(root,release=RELEASE,region=REGION,brick=brick,band=b)
                w=f.wcs; scale=float(np.sqrt(f.local_pixel_area_arcsec2))
                tx,ty=map(float,w.all_world2pix(*TARGET,0))
                pad=int(np.ceil(OUTER/scale))+5
                ny,nx=f.shape
                x0,x1=max(0,int(np.floor(tx))-pad),min(nx,int(np.ceil(tx))+pad+1)
                y0,y1=max(0,int(np.floor(ty))-pad),min(ny,int(np.ceil(ty))+pad+1)
                sl=np.s_[y0:y1,x0:x1]
                data=f.image_nMgy[sl]; valid=f.valid[sl]
                yy,xx=np.mgrid[y0:y1,x0:x1]
                ra,dec=w.all_pix2world(xx,yy,0); east,north=offsets(ra,dec); rad=np.hypot(east,north)
                lo,hi=BOUNDS[brick]
                nominal=(ra>=lo)&(ra<hi)&(dec>=68.125)&(dec<68.375)
                native=~f.mask_reasons["NPRIMARY"][sl]
                own=nominal&native
                safe0=valid&own
                for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                    # CLUSTER is a defined semantic bit but not a legacy_validity reason.
                    safe0 &= ~named_bit(f.maskbits[sl], flag)
                cx,cy=w.all_world2pix(cra,cdec,0)
                pos=np.column_stack((cx-x0,cy-y0))
                if not np.isfinite(pos).all(): raise ValueError("Nonfinite catalogue positions")
                radii=np.minimum(30.,np.maximum(3*fwhm,3*sizes))/scale
                br=row["bricks"][brick]=dict(window_xyxy=[x0,y0,x1,y1],target_xy_native=[tx,ty],
                    native_grid=f.native_grid_fingerprint,pixel_scale_arcsec=scale,
                    ownership_disagreement_pixels=int(((nominal!=native)&(rad<=OUTER)).sum()),
                    owned_valid_pixels=int((valid&own&(rad<=OUTER)).sum()),trials=[])
                if brick==BRICKS[0]:
                    br["occupancy_all_primary"]=occupancy(multiplicity(data.shape,pos[primary],radii[primary]),valid,rad)
                    br["occupancy_without_L_refs"]=occupancy(multiplicity(data.shape,pos[ordinary],radii[ordinary]),valid,rad)
                preview=None
                for k in (3,6):
                    veto=circle_union(data.shape,pos,np.maximum(k*fwhm,3*sizes)/scale)
                    for guard in GUARDS:
                        safe=safe0&~veto&(rad>=guard)&(rad<=OUTER)
                        rr=blocks(data,safe,east,north,brick)
                        pools[k,guard].extend(rr)
                        br["trials"].append(dict(mask_fwhm=k,guard_arcsec=guard,safe_pixels=int(safe.sum()),safe_sha256=native_boolean_mask_sha256(safe),n_blocks=len(rr)))
                        if k==3 and guard==GUARDS[0]: preview=safe.copy()
                v=data[valid&(rad<=OUTER)]
                med=float(np.median(v)); sig=float(1.4826*np.median(abs(v-med)))
                if not np.isfinite(sig) or sig<=0: raise ValueError("Invalid display stretch")
                fig,ax=plt.subplots(1,2,figsize=(10,5),constrained_layout=True)
                ax[0].imshow(np.where(valid,data,np.nan),origin="lower",cmap="gray",vmin=med-2*sig,vmax=med+5*sig)
                ax[1].imshow(preview,origin="lower",cmap="gray")
                for axis,title in zip(ax,("Native image","Owned sky support")):
                    axis.contour(rad,levels=[100,120,150,210],colors=["orange","cyan","white","yellow"],linewidths=.5)
                    axis.set_title(title)
                fig.suptitle(f"BK5N {brick} {b} - screening only")
                buf=io.BytesIO();fig.savefig(buf,format="png",dpi=120);plt.close(fig)
                previews[f"{brick}-{b}.png"]=buf.getvalue()
                del f,data,valid,ra,dec,east,north,rad,xx,yy,safe0,own,nominal,native,preview
            for (k,g),rr in pools.items():
                # x_pix/y_pix fields deliberately carry common tangent arcsec;
                # candidate uses origin 0, scale 1, no aperture samples.
                row["pooled_trials"].append(dict(mask_fwhm=k,guard_arcsec=g,blocks=rr,
                    candidates=[candidate(rr,m,[],0.,0.,1.,required_radius_arcsec=100.) for m in ("constant","plane")]))
            row["status"]="SCREENING_COMPLETE_NOT_ADOPTED"
        except (ValueError,RuntimeError,OSError) as exc:
            row.update(status="BLOCKED",reason=str(exc))
        print(b,row["status"],flush=True)
    for rel,e in entries.items():
        if sha(root/rel)!=e["sha256"]: raise RuntimeError("Original modified: "+rel)
    if git("status","--porcelain") or git("rev-parse","HEAD")!=out["git_commit"]: raise RuntimeError("Checkout changed")
    out["originals_unchanged"]=True
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    dest=root/f"benchmark-bk5n-scene-sky-{stamp}.zip";tmp=dest.with_suffix(".partial")
    try:
        with zipfile.ZipFile(tmp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("scene-sky-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
            for name,data in previews.items(): z.writestr(name,data)
        tmp.rename(dest)
    finally:
        tmp.unlink(missing_ok=True)
    print("Report:",dest,flush=True)
    return 0 if all(v["status"]=="SCREENING_COMPLETE_NOT_ADOPTED" for v in out["bands"].values()) else 2

if __name__=="__main__":
    raise SystemExit(main())
