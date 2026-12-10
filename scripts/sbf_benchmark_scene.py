"""SBF17B: read-only scene inventory from an SBF17 acquisition handoff.

No photometric fitting, source classification, PSF adoption, or network.
"""
from __future__ import annotations
import argparse
from collections import Counter
import json
from pathlib import Path
import subprocess
import time
import zipfile
import numpy as np

from sbf_benchmark import (encode,digest,sha,verify_plan,local_path,locked,
                           provenance,ROOT,BANDS)


def receipt(path):
    with zipfile.ZipFile(path) as z:
        expected={"START_HERE.md","plan.json","report.json","manifest.json"}
        if set(z.namelist())!=expected or len(z.namelist())!=4:
            raise ValueError("Unexpected input handoff members")
        if sum(i.file_size for i in z.infolist())>32*1024**2 or z.testzip() is not None:
            raise ValueError("Invalid input handoff archive")
        manifest=json.loads(z.read("manifest.json"))
        if manifest["schema"]!="desidera.sbf17.handoff/1":
            raise ValueError("Unexpected handoff schema")
        rows=manifest["files"]
        if {v["path"] for v in rows}!=expected-{"manifest.json"} or len(rows)!=3:
            raise ValueError("Unexpected member manifest")
        for v in rows:
            raw=z.read(v["path"])
            if len(raw)!=v["size_bytes"] or digest(raw)!=v["sha256"]:
                raise ValueError("Input member hash mismatch")
        p=json.loads(z.read("plan.json"));r=json.loads(z.read("report.json"))
    entries=verify_plan(p)
    inv={v["relative_path"]:v for v in r["inventory"]}
    if (len(inv)!=len(r["inventory"]) or set(inv)!={e["relative_path"] for e in entries}
            or p["plan_sha256"]!=r["plan_sha256"] or r["science_adopted"] is not False
            or r["distance_measured"] is not False):
        raise ValueError("Input receipt lineage mismatch")
    return p,r,entries,inv


def summary(x):
    x=np.asarray(x,dtype=float);x=x[np.isfinite(x)]
    if not x.size:return dict(n=0)
    return dict(n=int(x.size),median=float(np.median(x)),
                mad_sigma=float(1.4826*np.median(abs(x-np.median(x)))),
                p16=float(np.percentile(x,16)),p84=float(np.percentile(x,84)),
                mean=float(x.mean()))


def geometry(wcs,shape,target,outer):
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    p=SkyCoord(*target,unit="deg",frame="icrs")
    x,y=wcs.world_to_pixel(p)
    xe,ye=wcs.world_to_pixel(p.directional_offset_by(90*u.deg,1*u.arcsec))
    xn,yn=wcs.world_to_pixel(p.directional_offset_by(0*u.deg,1*u.arcsec))
    j=np.array([[xe-x,xn-x],[ye-y,yn-y]],float)
    if not np.isfinite(j).all() or abs(np.linalg.det(j))<1e-10:
        raise ValueError("Invalid local WCS Jacobian")
    inv=np.linalg.inv(j)
    dx,dy=outer*np.linalg.norm(j,axis=1)+2
    ny,nx=shape
    # Clip to the native grid; no padding. Tile origin stays aligned to brick.
    x0=max(0,min(nx,64*int(np.floor((x-dx)/64))))
    y0=max(0,min(ny,64*int(np.floor((y-dy)/64))))
    x1=max(0,min(nx,64*int(np.ceil((x+dx+1)/64))))
    y1=max(0,min(ny,64*int(np.ceil((y+dy+1)/64))))
    yy,xx=np.ogrid[y0:y1,x0:x1]
    e=inv[0,0]*(xx-x)+inv[0,1]*(yy-y)
    n=inv[1,0]*(xx-x)+inv[1,1]*(yy-y)
    return (x0,y0,x1,y1),np.hypot(e,n)


def catalogue(path,brick,target,outer):
    from astropy.io import fits
    from astropy.coordinates import SkyCoord
    import astropy.units as u
    def strings(a):
        return np.char.strip(np.asarray(a).astype(str))
    def counts(a):
        return dict(sorted(Counter(strings(a).tolist()).items()))
    with fits.open(path,memmap=True) as h:
        tables=[v for v in h if isinstance(v,fits.BinTableHDU)]
        if len(tables)!=1:raise ValueError("Expected one native Tractor table")
        d=tables[0].data;cols={n.upper():n for n in tables[0].columns.names}
        required={"BRICKNAME","BRICK_PRIMARY","RA","DEC","TYPE","OBJID"}
        if required-set(cols):raise ValueError("Missing basic Tractor columns")
        def get(k):return np.asarray(d[cols[k]])
        if np.any(strings(get("BRICKNAME"))!=brick):raise ValueError("Tractor brick identity mismatch")
        ra,dec=get("RA").astype(float),get("DEC").astype(float)
        good=np.isfinite(ra)&np.isfinite(dec)&(ra>=0)&(ra<360)&(abs(dec)<=90)
        rad=np.full(len(d),np.inf)
        c=SkyCoord(*target,unit="deg")
        rad[good]=SkyCoord(ra[good]*u.deg,dec[good]*u.deg).separation(c).arcsec
        primary=get("BRICK_PRIMARY").astype(bool);near=(rad<=outer)&primary
        seeing={}
        for b in BANDS:
            key="PSFSIZE_"+b.upper()
            if key not in cols:
                seeing[b]=dict(status="MISSING_COLUMN");continue
            v=get(key).astype(float);valid=np.isfinite(v)&(v>=.2)&(v<=8)
            seeing[b]=dict(status="CATALOGUE_PRIOR_NOT_PSF",rings=[
                dict(radius_arcsec=r,**summary(v[primary&valid&(rad<=r)]))
                for r in (90,180,240)])
        nearest=[]
        for i in np.flatnonzero(rad<=30)[np.argsort(rad[rad<=30])][:50]:
            row=dict(objid=int(get("OBJID")[i]),type=str(strings(get("TYPE"))[i]),
                     ra=float(ra[i]),dec=float(dec[i]),offset_arcsec=float(rad[i]),
                     brick_primary=bool(primary[i]))
            for key in ("REF_CAT","SHAPE_R","SHAPE_E1","SHAPE_E2","SERSIC","FLUX_G","FLUX_R"):
                if key in cols:
                    v=get(key)[i]
                    if key=="REF_CAT":row[key]=str(strings([v])[0])
                    else:row[key]=float(v) if np.isfinite(v) else None
            nearest.append(row)
        return dict(rows=len(d),finite_coordinate_rows=int(good.sum()),
                    primary_rows=int(primary.sum()),primary_within_outer=int(near.sum()),
                    columns=sorted(cols),types=counts(get("TYPE")[near]),
                    ref_cat=counts(get("REF_CAT")[near]) if "REF_CAT" in cols else None,
                    psfsize_arcsec=seeing,nearest_30arcsec=nearest,
                    scope="Raw catalogue inventory only; no Gaia or source identity adoption")


def scan_brick(cache,hit,target,cfg,entries,inv):
    from lsbpipe.photometry.native_fits import load_native_legacy_quartet
    from lsbpipe.survey import _check_wcs_compatible,named_bit
    brick=hit["name"];rel=hit["release"];reg=hit["region"]
    chosen=[e for e in entries if e["brick"]==brick and e["release"]==rel and e["region"]==reg]
    by={(e["kind"],e["band"]):e for e in chosen}
    arrays={};grid=None;box=None
    for b in BANDS:
        f=load_native_legacy_quartet(cache,release=rel,region=reg,brick=brick,band=b,
                                     require_explicit_bunit=True,hash_inputs=True)
        for k,v in f.source_evidence["local_hashes"].items():
            e=by[k,None if k=="maskbits" else b]
            if v!=inv[e["relative_path"]]["sha256"]:raise ValueError("Native quartet hash differs")
        if grid is None:
            grid=f.wcs;shape=f.shape
            box,rad=geometry(grid,shape,target,cfg["sky_outer_arcsec"])
        else:
            if f.shape!=shape:raise ValueError("Cross-band shape mismatch")
            _check_wcs_compatible(grid,f.wcs,shape,"g/r")
        x0,y0,x1,y1=box;sl=np.s_[y0:y1,x0:x1]
        bits=f.maskbits[sl]
        primary=~named_bit(bits,"NPRIMARY")
        sky_veto=np.logical_or.reduce([named_bit(bits,k) for k in
                   ("BRIGHT","MEDIUM","GALAXY","CLUSTER","BAILOUT")])
        arrays[b]=dict(image=f.image_nMgy[sl].copy(),ivar=f.invvar_nMgy2[sl].copy(),
                       nexp=f.nexp[sl].copy(),valid=f.valid[sl].copy(),
                       primary=primary.copy(),sky_veto=sky_veto.copy())
        del f
    common=arrays["g"]["valid"]&arrays["r"]["valid"]
    primary=arrays["g"]["primary"]&arrays["r"]["primary"]
    safe=common&primary&~(arrays["g"]["sky_veto"]|arrays["r"]["sky_veto"])
    masks={"target":rad<=cfg["target_radius_arcsec"],
           "sky_annulus":(rad>=cfg["sky_inner_arcsec"])&(rad<=cfg["sky_outer_arcsec"])}
    result={}
    for name,m in masks.items():
        joint=m&common;owned=joint&primary
        g=arrays["g"]["nexp"][owned];r=arrays["r"]["nexp"][owned]
        pairs,n=np.unique(np.column_stack([g,r]),axis=0,return_counts=True)
        result[name]=dict(sampled=int(m.sum()),common_valid=int(joint.sum()),
                          common_primary_valid=int(owned.sum()),sky_flag_clear=int((m&safe).sum()),
                          nexp_pairs=[dict(g=int(a),r=int(b),pixels=int(k))
                                      for (a,b),k in zip(pairs,n)],
                          raw_image_nMgy={b:summary(arrays[b]["image"][owned]) for b in BANDS},
                          formal_pixel_sigma_nMgy={b:summary(1/np.sqrt(arrays[b]["ivar"][owned])) for b in BANDS})
    # Raw per-tile means/medians for scene review, not a sky fit. Catalogue
    # sources are not masked here. Keep native brick IDs and no mosaic.
    tiles=[]
    for y in range(0,rad.shape[0]-63,64):
        for x in range(0,rad.shape[1]-63,64):
            sl=np.s_[y:y+64,x:x+64];m=(masks["sky_annulus"]&safe)[sl]
            if m.sum()<2048:continue
            tiles.append(dict(x=x+x0,y=y+y0,pixels=int(m.sum()),
                              radius_mean_arcsec=float(rad[sl][m].mean()),
                              raw={b:summary(arrays[b]["image"][sl][m]) for b in BANDS}))
    cat=local_path(cache,by["tractor",None])
    return dict(brick=brick,status="SCENE_INVENTORY_NOT_ADOPTED",window_xyxy=list(box),
                native_shape=list(shape),cross_band_wcs_checked=True,
                regions=result,raw_sky_tiles=tiles,
                catalogue=catalogue(cat,brick,target,cfg["sky_outer_arcsec"]),
                psf_status=("DR11_STRICT_PSF_REQUIRES_SEPARATE_RUN" if rel=="dr11"
                            else "BLOCKED_STRICT_GAIA_MATCHER_RELEASE_UNSUPPORTED"))


def main(argv=None):
    p=argparse.ArgumentParser(description=__doc__)
    for k in ("input","cache","output"):p.add_argument("--"+k,type=Path,required=True)
    p.add_argument("--id",required=True)
    a=p.parse_args(argv);start=time.perf_counter()
    if a.output.exists() or not a.output.parent.is_dir():p.error("Need unused output and existing parent")
    plan,prior,entries,inv=receipt(a.input)
    case=next((c for c in plan["cases"] if c["object"]["id"]==a.id),None)
    if case is None:p.error("ID absent from plan")
    cfg=plan["settings"];obj=case["object"];target=(obj["ra_deg"],obj["dec_deg"])
    selected=case["manifest"]["products"];cache=a.cache.resolve(strict=True)
    # Untracked local files are recorded, not removed; tracked changes block.
    tracked=subprocess.check_output(["git","-C",str(ROOT),"status","--porcelain","--untracked-files=no"],text=True).strip()
    if tracked:p.error("Tracked checkout changes; inspect git status before proceeding")
    rows=[]
    with locked(cache):
        for e in selected:
            r=inv[e["relative_path"]];path=local_path(cache,e)
            if r["state"] not in ("DOWNLOADED","REUSED_LOCAL_UNVERIFIED") or not path.is_file() or sha(path)!=r["sha256"]:
                p.error("Missing or changed local receipt product: "+e["relative_path"])
        for hit in case["manifest"]["bricks"]:
            try:row=scan_brick(cache,hit,target,cfg,selected,inv)
            except (OSError,ValueError,RuntimeError,ImportError,KeyError) as exc:
                row=dict(brick=hit["name"],status="BLOCKED",error=str(exc))
            rows.append(row);print(row["brick"],row["status"],flush=True)
        for e in selected:
            if sha(local_path(cache,e))!=inv[e["relative_path"]]["sha256"]:
                raise RuntimeError("Original input changed during scene inventory")
    complete=bool(rows) and all(r["status"]=="SCENE_INVENTORY_NOT_ADOPTED" for r in rows)
    report=dict(schema="desidera.sbf17.scene-inventory/1",object=obj,settings=cfg,
                input_sha256=sha(a.input),plan_sha256=plan["plan_sha256"],
                provenance={**provenance(), "scene_runner_sha256":sha(Path(__file__))},tracked_checkout_clean=True,
                input_receipt_git_dirty=prior["provenance"]["git_dirty"],originals_unchanged=True,
                status="SCENE_INVENTORY_NOT_ADOPTED" if complete else "SCENE_INVENTORY_PARTIAL",
                distance_Mpc=None,distance_measured=False,science_adopted=False,
                selected_brick=None,bricks=rows,elapsed_seconds=time.perf_counter()-start,
                limitations=["Circular local tangent regions only; cross-band common support within each native brick.",
                             "Primary flag does not establish statistical independence between bricks.",
                             "Raw sky tiles retain catalogue sources and diffuse galaxy light; no sky model adopted.",
                             "Catalogue PSFSIZE is a seeing prior only. No empirical PSF, photometry or SBF fit.",
                             "DR9 not supported by existing DR11 strict Gaia matcher; no reinterpretation of flags."])
    raw=encode(report)
    with zipfile.ZipFile(a.output,"x",compression=zipfile.ZIP_DEFLATED) as z:
        z.writestr("scene-report.json",raw)
        z.writestr("manifest.json",encode(dict(files=[dict(path="scene-report.json",
                                                  sha256=digest(raw),size_bytes=len(raw))])))
    print(a.output,sha(a.output),flush=True)
    return 0 if complete else 2


if __name__=="__main__":
    raise SystemExit(main())
