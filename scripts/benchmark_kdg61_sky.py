"""DB01 native scene inventory and conditional residual-sky screening.

No sky subtraction, photometric source classification, PSF adoption, or network.
Catalog disks are sky-only vetoes. Fit constant and plane with spatial holdouts.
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
from benchmark_kdg61_psf0 import TARGET, BRICK, RELEASE, REGION, BANDS, sha, clean
from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.psf_tractor_gaia import read_native_tractor_gaia
from lsbpipe.photometry.residual_sky_diagnostic import tile_rows, candidate, empty_samples
from lsbpipe.photometry.sky_masks import native_boolean_mask_sha256


def circle_union(shape, positions, radii):
    out = np.zeros(shape, dtype=bool)
    ny, nx = shape
    for (x, y), rad in zip(positions, radii):
        if not np.isfinite([x, y, rad]).all() or rad <= 0:
            raise ValueError("Invalid catalogue mask geometry")
        x0, x1 = max(0, int(np.floor(x-rad))), min(nx, int(np.ceil(x+rad))+1)
        y0, y1 = max(0, int(np.floor(y-rad))), min(ny, int(np.ceil(y+rad))+1)
        if x1 <= x0 or y1 <= y0:
            continue
        yy, xx = np.ogrid[y0:y1, x0:x1]
        out[y0:y1, x0:x1] |= (xx-x)**2+(yy-y)**2 <= rad**2
    return out


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--wings-report", type=Path, required=True)
    a = p.parse_args()
    root = a.directory.resolve(strict=True)
    with zipfile.ZipFile(a.wings_report) as z:
        wing = json.loads(z.read("wings-report.json"))
    if (tuple(wing["target"]) != TARGET or wing["brick"] != BRICK or
            wing["release"] != RELEASE or wing["region"] != REGION or
            wing["science_adopted"] or wing["git_dirty"]):
        raise ValueError("Unexpected wing diagnostic lineage")
    expected = wing["original_hashes_verified"]
    repo = Path(__file__).resolve().parent.parent
    out = {"status": "DIAGNOSTIC_NOT_ADOPTED", "science_adopted": False,
           "target": TARGET, "brick": BRICK, "release": RELEASE, "region": REGION,
           "git_commit": subprocess.check_output(["git", "-C", str(repo), "rev-parse", "HEAD"], text=True).strip(),
           "git_dirty": bool(subprocess.check_output(["git", "-C", str(repo), "status", "--porcelain"], text=True).strip()),
           "wings_report_sha256": sha(a.wings_report), "original_hashes_verified": expected,
           "sky_only": True, "halo_subtracted": False, "photometry_measured": False,
           "psf_adopted": False, "sky_adopted": False,
           "geometry": "native small-field circular screening, not isophotes",
           "mask_recipe": "All catalogue sources including nonprimary; disks max(k*FWHM,3*positive catalog shape_r); no target membership claim. Native BRIGHT/MEDIUM/GALAXY/CLUSTER veto sky only.",
           "core_width_source": "frozen Moffat geometry, not an adopted PSF",
           "trials": {"target_guards_arcsec": [140,180], "mask_radii_fwhm": [3,6],
                      "tile_pix": 64, "local_outer_arcsec": 300, "required_target_hull_arcsec": 140},
           "bands": {}}
    images = {}
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for b in BANDS:
        row = out["bands"][b] = {}
        print(f"{b}: native scene and sky", flush=True)
        try:
            frame = load_native_legacy_quartet(root, release=RELEASE, region=REGION,
                brick=BRICK, band=b, hash_inputs=True, require_explicit_bunit=True)
            hashes = {k: expected[f"{k}:{None if k == 'maskbits' else b}"]
                      for k in ("image","invvar","nexp","maskbits")}
            if dict(frame.source_evidence["local_hashes"]) != hashes:
                raise ValueError("Quartet hash mismatch")
            matcher = read_native_tractor_gaia(
                root, release=RELEASE, region=REGION, brick=BRICK, frame=frame, include_nonprimary=True)
            if matcher.source_sha256 != expected["tractor:None"]:
                raise ValueError("Tractor hash mismatch")
            fwhm = float(wing["bands"][b]["core_geometry"]["measured_core_fwhm_axis_geometric_mean_native_pix"])
            scale = float(np.sqrt(frame.local_pixel_area_arcsec2))
            tx, ty = map(float, frame.wcs.all_world2pix(*TARGET, 0))
            ny, nx = frame.shape
            pad = int(np.ceil(300/scale))+1
            x0,x1=max(0,int(np.floor(tx))-pad),min(nx,int(np.ceil(tx))+pad+1)
            y0,y1=max(0,int(np.floor(ty))-pad),min(ny,int(np.ceil(ty))+pad+1)
            sl = np.s_[y0:y1,x0:x1]
            data = frame.image_nMgy[sl]
            valid = frame.valid[sl].copy()
            native_sky = valid.copy()
            for flag in ("BRIGHT","MEDIUM","GALAXY","CLUSTER"):
                if flag in frame.mask_reasons:
                    native_sky &= ~frame.mask_reasons[flag][sl]
            cx,cy=tx-x0,ty-y0
            yy,xx=np.ogrid[:data.shape[0],:data.shape[1]]
            radius=np.hypot(xx-cx,yy-cy)*scale
            positions=np.asarray(matcher.pixel_positions)-[x0,y0]
            sizes=np.array([max(0.,float(s["shape_r_arcsec"] or 0.))/scale
                            for s in matcher.rows])
            near=[]
            for s, (x,y) in zip(matcher.rows, positions):
                d=float(np.hypot(x-cx,y-cy)*scale)
                if d<=210:
                    near.append(dict(s, offset_arcsec=d, x_pix=float(x+x0), y_pix=float(y+y0)))
            row.update(target_xy_full_pix=[tx,ty], window_xyxy=[x0,y0,x1,y1],
                pixel_scale_arcsec=scale, core_fwhm_pix=fwhm,
                n_catalog_rows=len(matcher.rows), nearby_sources=sorted(near,key=lambda s:s["offset_arcsec"]),
                target_membership_unresolved=True, trials=[])
            safe_preview=None
            for k in (3,6):
                veto=circle_union(data.shape, positions, np.maximum(k*fwhm,3*sizes))
                for guard in (140,180):
                    safe=native_sky & ~veto & (radius>=guard) & (radius<=300)
                    blocks=tile_rows(data,safe,cx,cy,scale,64)
                    apertures=empty_samples(data,safe,cx,cy,scale)
                    trial=dict(mask_fwhm=k,guard_arcsec=guard,
                        safe_pixels=int(safe.sum()),safe_sha256=native_boolean_mask_sha256(safe),
                        blocks=blocks,candidates=[candidate(blocks,m,apertures,cx,cy,scale,
                            required_radius_arcsec=140.) for m in ("constant","plane")])
                    row["trials"].append(trial)
                    if k==3 and guard==140:
                        safe_preview=safe.copy()
                    print(f"{b}: mask {k} FWHM, guard {guard}: {len(blocks)} blocks", flush=True)
            fig, ax=plt.subplots(1,2,figsize=(11,5),constrained_layout=True)
            sample=data[valid & (radius>=140) & (radius<=300)]
            med=float(np.median(sample)); sigma=float(1.4826*np.median(abs(sample-med)))
            if not np.isfinite(sigma) or sigma<=0:
                raise ValueError("Invalid display stretch")
            ax[0].imshow(np.where(valid,data,np.nan),origin="lower",cmap="gray",
                vmin=med-2*sigma,vmax=med+5*sigma,interpolation="nearest")
            ax[1].imshow(safe_preview,origin="lower",cmap="gray",interpolation="nearest")
            for axis,title in zip(ax,("Original native image","Sky-only eligible pixels (white)")):
                axis.contour(radius,levels=[140,180,300],colors=["orange","cyan","white"],linewidths=.6)
                axis.set_title(title);axis.set_aspect("equal")
            fig.suptitle(f"KDG 61 {b} — conditional screening, not adopted")
            buf=io.BytesIO()
            fig.savefig(buf,format="png",dpi=130);plt.close(fig)
            images[b]=buf.getvalue()
            row["status"]="SCREENING_COMPLETE_NOT_ADOPTED"
        except (ValueError,RuntimeError,OSError) as exc:
            row.update(status="BLOCKED",reason=str(exc))
        finally:
            frame=matcher=data=valid=native_sky=safe_preview=None
        print(f"{b}: {row['status']}",flush=True)
    stamp=datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    path=root/f"benchmark-sky-{stamp}.zip"
    temp=path.with_suffix(".partial")
    try:
        with zipfile.ZipFile(temp,"x",compression=zipfile.ZIP_DEFLATED) as z:
            z.writestr("sky-report.json",json.dumps(clean(out),indent=2,allow_nan=False))
            for b,data in images.items():
                z.writestr(f"{b}-scene-sky.png",data)
        temp.rename(path)
    finally:
        temp.unlink(missing_ok=True)
    print(f"Report: {path}",flush=True)
    return 0 if all(x["status"]=="SCREENING_COMPLETE_NOT_ADOPTED" for x in out["bands"].values()) else 2


if __name__=="__main__":
    raise SystemExit(main())
