"""BK5N SBF04D: frozen source census and local PSF-candidate identity audit.

Counts are catalogue counts, not a completeness-corrected LF. No distance
or contamination adoption. Requires Astropy (existing astro extra).
"""
from __future__ import annotations

import argparse
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np
from scipy.spatial import cKDTree

SOURCE_SHA = "24e97be5ddeea0deb1cd9a52070e045b26cfe9acdeda51fd31df67d6c500beeb"
BRICKS = ("1508p682", "1515p682")
EDGES = np.arange(18., 25.51, .5)


def sha(raw):
    return hashlib.sha256(raw).hexdigest()


def read_npz(z, name):
    with np.load(io.BytesIO(z.read(name)), allow_pickle=False) as a:
        return {k: a[k] for k in a.files}


def verify_zip(z):
    if z.testzip() is not None:
        raise ValueError("ZIP CRC failure")
    m = json.loads(z.read("manifest.json"))
    for k, h in m["files_sha256"].items():
        if sha(z.read(k)) != h:
            raise ValueError("Member digest mismatch: " + k)


def strings(col):
    return np.char.strip(np.asarray(col).astype("U"))


def census(cat, support, x0, y0):
    """Nearest native pixel, owned support and primary catalogue rows only."""
    x = np.rint(cat["bx"] - x0).astype(int)
    y = np.rint(cat["by"] - y0).astype(int)
    inside = (x >= 0) & (x < support.shape[1]) & (y >= 0) & (y < support.shape[0])
    select = inside & np.asarray(cat["brick_primary"], bool)
    idx = np.flatnonzero(select)
    select[idx] &= support[y[idx], x[idx]]
    select &= (np.isfinite(cat["flux_r"]) & (cat["flux_r"] > 0) &
               np.isfinite(cat["flux_ivar_r"]) & (cat["flux_ivar_r"] > 0))
    c = cat[select]
    mag = 22.5 - 2.5 * np.log10(c["flux_r"])
    sn = c["flux_r"] * np.sqrt(c["flux_ivar_r"])
    gaia = (strings(c["ref_cat"]) == "G3") & (c["ref_id"] > 0)
    return dict(rows=len(c), gaia=int(gaia.sum()),
                psf=int((strings(c["type"]) == "PSF").sum()),
                hist=np.histogram(mag, EDGES)[0].tolist(),
                hist5=np.histogram(mag[sn >= 5], EDGES)[0].tolist())


def point_recovery(data, kernel):
    """Conditional r-only recovery near an already specified position.

    Nonoverlapping control stamps, independent train/test subsets, local
    plane projection, 25 centroid hypotheses, empirical 99th-percentile
    null maximum. No actual full-field source detector or catalogue refit.
    """
    from scipy.ndimage import binary_erosion, shift

    k = np.asarray(kernel, float)
    if k.shape != (31, 31) or not np.isfinite(k).all() or not np.isclose(k.sum(), 1):
        raise ValueError("Expected normalized empirical 31x31 PSF")
    rng = np.random.default_rng(1904)
    yy, xx = np.mgrid[-15:16, -15:16]
    b = np.stack([np.ones_like(xx), xx, yy], -1).reshape(-1, 3)
    templates = np.array([shift(k, (y, x), order=1, mode="constant").ravel()
                          for y in range(-2, 3) for x in range(-2, 3)])
    q = np.linalg.qr(b)[0]
    t = templates - (templates @ q) @ q.T
    t /= np.sum(t*t, axis=1)[:, None]
    rows = []
    for i in range(2):
        a, g = data[f"sky_r_{i}.npz"], data[f"sky_g_{i}.npz"]
        m = a["prior_safe"] & g["prior_safe"]
        eligible = binary_erosion(m, structure=np.ones((31, 31)))
        ny, nx = m.shape
        dy, dx = rng.integers(0, 31, size=2)
        pts = [(y,x) for y in range(15+dy, ny-15, 31)
               for x in range(15+dx, nx-15, 31) if eligible[y,x]]
        rng.shuffle(pts)
        v = np.array([a["image_nMgy"][y-15:y+16,x-15:x+16].ravel() for y,x in pts])
        n = len(v)
        if n < 40:
            raise ValueError("Insufficient disjoint control stamps")
        split = n//2
        null = v @ t.T
        threshold = np.quantile(null[:split].max(axis=1), .99)
        test = null[split:]
        baseline = test.max(axis=1) > threshold
        mags = np.arange(21, 25.01, .5)
        recovery = []
        for mag in mags:
            flux = 10**(.4*(22.5-mag))
            sim = []
            for j in range(len(test)):
                dy, dx = rng.uniform(-.5,.5,2)
                inj = shift(k,(dy,dx),order=1,mode="constant")
                inj /= inj.sum()
                sim.append((test[j]+flux*(t@inj.ravel())).max() > threshold)
            recovery.append(float(np.mean(sim)))
        rows.append(dict(brick=i, stamps=n, train=split, test=n-split,
                         threshold_nMgy=float(threshold),
                         null_rate=float(baseline.mean()), magnitudes=mags.tolist(),
                         fraction=recovery))
    return rows


def main():
    from astropy.io import fits
    from astropy.wcs import WCS

    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--sources", type=Path, required=True)
    p.add_argument("--sbf-inputs", type=Path, required=True)
    p.add_argument("--psf-audit", type=Path, required=True)
    p.add_argument("--output", type=Path, required=True)
    args = p.parse_args()
    if sha(args.sources.read_bytes()) != SOURCE_SHA:
        raise ValueError("Frozen SBF04D source identity differs")
    with zipfile.ZipFile(args.sources) as z, zipfile.ZipFile(args.sbf_inputs) as old, zipfile.ZipFile(args.psf_audit) as ps:
        verify_zip(z)
        verify_zip(old)
        r = json.loads(z.read("result.json"))
        if sha(args.sbf_inputs.read_bytes()) != r["parent_sha256"]:
            raise ValueError("Parent SBF01 identity differs")
        a = read_npz(old, "arrays.npz")
        candidates = json.loads(ps.read("candidates.json"))
        audit = json.loads(ps.read("evaluation.json"))
        if audit["input_sha256"] != r["parent_sha256"]:
            raise ValueError("PSF audit lineage differs")
        data, counts, cats = {}, {}, {}
        pieces = {v["member"]: v for v in r["pieces"]}
        for name, v in pieces.items():
            prefix = name[:-4] + "_"
            x = read_npz(z, name)
            s = x["prior_safe"]
            np.testing.assert_array_equal(s, a[prefix+("valid" if v["role"] == "target" else "safe")])
            for k, l in (("image_nMgy", "image_nMgy"), ("invvar_nMgy2", "ivar_nMgy2"), ("nexp", "nexp")):
                np.testing.assert_array_equal(x[k][s], a[prefix+l][s])
            data[name] = x
            counts[name] = int(s.sum())
        for v in r["catalogues"]:
            with fits.open(io.BytesIO(z.read(v["member"])), memmap=False) as hdus:
                t = next(h for h in hdus if isinstance(h, fits.BinTableHDU))
                keys = ("bx", "by", "ra", "dec", "brick_primary", "objid", "type",
                        "ref_cat", "ref_id", "flux_r", "flux_ivar_r", "nobs_r", "fitbits", "maskbits")
                # Astropy evaluates FITS logical columns before copying.
                cat = {k: np.array(t.data[k]) for k in keys}
                cats[v["brick"]] = cat
        cat = cats[BRICKS[0]]
        xy = np.column_stack([cat["bx"], cat["by"]])
        tree = cKDTree(xy)
        x0, y0, _, _ = pieces["target_r.npz"]["window_xyxy"]
        matches = []
        for row in candidates["r"]:
            pos = [row["x"]+row["dx"]+x0, row["y"]+row["dy"]+y0]
            dis, ind = tree.query(pos, k=2)
            j = ind[0]
            matches.append(dict(id=row["id"], distance=float(dis[0]), second=float(dis[1]),
                objid=int(cat["objid"][j]), type=str(strings(cat["type"])[j]),
                ref_cat=str(strings(cat["ref_cat"])[j]), ref_id=str(cat["ref_id"][j]),
                primary=bool(cat["brick_primary"][j]), rmag=float(22.5-2.5*np.log10(cat["flux_r"][j])),
                nobs_r=int(cat["nobs_r"][j]), fitbits=int(cat["fitbits"][j]), maskbits=int(cat["maskbits"][j])))
        rows = []
        for i, brick in enumerate(BRICKS):
            name = f"sky_g_{i}.npz"
            v = pieces[name]
            g, rr = data[name], data[f"sky_r_{i}.npz"]
            w = WCS(fits.Header.fromstring(v["wcs_header"], sep="\n")).celestial
            x0, y0, _, _ = v["window_xyxy"]
            c = cats[brick]
            xp, yp = w.all_world2pix(c["ra"], c["dec"], 0)
            delta = np.hypot(xp-(c["bx"]-x0), yp-(c["by"]-y0))
            if np.max(delta) > .01:
                raise ValueError("Tractor BX/BY parity failed")
            cx, cy = w.all_world2pix(151.167917, 68.255556, 0)
            yy, xx = np.indices(g["valid"].shape)
            radius = np.hypot(xx-cx, yy-cy)*.262
            support = g["valid"] & rr["valid"] & g["owned"] & rr["owned"] & (radius >= 120) & (radius < 200)
            for k in ("BRIGHT", "GALAXY", "CLUSTER", "MEDIUM"):
                if "reason_"+k in g:
                    support &= ~g["reason_"+k] & ~rr["reason_"+k]
            # Convert columns into a structured table for the pure census kernel.
            structured = np.rec.fromarrays(list(c.values()), names=list(c))
            row = census(structured, support, x0, y0)
            row.update(brick=brick, pixels=int(support.sum()), area_arcmin2=float(support.sum()*.068644/3600),
                       max_bxby_offset_pix=float(delta.max()))
            rows.append(row)
        kernels = read_npz(ps, "kernels.npz")
        recovery = point_recovery(data, kernels["r_empirical"])
    out = dict(status="SOURCE_CENSUS_NOT_ADOPTED", archive_sha256=SOURCE_SHA,
               safe_counts=counts, matches=matches, mag_edges=EDGES.tolist(), census=rows,
               conditional_point_recovery=recovery,
               completeness_measured=False, distance_measured=False, science_adopted=False)
    with args.output.open("x", encoding="utf-8") as f:
        json.dump(out, f, indent=2, allow_nan=False)
    print(json.dumps(out, indent=2))


if __name__ == "__main__":
    main()
