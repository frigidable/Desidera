"""Collect external evidence for NGC2146sat without adopting catalogue matches.

No raw project files are modified. A single new ZIP preserves returned tables,
units, query parameters, source URLs and failures. Cone searches are discovery,
not total photometry or proof of absence. Network execution is opt-in via CLI.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
import hashlib
import importlib.metadata
import io
import json
from pathlib import Path
import zipfile

RA, DEC = 96.06744214860878, 77.96874953551217
BRICK = "0965p780"
RADIUS_ARCMIN = 3
MAX_RESPONSE = 32 * 1024 * 1024


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output", required=True, type=Path)
    parser.add_argument("--followup", action="store_true",
                        help="Use CDS mirrors and the NED names found in the first archive")
    parser.add_argument("--ps1-output", type=Path,
                        help="Optional separate ZIP of native PS1 cutouts (not photometry)")
    parser.add_argument("--catalogues-only", action="store_true",
                        help="Retry VizieR catalogues only, using the Harvard mirror")
    args = parser.parse_args()
    if args.catalogues_only and args.ps1_output is not None:
        parser.error("Catalogue retry cannot download PS1 images")
    if args.ps1_output is not None:
        if (args.ps1_output.exists() or not args.ps1_output.parent.is_dir()
                or args.ps1_output.resolve() == args.output.resolve()):
            parser.error("PS1 output must be a distinct new file in an existing directory")
    if args.output.exists() or not args.output.parent.is_dir():
        parser.error("Output must be a new file in an existing directory")
    import requests
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy.table import Table
    from astropy.wcs import WCS
    import numpy as np
    from astroquery.simbad import Simbad
    from astroquery.ipac.ned import Ned
    from astroquery.vizier import Vizier
    from astroquery.mast import Observations
    from astroquery.sdss import SDSS

    center = SkyCoord(RA, DEC, unit="deg", frame="icrs")
    radius = RADIUS_ARCMIN * u.arcmin
    entries = []
    versions = {p: importlib.metadata.version(p)
                for p in ("astropy", "astroquery", "requests")}
    report = dict(schema="desidera.ngc2146sat-external-evidence/1",
                  created_utc=datetime.now(timezone.utc).isoformat(),
                  center_icrs_deg=[RA, DEC], radius_arcmin=RADIUS_ARCMIN,
                  package_versions=versions, science_adopted=False,
                  covariance_calibrated=False, entries=entries)

    with zipfile.ZipFile(args.output, "x", compression=zipfile.ZIP_DEFLATED) as z:
        def save(name, raw):
            z.writestr(name, raw)
            return dict(path=name, bytes=len(raw),
                        sha256=hashlib.sha256(raw).hexdigest())

        def query(key, source, params, call):
            row = dict(key=key, source=source, parameters=params, files=[])
            entries.append(row)
            print(key, flush=True)
            try:
                result = call()
                if result is None:
                    tables = []
                elif isinstance(result, Table):
                    tables = [("result", result)]
                else:
                    tables = [(key, result[key]) for key in result.keys()]
                total = 0
                for i, (label, table) in enumerate(tables):
                    if not isinstance(table, Table):
                        raise TypeError("Expected Astropy table")
                    stream = io.StringIO()
                    table.write(stream, format="ascii.ecsv")
                    rec = save(f"{key}_{i}.ecsv", stream.getvalue().encode("utf-8"))
                    rec.update(table=str(label), rows=len(table),
                               columns=table.colnames)
                    row["files"].append(rec)
                    total += len(table)
                row.update(rows=total, status="RETURNED_ROWS" if total else
                           "NO_RETURNED_ROWS_NOT_ABSENCE")
            except Exception as exc:
                row.update(status="ERROR", error_type=type(exc).__name__,
                           error=str(exc)[:2000])
            print("  " + row["status"], flush=True)

        def download(key, url, params, validate):
            row = dict(key=key, source=url, parameters=params, files=[])
            entries.append(row)
            print(key, flush=True)
            try:
                with requests.get(url, params=params, timeout=(15, 90),
                                  stream=True) as response:
                    row["http_status"] = response.status_code
                    row["response_url"] = response.url
                    response.raise_for_status()
                    raw = bytearray()
                    for chunk in response.iter_content(65536):
                        raw.extend(chunk)
                        if len(raw) > MAX_RESPONSE:
                            raise ValueError("Response exceeds bounded metadata download")
                raw = bytes(raw)
                suffix, n = validate(raw)
                row["files"].append(save(key + suffix, raw))
                row.update(rows=n, status="RETURNED_ROWS" if n else
                           "NO_RETURNED_ROWS_NOT_ABSENCE")
            except Exception as exc:
                row.update(status="ERROR", error_type=type(exc).__name__,
                           error=str(exc)[:2000])
            print("  " + row["status"], flush=True)

        sim = Simbad()
        sim.TIMEOUT = 60
        if args.followup:
            sim.server = "simbad.harvard.edu"
        Ned.TIMEOUT = 60
        viz = Vizier(columns=["**"], row_limit=-1, timeout=60,
                     **({"vizier_server": "vizier.cfa.harvard.edu"} if args.followup or args.catalogues_only else {}))
        cone = dict(ra_deg=RA, dec_deg=DEC, radius_arcmin=RADIUS_ARCMIN)
        def collect_vizier():
            for key, cat in (
                ("lv", "J/MNRAS/479/4136"), ("50mgc", "J/AJ/167/31"), ("sga2020", "J/ApJS/269/3"),
                ("udg", "J/ApJS/267/27"), ("gaia", "I/355/gaiadr3"),
                ("allwise", "II/328/allwise"), ("2mass_psc", "II/246/out"),
                ("2mass_xsc", "VII/233/xsc"),
            ):
                query("vizier_" + key, "CDS VizieR:" + viz.VIZIER_SERVER, dict(cone, catalog=cat),
                      lambda cat=cat: viz.query_region(center, radius=radius, catalog=cat))

        if args.catalogues_only:
            collect_vizier()
            report["status"] = ("COLLECTED_WITH_ERRORS" if any(
                r["status"] == "ERROR" for r in entries) else "COLLECTED_NOT_REVIEWED")
            z.writestr("manifest.json", json.dumps(report, indent=2, ensure_ascii=False))
            print(f"Saved {args.output}; {report['status']}")
            return 0
        sim_names = ("[KKK2015] NGC2146sat", "PGC 5479042")
        if args.followup:
            sim_names += ("NGC 2146:[KKM2018a] sat", "WISEA J062415.56+775807.1")
        for i, name in enumerate(sim_names):
            query(f"simbad_name_{i}", "SIMBAD:" + sim.server, {"name": name},
                  lambda name=name: sim.query_object(name))
            query(f"simbad_ids_{i}", "SIMBAD:" + sim.server, {"name": name},
                  lambda name=name: sim.query_objectids(name))
        query("simbad_cone", "SIMBAD:" + sim.server, cone,
              lambda: sim.query_region(center, radius=radius))
        query("ned_cone", "NASA/IPAC NED", cone,
              lambda: Ned.query_region(center, radius=radius))
        ned_names = ("NGC2146sat", "PGC 5479042", "NGC 2146")
        if args.followup:
            ned_names = ("NGC 2146:[KKM2018a] sat", "WISEA J062415.56+775807.1")
        for i, name in enumerate(ned_names):
            query(f"ned_identity_{i}", "NASA/IPAC NED", {"name": name},
                  lambda name=name: Ned.query_object(name))
            for kind in ("photometry", "redshifts", "diameters", "references", "positions"):
                query(f"ned_{i}_{kind}", "NASA/IPAC NED",
                      {"name": name, "table": kind},
                      lambda name=name, kind=kind: Ned.get_table(name, table=kind))
        collect_vizier()
        if args.followup:
            query("galex_nga_products", "MAST", {"obsid": "1200"},
                  lambda: Observations.get_product_list("1200"))
        query("sdss_cone", "SDSS", cone,
              lambda: SDSS.query_region(center, radius=radius, spectro=False))
        query("mast_observations", "MAST", cone,
              lambda: Observations.query_region(center, radius=radius))

        def ps1_validate(raw):
            table = Table.read(raw.decode("utf-8").splitlines(), format="ascii")
            if not {"filename", "filter"}.issubset(table.colnames):
                raise ValueError("Unexpected PS1 filename service schema")
            return ".txt", len(table)

        download("ps1_stack_filenames",
                 "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
                 dict(ra=RA, dec=DEC, filters="grizy", type="stack"), ps1_validate)

        def ccd_validate(raw):
            with fits.open(io.BytesIO(raw), memmap=False) as hdus:
                tables = [h for h in hdus if isinstance(h, fits.BinTableHDU)]
                if len(tables) != 1:
                    raise ValueError("Expected exactly one CCD binary table")
                names = {n.lower() for n in tables[0].columns.names}
                mandatory = {"camera", "expnum", "ccdname", "filter",
                             "brick_x0", "brick_x1", "brick_y0", "brick_y1"}
                if not mandatory.issubset(names):
                    raise ValueError("Missing required CCD columns")
                return ".fits", len(tables[0].data)

        for release in ("dr9", "dr11"):
            url = (f"https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/"
                   f"{release}/north/coadd/096/{BRICK}/legacysurvey-{BRICK}-ccds.fits")
            download(release + "_north_ccds", url, {}, ccd_validate)
        if args.ps1_output is not None:
            # Store actual FITS separately. A successful receipt is not
            # a validated zero point, mask, sky or scientific measurement.
            ps1 = dict(status="COLLECTING", skycell=[2604, 58],
                       center_icrs_deg=[RA, DEC], size_pixels=1800,
                       science_adopted=False, products=[])
            report["ps1_cutouts"] = ps1
            with zipfile.ZipFile(args.ps1_output, "x",
                                 compression=zipfile.ZIP_DEFLATED) as images:
                for kind in ("stack", "stack.wt", "stack.mask", "stack.exp"):
                    params = dict(ra=RA, dec=DEC, filters="grizy", type=kind)
                    try:
                        response = requests.get(
                            "https://ps1images.stsci.edu/cgi-bin/ps1filenames.py",
                            params=params, timeout=(15, 90))
                        response.raise_for_status()
                        raw = response.content
                        if len(raw) > 1024*1024:
                            raise ValueError("Unexpected filename table size")
                        table = Table.read(raw.decode("utf-8").splitlines(), format="ascii")
                        save("ps1_" + kind + "_filenames.txt", raw)
                    except Exception as exc:
                        ps1["products"].append(dict(kind=kind, status="ERROR",
                                                    error=str(exc)[:2000]))
                        continue
                    for b in "grizy":
                        row = dict(kind=kind, band=b, status="RUNNING")
                        ps1["products"].append(row)
                        print("PS1", kind, b, flush=True)
                        try:
                            selected = table[(table["filter"] == b) &
                                             (table["projcell"] == 2604) &
                                             (table["subcell"] == 58)]
                            if len(selected) != 1:
                                raise ValueError("Expected one product in frozen skycell 2604.058")
                            name = str(selected[0]["filename"])
                            if not name.startswith("/rings.v3.skycell/2604/058/"):
                                raise ValueError("Unexpected source filename")
                            if "badflag" in table.colnames and int(selected[0]["badflag"]) != 0:
                                raise ValueError("Archive badflag set")
                            params = dict(ra=RA, dec=DEC, size=1800,
                                          format="fits", red=name)
                            with requests.get(
                                "https://ps1images.stsci.edu/cgi-bin/fitscut.cgi",
                                params=params, timeout=(15, 180), stream=True) as res:
                                row.update(url=res.url, http_status=res.status_code)
                                res.raise_for_status()
                                data = bytearray()
                                for chunk in res.iter_content(65536):
                                    data.extend(chunk)
                                    if len(data) > MAX_RESPONSE:
                                        raise ValueError("Cutout exceeds bounded download size")
                            raw = bytes(data)
                            with fits.open(io.BytesIO(raw), memmap=False) as hdus:
                                hdus.verify("exception")
                                h = [h for h in hdus if h.data is not None and
                                     h.data.ndim == 2 and
                                     isinstance(h, (fits.PrimaryHDU, fits.ImageHDU,
                                                    fits.CompImageHDU))]
                                if len(h) != 1:
                                    raise ValueError("Expected one 2D FITS raster")
                                h = h[0]
                                w = WCS(h.header).celestial
                                if not w.has_celestial:
                                    raise ValueError("No celestial WCS")
                                px, py = w.world_to_pixel(center)
                                ny, nx = h.data.shape
                                if not (0 <= px < nx and 0 <= py < ny):
                                    raise ValueError("Requested position outside returned FITS")
                                row.update(shape=[ny, nx], dtype=str(h.data.dtype),
                                           finite_fraction=float(np.isfinite(h.data).mean()),
                                           center_xy=[float(px), float(py)],
                                           bunit=h.header.get("BUNIT"),
                                           exptime=h.header.get("EXPTIME"),
                                           fpa_zp=h.header.get("FPA.ZP"),
                                           source_filename=name)
                            dest = f"ps1-2604.058-{b}-{kind}.fits"
                            images.writestr(dest, raw)
                            row.update(status="FITS_RECEIVED_NOT_VALIDATED", path=dest,
                                       bytes=len(raw), sha256=hashlib.sha256(raw).hexdigest())
                        except Exception as exc:
                            row.update(status="ERROR", error=str(exc)[:2000])
                ps1["status"] = ("COLLECTED_NOT_REVIEWED" if
                    len(ps1["products"]) == 20 and all(
                        r["status"] == "FITS_RECEIVED_NOT_VALIDATED" for r in ps1["products"])
                    else "COLLECTED_WITH_ERRORS")
                images.writestr("manifest.json", json.dumps(ps1, indent=2, allow_nan=False))
        report["status"] = "COLLECTED_WITH_ERRORS" if any(
            r["status"] == "ERROR" for r in entries) or report.get("ps1_cutouts", {}).get("status") == "COLLECTED_WITH_ERRORS" else "COLLECTED_NOT_REVIEWED"
        z.writestr("manifest.json", json.dumps(report, indent=2, ensure_ascii=False))
    print(f"Saved {args.output}; {report['status']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
