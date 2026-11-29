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
    args = parser.parse_args()
    if args.output.exists() or not args.output.parent.is_dir():
        parser.error("Output must be a new file in an existing directory")
    import requests
    from astropy import units as u
    from astropy.coordinates import SkyCoord
    from astropy.io import fits
    from astropy.table import Table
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
                    tables = list(result.items())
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
        Ned.TIMEOUT = 60
        viz = Vizier(columns=["**"], row_limit=-1, timeout=60)
        cone = dict(ra_deg=RA, dec_deg=DEC, radius_arcmin=RADIUS_ARCMIN)
        for i, name in enumerate(("[KKK2015] NGC2146sat", "PGC 5479042")):
            query(f"simbad_name_{i}", "SIMBAD", {"name": name},
                  lambda name=name: sim.query_object(name))
            query(f"simbad_ids_{i}", "SIMBAD", {"name": name},
                  lambda name=name: sim.query_objectids(name))
        query("simbad_cone", "SIMBAD", cone,
              lambda: sim.query_region(center, radius=radius))
        query("ned_cone", "NASA/IPAC NED", cone,
              lambda: Ned.query_region(center, radius=radius))
        for i, name in enumerate(("NGC2146sat", "PGC 5479042", "NGC 2146")):
            query(f"ned_identity_{i}", "NASA/IPAC NED", {"name": name},
                  lambda name=name: Ned.query_object(name))
            for kind in ("photometry", "redshifts", "diameters", "references", "distances"):
                query(f"ned_{i}_{kind}", "NASA/IPAC NED",
                      {"name": name, "table": kind},
                      lambda name=name, kind=kind: Ned.get_table(name, table=kind))
        for key, cat in (
            ("lv", "J/MNRAS/479/4136"), ("sga2020", "J/ApJS/269/3"),
            ("udg", "J/ApJS/267/27"), ("gaia", "I/355/gaiadr3"),
            ("allwise", "II/328/allwise"), ("2mass_psc", "II/246/out"),
            ("2mass_xsc", "VII/233/xsc"),
        ):
            query("vizier_" + key, "CDS VizieR", dict(cone, catalog=cat),
                  lambda cat=cat: viz.query_region(center, radius=radius, catalog=cat))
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
        report["status"] = "COLLECTED_WITH_ERRORS" if any(
            r["status"] == "ERROR" for r in entries) else "COLLECTED_NOT_REVIEWED"
        z.writestr("manifest.json", json.dumps(report, indent=2, ensure_ascii=False))
    print(f"Saved {args.output}; {report['status']}")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
