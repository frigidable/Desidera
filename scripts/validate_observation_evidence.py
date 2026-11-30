"""CORE-01a real-data acceptance driver for existing Legacy/T05 receipts.

No network, no photometry, no modification of inputs. Uses the generic
observation evidence adapter; receipt-specific orchestration stays here.
"""
from __future__ import annotations

import argparse
from datetime import datetime, timezone
from hashlib import sha256
import json
from pathlib import Path
import subprocess

from lsbpipe.photometry.native_fits import load_native_legacy_quartet
from lsbpipe.photometry.observation_evidence import (
    CCDProductSpec, MosaicLS9Spec, inspect_mosaic_ls9_triplet,
    describe_native_coadd, evidence_key,
)
from lsbpipe.surveys.observation_lineage import CCDIdentity


def digest(path):
    h = sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            h.update(chunk)
    return h.hexdigest()


def read_receipt(path, expected):
    raw = path.read_bytes()
    if sha256(raw).hexdigest() != expected:
        raise ValueError("Frozen receipt SHA differs: " + str(path))
    return json.loads(raw)


def safe_path(root, relative):
    p = Path(relative)
    if p.is_absolute() or ".." in p.parts:
        raise ValueError("Unsafe relative input path")
    path = root/p
    if not path.resolve().is_relative_to(root):
        raise ValueError("Input escapes root")
    if path.is_symlink() or any(v.is_symlink() for v in path.parents if v != root and v.is_relative_to(root)):
        raise ValueError("Symlinked original")
    return path


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", type=Path, required=True)
    p.add_argument("--release", required=True)
    p.add_argument("--region", required=True)
    p.add_argument("--brick", required=True)
    p.add_argument("--download-report", type=Path, required=True)
    p.add_argument("--download-sha256", required=True)
    p.add_argument("--lineage-report", type=Path, required=True)
    p.add_argument("--lineage-sha256", required=True)
    p.add_argument("--ccd-report", type=Path, required=True)
    p.add_argument("--ccd-sha256", required=True)
    a = p.parse_args()
    root = a.directory.resolve(strict=True)
    repo = Path(__file__).resolve().parent.parent
    def git(*args):
        return subprocess.check_output(["git", "-C", str(repo), *args], text=True).strip()
    if git("status", "--porcelain"):
        raise ValueError("Require clean checkout")
    commit = git("rev-parse", "HEAD")
    download = read_receipt(a.download_report, a.download_sha256)
    lineage = read_receipt(a.lineage_report, a.lineage_sha256)
    ccd = read_receipt(a.ccd_report, a.ccd_sha256)
    if (not download["complete"] or not lineage["metadata_audit_complete"]
        or lineage["science_adopted"] or ccd["science_adopted"]
        or not lineage["originals_unchanged"] or not ccd["originals_unchanged"]):
        raise ValueError("Unexpected parent status")
    if lineage["parent_sha256"].get("download") != a.download_sha256:
        raise ValueError("Lineage/download parent mismatch")
    if ccd["parent_sha256"].get("lineage") != a.lineage_sha256 or ccd["parent_sha256"].get("download") != a.download_sha256:
        raise ValueError("CCD receipt parent mismatch")
    inputs = {}
    def add(rel, h):
        if rel in inputs and inputs[rel] != h:
            raise ValueError("Conflicting input fingerprints")
        inputs[rel] = h
    for v in download["results"]:
        if v["state"] != "DOWNLOADED":
            raise ValueError("Original receipt incomplete")
        add(v["relative_path"], v["sha256"])
    for v in lineage["samples"].values():
        add(v["relative_path"], v["sha256"])
    for v in ccd["results"]:
        if v["status"] == "ARCHIVE_BYTES_VERIFIED":
            actual = v
        elif v["status"] == "BLOCKED":
            actual = v["transfer"]["quarantine"]
        else:
            raise ValueError("Unsupported CCD receipt state")
        add(actual["relative_path"], actual["sha256"])
    def verify():
        for rel, h in inputs.items():
            if digest(safe_path(root, rel)) != h:
                raise ValueError("Original changed: "+rel)
    verify()
    sample = lineage["samples"][a.release+"/"+a.brick]
    frame = load_native_legacy_quartet(root, release=a.release, region=a.region,
                                       brick=a.brick, band="z")
    coadd = describe_native_coadd(frame)
    for role, filename in frame.source_evidence["files"].items():
        rel = Path(filename).relative_to(root).as_posix()
        if coadd["source_hashes"][role] != inputs[rel]:
            raise ValueError("Loaded coadd not in frozen inventory")
    del frame
    rows = sample["rows"]
    observations = []
    grouped = {}
    for item in ccd["results"]:
        grouped.setdefault((item["expnum"], item["ccdname"], item["image_hdu"]), []).append(item)
    for (exp, detector, hdu), items in sorted(grouped.items()):
        matched = [v for v in rows if str(v["expnum"]) == exp and
                   v["ccdname"] == detector and v["image_hdu"] == hdu and
                   v["filter"] == "z" and v["camera"] == "mosaic"]
        if len(matched) != 1:
            raise ValueError("Missing or ambiguous selected CCD row")
        row = matched[0]
        if len(items) != 3 or {v["role"] for v in items} != {"ooi","oow","ood"}:
            raise ValueError("Unexpected triplet manifest")
        expected = MosaicLS9Spec(CCDIdentity("legacy_surveys", "mosaic", exp, detector),
                                  row["plver"], row["plprocid"],
                                  (row["height"], row["width"]), row["exptime"], row["ccdzpt"])
        ps = []
        for v in items:
            forensic = v["status"] != "ARCHIVE_BYTES_VERIFIED"
            actual = v["transfer"]["quarantine"] if forensic else v
            ps.append(CCDProductSpec(v["role"], safe_path(root, actual["relative_path"]),
                                     actual["sha256"], v["expected_md5"], hdu, forensic))
        r = inspect_mosaic_ls9_triplet(expected, ps)
        # The association has its own scope; leave the keyed core record intact.
        expected_blocked = any(v["status"] != "ARCHIVE_BYTES_VERIFIED" for v in items)
        expected_status = "BLOCKED" if expected_blocked else "NATIVE_DIAGNOSTIC_INPUT_ONLY"
        # A quarantined DQ must block, but no other unexpected product failure
        # can be hidden behind that expected block.
        checks = all((r["products"][v["role"]]["status"] == "PRODUCT_DIAGNOSTIC_VERIFIED"
                      if v["status"] == "ARCHIVE_BYTES_VERIFIED"
                      else r["products"][v["role"]].get("fits_status") == "NOT_READ"
                           and "ARCHIVE_MD5_MISMATCH" in r["products"][v["role"]]["reasons"]
                           and "FORENSIC_ONLY" in r["products"][v["role"]]["reasons"])
                     for v in items)
        observations.append(dict(evidence=r, asserted_coadd_constituent=True,
                                 joint_independent_likelihood_allowed=False,
                                 expected_status=expected_status,
                                 expected_gate_pass=bool(checks and r["status"] == expected_status)))
        print(exp, detector, r["status"], r["reasons"], flush=True)
    verify()
    if git("status", "--porcelain") or git("rev-parse", "HEAD") != commit:
        raise RuntimeError("Checkout changed")
    gate_pass = (coadd["status"] == "NATIVE_DIAGNOSTIC_INPUT_ONLY"
                 and bool(observations) and all(v["expected_gate_pass"] for v in observations))
    result = dict(schema="desidera.core-01a-real-validation/1",
                  git_commit=commit, git_dirty=False, originals_unchanged=True,
                  parent_sha256=dict(download=a.download_sha256, lineage=a.lineage_sha256, ccd=a.ccd_sha256),
                  input_count=len(inputs), coadd=coadd, ccd_observations=observations,
                  science_adopted=False, independence_certified=False,
                  quarantine_pixels_read=False, calibration_adopted=False,
                  expected_gate_pass=gate_pass,
                  status="DIAGNOSTIC_NOT_ADOPTED" if gate_pass else "UNEXPECTED_INPUT_GATE_FAILURE")
    result["evidence_sha256"] = evidence_key(result)
    stamp = datetime.now(timezone.utc).strftime("%Y%m%dT%H%M%S%fZ")
    path = root/f"core-01a-observation-evidence-{stamp}.json"
    with path.open("x", encoding="utf-8") as f:
        json.dump(result, f, indent=2, allow_nan=False)
    print("Report:", path)
    return 0 if gate_pass else 2


if __name__ == "__main__":
    raise SystemExit(main())
