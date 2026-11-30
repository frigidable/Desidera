"""Offline audit of a frozen receipt manifest, not a numerical science replay.

Only explicit manifest paths are read. The manifest is trusted configuration
from version control; its digest is recorded, not a digital signature.
"""
from __future__ import annotations

import argparse
import csv
from hashlib import sha256
import io
import json
from pathlib import Path
import re
import zipfile

FIELDS = ("filename", "sha256", "json_member", "git_commit", "parent_count")
LEGACY_PARENT_FIELDS = ("download_report_sha256", "preflight_sha256",
                        "scene_report_sha256", "moffat_report_sha256")
HEX = re.compile(r"[0-9a-f]{64}")


def audit(root, manifest):
    root = Path(root).resolve(strict=True)
    raw = Path(manifest).read_bytes()
    reader = csv.DictReader(io.StringIO(raw.decode("utf-8-sig")), delimiter="\t")
    if tuple(reader.fieldnames or ()) != FIELDS:
        raise ValueError("Unknown manifest columns")
    entries = list(reader)
    if not entries:
        raise ValueError("Empty receipt manifest")
    names, digests = set(), set()
    for row in entries:
        name, digest = row["filename"], row["sha256"]
        if (not name or Path(name).name != name or name in (".", "..")
                or "/" in name or "\\" in name or ":" in name):
            raise ValueError("Receipt must be a basename")
        if name in names or digest in digests or not HEX.fullmatch(digest):
            raise ValueError("Duplicate receipt name/digest or invalid SHA256")
        if not re.fullmatch(r"(?:[0-9a-f]{40})?", row["git_commit"]):
            raise ValueError("Invalid execution commit")
        if not row["parent_count"].isdigit():
            raise ValueError("Invalid parent count")
        names.add(name)
        digests.add(digest)
    graph, results = {}, []
    for row in entries:
        path = root / row["filename"]
        if path.is_symlink() or not path.is_file():
            raise ValueError("Missing or symlinked receipt: " + path.name)
        data = path.read_bytes()
        digest = sha256(data).hexdigest()
        if digest != row["sha256"]:
            raise ValueError("Receipt SHA256 mismatch: " + path.name)
        member = row["json_member"]
        if member:
            with zipfile.ZipFile(io.BytesIO(data)) as archive:
                members = archive.namelist()
                if len(members) != len(set(members)) or members.count(member) != 1:
                    raise ValueError("Duplicate or missing ZIP member: " + path.name)
                if archive.testzip() is not None:
                    raise ValueError("ZIP CRC failure: " + path.name)
                receipt = json.loads(archive.read(member))
        else:
            receipt = json.loads(data)
        if not isinstance(receipt, dict):
            raise ValueError("Expected receipt mapping: " + path.name)
        if receipt.get("git_commit", "") != row["git_commit"]:
            raise ValueError("Execution commit mismatch: " + path.name)
        if row["git_commit"] and (receipt.get("git_dirty") is not False
                                 or receipt.get("science_adopted") is not False):
            raise ValueError("Unexpected execution/adoption state: " + path.name)
        parents = receipt.get("parent_sha256", {})
        if not isinstance(parents, dict):
            raise ValueError("Malformed parent mapping: " + path.name)
        parents = {"parent_sha256."+k: v for k, v in parents.items()}
        parents.update({k: receipt[k] for k in LEGACY_PARENT_FIELDS if k in receipt})
        if len(parents) != int(row["parent_count"]):
            raise ValueError("Parent count differs: " + path.name)
        for field, value in parents.items():
            if not isinstance(value, str) or value not in digests:
                raise ValueError("Unresolved parent: " + path.name + " " + field)
        graph[digest] = tuple(parents.values())
        results.append(dict(filename=path.name, sha256=digest, size_bytes=len(data),
                            git_commit=row["git_commit"] or None, parents=parents,
                            status=receipt.get("status"), zip_crc_checked=bool(member)))
    visiting, done = set(), set()
    def visit(node):
        if node in visiting:
            raise ValueError("Cyclic receipt dependency")
        if node not in done:
            visiting.add(node)
            for parent in graph[node]:
                visit(parent)
            visiting.remove(node)
            done.add(node)
    for node in graph:
        visit(node)
    return dict(schema="desidera.frozen-receipt-audit/1", status="RECEIPT_GRAPH_VERIFIED",
                manifest_sha256=sha256(raw).hexdigest(), receipt_count=len(results),
                parent_reference_count=sum(len(v) for v in graph.values()),
                zip_count=sum(v["zip_crc_checked"] for v in results),
                total_bytes=sum(v["size_bytes"] for v in results), receipts=results,
                original_fits_rehashed=False, numerical_regression_run=False,
                science_adopted=False, independence_certified=False)


def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument("--directory", required=True, type=Path)
    p.add_argument("--manifest", required=True, type=Path)
    p.add_argument("--output", type=Path, help="New JSON only; never overwrite")
    a = p.parse_args()
    result = audit(a.directory, a.manifest)
    if a.output is not None:
        with a.output.open("x", encoding="utf-8") as f:
            json.dump(result, f, indent=2, allow_nan=False)
    print(json.dumps({k:v for k,v in result.items() if k != "receipts"}, indent=2))
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
