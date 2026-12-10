"""Receipt integrity is not scientific validity; offline negative controls."""
from hashlib import sha256
import csv
import json
from pathlib import Path
import runpy
import zipfile

import pytest

# In checkout, scripts are outside the installed package.
SCRIPT = Path(__file__).resolve().parents[1] / "scripts" / "validate_frozen_receipts.py"
ns = runpy.run_path(str(SCRIPT))
audit, FIELDS = ns["audit"], ns["FIELDS"]


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


@pytest.fixture
def receipts(tmp_path):
    p = tmp_path / "a.json"
    q = tmp_path / "b.zip"
    m = tmp_path / "manifest.tsv"
    p.write_text("{}", encoding="utf-8")
    def make(*, parent=None, member="r.json", count=1, dirty=False, adopt=False):
        with zipfile.ZipFile(q, "w") as z:
            z.writestr("r.json", json.dumps({"git_commit":"a"*40, "git_dirty":dirty,
                      "science_adopted":adopt, "parent_sha256":{"a":parent or digest(p)}}))
        with m.open("w", encoding="utf-8", newline="") as f:
            w = csv.writer(f, delimiter="\t")
            w.writerow(FIELDS)
            w.writerows([["a.json", digest(p), "", "", 0],
                         ["b.zip", digest(q), member, "a"*40, count]])
    make()
    return tmp_path, p, q, m, make


def test_frozen_graph_does_not_adopt_science(receipts):
    root, p, q, m, _ = receipts
    before = [digest(v) for v in (p, q, m)]
    report = audit(root, m)
    assert report["receipt_count"] == 2
    assert report["parent_reference_count"] == 1
    assert report["zip_count"] == 1
    for flag in ("science_adopted", "numerical_regression_run", "original_fits_rehashed",
                 "independence_certified"):
        assert report[flag] is False
    assert before == [digest(v) for v in (p, q, m)]


@pytest.mark.parametrize("kw,error", [
    ({"parent":"0"*64}, "Unresolved parent"),
    ({"member":"missing.json"}, "missing ZIP member"),
    ({"count":0}, "Parent count differs"),
    ({"dirty":True}, "execution/adoption state"),
    ({"adopt":True}, "execution/adoption state"),
])
def test_bad_lineage_is_blocked(receipts, kw, error):
    root, _, _, m, make = receipts
    make(**kw)
    with pytest.raises(ValueError, match=error):
        audit(root, m)


@pytest.mark.parametrize("missing", [False, True])
def test_changed_or_missing_receipt(receipts, missing):
    root, p, _, m, _ = receipts
    if missing:
        p.unlink()
    else:
        p.write_text('{"changed":true}', encoding="utf-8")
    with pytest.raises(ValueError, match="Missing or symlinked" if missing else "SHA256 mismatch"):
        audit(root, m)
