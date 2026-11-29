import importlib.util
from pathlib import Path

p = Path(__file__).resolve().parents[1] / "scripts" / "collect_ngc2146sat_ccd.py"
spec = importlib.util.spec_from_file_location("ccd_acquisition", p)
mod = importlib.util.module_from_spec(spec)
spec.loader.exec_module(mod)


def test_exact_name_and_hash_not_prefix():
    name = mod.NAMES["ooi"]
    a = {"archive_filename": "/a/" + name, "md5sum": "a"*32}
    b = {"original_filename": name, "md5sum": "a"*32}
    c = {"archive_filename": "/a/" + name + ".other", "md5sum": "b"*32}
    d = {"original_filename": name, "md5sum": "bad"}
    assert set(mod.exact_candidates([a,b,c,d], name)) == {"a"*32}
    assert len(mod.exact_candidates([a, dict(b, md5sum="c"*32)], name)) == 2



def test_parse_qualified_and_legacy_archive_responses():
    fields = ["md5sum", "archive_filename"]
    row = {"md5sum": "a"*32, "archive_filename": mod.NAMES["ooi"]}
    for prefix in ("", "file:"):
        raw = {prefix+k: v for k,v in row.items()}
        header = {"HEADER": {k: {} for k in raw}}
        assert mod.parse_archive_response([header, raw], fields) == [row]
        assert mod.parse_archive_response([header], fields) == []


def test_parse_archive_response_rejects_invalid_schema():
    import pytest
    for bad in ({}, [], [{"error": "bad"}], [{"HEADER": {}}],
                [{"HEADER": {"md5sum": {}}}, {}]):
        with pytest.raises(ValueError):
            mod.parse_archive_response(bad, ["md5sum"])
