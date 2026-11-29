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


def test_parse_dual_aliases_from_live_response_shape():
    fields = ["md5sum", "archive_filename", "original_filename",
              "instrument", "proc_type"]
    expected = dict(md5sum="645532de30170099d17fad8c7afffd3b",
                    archive_filename="/net/archive/pipe/20170202/bok23m/2015A-0801/" + mod.NAMES["ooi"],
                    original_filename="/descache/bass/20170202/d7787.0035.fits",
                    instrument="90prime", proc_type="instcal")
    row = dict(expected, **{"file:"+k: v for k,v in expected.items()})
    header = {"HEADER": {k: "category" if k.split(":")[-1] in
                         ("instrument", "proc_type") else "str" for k in row}}
    assert mod.parse_archive_response([header, row], fields) == [expected]
    assert mod.parse_archive_response([header], fields) == []
    assert list(mod.exact_candidates([expected], mod.NAMES["ooi"])) == [expected["md5sum"]]


def test_parse_dual_aliases_rejects_conflict_and_missing():
    import pytest
    header = {"HEADER": {"md5sum": "str", "file:md5sum": "str"}}
    for row in ({"md5sum": "a"*32, "file:md5sum": "b"*32},
                {"md5sum": "a"*32}):
        with pytest.raises(ValueError):
            mod.parse_archive_response([header, row], ["md5sum"])
    with pytest.raises(ValueError):
        mod.parse_archive_response(
            [{"HEADER": {"md5sum": "str", "file:md5sum": "int"}}], ["md5sum"])
