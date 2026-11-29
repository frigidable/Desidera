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
