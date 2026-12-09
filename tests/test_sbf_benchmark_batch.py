"""Offline contract tests for the SBF17 batch input runner."""
import hashlib
import json
from pathlib import Path
import sys
import zipfile

import pytest
from lsbpipe.surveys.legacy import BrickHit

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
import sbf_benchmark as b


def plan():
    rows,h=b.registry()
    cfg=b.settings("dr9","north",6.,60.,90.,150.,8)
    objects=b.select(["DB04","DB06"],rows)
    hit=BrickHit("dr9","north","1830p360",182.9,183.2,35.9,36.1,{"g":3,"r":4})
    return b.make_plan(objects,cfg,lambda f:[hit],[],h)


def test_registry_and_holdout_lock():
    rows,_=b.registry()
    assert len(rows)==24
    assert len([r for r in rows.values() if r["split"]=="holdout"])==11
    for ids in (["DB14"],["DB03"],["DB04","DB04"],["DB99"]):
        with pytest.raises(ValueError):
            b.select(ids,rows)


def test_plan_dedup_and_tamper():
    p=plan()
    assert len(b.verify_plan(p))==8
    assert sum(len(c["manifest"]["products"]) for c in p["cases"])==16
    p["settings"]["target_radius_arcsec"]=59
    with pytest.raises(ValueError,match="hash"):
        b.verify_plan(p)


def test_resigned_product_tamper():
    p=plan()
    p["cases"][0]["manifest"]["products"][0]["url"]="https://invalid.example/a"
    del p["plan_sha256"]
    p["plan_sha256"]=b.digest(b.encode(p))
    with pytest.raises(ValueError,match="manifest"):
        b.verify_plan(p)


def test_offline_run_and_bundle(tmp_path,monkeypatch):
    from lsbpipe.surveys import transfer
    def fail(*a,**k):
        pytest.fail("Unexpected network transfer")
    monkeypatch.setattr(transfer,"download_product",fail)
    p=plan()
    path=tmp_path/"plan.json"
    path.write_bytes(b.encode(p))
    out=tmp_path/"return.zip"
    assert b.main(["run","--plan",str(path),"--cache",str(tmp_path),
                   "--output",str(out)])==2
    with zipfile.ZipFile(out) as z:
        assert z.testzip() is None
        report=json.loads(z.read("report.json"))
        assert report["unique_products"]==8
        assert report["requested_products"]==16
        assert all(r["state"]=="MISSING_LOCAL" for r in report["inventory"])
        assert all(c["sbf_status"]=="NOT_EVALUATED" for c in report["cases"])
        assert report["distance_Mpc"] is None and not report["science_adopted"]
        for f in json.loads(z.read("manifest.json"))["files"]:
            raw=z.read(f["path"])
            assert len(raw)==f["size_bytes"]
            assert hashlib.sha256(raw).hexdigest()==f["sha256"]
    assert not (tmp_path/".sbf17-cache.lock").exists()


def test_existing_file_never_overwritten(tmp_path,monkeypatch):
    from lsbpipe.surveys import transfer
    def fail(*a,**k):
        pytest.fail("Existing file should not trigger network")
    monkeypatch.setattr(transfer,"download_product",fail)
    e=b.verify_plan(plan())[0]
    p=tmp_path/e["relative_path"]
    p.parent.mkdir(parents=True)
    p.write_bytes(b"bad")
    assert b.acquire(e,tmp_path,True,b.MIB)["state"]=="ERROR"
    assert p.read_bytes()==b"bad"
    raw=b"SIMPLE  ="+b" "*71
    p.write_bytes(raw)
    r=b.acquire(e,tmp_path,True,b.MIB)
    assert r["state"]=="REUSED_LOCAL_UNVERIFIED"
    assert r["sha256"]==hashlib.sha256(raw).hexdigest()


def test_lock(tmp_path):
    with b.locked(tmp_path):
        with pytest.raises(FileExistsError):
            with b.locked(tmp_path):
                pass
    assert not (tmp_path/".sbf17-cache.lock").exists()


def test_supplemental_kdg64_preserves_frozen_sample():
    fixed,h=b.registry()
    expanded,h2=b.registry(include_supplemental=True)
    assert len(fixed)==24 and h==h2
    assert set(expanded)-set(fixed)=={"DEV-KDG64"}
    assert all(expanded[k]==v for k,v in fixed.items())
    obj=b.select(["DEV-KDG64"],expanded)[0]
    assert obj["name"]=="KDG 64" and obj["field_group"]=="M81"
    assert obj["ra_deg"]==151.758333 and obj["dec_deg"]==67.828722
    assert obj["split"]=="development"
    cfg=b.settings("dr9","north",12.,150.,270.,330.,8)
    hit=BrickHit("dr9","north","1517p678",151.5,152.,67.7,67.95,{"g":3,"r":4})
    p=b.make_plan([obj],cfg,lambda f:[hit],[],h)
    assert len(b.verify_plan(p))==8
    with pytest.raises(ValueError,match="Holdout"):
        b.select(["DB14"],expanded)


def test_serial_transient_retries(tmp_path,monkeypatch):
    import http.client
    from lsbpipe.surveys import transfer
    entries=b.verify_plan(plan())[:3]
    errors=[TimeoutError("The read operation timed out"),
            http.client.RemoteDisconnected("Remote end closed connection without response"),
            ValueError("Invalid science FITS")]
    initial=[b.transfer_error(e["relative_path"],err) for e,err in zip(entries,errors)]
    calls=[];delays=[]
    def download(e,cache,**kw):
        calls.append(e["relative_path"])
        if e==entries[0] and calls.count(e["relative_path"])==1:
            raise TimeoutError("Repeated timeout")
        return dict(relative_path=e["relative_path"],state="DOWNLOADED",size_bytes=80,sha256="test")
    monkeypatch.setattr(transfer,"download_product",download)
    monkeypatch.setattr(b.time,"sleep",delays.append)
    out=b.retry_failed(entries,initial,tmp_path,b.MIB,2)
    assert [r["state"] for r in out]==["DOWNLOADED","DOWNLOADED","ERROR"]
    assert calls==[entries[0]["relative_path"]]*2+[entries[1]["relative_path"]]
    assert delays==[2,4,2]
    assert out[0]["retry_attempts"]==2 and len(out[0]["retry_history"])==2
    assert out[1]["retry_attempts"]==1
    assert "retry_attempts" not in out[2]


def test_retry_http_and_local_policy():
    import urllib.error
    import http.client
    from email.message import Message
    def err(code,header=None):
        headers=Message()
        if header is not None:headers["Retry-After"]=header
        return urllib.error.HTTPError("https://example.invalid",code,"test",headers,None)
    assert b.transient_transfer_error(err(503))
    assert not b.transient_transfer_error(err(404))
    assert b.transient_transfer_error(urllib.error.URLError(TimeoutError()))
    assert b.transient_transfer_error(http.client.IncompleteRead(b"bad",100))
    assert not b.transient_transfer_error(PermissionError())
    assert not b.transient_transfer_error(ValueError("bad FITS"))
    assert b.transfer_error("test",err(429,"15"))["retry_after_seconds"]==15
    assert not b.transfer_error("test",err(429,"120"))["retryable"]
    assert not b.transfer_error("test",err(429,"Thu, 10 Dec 2026 12:00:00 GMT"))["retryable"]
