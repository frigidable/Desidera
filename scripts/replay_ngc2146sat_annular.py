"""Replay the archived NGC2146sat ring-domain reference through DESIDERA.

Requires local historical archives. No downloads, no FITS edits, no adoption.
Run with Python 3.10+ and an installed checkout. Output is a new JSON file.
"""
from __future__ import annotations

import argparse
import csv
import hashlib
import io
import json
from pathlib import Path
import zipfile

import numpy as np

from lsbpipe.photometry.annular_inference import fit_conditional_gls, conditional_holdout
from lsbpipe.photometry.radial_models import sersic_intensity

TEMPLATE_MEMBER = "NGC2146sat_outer_control_template.npz"
TEMPLATE_HASH = "8ce18207e5c9adc9ffc4e31070c07e946708767d88c556feae4eb502d4caa355"
REFERENCE_HASH = "b677b20fa4d53beea80bf315fbeceeea1db0e00c36c2c7cc7cb125f684e38cb7"
HOLDOUT_HASH = "2c695197c2f679fb569383cc4211b6dcf31f81538e44a23c34eb2331798b775f"
KEY = "core26_compact_refit_50_L15_A50"
HOLDOUT_KEY = "core26_compact_refit_45_L15_A50"
SOURCE_CHECK_HASH = "f27db2ad782425a9344b28c67bb4e76dfe9d6ab3346f2eaf23cfb8bcaee3e0f0"


def digest(data):
    return hashlib.sha256(data).hexdigest()


ORIGINAL_SHA256 = {
    "g_image":"9a36705f5682a7484973c0b0ed819ee6c1445c92f3db07279edf5656e2d16f31",
    "g_invvar":"7fe9eeb55934e29186384447fd7cdf9d5cc233ac1b11a58269d70c033106964d",
    "g_nexp":"ba3dd6f31e6c169d7ba471f95215f882034ff9c8bc25b6cbd18789e691f94672",
    "r_image":"d013e9da6623add3f1fc6439a17c917df7bbb05091585601275ac06c369e6df4",
    "r_invvar":"d3e62dbea249ededae6de8bd58d89e7806cce804dadcf30525d9131ef5c6aea2",
    "r_nexp":"b2d61c9b6c0f93281a93e51ba4dd26d9140974d92fa8d3c46b9563181044f25d",
    "maskbits":"77dff867282b8dcd210fedae7ddb74e6c7584f30a90e9166fedeb96357b2bdbe",
    "tractor":"45fe197aeee8006dbf59a05482d874b777cb8272c49208498f95caa7451ff272",
}


def original_preflight(root):
    """Verify original local file bytes, without opening or altering FITS."""
    root=Path(root)
    coadd=root/"dr11/north/coadd/096/0965p780"
    files={}
    for key,expected in ORIGINAL_SHA256.items():
        if key=="tractor":
            path=root/"dr11/north/tractor/096/tractor-0965p780.fits"
        elif key=="maskbits":
            path=coadd/"legacysurvey-0965p780-maskbits.fits.fz"
        else:
            band,kind=key.split("_")
            path=coadd/f"legacysurvey-0965p780-{kind}-{band}.fits.fz"
        actual=None
        if path.is_file():
            h=hashlib.sha256()
            with path.open("rb") as f:
                for block in iter(lambda:f.read(1024*1024),b""):
                    h.update(block)
            actual=h.hexdigest()
        files[key]={"path":str(path),"expected_sha256":expected,
                    "actual_sha256":actual,
                    "status":"MATCH" if actual==expected else ("MISSING" if actual is None else "MISMATCH")}
    return {"files":files,"all_original_bytes_match":all(v["status"]=="MATCH" for v in files.values()),
            "fits_pixels_reprocessed":False}


def checked_archive(path, expected):
    data=Path(path).read_bytes()
    if digest(data)!=expected:
        raise ValueError(f"Reference SHA-256 mismatch: {path}")
    return zipfile.ZipFile(io.BytesIO(data))


def csv_rows(z,name):
    return list(csv.DictReader(io.StringIO(z.read(name).decode("utf-8"))))


def replay(template_archive, reference_archive, holdout_archive, source_check_archive=None):
    with zipfile.ZipFile(template_archive) as z:
        data=z.read(TEMPLATE_MEMBER)
    if digest(data)!=TEMPLATE_HASH:
        raise ValueError("Archived operator template SHA-256 mismatch")
    with np.load(io.BytesIO(data),allow_pickle=False) as z:
        t={name:z[name] for name in ("rg","ops_g","ops_r","d","C","init","lo","hi")}
    with checked_archive(reference_archive,REFERENCE_HASH) as z:
        rows=[r for r in csv_rows(z,"rings.csv") if r["key"]==KEY]
        fits=[r for r in csv_rows(z,"fits.csv") if r["key"]==KEY]
        with np.load(io.BytesIO(z.read("covariances.npz")),allow_pickle=False) as c:
            reference_cov=c[KEY]
    with checked_archive(holdout_archive,HOLDOUT_HASH) as z:
        held=[r for r in csv_rows(z,"holdout_45_50.csv") if r["key"]==HOLDOUT_KEY]
    ordered=[r for b in "gr" for r in sorted(
        (r for r in rows if r["band"]==b),key=lambda row:float(row["a"]))]
    if len(ordered)!=20 or len(fits)!=2 or len(held)!=1:
        raise ValueError("Incomplete archived reference")
    for i,b in enumerate("gr"):
        if [float(r["a"]) for r in ordered[i*10:(i+1)*10]]!=list(range(5,51,5)):
            raise ValueError("Reference ring order mismatch")
    d,c=t["d"],t["C"]
    np.testing.assert_allclose(d,[float(r["observed"]) for r in ordered],rtol=0,atol=1e-10)
    np.testing.assert_allclose(c,reference_cov,rtol=0,atol=1e-10)
    source_check=None
    if source_check_archive is not None:
        with checked_archive(source_check_archive,SOURCE_CHECK_HASH) as z:
            cross=[r for r in csv_rows(z,"rings.csv") if r["key"]=="baseline_compact_refit_50_L15_A50"]
            cross=[r for b in "gr" for r in sorted((r for r in cross if r["band"]==b),key=lambda row:float(row["a"]))]
            if len(cross)!=20:
                raise ValueError("Incomplete cross-archive rings")
            np.testing.assert_allclose(d,[float(r["observed"]) for r in cross],rtol=0,atol=1e-12)
            np.testing.assert_allclose(np.sqrt(np.diag(c)),[float(r["sigma"]) for r in cross],rtol=0,atol=1e-12)
            with np.load(io.BytesIO(z.read("covariances.npz")),allow_pickle=False) as cov:
                np.testing.assert_array_equal(c,cov["baseline_compact_refit_50_L15_A50"])
                ix=np.r_[0:9,10:19]
                np.testing.assert_array_equal(c[np.ix_(ix,ix)],cov["baseline_compact_refit_45_L15_A50"])
            source_check={"archive_sha256":SOURCE_CHECK_HASH,"ring_match_atol_nMgy":1e-12,"exact_covariance_match":True}
    # Original archived vector uses log I0, log scale, linear index.
    # The new fitting convention uses log for all three parameters.
    initial,lo,hi=(t[k].copy() for k in ("init","lo","hi"))
    for a in (initial,lo,hi):
        a[2::3]=np.log(a[2::3])
    def predict(z):
        return np.concatenate([
            t["ops_"+b]@sersic_intensity(t["rg"],*np.exp(z[3*i:3*i+3]))
            for i,b in enumerate("gr")])
    train=np.tile(np.array([False]+[True]*9),2)
    full=fit_conditional_gls(d,c,predict,initial,(lo,hi),train=train)
    if not full["success"] or full["boundary"] or full["conditional_parameter_covariance"] is None:
        raise RuntimeError("Reference fit failed or is not an interior full-rank solution")
    np.testing.assert_allclose(full["chi2"],float(fits[0]["chi2"]),rtol=0,atol=1e-5)
    ref_model=np.array([float(r["model"]) for r in ordered])
    model_error=float(np.max(np.abs(full["prediction"]-ref_model)))
    if model_error>5e-4:
        raise AssertionError("Archived ring prediction mismatch")
    train=np.tile(np.array([False]+[True]*8+[False]),2)
    test=np.tile(np.array([False]*9+[True]),2)
    fitted=fit_conditional_gls(d,c,predict,initial,(lo,hi),train=train)
    if not fitted["success"] or fitted["boundary"] or fitted["conditional_parameter_covariance"] is None:
        raise RuntimeError("Held-out reference fit failed")
    p=fitted["parameters"]
    j=np.column_stack([(predict(p+v*1e-5)-predict(p-v*1e-5))/(2e-5)
                       for v in np.eye(len(p))])
    result=conditional_holdout(d,fitted["prediction"],c,j,
                              fitted["conditional_parameter_covariance"],
                              train=train,test=test)
    np.testing.assert_allclose(result["chi2"],float(held[0]["chi2"]),rtol=0,atol=5e-4)
    expected=np.array([float(held[0]["observed_"+b])-float(held[0]["prediction_"+b])
                       for b in "gr"])
    np.testing.assert_allclose(result["residual"],expected,rtol=0,atol=5e-4)
    return {"status":"DIAGNOSTIC_NOT_ADOPTED",
            "scope":"ARCHIVED_RING_DOMAIN_ONLY_NOT_NATIVE_FITS_REPLAY",
            "reference_key":KEY,"band_order":["g","r"],
            "source_sha256":{"template_member":TEMPLATE_HASH,"reference":REFERENCE_HASH,
                             "holdout":HOLDOUT_HASH},
            "cross_archive_check":source_check,
            "training_fit":{"chi2":fitted["chi2"],"dof":fitted["dof"],
                            "physical_parameter_vector":np.exp(fitted["parameters"]).tolist()},
            "full_fit":{"chi2":full["chi2"],"dof":full["dof"],
                        "physical_parameter_vector":np.exp(full["parameters"]).tolist(),
                        "parameter_order_per_band":["I0_nMgy_per_pixel","scale_arcsec","index"],
                        "max_model_difference_nMgy":model_error},
            "holdout":{"chi2":result["chi2"],"residual_nMgy":result["residual"].tolist(),
                       "covariance_nMgy2":result["predictive_covariance"].tolist()},
            "covariance_calibrated":False,"native_fits_replayed":False}


def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--template-archive",required=True,type=Path)
    p.add_argument("--reference-archive",required=True,type=Path)
    p.add_argument("--holdout-archive",required=True,type=Path)
    p.add_argument("--source-check-archive",type=Path)
    p.add_argument("--data-root",type=Path,help="Optional original local FITS/Tractor byte verification")
    p.add_argument("--output",required=True,type=Path)
    a=p.parse_args()
    result=replay(a.template_archive,a.reference_archive,a.holdout_archive,a.source_check_archive)
    if a.data_root is not None:
        result["original_preflight"]=original_preflight(a.data_root)
    with a.output.open("x",encoding="utf-8") as f:
        json.dump(result,f,indent=2,allow_nan=False)
        f.write("\n")
    print(json.dumps(result,indent=2,allow_nan=False))
    return 2 if a.data_root is not None and not result["original_preflight"]["all_original_bytes_match"] else 0


if __name__=="__main__":
    raise SystemExit(main())
