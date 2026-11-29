import sys
from pathlib import Path
import numpy as np

sys.path.insert(0,str(Path(__file__).resolve().parents[1]/"scripts"))
from review_ngc2146sat_ccd import codes,quantiles,cal_candidates,tile_diagnostics


def test_candidate_paths_are_explicit():
    base="https://portal.nersc.gov/cfs/cosmo/data/legacysurvey/dr11/calib/"
    for kind,suffix in (("psfex","psfex"),("sky","splinesky")):
        assert cal_candidates(kind)==[
            base+kind+"/90prime/CP/V2.3/CP20170202/"
            +"ksb_170203_024901_ooi_r_ls9-"+suffix+".fits"]


def test_codes_and_empty_quantiles():
    assert codes(np.array([0,0,1,7,7]))=={"0":2,"1":1,"7":2}
    assert quantiles([np.nan])=={"n":0,"q":[]}


def test_tile_inventory_uses_dq_and_guards():
    rng=np.random.default_rng(21)
    im=rng.normal(size=(256,256))
    iv=np.ones_like(im)
    dq=np.zeros_like(im,dtype=int)
    center=(-1000,-1000)
    rows=tile_diagnostics(im,iv,dq,center,center,.45)
    assert len(rows)==1
    assert rows[0]["origin_xy"]==[64,64]
    assert .9<rows[0]["normalized_mad"]<1.1
    dq[100,100]=1
    assert tile_diagnostics(im,iv,dq,center,center,.45)==[]


def test_calibration_table_inventory():
    import io
    from astropy.io import fits
    from review_ngc2146sat_ccd import inspect_calibration
    cols=[
        fits.Column(name="expnum",format="K",array=[77870035,77870035,1]),
        fits.Column(name="ccdname",format="8A",array=["ccd2"," CCD3","CCD3"]),
        fits.Column(name="version",format="16A",array=["v","v","v"]),
        fits.Column(name="model",format="3E",array=[[1,2,3],[4,5,6],[7,8,9]])
    ]
    buf=io.BytesIO()
    fits.HDUList([fits.PrimaryHDU(),fits.BinTableHDU.from_columns(cols)]).writeto(buf)
    tables=inspect_calibration(buf.getvalue())
    assert len(tables)==1
    assert len(tables[0]["matches"])==1
    row=tables[0]["matches"][0]
    assert row["row_index"]==1
    assert row["array_columns"]["model"]["shape"]==[3]
    assert row["array_columns"]["model"]["min"]==4
    assert row["array_columns"]["model"]["max"]==6


def test_psf_polynomial_order():
    from review_ngc2146sat_ccd import evaluate_psfex
    b=np.broadcast_to(np.arange(1,7)[:,None,None],(6,31,31))
    row=dict(poldeg1=2,psf_samp=1,polngrp=1,polnaxis=2,polgrp1=1,
             polgrp2=1,polname1="X_IMAGE",polname2="Y_IMAGE",
             psf_mask=b,polzero1=0,polzero2=0,polscal1=1,polscal2=1)
    np.testing.assert_allclose(evaluate_psfex(row,2,3),
                               1+2*2+3*4+4*3+5*6+6*9)


def test_splinesky_axes_and_offsets():
    from review_ngc2146sat_ccd import evaluate_splinesky
    x=np.arange(6.); y=np.arange(7.)
    row=dict(xgrid=x,ygrid=y,gridvals=2*x[None,:]+3*y[:,None],
             order=3,x0=1,y0=2)
    np.testing.assert_allclose(evaluate_splinesky(row,[0,1],[0,1,2]),
                               [[8,10],[11,13],[14,16]],atol=1e-10)
