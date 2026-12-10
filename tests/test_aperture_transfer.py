import numpy as np
import pytest
from lsbpipe.photometry.aperture_transfer import select_translations


def test_translation_uses_geometry_and_per_ring_retention():
    t=np.array([[0,0,-1],[1,1,1]],dtype=int)
    g=np.ones((8,10),dtype=bool)
    s=g.copy()
    s[1,1]=False
    out=select_translations(t,g,s,stride=1,buffer_pixels=1,min_fraction=1,max_folds=10)
    assert (1,1) not in out["selected"]
    assert out["n_candidates"]>0
    boxes=out["selected"]
    assert all(abs(x-u)>=5 or abs(y-v)>=4 for i,(x,y) in enumerate(boxes)
               for u,v in boxes[i+1:])


def test_translation_refuses_geometric_guard_even_if_retention_allowed():
    t=np.array([[0,0],[1,1]],dtype=int)
    g=np.ones((4,4),dtype=bool)
    g[1,1]=False
    assert select_translations(t,g,g,stride=1,buffer_pixels=1,min_fraction=.5)["n_candidates"]==0


def test_translation_reports_no_possible_area_and_rejects_inconsistent_masks():
    t=np.zeros((5,5),dtype=int)
    g=np.ones((5,5),dtype=bool)
    assert select_translations(t,g,g,buffer_pixels=1)=={"n_candidates":0,"selected":[]}
    with pytest.raises(ValueError):
        select_translations(t,~g,g)


def test_control_projection_preserves_signed_flux_and_full_cumulative_covariance():
    from types import SimpleNamespace as NS
    from astropy.wcs import WCS
    from lsbpipe.photometry.aperture_transfer import project_control
    w=WCS(naxis=2)
    w.wcs.crpix=[1,1]
    w.wcs.cdelt=[-1/3600,1/3600]
    w.wcs.crval=[96,77]
    w.wcs.ctype=["RA---TAN","DEC--TAN"]
    shape=(80,80)
    label=np.full(shape,-1,dtype=np.int32)
    label[60,60:62]=0
    label[60,62:64]=1
    keys=np.array([[0,0]]+[[4*i,4] for i in range(1,14)],dtype=int)
    train=np.zeros(len(keys),dtype=bool); train[0]=True
    cal=~train
    frames=[]; fits=[]; corrections=[]
    for i,band in enumerate("gr"):
        image=np.zeros(shape); image[60,60:64]=[1,-2,3,4] if i==0 else [2,3,-1,2]
        f=NS(band=band,shape=shape,wcs=w,valid=np.ones(shape,dtype=bool),
             image_nMgy=image,invvar_nMgy2=np.full(shape,1e8),
             native_grid_fingerprint="grid",native_input_sha256=band)
        zero=NS(grid_id="grid",input_sha256=band,values=np.zeros(shape))
        influence=np.zeros((1,len(keys))); influence[0,0]=1
        h=dict(grid_id="grid",native_input_sha256=band,block_size=4,
               block_xy=keys,far=train,near=np.zeros_like(train),
               far_control=cal,far_validation=np.zeros_like(train),
               star_icrs=(96,77),far_star_guard_arcsec=1,sky_degree=0,
               sky_coefficients=np.zeros(1),sky=zero,halo=zero,
               sky_influence=influence,block_formal_mean_variance=np.full(len(keys),1e-8),
               block_means=.01*np.sin(np.arange(len(keys))*(1+i*.45)),
               block_sky_design=np.ones((len(keys),1)),
               block_footprint_sha256=["same"]*len(keys))
        frames.append(f); fits.append(h); corrections.append((zero,))
    result=project_control(frames,fits,corrections,label)
    np.testing.assert_array_equal(result["ring_flux_nMgy"],[[-1,7],[5,1]])
    np.testing.assert_array_equal(result["cumulative_flux_nMgy"],[[-1,6],[5,6]])
    c=result["ring_covariance_nMgy2"]
    a=np.kron(np.eye(2),np.tril(np.ones((2,2))))
    np.testing.assert_allclose(result["cumulative_covariance_nMgy2"],a@c@a.T)
    assert np.linalg.eigvalsh(c)[0]>0
    assert result["n_matched_far_controls"]==13
    bad=label.copy(); bad[0,0]=0
    with pytest.raises(ValueError,match="intersects"):
        project_control(frames,fits,corrections,bad)


def test_historical_source_clean_gaia_and_extended_radii():
    from lsbpipe.photometry.aperture_transfer import historical_source_clean
    dtype=[(k,"f8") for k in ("bx","by","gaia_phot_g_mean_mag","flux_g","flux_r","shape_r")]+[("type","S4")]
    cat=np.array([(150,150,11.5,1,1,0,b"PSF"),(450,150,0,100,10,5,b"EXP"),
                  (450,450,0,1000,1,0,b"PSF")],dtype=dtype)
    mask,r=historical_source_clean(cat,(600,600),pixel_scale=1.)
    np.testing.assert_array_equal(r,[130,20,9])
    assert not mask[150,279] and mask[150,280]
    assert not mask[150,469] and mask[150,470]
    assert not mask[450,458] and mask[450,459]


def test_inventory_requires_all_rings_and_matches_ivar():
    from lsbpipe.photometry.aperture_transfer import inventory_full_scale
    t=np.arange(10,dtype=int).reshape(2,5)
    g=np.ones((12,16),dtype=bool)
    s=g.copy(); s[1,1]=False
    iv=np.ones_like(g,dtype=float)
    out=inventory_full_scale(t,g,s,[iv,iv],np.ones((2,10)),stride=4,buffer_pixels=1)
    row=next(r for r in out["candidates"] if r["origin_xy"]==[1,1])
    assert row["minimum_ring_retention"]==0 and not row["eligible"]
    assert out["n_coverage_and_ivar_eligible"]>0
    bad=inventory_full_scale(t,g,g,[iv*10,iv],np.ones((2,10)),stride=4,buffer_pixels=1)
    assert bad["n_coverage_and_ivar_eligible"]==0
    assert bad["retention_counts"]["1.0"]==bad["n_grid"]


def test_exhaustive_inventory_matches_direct_search_and_coarse_grid():
    from lsbpipe.photometry.aperture_transfer import inventory_full_scale, exhaustive_full_scale
    rng=np.random.default_rng(12)
    t=np.arange(10,dtype=int).reshape(2,5)
    g=np.ones((20,22),dtype=bool); g[:2]=False; g[9:11,10:13]=False
    s=g & (rng.random(g.shape)>.12)
    iv=[np.ones(g.shape),np.ones(g.shape)*1.3]
    tv=np.ones((2,10))
    coarse=inventory_full_scale(t,g,s,iv,tv,stride=4,buffer_pixels=1)
    brute=inventory_full_scale(t,g,s,iv,tv,stride=1,buffer_pixels=1)
    exact=exhaustive_full_scale(t,g,s,iv,tv,coarse,coarse_stride=4,buffer_pixels=1)
    for key in ("n_grid","n_geometry_eligible","n_coverage_and_ivar_eligible",
                "best_minimum_retention"):
        assert exact[key]==brute[key]
    assert [r["origin_xy"] for r in exact["candidates"]]==[
        r["origin_xy"] for r in brute["candidates"] if r["minimum_ring_retention"]>=.9]
    assert exact["coarse_count_closure"]
    coarse["candidates"][0]["ring_counts"][0]+=1
    with pytest.raises(AssertionError):
        exhaustive_full_scale(t,g,s,iv,tv,coarse,coarse_stride=4,buffer_pixels=1)
