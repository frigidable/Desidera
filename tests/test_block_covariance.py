import numpy as np
import pytest
from scipy.spatial.distance import cdist

from lsbpipe.photometry.block_covariance import (
    correction_influence, within_tile_diagonal_remainder,
    conditional_block_covariance,
)


def test_sky_halo_influence_coupling_and_disjoint_training():
    counts=np.array([[3,2,0,0],[0,1,0,0]])
    x=np.array([[5.],[1.]])
    h=np.array([2.,.4])
    b=np.array([[0.,0.,.5,.5]])
    a=np.array([0.,0.,-1.,1.])
    train=np.array([False,False,True,True])
    l=correction_influence(counts,x,h,b,a,training_tiles=train)
    np.testing.assert_allclose(l,counts-x@b-np.outer(h,a))
    values=np.array([.3,.7,1.,1.2])
    np.testing.assert_allclose(l@values,counts@values-x@(b@values)-h*(a@values))
    with pytest.raises(ValueError):
        correction_influence(counts,x,h,b,a,training_tiles=np.array([False,True,True,True]))
    with pytest.raises(ValueError):
        correction_influence(counts,x,h,b,np.ones(4),training_tiles=train)


def test_within_tile_covariance_is_orthogonal_to_tile_sum():
    v=np.array([[1.,3.,0.],[2.,0.,0.]])
    d=within_tile_diagonal_remainder(v)
    np.testing.assert_allclose(d,[[2/3,-2/3],[-2/3,2/3]])
    np.testing.assert_allclose(d@np.ones(2),0,atol=1e-14)
    assert np.linalg.eigvalsh(d).min()>-1e-14


def test_spatial_block_covariance_matches_full_kron():
    xy=np.array([[0.,0.],[3.,0.],[0.,4.]])
    l=[np.array([[1.,2.,-1.],[0.,2.,-2.]]),np.array([[2.,-1.,0.]])]
    rho=np.array([[1.,.4],[.4,1.]])
    scales=np.array([.2,.5])
    rem=[np.eye(2)*.1,np.eye(1)*.2]
    from scipy.linalg import block_diag
    k=.6*np.exp(-cdist(xy,xy)/3)+.4*np.eye(3)
    op=block_diag(*l)
    truth=op@np.kron(rho*np.outer(scales,scales),k)@op.T+block_diag(*rem)
    result=conditional_block_covariance(xy,l,scales,rho,rem,band_order=("g","r"),
                                        length_arcsec=3,mix=.6)
    np.testing.assert_allclose(result["covariance"],truth,atol=1e-14)
    assert not result["covariance_calibrated"]
    for bad in ([[1,2],[2,1]],[[2,0],[0,1]]):
        with pytest.raises(ValueError):
            conditional_block_covariance(xy,l,scales,bad,rem,band_order=("g","r"),
                                         length_arcsec=3,mix=.6)
    with pytest.raises(ValueError):
        conditional_block_covariance(xy,l,scales,rho,rem,band_order=("g","r"),
                                     length_arcsec=3,mix=.6,max_tiles=2)


def test_single_ring_exact_zero_and_paired_controls():
    from lsbpipe.photometry.block_covariance import paired_control_statistics
    assert np.array_equal(within_tile_diagonal_remainder([[.1,.2,3.7]]),[[0.]])
    r=np.array([[-2.,-3.],[-1.,-1.],[0.,.2],[1.,1.2],[2.,4.]])
    result=paired_control_statistics(r,band_order=("g","r"),tile_ids=range(5),
                                     minimum_tiles=4,clip_sigma=3.)
    assert result["n_matched_tiles"]==5
    np.testing.assert_allclose(result["scales"],1.4826*np.median(
        np.abs(r-np.median(r,axis=0)),axis=0))
    np.testing.assert_allclose(np.diag(result["correlation"]),1.)
    assert np.linalg.eigvalsh(result["correlation"]).min()>=0
    with pytest.raises(ValueError):
        paired_control_statistics(r,band_order=("g","r"),tile_ids=[0,0,1,2,3],
                                  minimum_tiles=4,clip_sigma=3.)


def test_noise_split_and_exact_independent_ivar_propagation():
    from lsbpipe.photometry.block_covariance import (
        split_control_block_noise, independent_ivar_covariance,
    )
    rho=np.array([[1.,.3],[.3,1.]])
    result=split_control_block_noise([2.,3.],rho,[[1.,2.],[1.,2.]])
    s=result["coherent_scales"]
    np.testing.assert_allclose(result["coherent_correlation"]*np.outer(s,s),
                               [[3.,1.8],[1.8,7.]])
    with pytest.raises(ValueError):
        split_control_block_noise([1.,1.],[[1.,.9],[.9,1.]],[[.5,.5]])
    q=np.array([[-1.,.5],[2.,1.]])
    v=np.array([.2,.3])
    t=np.array([.1,.4])
    np.testing.assert_allclose(independent_ivar_covariance(v,q,t),
                               np.diag(v)+q@np.diag(t)@q.T)


@pytest.mark.parametrize("distributed",[False,True])
def test_native_scene_block_covariance_pipeline(distributed):
    WCS=pytest.importorskip("astropy.wcs").WCS
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from lsbpipe.scene import SceneState
    from lsbpipe.photometry.contracts import NativeBandFrame, PSFDescription
    from lsbpipe.photometry.stellar_contamination import (
        compact_halo_template, fit_native_independent_sky_halo,
    )
    from lsbpipe.photometry.radial_models import EllipseNode, NestedEllipse
    from lsbpipe.photometry.native_annular_diagnostic import (
        common_native_validity, prepare_native_annuli,
    )
    from lsbpipe.photometry.block_covariance import native_scene_block_covariance
    w=WCS(naxis=2)
    w.wcs.crpix=[41.,41.]
    w.wcs.crval=[96.,78.]
    w.wcs.cdelt=[-1/3600,1/3600]
    w.wcs.ctype=["RA---TAN","DEC--TAN"]
    yy,xx=np.indices((81,81))
    world=w.pixel_to_world(xx,yy).icrs
    star=SkyCoord(96*u.deg,78*u.deg,frame="icrs")
    gal=w.pixel_to_world(20.,60.).icrs
    gi=(gal.ra.deg,gal.dec.deg)
    rad=star.separation(world).arcsec
    pa=star.position_angle(world).rad
    template=compact_halo_template(rad,cutoff_arcsec=20,power=0,pivot_arcsec=8,core_arcsec=4)
    base=.02+.001*rad*np.sin(pa)/25-.002*rad*np.cos(pa)/25
    rng=np.random.default_rng(1234)
    noise=rng.normal(0,.001,(2,27,27))
    frames=[];scenes=[];fits=[]
    for i,band in enumerate(("g","r")):
        fluct=noise[i,yy//3,xx//3]+.3*noise[0,yy//3,xx//3]
        im=base+(.03+i*.01)*np.nan_to_num(template,nan=0.)+fluct
        im[rad<4]=99.
        f=NativeBandFrame(im,np.full(im.shape,1e8),np.ones(im.shape),
                          np.zeros(im.shape,dtype=np.uint32),w,
                          release="dr9",region="south",brick="0965p780",band=band)
        scene=SceneState("synthetic",f.native_grid_fingerprint,band,f.shape,())
        fit=fit_native_independent_sky_halo(f,scene,star_icrs=(96.,78.),galaxy_icrs=gi,
            core_arcsec=4,cutoff_arcsec=20,power=0,pivot_arcsec=8,
            galaxy_guard_arcsec=11,far_star_guard_arcsec=25,rays=(),block_size=3,
            minimum_block_fraction=.8,holdout_pa_deg=0,holdout_width_deg=90,buffer_deg=10,
            calibration_macroblock_tiles=3 if distributed else None)
        for layer in fit["proposed_layers"]:
            scene=scene.with_layer(layer)
        frames.append(f);scenes.append(scene);fits.append(fit)
    common=common_native_validity(frames,scenes)
    assert not common[40,40]
    kernel=np.zeros((3,3));kernel[1,1]=1
    psf=PSFDescription("EMPIRICAL_KERNEL",kernel,{"fixture":"synthetic"})
    node=EllipseNode(0,0,.9,0)
    geometry=NestedEllipse(node,node,2,10)
    records=[]
    for f,s,h in zip(frames,scenes,fits):
        records.append(prepare_native_annuli(f,s,geometry,
            anchor_icrs=gi,ring_edges=[0,2,4,6],radial_nodes=np.linspace(0,120,601),
            corrections=(h["sky"],h["halo"]),psf=psf,
            psf_input_sha256=f.native_input_sha256,psf_grid_id=f.native_grid_fingerprint,
            n_sectors=4,ring_min=.5,cumulative_min=.5,sector_min=.4,
            common_valid=common,retain_pixel_support=True))
    result=native_scene_block_covariance(frames,records,fits,length_arcsec=5,mix=.5,
                                           minimum_control_tiles=8,clip_sigma=3.)
    assert result["covariance"].shape==(6,6)
    assert result["n_matched_far_controls"]>=8
    assert np.linalg.eigvalsh(result["covariance"]).min()>0
    assert not result["covariance_calibrated"]
    assert result["covariance_model"]=="ADDITIVE_COHERENT_TILE_AND_INDEPENDENT_IVAR"
    if distributed:
        for h in fits:
            roles=np.stack([h[k] for k in ("far","near","holdout","far_control","far_validation")])
            assert np.all(roles.sum(axis=0)==1)
            assert np.all(h["sky_influence"][:,~h["far"]]==0)
            assert h["far_control"].sum()>8 and h["far_validation"].sum()>8
        val=result["external_validation"]
        assert result["noise_role_policy"]=="DISTRIBUTED_MACROBLOCK_CALIBRATION"
        assert val["n_matched_validation_tiles"]>=8
        assert val["includes_frozen_plane_influence"] and not val["covariance_calibrated"]
        assert not set(result["matched_far_control_tiles"])&set(val["tile_xy_native"])
        assert np.all(np.isfinite(val["residual_nMgy_per_pixel"]))
        assert np.all(val["predictive_sigma_nMgy_per_pixel"]>0)
        assert 0<=val["joint_fraction_within_nominal_95"]<=1
        # Deliberate same-band leakage must block instead of reporting a
        # predictive interval with calibration data in its test sample.
        badfit=dict(fits[0],far_validation=fits[0]["far_validation"]|fits[0]["far_control"])
        with pytest.raises(ValueError,match="validation block roles"):
            native_scene_block_covariance(frames,records,[badfit,fits[1]],
                length_arcsec=5,mix=.5,minimum_control_tiles=8,clip_sigma=3.)
    else:
        assert result["noise_role_policy"]=="LEGACY_SECTOR_CONTROL"
        assert result["external_validation"] is None
    bad=dict(records[0],ring_index_sha256="not-the-original")
    with pytest.raises(ValueError):
        native_scene_block_covariance(frames,[bad,records[1]],fits,
            length_arcsec=5,mix=.5,minimum_control_tiles=8,clip_sigma=3.)


@pytest.mark.parametrize("dtype",[np.float32,np.float64])
def test_native_aperture_group_overlap_pixel_oracle(dtype):
    from lsbpipe.photometry.block_covariance import native_aperture_group_overlap
    from lsbpipe.photometry.radial_models import observed_native_apertures
    from lsbpipe.photometry.uncertainty_budget import conditional_aperture_correction_covariance
    y,x = np.indices((13,15))
    r = np.hypot(x-7,y-6)
    grouped = r<5
    keep = grouped & ((x+y)%3!=0)
    labels = np.full(r.shape,-1,int)
    labels[grouped] = (x[grouped]>=7).astype(int)
    counts = np.bincount(labels[grouped])
    edges = [0,2,4,5]
    iv = dict(g=(2+x+y).astype(dtype),r=(3+2*x+y).astype(dtype))
    for b in iv:
        iv[b][~grouped] = 0
    bands = ("r","g")
    ext = dict(r=[.3,.4],g=[.8])
    z = native_aperture_group_overlap(r,keep,labels,counts,iv,edges,
             band_order=bands,grid_id="synthetic",external_variances=ext)
    # Independent pixel space: native pixels of each band, then three
    # external means (modeled as independent single-pixel observations).
    p = int(grouped.sum())
    L = np.zeros((6,2*p+3))
    D = np.zeros((7,2*p+3))
    H = np.zeros((2*p+3,7))
    pixvar = np.concatenate([1./iv[b][grouped] for b in bands]+[np.array([.3,.4,.8])])
    for j,b in enumerate(bands):
        sl = slice(j*p,(j+1)*p)
        for i,limit in enumerate(edges[1:]):
            L[2*i+j,sl] = keep[grouped] & (r[grouped]<limit)
        for k,n in enumerate(counts):
            mask = labels[grouped]==k
            D[2*k+j,sl] = mask/n
            H[sl,2*k+j] = mask
    D[4:,2*p:] = np.eye(3)
    H[2*p:,4:] = np.eye(3)
    V = (L*pixvar)@L.T
    W = (L*pixvar)@D.T
    v = np.diag((D*pixvar)@D.T)
    np.testing.assert_allclose(z["raw_white"],V,atol=1e-12,rtol=1e-12)
    np.testing.assert_allclose(z["raw_group_cross_white"],W,atol=1e-12,rtol=1e-12)
    np.testing.assert_allclose(z["group_variance"],v,atol=1e-12,rtol=1e-12)
    np.testing.assert_array_equal(z["raw_group_response"],L@H)
    m = observed_native_apertures(r,keep,{b:np.ones_like(r) for b in bands},iv,edges,
                 pixel_area_arcsec2=1.,band_order=bands,grid_id="synthetic")
    for j,b in enumerate(bands):
        np.testing.assert_array_equal(z["raw_white"][j::2,j::2],
                                     m["formal_cumulative_covariance_nMgy2"][b])
    rng = np.random.default_rng(2)
    A,B = rng.normal(size=(2,7))*.01,rng.normal(size=(6,2))
    out = conditional_aperture_correction_covariance(
        z["raw_white"],z["raw_group_cross_white"],z["group_variance"],
        A,B,z["raw_group_response"])
    R = L-B@A@D
    np.testing.assert_allclose(out["corrected_white"],(R*pixvar)@R.T,atol=1e-12,rtol=1e-12)
    assert not z["science_adopted"] and not z["covariance_calibrated"]


def test_native_aperture_group_overlap_rejects_bad_census_and_ivar():
    from lsbpipe.photometry.block_covariance import native_aperture_group_overlap
    y,x = np.indices((13,13))
    r = np.hypot(x-6,y-6)
    keep = r<5
    g = np.where(keep,0,-1)
    n = np.array([keep.sum()])
    iv = dict(g=np.ones_like(r))
    kw = dict(band_order=("g",),grid_id="synthetic",external_variances={"g":[]})
    with pytest.raises(ValueError,match="count mismatch"):
        native_aperture_group_overlap(r,keep,g,n+1,iv,[0,2,5],**kw)
    bad = keep.copy()
    bad[0,0] = True
    with pytest.raises(ValueError,match="outside"):
        native_aperture_group_overlap(r,bad,g,n,iv,[0,2,5],**kw)
    with pytest.raises(ValueError,match="IVAR"):
        native_aperture_group_overlap(r,keep,g,n,dict(g=np.zeros_like(r)),[0,2,5],**kw)
    with pytest.raises(ValueError,match="external"):
        native_aperture_group_overlap(r,keep,g,n,iv,[0,2,5],
                                       **dict(kw,external_variances={"g":[-1.]}))


@pytest.mark.parametrize("dtype",[np.float32,np.float64])
def test_native_restored_aperture_operands_pixel_oracle(dtype):
    from lsbpipe.photometry.block_covariance import native_restored_aperture_operands
    from lsbpipe.photometry.radial_models import native_restoration_weights
    from lsbpipe.photometry.uncertainty_budget import conditional_aperture_correction_covariance
    geom = np.zeros((7,7),bool)
    geom[2:5,2:5] = True
    keep = geom.copy()
    keep[2,2:5] = False
    ring = np.zeros(geom.shape,int)
    ring[3:,3:] = 1
    ref = np.full(geom.shape,-1,int)
    ref[2,2:4] = 24  # Same outer retained donor used twice.
    geo = dict(geom=geom,ring=ring,bins=np.zeros_like(ring),
               octant=np.zeros_like(ring),reflection=ref)
    weights = native_restoration_weights(geo,keep,"symmetry_then_model",
                  edges_arcsec=[0,1,2],grid_id="synthetic",minimum_donors=1,
                  minimum_coverage=.30,minimum_octants=1)
    L,F = weights["observed_weights"],weights["fallback_masks"]
    grouped = geom.copy()
    grouped[2,4] = False  # Fallback pixel has no measured original IVAR.
    y,x = np.indices(geom.shape)
    groups = np.full(geom.shape,-1,int)
    groups[grouped] = (x[grouped]>=3).astype(int)
    counts = np.bincount(groups[grouped])
    bands = ("r","g")
    iv = dict(r=(1+x+y).astype(dtype),g=(2+2*x+y).astype(dtype))
    for b in bands:
        iv[b][~grouped] = 0
    templates = dict(r=(x+y)/100.,g=(x+2*y)/100.)
    dh = {b:np.stack([x*.03,y*.04,(x-y)*.01]) for b in bands}
    units = [.01,.02]
    kw = dict(band_order=bands,grid_id="synthetic",external_variances=dict(r=[.3],g=[.8]))
    z = native_restored_aperture_operands(weights,groups,counts,iv,templates,units,dh,dh,**kw)
    p = int(grouped.sum())
    pixvar = np.concatenate([1./iv[b][grouped] for b in bands]+[np.array([.3,.8])])
    raw = np.zeros((4,2*p+2))
    D = np.zeros((6,2*p+2))
    G = np.zeros((2*p+2,6))
    pixel_sub = np.zeros((2*p+2,10))
    missing_add = np.zeros((4,10))
    for j,b in enumerate(bands):
        sl = slice(j*p,(j+1)*p)
        block = np.zeros((2,p))
        block[:,keep[grouped]] = L
        raw[j::2,sl] = block
        for k,n in enumerate(counts):
            mask = groups[grouped]==k
            D[2*k+j,sl] = mask/n
            G[sl,2*k+j] = mask
        pixel_sub[sl,6+j] = templates[b][grouped]
        pixel_sub[sl,8+j] = units[j]
        for i,m in enumerate(F):
            missing_add[2*i+j,3*j:3*j+3] = dh[b][:,m].sum(axis=1)
    D[4:,2*p:] = np.eye(2)
    G[2*p:,4:] = np.eye(2)
    V = (raw*pixvar)@raw.T
    W = (raw*pixvar)@D.T
    v = np.diag((D*pixvar)@D.T)
    for k,want in (("raw_white",V),("raw_group_cross_white",W),
                   ("raw_group_response",raw@G),("group_variance",v),
                   ("subtraction_jacobian",raw@pixel_sub),
                   ("fallback_galaxy_jacobian",missing_add),
                   ("net_subtraction_jacobian",raw@pixel_sub-missing_add)):
        np.testing.assert_allclose(z[k],want,rtol=1e-12,atol=1e-12)
    rng = np.random.default_rng(16)
    A = rng.normal(size=(10,6))*.01
    P = (raw@pixel_sub-missing_add)@A
    R = raw-P@D
    K = np.eye(6)*.02
    cov = conditional_aperture_correction_covariance(z["raw_white"],z["raw_group_cross_white"],
               z["group_variance"],A,z["net_subtraction_jacobian"],z["raw_group_response"],
               coherent_hypotheses={"test":K})
    expected = (R*pixvar)@R.T
    np.testing.assert_allclose(cov["corrected_white"],expected,rtol=1e-12,atol=1e-12)
    np.testing.assert_allclose(cov["coherent_hypotheses"]["test"],
                                expected+(raw@G-P)@K@(raw@G-P).T,rtol=1e-12,atol=1e-12)
    assert z["max_derivative_step_change"]==0
    assert not z["science_adopted"] and not z["covariance_calibrated"]


def test_native_restored_aperture_operands_invalid_fallback_and_derivatives():
    from lsbpipe.photometry.block_covariance import native_restored_aperture_operands
    from lsbpipe.photometry.radial_models import native_restoration_weights
    geom = np.zeros((5,5),bool)
    geom[2,1:4] = True
    keep = geom.copy()
    keep[2,1] = False
    z = np.zeros(geom.shape,int)
    geo = dict(geom=geom,ring=z,bins=z,octant=z,reflection=np.full_like(z,-1))
    w = native_restoration_weights(geo,keep,"model",edges_arcsec=[0,1],grid_id="synthetic",
                                  minimum_donors=1,minimum_coverage=.3,minimum_octants=1)
    groups = np.where(geom,0,-1)
    args = (groups,[3],{"g":np.ones_like(z)},{"g":np.zeros_like(z)},[1.])
    dh = {"g":np.ones((3,)+geom.shape)}
    kw = dict(band_order=("g",),grid_id="synthetic",external_variances={"g":[]})
    with pytest.raises(ValueError,match="step disagreement"):
        native_restored_aperture_operands(w,*args,dh,{"g":dh["g"]*2},**kw)
    bad = dict(w,fallback_masks=np.array([geom]))
    with pytest.raises(ValueError,match="overlap"):
        native_restored_aperture_operands(bad,*args,dh,dh,**kw)
    with pytest.raises(ValueError,match="count mismatch"):
        native_restored_aperture_operands(w,groups,[2],*args[2:],dh,dh,**kw)
