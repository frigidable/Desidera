import numpy as np
import pytest
from scipy.signal import fftconvolve

from lsbpipe.photometry.native_workflow import (
    WorkflowBlocked, prepare_scene_candidates, run_reviewed_annular_workflow,
)


def test_review_gates():
    with pytest.raises(WorkflowBlocked,match="MASK_REVIEW"):
        run_reviewed_annular_workflow(None,masks_confirmed=False,geometry_confirmed=False,
            geometry=None,anchor_icrs=(96,78),annular_settings={},
            covariance_settings={},fit_settings={})


def test_full_native_workflow(tmp_path):
    WCS=pytest.importorskip("astropy.wcs").WCS
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from lsbpipe.scene import SceneState
    from lsbpipe.photometry.contracts import NativeBandFrame, PSFDescription
    from lsbpipe.photometry.radial_models import EllipseNode, NestedEllipse, sersic_intensity
    from lsbpipe.photometry.stellar_contamination import compact_halo_template
    from lsbpipe.photometry.native_workflow import geometry_candidates
    import zipfile
    import json

    w=WCS(naxis=2)
    w.wcs.crpix=[41.,41.]
    w.wcs.crval=[96.,78.]
    w.wcs.cdelt=[-1/3600,1/3600]
    w.wcs.ctype=["RA---TAN","DEC--TAN"]
    yy,xx=np.indices((81,81))
    world=w.pixel_to_world(xx,yy).icrs
    star=SkyCoord(96*u.deg,78*u.deg,frame="icrs")
    gal=w.pixel_to_world(20.3,60.3).icrs
    anchor=(gal.ra.deg,gal.dec.deg)
    r=star.separation(world).arcsec
    pa=star.position_angle(world).rad
    halo=compact_halo_template(r,cutoff_arcsec=20,power=0,pivot_arcsec=8,core_arcsec=4)
    sky=.02+.001*r*np.sin(pa)/25-.002*r*np.cos(pa)/25
    node=EllipseNode(0.,0.,.9,10.)
    geo=NestedEllipse(node,node,2,10)
    gr=gal.separation(world).arcsec
    gp=gal.position_angle(world).rad
    radius=geo.radius(gr*np.sin(gp),gr*np.cos(gp))
    rng=np.random.default_rng(20261128)
    noise=rng.normal(0,.00008,(2,27,27))
    kernels=[np.array([[0,1,0],[1,4,2],[0,3,0]],float)/11,
             np.array([[1,2,1],[2,4,2],[1,2,1]],float)/16]
    truth=np.array([[.06,3.5,.6],[.08,3.3,.65]])
    frames=[];scenes=[];psfs=[];identities=[];settings=[]
    for i,b in enumerate(("g","r")):
        light=fftconvolve(sersic_intensity(radius,*truth[i]),kernels[i],mode="same")
        fluct=noise[i,yy//3,xx//3]+.25*noise[0,yy//3,xx//3]
        image=sky+(.03+.01*i)*np.nan_to_num(halo,nan=0.)+light+fluct
        image[r<4]=99.
        f=NativeBandFrame(image,np.full(image.shape,1e10),np.ones(image.shape),
                          np.zeros(image.shape,dtype=np.uint32),w,
                          release="dr9",region="south",brick="0965p780",band=b)
        grid=f.native_grid_fingerprint
        frames.append(f);scenes.append(SceneState("synthetic",grid,b,f.shape,()))
        psfs.append(PSFDescription("EMPIRICAL_KERNEL",kernels[i],{"fixture":"synthetic"}))
        identities.append((f.native_input_sha256,grid))
        settings.append(dict(star_icrs=(96.,78.),galaxy_icrs=anchor,
            core_arcsec=4,cutoff_arcsec=20,power=0,pivot_arcsec=8,
            galaxy_guard_arcsec=17,far_star_guard_arcsec=25,rays=(),
            block_size=3,minimum_block_fraction=.8,holdout_pa_deg=0,
            holdout_width_deg=90,buffer_deg=10))
    prepared=prepare_scene_candidates(frames,scenes,halo_settings=settings,
        compact_sources=[None,None],psfs=psfs,psf_identities=identities)
    assert all(len(s.layers)==0 for s in scenes)
    assert all(len(s.layers)==2 for s in prepared.proposed_scenes)
    with pytest.raises(WorkflowBlocked,match="MASK_REVIEW"):
        geometry_candidates(prepared,masks_confirmed=False,anchor_icrs=anchor,
            region=np.ones(frames[0].shape,dtype=bool),region_grid_id=identities[0][1],
            geometry_settings={})
    ann=dict(ring_edges=np.arange(0,14,2.),radial_nodes=np.linspace(0,120,6001),
             n_sectors=4,ring_min=.7,cumulative_min=.7,sector_min=.5)
    cov=dict(length_arcsec=5,mix=.5,minimum_control_tiles=8,clip_sigma=3.)
    tr=np.array([True]*5+[False])
    fs=dict(train_rings=tr,test_rings=~tr,initial=np.log(truth.ravel()),
            bounds=(np.log([.005,1.,.3]*2),np.log([.3,8.,1.5]*2)))
    args=dict(masks_confirmed=True,geometry_confirmed=True,geometry=geo,
              anchor_icrs=anchor,annular_settings=ann,covariance_settings=cov,fit_settings=fs)
    path=tmp_path/"joint.zip"
    with pytest.raises(WorkflowBlocked,match="GEOMETRY_REVIEW"):
        run_reviewed_annular_workflow(prepared,**dict(args,geometry_confirmed=False),output=path)
    assert not path.exists()
    from lsbpipe.gui.joint_native_inputs import JointNativeInputs
    from lsbpipe.gui.joint_launch import run_joint_launch, export_joint_launch
    inputs=JointNativeInputs("synthetic-native-workflow",("dr9","south","0965p780"),
        anchor,"synthetic-draft",tuple(frames),tuple(scenes),tuple(psfs),
        tuple(identities),tuple({"band":f.band,"fixture":"synthetic"} for f in frames))
    session={"inputs":inputs,"prepared":prepared,"config":{
        "geometry":geo,"annular":ann,"covariance":cov,"fit":fs,
        "asymptotic":{"aperture_count":6},"authored":{"fixture":"synthetic"}}}
    with pytest.raises(WorkflowBlocked,match="MASK_REVIEW"):
        run_joint_launch(session,masks_confirmed=False,geometry_confirmed=True)
    from lsbpipe.gui.joint_launch import (
        compare_launch_geometry, resolve_launch_geometry, geometry_candidate_usable,
    )
    comparison_settings=dict(region_inner_arcsec=0.,region_outer_arcsec=12.,
        holdout_pa_deg=180.,holdout_width_deg=100.,buffer_tiles=1,block_size=2,
        min_block_fraction=.5,block_scales=[.0001,.0001],
        midpoint_lower=[-.2,-.2,.87,9.],midpoint_upper=[.2,.2,.93,11.],
        delta_limits=[.15,.15,.02,1.],delta_scales=[.5,.5,.05,5.],max_nfev=50)
    with pytest.raises(ValueError,match="Confirm"):
        compare_launch_geometry(session,comparison_settings,masks_confirmed=False)
    comparison=compare_launch_geometry(session,comparison_settings,masks_confirmed=True)
    assert set(comparison["candidates"])=={"fixed","constant","variable"}
    assert not np.any(comparison["train"]&comparison["holdout"])
    assert comparison["selected_geometry"] is None
    assert geometry_candidate_usable(comparison["candidates"]["fixed"],"fixed",2)
    session["geometry_comparison"]=comparison
    with pytest.raises(ValueError,match="confirmation"):
        resolve_launch_geometry(session,"fixed",confirmed=False)
    stale=dict(session,config=dict(session["config"],authored={"fixture":"changed"}))
    with pytest.raises(ValueError,match="stale"):
        resolve_launch_geometry(stale,"fixed",confirmed=True)
    chosen,evidence=resolve_launch_geometry(session,"fixed",confirmed=True)
    assert chosen==geo
    assert evidence["selected_mode"]=="fixed"
    assert not evidence["annular_holdout_independent_of_geometry_selection"]
    assert not evidence["geometry_uncertainty_propagated"]
    from importlib.util import find_spec
    has_matplotlib=find_spec("matplotlib") is not None
    out=run_joint_launch(session,masks_confirmed=True,geometry_confirmed=True,geometry_mode="fixed")
    assert not path.exists()
    assert out["fit"]["native_launch_evidence"]["project_id"]=="synthetic-native-workflow"
    export_joint_launch(path,session,out,publication=has_matplotlib)
    assert "asymptotic_diagnostic" in out["fit"]
    assert out["stage"]=="DIAGNOSTIC_COMPLETE"
    assert out["fit"]["holdout"] is not None
    assert not out["science_adopted"] and not out["covariance_calibrated"]
    np.testing.assert_allclose(np.exp(out["fit"]["parameters"]).reshape(2,3),
                               truth,rtol=.15)
    with zipfile.ZipFile(path) as z:
        assert z.testzip() is None
        fit=json.loads(z.read("fit.json"))
        assert fit["workflow"]["masks_explicitly_reviewed"]
        assert fit["native_launch_evidence"]["geometry_comparison"]["selected_mode"]=="fixed"
        assert fit["native_launch_evidence"]["selected_geometry"]==fit["native_launch_evidence"]["geometry_comparison"]["candidates"]["fixed"]["geometry"]
        assert "asymptotic.json" in z.namelist()
        if has_matplotlib:
            import io
            import hashlib
            manifest=json.loads(z.read("manifest.json"))
            assert manifest["six_figure_diagnostic"]
            names=("01_stellar_halo","02_prepared_images","03_curve_of_growth",
                   "04_surface_brightness","05_model_residual","06_radial_model")
            for name in names:
                assert z.read(name+".png").startswith(b"\x89PNG\r\n\x1a\n")
                assert b"<svg" in z.read(name+".svg")
            for name,digest in manifest["files_sha256"].items():
                assert hashlib.sha256(z.read(name)).hexdigest()==digest
            qa=json.loads(z.read("publication_qa.json"))
            assert not qa["masked_pixels_reconstructed"]
            assert max(r["max_model_ring_difference_nMgy"] for r in qa["ring_closure"])<1e-8
            with np.load(io.BytesIO(z.read("publication_arrays.npz")),allow_pickle=False) as a:
                assert np.isnan(a["band0_prepared"][~a["common_valid"]]).all()
                assert np.isnan(a["band0_residual"][~a["common_valid"]]).all()
                np.testing.assert_allclose(a["band0_prepared"]-a["band0_model"],
                                           a["band0_residual"])
                np.testing.assert_allclose(a["band0_observed_ring_flux"],
                                           out["records"][0]["observed_flux_nMgy"])
            assert not fit["workflow"]["full_geometry_containment_verified"]
    from lsbpipe.photometry.joint_archive_review import read_joint_archive
    review=read_joint_archive(path,project_id="synthetic-native-workflow",
        source_triplet=("dr9","south","0965p780"),target_icrs=anchor,target_radius_arcsec=60.)
    with pytest.raises(ValueError,match="different project or source"):
        read_joint_archive(path,project_id="wrong-project",
            source_triplet=("dr9","south","0965p780"),target_icrs=anchor,target_radius_arcsec=60.)
    assert len(review["rows"])==12
    assert review["archive_sha256"]
    assert bool(review["figures"])==has_matplotlib
    assert review["asymptotic"] is not None
    assert not review["original_fits_reverified"]
    assert all(len(s.layers)==0 for s in scenes)
    assert tuple(f.native_input_sha256 for f in frames)==tuple(i[0] for i in identities)
    from lsbpipe.photometry.publication_products import publication_arrays
    from lsbpipe.photometry.native_annular_diagnostic import NativeCorrection
    original=prepared.corrections[0][0]
    wrong=NativeCorrection(original.kind,original.grid_id,original.input_sha256,
                           original.source,original.values+.01)
    with pytest.raises(ValueError,match="corrections differ"):
        publication_arrays(out["records"],out["covariance"]["covariance"],out["fit"],
            frames=prepared.frames,scenes=prepared.proposed_scenes,psfs=prepared.psfs,
            corrections_by_band=((wrong,)+prepared.corrections[0][1:],prepared.corrections[1]))
    # Force an invalid requested support rather than silently dropping rings.
    bad=dict(fs,train_rings=np.ones(6,dtype=bool))
    with pytest.raises(WorkflowBlocked,match="COVERAGE"):
        run_reviewed_annular_workflow(prepared,**dict(args,fit_settings=bad))

    # Background-only edge guard: same annular support, different block
    # training and fresh covariance. Artificial fixture, not observed data.
    from lsbpipe.scene import evaluate_mask, MaskLayer, LayerKind
    from lsbpipe.photometry.stellar_contamination import native_background_edge_layer
    from lsbpipe.photometry.native_annular_diagnostic import (
        common_native_validity, prepare_native_annuli, fit_native_covariance_sersic,
    )
    from lsbpipe.photometry.block_covariance import native_scene_block_covariance
    margins=dict(left=0.,right=4.5,bottom=0.,top=0.)
    layers=[native_background_edge_layer(f,full_shape=(81,100),
        window_xyxy=(19,0,100,81),margins_pixels=margins,reason="synthetic edge")
        for f in frames]
    assert all(l.kind==LayerKind.BACKGROUND_EXCLUDE for l in layers)
    assert np.all(layers[0].data[:,77:]) and not layers[0].data[:,:77].any()
    interior=native_background_edge_layer(frames[0],full_shape=(100,100),
        window_xyxy=(0,0,81,81),margins_pixels=margins,reason="synthetic interior")
    assert not interior.data.any()  # arbitrary cutout border is not a brick edge
    with pytest.raises(ValueError,match="shape mismatch"):
        native_background_edge_layer(frames[0],full_shape=(100,100),
            window_xyxy=(0,0,80,81),margins_pixels=margins,reason="wrong window")
    restored_layer=MaskLayer.from_dict(layers[0].to_dict())
    np.testing.assert_array_equal(restored_layer.data,layers[0].data)
    guarded=[s.with_layer(l) for s,l in zip(scenes,layers)]
    np.testing.assert_array_equal(common_native_validity(frames,scenes),
                                  common_native_validity(frames,guarded))
    from lsbpipe.scene import Operation
    f=frames[0]
    full=np.ones(f.shape,dtype=bool)
    for op,kind in ((Operation.SKY_FIT,LayerKind.SKY_TRAIN),
                    (Operation.SKY_HOLDOUT,LayerKind.SKY_HOLDOUT)):
        ss=guarded[0].with_layer(MaskLayer("selection",kind,full,f.native_grid_fingerprint,f.band))
        decision=evaluate_mask(ss,f.image_nMgy,f.invvar_nMgy2,grid_id=f.native_grid_fingerprint,
                               operation=op,observation_valid=f.valid)
        assert not decision.valid[layers[0].data].any()
    guarded_p=prepare_scene_candidates(frames,guarded,halo_settings=settings,
        compact_sources=[None,None],psfs=psfs,psf_identities=identities)
    common=common_native_validity(frames,guarded_p.proposed_scenes)
    np.testing.assert_array_equal(common,common_native_validity(frames,prepared.proposed_scenes))
    for h,old in zip(guarded_p.halo_fits,prepared.halo_fits):
        assert h["background_exclusion_policy"]=="REJECT_ENTIRE_INTERSECTING_BLOCK"
        assert h["background_exclusions"][0]["name"]=="native_background_edge"
        assert h["n_background_intersecting_complete_blocks"]==54
        assert h["far"].sum()<old["far"].sum()
        # A tile beginning at x=75 intersects the guard at x=77.
        assert np.all(h["block_xy"][:,0]<75)
    records=tuple(prepare_native_annuli(f,s,geo,anchor_icrs=anchor,
        corrections=c,psf=p,psf_input_sha256=f.native_input_sha256,
        psf_grid_id=f.native_grid_fingerprint,common_valid=common,
        retain_pixel_support=True,retain_full_aperture_operator=True,**ann)
        for f,s,c,p in zip(frames,guarded_p.proposed_scenes,guarded_p.corrections,psfs))
    for new,old in zip(records,out["records"]):
        np.testing.assert_array_equal(new["ring_index"],old["ring_index"])
        np.testing.assert_array_equal(new["formal_diagonal_variance_nMgy2"],old["formal_diagonal_variance_nMgy2"])
    new_cov=native_scene_block_covariance(frames,records,guarded_p.halo_fits,**cov)
    assert not np.array_equal(new_cov["covariance"],out["covariance"]["covariance"])
    assert new_cov["record_sha256"]!=out["covariance"]["record_sha256"]
    with pytest.raises(ValueError,match="exact annular inputs"):
        fit_native_covariance_sersic(records,out["covariance"],**fs)

    from lsbpipe.photometry.pixel_injection import run_differential_sersic_injection
    profiles=truth.copy()
    profiles[:,0]*=.25
    recovered=run_differential_sersic_injection(frames,scenes,psfs=psfs,
        psf_identities=identities,halo_settings=settings,compact_sources=[None,None],
        injection_geometry=geo,injection_anchor_icrs=anchor,
        injection_profiles=profiles,workflow_settings=args)
    assert not recovered["science_adopted"]
    assert recovered["sky_halo_covariance_refitted"]
    for band in ("g","r"):
        row=recovered["bands"][band]
        assert np.all(row["expected_valid_ring_flux_nMgy"]>0)
        assert np.isfinite(row["ring_flux_bias_nMgy"]).all()
        assert row["fitted_model_total_change_nMgy"]>0
    assert tuple(f.native_input_sha256 for f in frames)==tuple(i[0] for i in identities)

def _reviewed_joint_fixture():
    from astropy.wcs import WCS
    from lsbpipe.scene import SceneState,MaskLayer,LayerKind
    from lsbpipe.photometry.contracts import NativeBandFrame,PSFDescription
    from lsbpipe.photometry.radial_models import EllipseNode
    w=WCS(naxis=2)
    w.wcs.crpix=[11.,11.];w.wcs.crval=[96.,78.]
    w.wcs.cdelt=[-1/3600,1/3600];w.wcs.ctype=["RA---TAN","DEC--TAN"]
    shape=(21,21)
    frames=[];scenes=[];psfs=[];ids=[]
    kernel=np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]])
    for i,b in enumerate(("g","r")):
        bits=np.zeros(shape,np.uint32);bits[8,8+i]=1  # NPRIMARY
        image=np.full(shape,-.01+i*.02)
        iv=np.ones(shape);iv[9,8+i]=0.
        f=NativeBandFrame(image,iv,np.ones(shape),bits,w,
                          release="dr9",region="south",brick="0965p780",band=b)
        grid=f.native_grid_fingerprint
        mask=np.zeros(shape,bool);mask[10,8+i]=True
        scene=SceneState("review-fixture",grid,b,shape,()).with_layer(
            MaskLayer("manual",LayerKind.MANUAL_EXCLUDE,mask,grid,b))
        frames.append(f);scenes.append(scene)
        psfs.append(PSFDescription("EMPIRICAL_KERNEL",kernel,{"fixture":b,"nested":{"review":[1,2]}}))
        ids.append((f.native_input_sha256,grid))
    region=np.zeros(shape,bool);region[5:16,5:16]=True
    return dict(frames=frames,scenes=scenes,psfs=psfs,psf_identities=ids,band_order=("g","r"),
                anchor_icrs=(96.,78.),reference_geometry=EllipseNode(0.,0.,.7,20.),
                region=region,region_grid_id=grid,masks_confirmed=True,geometry_confirmed=True)


def test_reviewed_joint_inputs_support_and_immutability():
    from lsbpipe.photometry.native_workflow import ReviewedJointSceneInputs
    a=_reviewed_joint_fixture()
    v=ReviewedJointSceneInputs(**a)
    expected=a["region"].copy();expected[8:11,8:10]=False
    np.testing.assert_array_equal(v.common_support,expected)
    assert v.evidence()["observed_pixels"]==115
    assert v.evidence()["requested_pixels"]==121
    assert v.frames[0].image_nMgy[11,11]==-.01
    assert len(v.review_sha256)==64
    assert v.require_review(v.review_sha256) is v
    assert ReviewedJointSceneInputs(**a).review_sha256==v.review_sha256
    a["region"][:]=False
    a["frames"].reverse()
    np.testing.assert_array_equal(v.common_support,expected)
    assert tuple(f.band for f in v.frames)==("g","r")
    for arr in (v.region,v.common_support):
        with pytest.raises(ValueError):
            arr.setflags(write=True)
    evidence=v.evidence()
    assert not any(evidence[k] for k in ("science_adopted","geometry_adopted","covariance_calibrated",
                                         "physical_psf_validated","spatial_transfer_validated","independent_validation",
                                         "sky_estimated","original_fits_reverified"))
    evidence["band_order"].reverse()
    assert v.evidence()["band_order"]==["g","r"]


def test_reviewed_joint_inputs_invalidate_even_sky_only_mask_and_psf():
    from lsbpipe.photometry.native_workflow import ReviewedJointSceneInputs
    from lsbpipe.scene import MaskLayer,LayerKind
    from lsbpipe.photometry.contracts import PSFDescription
    from lsbpipe.photometry.radial_models import EllipseNode
    a=_reviewed_joint_fixture()
    old=ReviewedJointSceneInputs(**a)
    s=a["scenes"][0]
    mask=np.zeros(s.shape,bool);mask[17,17]=True
    changed=s.with_layer(MaskLayer("sky_veto",LayerKind.BACKGROUND_EXCLUDE,mask,s.grid_id,s.band))
    p=a["psfs"][0]
    for kw in (dict(scenes=[changed,a["scenes"][1]]),
               dict(psfs=[PSFDescription(p.state,p.kernel.T,dict(fixture="g")),a["psfs"][1]]),
               dict(psfs=[PSFDescription(p.state,p.kernel,dict(fixture="new provenance")),a["psfs"][1]]),
               dict(reference_geometry=EllipseNode(0.,0.,.71,20.)),
               dict(anchor_icrs=(96.0001,78.))):
        new=ReviewedJointSceneInputs(**dict(a,**kw))
        np.testing.assert_array_equal(new.common_support,old.common_support)
        assert new.review_sha256!=old.review_sha256
        with pytest.raises(WorkflowBlocked,match="Stale"):
            new.require_review(old.review_sha256)


@pytest.mark.parametrize("change,stage",[
    ("masks","MASK_REVIEW"),("geometry","GEOMETRY_REVIEW"),("bands","INPUT"),
    ("grid","INPUT"),("target","INPUT"),("identity","PSF_LINEAGE"),
    ("unknown_psf","PSF_LINEAGE"),("empty_provenance","PSF_LINEAGE"),
    ("empty_region","INPUT"),("integer_region","INPUT"),("empty_support","COMMON_SUPPORT"),
    ("padding","PSF_SUPPORT"),("anchor","INPUT")])
def test_reviewed_joint_inputs_vetoes(change,stage):
    from lsbpipe.photometry.native_workflow import ReviewedJointSceneInputs
    from lsbpipe.photometry.contracts import PSFDescription
    from lsbpipe.scene import SceneState
    a=_reviewed_joint_fixture()
    if change=="masks": a["masks_confirmed"]=False
    elif change=="geometry": a["geometry_confirmed"]=False
    elif change=="bands": a["band_order"]=("r","g")
    elif change=="grid": a["region_grid_id"]="wrong"
    elif change=="target":
        s=a["scenes"][1]
        a["scenes"][1]=SceneState("other",s.grid_id,s.band,s.shape,s.layers)
    elif change=="identity": a["psf_identities"][0]=a["psf_identities"][1]
    elif change=="unknown_psf": a["psfs"][0]=PSFDescription()
    elif change=="empty_provenance": a["psfs"][0]=PSFDescription("EMPIRICAL_KERNEL",a["psfs"][0].kernel)
    elif change=="empty_region": a["region"][:]=False
    elif change=="integer_region": a["region"]=a["region"].astype(int)
    elif change=="empty_support":
        a["region"][:]=False;a["region"][8,8]=True
    elif change=="padding": a["region"][0,0]=True
    elif change=="anchor": a["anchor_icrs"]=(360.,78.)
    with pytest.raises(WorkflowBlocked) as e:
        ReviewedJointSceneInputs(**a)
    assert e.value.stage==stage

def _fixed_joint_scene_fixture(compact_mode=None,*,joint=False,omit_offset=0.,sky_overlap=False,reference=None):
    from astropy.wcs import WCS
    from astropy.coordinates import SkyCoord
    from astropy import units as u
    from lsbpipe.scene import SceneState,MaskLayer,LayerKind
    from lsbpipe.photometry.contracts import NativeBandFrame,PSFDescription
    from lsbpipe.photometry.radial_models import EllipseNode,sersic_intensity
    from lsbpipe.photometry.native_annular_diagnostic import NativeCorrection
    from lsbpipe.photometry.native_workflow import ReviewedJointSceneInputs
    w=WCS(naxis=2)
    w.wcs.crpix=[37.,36.];w.wcs.crval=[96.,78.]
    w.wcs.cdelt=[-1/3600,1/3600];w.wcs.ctype=["RA---TAN","DEC--TAN"]
    shape=(71,73)
    y,x=np.indices(shape)
    anchor=SkyCoord(96*u.deg,78*u.deg,frame="icrs")
    coords=w.pixel_to_world(x,y).icrs
    d=anchor.separation(coords).arcsec;pa=anchor.position_angle(coords).rad
    e=d*np.sin(pa);n=d*np.cos(pa)
    g=EllipseNode(.5,-.75,.72,31.)
    theta=np.deg2rad(g.pa_deg)
    a=e-g.east_arcsec;b=n-g.north_arcsec
    radius=np.hypot(a*np.sin(theta)+b*np.cos(theta),(a*np.cos(theta)-b*np.sin(theta))/g.q)
    step=.25
    nodes=np.arange(int(np.ceil(radius.max()/step))+2)*step
    truth=np.array([[.035,12.,.8],[.052,15.,.9]])
    frames=[];scenes=[];psfs=[];ids=[];skies=[]
    kernels=(np.array([[0.,.1,0.],[.2,.4,.1],[0.,.2,0.]]),
             np.array([[1.,2.,1.],[2.,4.,2.],[1.,2.,1.]])/16.)
    region=radius<25.
    compact_flux=np.array([.4,.7])
    compact_images=None
    xy=(36.3,34.8)
    source=dict(shape_r_arcsec=2.,shape_e1=.23,shape_e2=.17)
    if compact_mode=="POINT":
        # Independent bilinear source deposit and direct convolution.
        impulse=np.zeros(shape)
        for iy in (34,35):
            for ix in (36,37):
                impulse[iy,ix]=(1-abs(ix-xy[0]))*(1-abs(iy-xy[1]))
        compact_images=[fftconvolve(impulse,k,mode="same") for k in kernels]
    elif compact_mode in ("ELLIPTICAL_EXP","ELLIPTICAL_DEV"):
        from lsbpipe.photometry.radial_models import native_finite_elliptical_template
        c=w.pixel_to_world([xy[0]-.5,xy[0]+.5,xy[0],xy[0]],
                           [xy[1],xy[1],xy[1]-.5,xy[1]+.5]).icrs
        d=anchor.separation(c).arcsec;theta=anchor.position_angle(c).rad
        ce=d*np.sin(theta);cn=d*np.cos(theta)
        jac=np.column_stack(([ce[1]-ce[0],cn[1]-cn[0]],[ce[3]-ce[2],cn[3]-cn[2]]))
        qa,compact_images=native_finite_elliptical_template(shape,*xy,jac,source,
                        1. if compact_mode=="ELLIPTICAL_EXP" else 4.,dict(zip(("g","r"),kernels)),
                        band_order=("g","r"),grid_id="fixture")
        assert qa["status"]=="FINITE_CATALOGUE_HYPOTHESIS"
    for j,band in enumerate(("g","r")):
        sky=(.001+j*.002)+e*.00002-n*.00003
        gal=fftconvolve(np.interp(radius,nodes,sersic_intensity(nodes,*truth[j])),
                       kernels[j],mode="same")
        im=gal+sky
        if joint and omit_offset:
            im[(radius>28.)&(e>=0)&(n>=0)]+=omit_offset
        if compact_images is not None:
            im+=compact_flux[j]*compact_images[j]
        mask=region & ((x+2*y+j)%23==0)
        im[mask]=99.  # excluded contaminant; never influences group statistics
        f=NativeBandFrame(im,np.full(shape,1e8),np.ones(shape),np.zeros(shape,np.uint32),w,
                         release="dr9",region="south",brick="0965p780",band=band)
        grid=f.native_grid_fingerprint
        s=SceneState("fixed-scene-fixture",grid,band,shape,()).with_layer(
            MaskLayer("manual",LayerKind.MANUAL_EXCLUDE,mask,grid,band))
        if joint:
            safe=(radius>28.)&(x>=3)&(x<shape[1]-3)&(y>=3)&(y<shape[0]-3)
            if sky_overlap:safe|=region
            s=s.with_layer(MaskLayer("sky_training",LayerKind.SKY_TRAIN,safe,grid,band))
        frames.append(f);scenes.append(s)
        psfs.append(PSFDescription("EMPIRICAL_KERNEL",kernels[j],{"fixture":band}))
        ids.append((f.native_input_sha256,grid))
        skies.append(NativeCorrection("residual_sky",grid,f.native_input_sha256,
                                      "synthetic explicit plane",sky))
    ref=g if reference is None else EllipseNode(*reference)
    inp=ReviewedJointSceneInputs(frames,scenes,psfs,ids,("g","r"),(96.,78.),ref,region,grid,True,True)
    args=dict(expected_review_sha256=inp.review_sha256,sky_corrections=skies,
              sky_review_sha256=inp.review_sha256,fine_mask=radius<10.,
              catalogue_mask=((x+y)%3==0),mask_grid_id=grid,origin=(0,0),
              fine_tile_size=2,coarse_tile_size=5,radial_step_arcsec=step,
              start=truth*np.array([.9,1.1,1.05]),coherent_floor_nMgy_pix=(.0002,.0003),
              profile_outer=False)
    if joint:
        args.update(sky_corrections=None,joint_sky=dict(degree="plane",tile_size=5,omit_quadrant=None))
    if compact_mode is not None:
        args["compact"]=dict(mode=compact_mode,source_id="fixture-source",center_xy=xy,
                              grid_id=grid,input_review_sha256=inp.review_sha256)
        if compact_mode!="POINT":
            args["compact"].update(source)
    return inp,args,truth


def test_reviewed_fixed_scene_end_to_end():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.radial_models import sersic_intensity
    inp,args,truth=_fixed_joint_scene_fixture()
    out=run_reviewed_fixed_scene(inp,**args)
    assert out["stage"]=="FIXED_SCENE_DIAGNOSTIC_COMPLETE"
    assert out["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(out["fit"]["parameters"],truth,rtol=1e-5,atol=1e-7)
    support=inp.common_support;g=out["grouping"]
    np.testing.assert_array_equal(g["groups"]>=0,support)
    assert g["counts"].sum()==support.sum()
    for j,(f,c) in enumerate(zip(inp.frames,args["sky_corrections"])):
        np.testing.assert_allclose(out["observed_raw_support_nMgy"][j],f.image_nMgy[support].sum())
        np.testing.assert_allclose(out["sky_support_nMgy"][j],c.values[support].sum())
        np.testing.assert_allclose(out["observed_sky_corrected_support_nMgy"][j],
                                    (f.image_nMgy[support]-c.values[support]).sum())
        p=out["radial_response"]
        np.testing.assert_allclose(p["response"][j]@sersic_intensity(p["radial_nodes_arcsec"],*truth[j]),
                                    out["corrected_mean_nMgy_pix"][:,j],rtol=1e-10,atol=1e-12)
    np.testing.assert_allclose(out["conditional_scale_nMgy_pix"]**2,
                                out["formal_mean_variance"]+np.array([.0002,.0003])**2)
    assert out["conditional_covariance"] is None
    assert not any(out[k] for k in ("science_adopted","covariance_calibrated","masked_flux_reconstructed",
                                    "geometry_adopted","sky_estimated_in_workflow","independent_validation"))
    assert out["model_total_kind"]=="UNTRUNCATED_MODEL_EXTRAPOLATION"
    assert np.all(out["model_total_nMgy"]>out["observed_sky_corrected_support_nMgy"])
    second=run_reviewed_fixed_scene(inp,**dict(args,coherent_floor_nMgy_pix=(0.,0.)))
    assert second["recipe_sha256"]!=out["recipe_sha256"]
    np.testing.assert_array_equal(second["raw_mean_nMgy_pix"],out["raw_mean_nMgy_pix"])


@pytest.mark.parametrize("change,stage",[
    ("stale_input","INPUT_REVIEW"),("stale_sky","SKY_LINEAGE"),("wrong_sky","SKY_LINEAGE"),
    ("missing_sky","SKY_LINEAGE"),("wrong_mask_grid","RECIPE"),("wrong_mask_dtype","RECIPE"),
    ("invalid_floor","RECIPE"),("invalid_step","RECIPE"),("pixel_budget","RESOURCE"),
    ("response_budget","RESOURCE")])
def test_reviewed_fixed_scene_vetoes(change,stage):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture()
    if change=="stale_input":args["expected_review_sha256"]="old"
    elif change=="stale_sky":args["sky_review_sha256"]="old"
    elif change=="wrong_sky":args["sky_corrections"]=args["sky_corrections"][::-1]
    elif change=="missing_sky":args["sky_corrections"]=[]
    elif change=="wrong_mask_grid":args["mask_grid_id"]="wrong"
    elif change=="wrong_mask_dtype":args["fine_mask"]=args["fine_mask"].astype(int)
    elif change=="invalid_floor":args["coherent_floor_nMgy_pix"]=(0.,-1.)
    elif change=="invalid_step":args["radial_step_arcsec"]=0.
    elif change=="pixel_budget":args["max_work_pixels"]=10
    elif change=="response_budget":args["max_response_elements"]=10
    with pytest.raises(WorkflowBlocked) as err:
        run_reviewed_fixed_scene(inp,**args)
    assert err.value.stage==stage


def test_reviewed_fixed_scene_blocked_fit_preserves_only_diagnostic_total(monkeypatch):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry import spatial_inference as core
    inp,args,_=_fixed_joint_scene_fixture()
    original=core.fit_conditional_fixed_scene
    def blocked(*a,**kw):
        val=original(*a,**kw)
        return dict(val,status="BLOCKED_FIT")
    monkeypatch.setattr(core,"fit_conditional_fixed_scene",blocked)
    out=run_reviewed_fixed_scene(inp,**args)
    assert out["status"]=="BLOCKED_FIT"
    assert out["stage"]=="FIXED_SCENE_BLOCKED"
    assert out["model_total_nMgy"] is None
    assert out["fit"]["status"]=="BLOCKED_FIT"
    assert np.isfinite(out["observed_sky_corrected_support_nMgy"]).all()

@pytest.mark.parametrize("mode",["POINT","ELLIPTICAL_EXP","ELLIPTICAL_DEV"])
def test_reviewed_fixed_scene_compact_recovery(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.radial_models import sersic_intensity
    inp,args,truth=_fixed_joint_scene_fixture(mode)
    out=run_reviewed_fixed_scene(inp,**args)
    assert out["stage"]=="FIXED_SCENE_DIAGNOSTIC_COMPLETE"
    np.testing.assert_allclose(out["fit"]["parameters"],truth,rtol=2e-5,atol=1e-7)
    np.testing.assert_allclose(out["compact_finite_flux_nMgy"],[.4,.7],rtol=2e-5,atol=1e-7)
    assert out["recipe"]["compact_mode"]==mode
    assert not out["compact_membership_inferred"]
    m=out["compact_observed_mass_fraction"]
    assert np.all((m>0)&(m<=1.+1e-10))
    np.testing.assert_allclose(out["compact_observed_support_nMgy"],m*out["compact_finite_flux_nMgy"])
    p=out["radial_response"]
    for j in range(2):
        gal=p["response"][j]@sersic_intensity(p["radial_nodes_arcsec"],*truth[j])
        np.testing.assert_allclose(gal+out["compact_mean_response"][:,j]*[.4,.7][j],
                            out["corrected_mean_nMgy_pix"][:,j],rtol=1e-10,atol=1e-12)
    if mode=="POINT":
        assert out["compact_template_qa"]["status"]=="FINITE_POINT_HYPOTHESIS"
    else:
        assert out["compact_template_qa"]["cutoff_re"]==12.
    np.testing.assert_allclose(out["fit"]["galaxy_support_nMgy"]+
                out["compact_observed_support_nMgy"]+out["fit"]["residual_signed_nMgy"],
                out["observed_sky_corrected_support_nMgy"],rtol=1e-10,atol=1e-9)


@pytest.mark.parametrize("change",["stale","grid","edge","unknown","missing_shape","extra_field","invalid_center"])
def test_reviewed_fixed_scene_compact_vetoes(change):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture("POINT")
    c=args["compact"]
    if change=="stale":c["input_review_sha256"]="old"
    elif change=="grid":c["grid_id"]="wrong"
    elif change=="edge":c["center_xy"]=(0.,0.)
    elif change=="unknown":c["mode"]="AUTO"
    elif change=="missing_shape":c["mode"]="ELLIPTICAL_DEV"
    elif change=="extra_field":c["flux"]=1.
    elif change=="invalid_center":c["center_xy"]=(np.nan,1.)
    with pytest.raises(WorkflowBlocked) as err:
        run_reviewed_fixed_scene(inp,**args)
    assert err.value.stage=="COMPACT_TEMPLATE"

@pytest.mark.parametrize("mode",[None,"POINT"])
def test_reviewed_joint_sky_truth(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,truth=_fixed_joint_scene_fixture(mode,joint=True)
    out=run_reviewed_fixed_scene(inp,**args)
    assert out["stage"]=="JOINT_SKY_DIAGNOSTIC_COMPLETE"
    assert out["sky_estimated_in_workflow"]
    np.testing.assert_allclose(out["fit"]["parameters"],truth,rtol=2e-5,atol=1e-7)
    np.testing.assert_allclose(out["fit"]["sky_coefficients_nMgy_pix"],
                                [[.001,.002,-.003],[.003,.002,-.003]],rtol=1e-5,atol=1e-8)
    if mode=="POINT":
        np.testing.assert_allclose(out["compact_finite_flux_nMgy"],[.4,.7],rtol=2e-5,atol=1e-7)
    for b in inp.band_order:
        qa=out["external_sky_qa"][b]
        assert qa["full_target_hull"] and qa["n_blocks"]>=12
        assert not np.any((qa["grouping"]["groups"]>=0)&inp.region)
    fit=out["fit"]
    np.testing.assert_allclose(out["observed_raw_support_nMgy"],fit["galaxy_support_nMgy"]+
        fit["compact_support_nMgy"]+fit["sky_support_nMgy"]+
        fit["nuisance_support_nMgy"]+fit["residual_signed_nMgy"],rtol=1e-10,atol=1e-9)
    assert not out["science_adopted"] and not out["covariance_calibrated"]


def test_reviewed_joint_sky_omitted_quadrant_invariance():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    a,ka,_=_fixed_joint_scene_fixture(joint=True)
    b,kb,_=_fixed_joint_scene_fixture(joint=True,omit_offset=.01)
    for k in (ka,kb):k["joint_sky"]["omit_quadrant"]=3
    r=run_reviewed_fixed_scene(a,**ka)
    s=run_reviewed_fixed_scene(b,**kb)
    assert r["status"]==s["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_array_equal(r["fit"]["parameters"],s["fit"]["parameters"])
    np.testing.assert_array_equal(r["fit"]["sky_coefficients_nMgy_pix"],s["fit"]["sky_coefficients_nMgy_pix"])
    for band in a.band_order:
        assert r["fit"]["external"][band]["n_test"]>0
        assert s["fit"]["external"][band]["test_mae"]>r["fit"]["external"][band]["test_mae"]


@pytest.mark.parametrize("case,stage",[("overlap","EXTERNAL_SKY"),("double_sky","SKY_LINEAGE"),
                                      ("bad_degree","EXTERNAL_SKY"),("no_sky_mask","EXTERNAL_SKY")])
def test_reviewed_joint_sky_vetoes(case,stage):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture(joint=case!="no_sky_mask",sky_overlap=case=="overlap")
    if case=="double_sky":
        args["sky_corrections"]=[]
    elif case=="bad_degree":
        args["joint_sky"]["degree"]="quadratic"
    elif case=="no_sky_mask":
        args.update(sky_corrections=None,joint_sky=dict(degree="constant",tile_size=5,omit_quadrant=None))
    with pytest.raises(WorkflowBlocked) as err:
        run_reviewed_fixed_scene(inp,**args)
    assert err.value.stage==stage

@pytest.mark.parametrize("mode",[None,"POINT"])
def test_reviewed_joint_free_geometry_truth(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.spatial_inference import native_variable_geometry_prediction
    inp,args,truth=_fixed_joint_scene_fixture(mode,joint=True,reference=(0.,0.,.78,22.))
    out=run_reviewed_fixed_scene(inp,**dict(args,geometry_mode="SHARED_FREE"))
    assert out["stage"]=="JOINT_GEOMETRY_SKY_DIAGNOSTIC_COMPLETE"
    assert out["geometry_estimated_in_workflow"] and out["sky_estimated_in_workflow"]
    assert not out["geometry_adopted"] and not out["science_adopted"]
    assert out["radial_response"] is None
    np.testing.assert_allclose(out["fitted_geometry_node"],[.5,-.75,.72,31.],rtol=1e-4,atol=1e-4)
    np.testing.assert_allclose(out["fit"]["parameters"],truth,rtol=1e-4,atol=1e-7)
    np.testing.assert_allclose(out["fit"]["sky_coefficients_nMgy_pix"],
                                [[.001,.002,-.003],[.003,.002,-.003]],rtol=1e-4,atol=1e-8)
    if mode=="POINT":
        np.testing.assert_allclose(out["compact_finite_flux_nMgy"],[.4,.7],rtol=1e-4,atol=1e-7)
    np.testing.assert_array_equal(out["grouping"]["groups"]>=0,inp.common_support)
    for j,b in enumerate(inp.band_order):
        op=out["geometry_operators"][b]
        assert op["matrix"].nnz<=out["target_response_entry_bound"]
        ext=out["external_sky_operands"][b]["geometry_operators"][0]
        assert ext["matrix"].nnz<=out["external_sky_qa"][b]["response_entry_bound"]
        np.testing.assert_allclose(native_variable_geometry_prediction(op,truth[j],
                        [.5,-.75,.72,31.],grid_id=inp.grid_id),
                        out["fit"]["target_galaxy_mean_nMgy_pix"][:,j],rtol=1e-4,atol=1e-8)
        assert not np.any((out["external_sky_qa"][b]["grouping"]["groups"]>=0)&inp.region)
    assert out["conditional_covariance"] is None
    assert not out["masked_flux_reconstructed"]
    assert out["recipe"]["geometry_start_policy"]=="FROZEN_REFERENCE_TWO_STARTS"


def test_reviewed_joint_free_geometry_omitted_quadrant_invariance():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    a,ka,_=_fixed_joint_scene_fixture(joint=True,reference=(0.,0.,.78,22.))
    b,kb,_=_fixed_joint_scene_fixture(joint=True,reference=(0.,0.,.78,22.),omit_offset=.01)
    for k in (ka,kb):
        k["joint_sky"]["omit_quadrant"]=3
        k["geometry_mode"]="SHARED_FREE"
    r=run_reviewed_fixed_scene(a,**ka);s=run_reviewed_fixed_scene(b,**kb)
    assert r["status"]==s["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    for key in ("geometry_node","parameters","sky_coefficients_nMgy_pix","objective"):
        np.testing.assert_array_equal(r["fit"][key],s["fit"][key])
    for band in a.band_order:
        assert s["fit"]["external"][band]["test_mae"]>r["fit"]["external"][band]["test_mae"]


@pytest.mark.parametrize("case,stage",[("mode","GEOMETRY_RECIPE"),("fixed_sky","GEOMETRY_RECIPE"),
    ("q","GEOMETRY_RECIPE"),("step","GEOMETRY_RECIPE"),("budget","RESOURCE")])
def test_reviewed_joint_free_geometry_vetoes(case,stage):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture(joint=case!="fixed_sky",
                reference=(0.,0.,.98 if case=="q" else .78,22.))
    args["geometry_mode"]="SHARED_FREE"
    if case=="mode":args["geometry_mode"]="AUTO"
    elif case=="step":args["radial_step_arcsec"]=.5
    elif case=="budget":args["max_response_elements"]=10
    with pytest.raises(WorkflowBlocked) as err:
        run_reviewed_fixed_scene(inp,**args)
    assert err.value.stage==stage


def test_reviewed_joint_free_geometry_blocked_support(monkeypatch):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry import spatial_inference as core
    inp,args,_=_fixed_joint_scene_fixture(joint=True,reference=(0.,0.,.78,22.))
    original=core.fit_conditional_joint_sky
    def blocked(*a,**kw):
        sky=dict(a[9]);sky["g"]=dict(sky["g"],full_target_hull=False)
        return original(*a[:9],sky,*a[10:],**kw)
    monkeypatch.setattr(core,"fit_conditional_joint_sky",blocked)
    out=run_reviewed_fixed_scene(inp,**dict(args,geometry_mode="SHARED_FREE"))
    assert out["status"]=="BLOCKED_EXTERNAL_SKY_SUPPORT"
    assert out["stage"]=="JOINT_GEOMETRY_SKY_BLOCKED"
    assert out["fitted_geometry_node"] is None and out["model_total_nMgy"] is None
    assert out["observed_sky_corrected_support_nMgy"] is None
    assert np.isfinite(out["observed_raw_support_nMgy"]).all()

@pytest.mark.parametrize("mode",["fixed","joint","free"])
def test_reviewed_scene_observed_growth(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.native_workflow import _joint_reference_coordinates
    inp,args,_=_fixed_joint_scene_fixture("POINT",joint=mode!="fixed",
                        reference=(0.,0.,.78,22.) if mode=="free" else None)
    edges=np.array([0.,5.,10.,15.,20.])
    if mode=="free":args["geometry_mode"]="SHARED_FREE"
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=edges))
    assert out["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    growth=out["aperture_growth"]
    assert growth["kind"]=="FIXED_REFERENCE_OBSERVED_APERTURES"
    assert growth["reference_geometry"]["q"]==inp.reference_geometry.q
    assert not growth["science_adopted"] and not growth["sky_compact_uncertainty_propagated"]
    e,n,r=_joint_reference_coordinates(inp)
    keep=inp.common_support
    for i,(lo,hi) in enumerate(zip(edges[:-1],edges[1:])):
        m=keep&(r>=lo)&(r<hi)
        assert growth["ring_counts"][i]==m.sum()
        for j,f in enumerate(inp.frames):
            np.testing.assert_allclose(growth["raw_observed"]["ring_flux_nMgy"][i,j],
                                        f.image_nMgy[m].sum())
            np.testing.assert_allclose(growth["formal_raw_ring_variance_nMgy2"][i,j],
                                        (1./f.invvar_nMgy2[m]).sum())
    raw=growth["raw_observed"]["ring_flux_nMgy"]
    corr=growth["sky_corrected_observed"]["ring_flux_nMgy"]
    diff=growth["conditional_diffuse_observed"]["ring_flux_nMgy"]
    np.testing.assert_allclose(raw,corr+growth["sky_ring_flux_nMgy"],atol=1e-9)
    np.testing.assert_allclose(corr,diff+growth["compact_ring_flux_nMgy"],atol=1e-9)
    for j,b in enumerate(inp.band_order):
        cv=np.cumsum(growth["formal_raw_ring_variance_nMgy2"][:,j])
        np.testing.assert_allclose(growth["formal_raw_cumulative_covariance_nMgy2"][b],
                                    np.minimum.outer(cv,cv))
    assert growth["cumulative_counts"][-1]<(inp.common_support.sum())
    np.testing.assert_array_equal(out["grouping"]["groups"]>=0,inp.common_support)


@pytest.mark.parametrize("edges",[[1.,5.],[0.,10.,9.],[0.,100.],[0.,.00001,5.]])
def test_reviewed_scene_aperture_vetoes(edges):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture()
    with pytest.raises(WorkflowBlocked) as err:
        run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=edges))
    assert err.value.stage=="APERTURE_GEOMETRY"


def test_reviewed_scene_blocked_joint_growth_retains_raw(monkeypatch):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry import spatial_inference as core
    inp,args,_=_fixed_joint_scene_fixture(joint=True)
    original=core.fit_conditional_joint_sky
    def blocked(*a,**kw):
        sky=dict(a[9]);sky["g"]=dict(sky["g"],full_target_hull=False)
        return original(*a[:9],sky,*a[10:],**kw)
    monkeypatch.setattr(core,"fit_conditional_joint_sky",blocked)
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.]))
    g=out["aperture_growth"]
    assert out["status"]=="BLOCKED_EXTERNAL_SKY_SUPPORT"
    assert g["raw_observed"] is not None
    assert g["sky_corrected_observed"] is None and g["conditional_diffuse_observed"] is None
    assert out["model_total_nMgy"] is None

@pytest.mark.parametrize("mode",["fixed","joint","free"])
def test_reviewed_scene_conditional_aperture_total(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture("POINT",joint=mode!="fixed",
                         reference=(0.,0.,.78,22.) if mode=="free" else None)
    if mode=="free":args["geometry_mode"]="SHARED_FREE"
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,15.,20.],
                                             model_aperture_correction=True))
    t=out["aperture_total"]
    assert t["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    assert t["model_missing_light_integrated_only"] and not t["masked_flux_reconstructed"]
    assert not t["empirical_asymptote_verified"] and t["conditional_covariance"] is None
    assert np.all(t["model_missing_cumulative_nMgy"][-1]>0)
    np.testing.assert_allclose(t["model_full_reference_aperture_cumulative_nMgy"],
                  t["model_observed_support_cumulative_nMgy"]+t["model_missing_cumulative_nMgy"])
    np.testing.assert_allclose(t["conditional_hybrid_reference_aperture_nMgy"],
                  t["observed_diffuse_cumulative_nMgy"]+t["model_missing_cumulative_nMgy"])
    expected=np.broadcast_to(out["model_total_nMgy"],(4,2))
    np.testing.assert_allclose(t["intrinsic_enclosed_at_own_geometry_nMgy"]+
                  t["intrinsic_outer_tail_at_own_geometry_nMgy"],expected)
    np.testing.assert_allclose(t["conditional_hybrid_total_nMgy"],expected,rtol=1e-4,atol=1e-7)
    np.testing.assert_allclose(t["conditional_hybrid_total_nMgy"],
                  t["conditional_hybrid_reference_aperture_nMgy"]+
                  t["model_transfer_nMgy"]+t["intrinsic_outer_tail_at_own_geometry_nMgy"])
    assert t["aperture_support_sha256"]==out["aperture_growth"]["support_sha256"]
    if mode=="free":
        assert t["model_geometry_node"][2]!=inp.reference_geometry.q
    assert t["analytic_enclosed_geometry"]=="MODEL_OWN_ELLIPSE"
    assert out["recipe"]["aperture_growth"]["model_correction"]=="MODEL_ONLY_INTEGRATED"


def test_reviewed_scene_conditional_aperture_requires_explicit_edges():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture()
    with pytest.raises(WorkflowBlocked,match="APERTURE_RECIPE"):
        run_reviewed_fixed_scene(inp,**dict(args,model_aperture_correction=True))


def test_reviewed_scene_blocked_total_retains_observed_growth(monkeypatch):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry import spatial_inference as core
    inp,args,_=_fixed_joint_scene_fixture(joint=True)
    original=core.fit_conditional_joint_sky
    def blocked(*a,**kw):
        sky=dict(a[9]);sky["g"]=dict(sky["g"],full_target_hull=False)
        return original(*a[:9],sky,*a[10:],**kw)
    monkeypatch.setattr(core,"fit_conditional_joint_sky",blocked)
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
                                             model_aperture_correction=True))
    assert out["aperture_total"]["status"]=="BLOCKED_SCENE_FIT"
    assert "conditional_hybrid_total_nMgy" not in out["aperture_total"]
    assert out["aperture_growth"]["raw_observed"] is not None
    assert out["aperture_growth"]["conditional_diffuse_observed"] is None


def test_reviewed_scene_model_aperture_padding_gate():
    from lsbpipe.photometry.native_workflow import _joint_model_aperture_correction
    inp,_,_=_fixed_joint_scene_fixture()
    # Geometry one pixel from edge with a 5x5 kernel; supported pixels can
    # still be interior but full model aperture must not use truncated PSF.
    from dataclasses import replace
    from lsbpipe.photometry.contracts import PSFDescription
    psfs=tuple(PSFDescription("EMPIRICAL_KERNEL",np.ones((5,5))/25.,{"fixture":b})
               for b in inp.band_order)
    inp=replace(inp,psfs=psfs)
    radius=np.full(inp.frames[0].shape,100.)
    radius[1,1]=1.
    growth=dict(edges_arcsec=np.array([0.,2.]),support_sha256="fixture",
                conditional_diffuse_observed={})
    out=_joint_model_aperture_correction(inp,growth,radius,np.zeros_like(radius,dtype=bool),
                 radius,radius,dict(status="DIAGNOSTIC_NOT_ADOPTED"),None,None,.25,False,100000)
    assert out["status"]=="BLOCKED_FULL_APERTURE_PSF_SUPPORT"

@pytest.mark.parametrize("mode",["fixed","joint","free_holdout"])
def test_reviewed_scene_white_overlap_operands(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene,_joint_reference_coordinates
    inp,args,_=_fixed_joint_scene_fixture(joint=mode!="fixed",
                          reference=(0.,0.,.78,22.) if mode=="free_holdout" else None)
    if mode=="free_holdout":
        args["geometry_mode"]="SHARED_FREE"
        args["joint_sky"]["omit_quadrant"]=3
    edges=[0.,5.,10.,15.,20.]
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=edges,
                                             aperture_white_operands=True))
    z=out["aperture_white_operands"]
    assert z["status"]=="DIAGNOSTIC_NOT_ADOPTED" and z["joint_white_psd_verified"]
    assert not z["correction_uncertainty_propagated"] and not z["covariance_calibrated"]
    assert not z["coherent_floor_used_as_noise_covariance"]
    assert out["conditional_covariance"] is None
    assert z["operand_sha256"]==out["recipe"]["aperture_growth"]["white_operands_sha256"]
    _,_,r=_joint_reference_coordinates(inp)
    group=out["grouping"];labels=group["groups"];counts=group["counts"];nt=len(counts)
    # Direct pixel sums for one aperture/group pair, including an aperture
    # smaller than the fitted support and masked pixels in both bands.
    g=int(labels[inp.common_support&(r<10.)][0])
    m=(labels==g)&(r<10.)
    for j,b in enumerate(inp.band_order):
        expected=np.sum(1./inp.frames[j].invvar_nMgy2[m])/counts[g]
        np.testing.assert_allclose(z["raw_group_cross_white"][2+j,2*g+j],expected)
        assert z["raw_group_response"][2+j,2*g+j]==m.sum()
        assert z["raw_group_cross_white"][2+j,2*g+1-j]==0.
        np.testing.assert_array_equal(z["raw_white"][j::2,j::2],
                        out["aperture_growth"]["formal_raw_cumulative_covariance_nMgy2"][b])
        lo,hi=z["external_column_slices"][b]
        assert np.all(z["raw_group_cross_white"][:,lo:hi]==0)
        if mode=="fixed":
            assert lo==hi==2*nt
        else:
            ext=out["external_sky_operands"][b]
            np.testing.assert_array_equal(z["group_variance"][lo:hi],ext["variance"])
            np.testing.assert_array_equal(z["raw_group_data_nMgy_pix"][lo:hi],ext["data"])
            expected=np.ones(hi-lo,bool) if mode=="joint" else ext["quadrant"]!=3
            np.testing.assert_array_equal(z["training_eligible_rows"][lo:hi],expected)
    np.testing.assert_array_equal(z["raw_group_data_nMgy_pix"][:2*nt],out["raw_mean_nMgy_pix"].ravel())
    assert z["training_eligible_rows"][:2*nt].all()
    if mode=="free_holdout":
        assert not z["training_eligible_rows"].all()


def test_reviewed_scene_white_operands_require_edges():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture()
    with pytest.raises(WorkflowBlocked,match="COVARIANCE_RECIPE"):
        run_reviewed_fixed_scene(inp,**dict(args,aperture_white_operands=True))


def test_reviewed_scene_white_operands_budget():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene,_joint_aperture_white_operands,_joint_reference_coordinates
    inp,args,_=_fixed_joint_scene_fixture()
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.]))
    growth=out["aperture_growth"]
    _,_,r=_joint_reference_coordinates(inp)
    with pytest.raises(ValueError,match="element budget"):
        _joint_aperture_white_operands(inp,growth,r,inp.common_support&(r<20.),
                out["grouping"],dict(mean=out["raw_mean_nMgy_pix"],
                    formal_mean_variance=out["formal_mean_variance"]),None,None,None,1)


def test_reviewed_scene_white_operands_survive_blocked_fit(monkeypatch):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry import spatial_inference as core
    inp,args,_=_fixed_joint_scene_fixture(joint=True)
    original=core.fit_conditional_joint_sky
    def blocked(*a,**kw):
        sky=dict(a[9]);sky["g"]=dict(sky["g"],full_target_hull=False)
        return original(*a[:9],sky,*a[10:],**kw)
    monkeypatch.setattr(core,"fit_conditional_joint_sky",blocked)
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
                                             aperture_white_operands=True))
    assert out["status"]=="BLOCKED_EXTERNAL_SKY_SUPPORT"
    assert out["aperture_white_operands"]["joint_white_psd_verified"]
    assert not out["aperture_white_operands"]["fitted_parameter_response_available"]
    assert out["conditional_covariance"] is None

@pytest.mark.parametrize("mode",["fixed","fixed_point","joint_point","joint_holdout"])
def test_reviewed_fixed_scene_score_response(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.spatial_inference import conditional_profiled_local_refit
    from lsbpipe.photometry.radial_models import sersic_intensity
    has="point" in mode;joint=mode.startswith("joint")
    inp,args,_=_fixed_joint_scene_fixture("POINT" if has else None,joint=joint)
    if mode=="joint_holdout":args["joint_sky"]["omit_quadrant"]=3
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
                            aperture_white_operands=True,score_response=True))
    a=out["score_response"];w=out["aperture_white_operands"]
    assert a["status"]=="CONDITIONAL_SCORE_RESPONSE",a
    assert a["white_operand_sha256"]==w["operand_sha256"]
    assert not a["covariance_calibrated"] and out["conditional_covariance"] is None
    z=a["parameters_scaled"];A=a["influence"];train=w["training_eligible_rows"]
    np.testing.assert_array_equal(A[:,~train],0.)
    np.testing.assert_allclose(a["hessian"]@A,a["score_data_response"],rtol=1e-7,atol=1e-7)
    nt=len(out["raw_mean_nMgy_pix"]);base=6+2*has
    R=out["radial_response"];nodes=R["radial_nodes_arcsec"]
    ext=out["external_sky_operands"];units=np.asarray(args["coherent_floor_nMgy_pix"])
    from lsbpipe.photometry.native_workflow import _joint_reference_coordinates
    e,n,_=_joint_reference_coordinates(inp)
    labels=out["grouping"]["groups"];keep=labels>=0;counts=out["grouping"]["counts"]
    X=np.column_stack((np.ones(nt),np.bincount(labels[keep],weights=e[keep]/100.,minlength=nt)/counts,
                         np.bincount(labels[keep],weights=n[keep]/100.,minlength=nt)/counts))
    def prediction(t):
        p=np.exp(t[:6].reshape(2,3))
        m=np.column_stack([R["response"][j]@sersic_intensity(nodes,*p[j]) for j in range(2)])
        if has:m+=out["compact_mean_response"]*t[6:base]
        pieces=[]
        if joint:
            c=t[base:].reshape(2,3)*units[:,None]
            m+=X@c.T
            for j,b in enumerate(inp.band_order):
                u=ext[b]
                pieces.append(u["response"]@sersic_intensity(u["nodes"],*p[j])+u["design"]@c[j])
        return np.concatenate([m.ravel(),*pieces])[train]
    y=w["raw_group_data_nMgy_pix"].copy()
    if not joint:y[:2*nt]=out["corrected_mean_nMgy_pix"].ravel()
    sig=np.concatenate([out["conditional_scale_nMgy_pix"].ravel(),*[
                  np.sqrt(ext[b]["variance"]+units[j]**2) for j,b in enumerate(inp.band_order)
                  ]] if joint else [out["conditional_scale_nMgy_pix"].ravel()])
    lo=np.r_[np.log([.0001,5.,.35]*2),[0.,0.] if has else [],[-np.inf]*6 if joint else []]
    hi=np.r_[np.log([2.,120.,4.]*2),[100.,100.] if has else [],[np.inf]*6 if joint else []]
    rng=np.random.default_rng(1434)
    delta=rng.normal(size=len(y))*sig*.001
    pp=conditional_profiled_local_refit(prediction,z,(y+delta)[train],sig[train],
                       np.zeros(nt,bool),lo,hi,band_order=inp.band_order)
    mm=conditional_profiled_local_refit(prediction,z,(y-delta)[train],sig[train],
                       np.zeros(nt,bool),lo,hi,band_order=inp.band_order)
    assert pp.success and mm.success
    expected=(pp.x-mm.x)/2
    np.testing.assert_allclose(A@delta,expected,rtol=.02,atol=2e-7)


@pytest.mark.parametrize("case",["missing_white","invalid_flag"])
def test_reviewed_scene_score_recipe_vetoes(case):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture()
    args.update(aperture_edges_arcsec=[0.,5.,10.,20.],score_response=True,
                aperture_white_operands=case=="invalid_flag")
    if case=="invalid_flag":args["score_response"]="yes"
    with pytest.raises(WorkflowBlocked,match="COVARIANCE_RECIPE"):
        run_reviewed_fixed_scene(inp,**args)


def test_reviewed_scene_score_blocks_compact_zero():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture("POINT")
    # Direct gate test with an admitted diagnostic and zero compact flux.
    from lsbpipe.photometry.native_workflow import _joint_fixed_score_response
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
                                            aperture_white_operands=True))
    fit=dict(out["fit"],compact_flux_nMgy=np.array([0.,.7]))
    got=_joint_fixed_score_response(inp,fit,out["aperture_white_operands"],
            out["radial_response"],out["compact_mean_response"],out["conditional_scale_nMgy_pix"],
            None,None,None,np.asarray(args["coherent_floor_nMgy_pix"]),None,
            out["corrected_mean_nMgy_pix"],10000000)
    assert got["status"]=="BLOCKED_PARAMETER_BOUND" and "influence" not in got

@pytest.mark.parametrize("mode",["free","free_point","free_holdout"])
def test_reviewed_free_scene_score_response(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene,_joint_reference_coordinates
    from lsbpipe.photometry.spatial_inference import (
        conditional_profiled_local_refit,native_variable_geometry_prediction)
    has=mode=="free_point"
    inp,args,_=_fixed_joint_scene_fixture("POINT" if has else None,joint=True,
                                          reference=(0.,0.,.78,22.))
    args["geometry_mode"]="SHARED_FREE"
    if mode=="free_holdout":args["joint_sky"]["omit_quadrant"]=3
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
                            aperture_white_operands=True,score_response=True))
    a=out["score_response"];w=out["aperture_white_operands"]
    assert a["status"]=="CONDITIONAL_SCORE_RESPONSE",a
    assert a["kind"]=="SHARED_FREE_GEOMETRY_ROBUST_SCORE_RESPONSE"
    assert a["white_operand_sha256"]==w["operand_sha256"]
    assert not a["covariance_calibrated"] and out["conditional_covariance"] is None
    z=a["parameters_scaled"];A=a["influence"];train=w["training_eligible_rows"]
    base=6+2*has;end=base+6
    assert a["geometry_parameter_indices"]==list(range(end,end+4))
    assert np.all(np.linalg.norm(A[end:],axis=1)>0)
    np.testing.assert_array_equal(A[:,~train],0.)
    np.testing.assert_allclose(a["hessian"]@A,a["score_data_response"],rtol=1e-7,atol=1e-7)
    ref=a["geometry_reference_node"]
    np.testing.assert_allclose(ref,[0.,0.,.78,22.])
    np.testing.assert_allclose([ref[0]+z[end],ref[1]+z[end+1],z[end+2],ref[3]+z[end+3]],
                               out["fitted_geometry_node"])
    nt=len(out["raw_mean_nMgy_pix"])
    ext=out["external_sky_operands"];units=np.asarray(args["coherent_floor_nMgy_pix"])
    e,n,_=_joint_reference_coordinates(inp)
    labels=out["grouping"]["groups"];keep=labels>=0;counts=out["grouping"]["counts"]
    X=np.column_stack((np.ones(nt),np.bincount(labels[keep],weights=e[keep]/100.,minlength=nt)/counts,
                         np.bincount(labels[keep],weights=n[keep]/100.,minlength=nt)/counts))
    def prediction(t):
        p=np.exp(t[:6].reshape(2,3))
        gn=[ref[0]+t[end],ref[1]+t[end+1],t[end+2],ref[3]+t[end+3]]
        m=np.column_stack([native_variable_geometry_prediction(out["geometry_operators"][b],
                    p[j],gn,grid_id=inp.grid_id) for j,b in enumerate(inp.band_order)])
        if has:m+=out["compact_mean_response"]*t[6:base]
        c=t[base:end].reshape(2,3)*units[:,None]
        m+=X@c.T
        pieces=[]
        for j,b in enumerate(inp.band_order):
            u=ext[b]
            pieces.append(np.concatenate([native_variable_geometry_prediction(op,p[j],gn,
                       grid_id=op["grid_id"]) for op in u["geometry_operators"]])+u["design"]@c[j])
        return np.concatenate([m.ravel(),*pieces])[train]
    y=w["raw_group_data_nMgy_pix"]
    sig=np.concatenate([out["conditional_scale_nMgy_pix"].ravel(),*[
                  np.sqrt(ext[b]["variance"]+units[j]**2) for j,b in enumerate(inp.band_order)]])
    lo=np.r_[np.log([.0001,5.,.35]*2),[0.,0.] if has else [],[-np.inf]*6,[-15.,-15.,.25,-90.]]
    hi=np.r_[np.log([2.,120.,4.]*2),[100.,100.] if has else [],[np.inf]*6,[15.,15.,.95,90.]]
    rng=np.random.default_rng(1434)
    delta=rng.normal(size=len(y))*sig*.001
    pp=conditional_profiled_local_refit(prediction,z,(y+delta)[train],sig[train],
                       np.zeros(nt,bool),lo,hi,band_order=inp.band_order)
    mm=conditional_profiled_local_refit(prediction,z,(y-delta)[train],sig[train],
                       np.zeros(nt,bool),lo,hi,band_order=inp.band_order)
    assert pp.success and mm.success
    expected=(pp.x-mm.x)/2
    # Mixed physical coordinates, compare in natural parameter units.
    natural=np.r_[np.ones(6),[10.,10.] if has else [],np.ones(6),[5.,5.,.1,15.]]
    np.testing.assert_allclose((A@delta)/natural,expected/natural,rtol=.03,atol=2e-7)


def test_reviewed_free_scene_score_blocks_geometry_bound():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene,_joint_fixed_score_response
    inp,args,_=_fixed_joint_scene_fixture(joint=True,reference=(0.,0.,.78,22.))
    out=run_reviewed_fixed_scene(inp,**dict(args,geometry_mode="SHARED_FREE",
                aperture_edges_arcsec=[0.,5.,10.,20.],aperture_white_operands=True))
    fit=dict(out["fit"],geometry_node=np.array([.5,-.75,.25001,31.]))
    got=_joint_fixed_score_response(inp,fit,out["aperture_white_operands"],None,None,
            out["conditional_scale_nMgy_pix"],None,None,out["external_sky_operands"],
            np.asarray(args["coherent_floor_nMgy_pix"]),out["recipe"]["joint_sky"],
            out["corrected_mean_nMgy_pix"],10000000,geometry_operators=out["geometry_operators"])
    assert got["status"]=="BLOCKED_PARAMETER_BOUND" and "influence" not in got

@pytest.mark.parametrize("mode",["fixed","joint_point","free_holdout"])
def test_reviewed_scene_photometric_white_covariance(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene,_joint_reference_coordinates
    has=mode=="joint_point";free=mode=="free_holdout"
    inp,args,_=_fixed_joint_scene_fixture("POINT" if has else None,joint=mode!="fixed",
                                            reference=(0.,0.,.78,22.) if free else None)
    if free:
        args["geometry_mode"]="SHARED_FREE"
        args["joint_sky"]["omit_quadrant"]=3
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
                 model_aperture_correction=True,aperture_white_operands=True,score_response=True,
                 photometric_white_covariance=True))
    p=out["photometric_white_covariance"];w=out["aperture_white_operands"];a=out["score_response"]
    assert p["status"]=="DIAGNOSTIC_NOT_ADOPTED",p
    assert not p["covariance_calibrated"] and not p["correlated_noise_included"]
    assert out["conditional_covariance"] is None
    A=a["influence"];B=p["correction_parameter_response"];D=p["raw_direct_response"]
    # Independent native-pixel noise oracle: derive each pixel's direct
    # and fitted-parameter influence; do not use W or v for this check.
    e,n,r=_joint_reference_coordinates(inp)
    group=out["grouping"];labels=group["groups"];counts=group["counts"]
    cov=np.zeros_like(p["joint_flux_parameter_covariance"])
    edges=out["aperture_growth"]["edges_arcsec"]
    for j,b in enumerate(inp.band_order):
        sel=labels>=0
        ids=labels[sel]
        L=np.zeros((len(edges[1:])*2,len(ids)))
        for i,limit in enumerate(edges[1:]):L[2*i+j]=r[sel]<limit
        U=A[:,2*ids+j]/counts[ids]
        R=np.vstack((D@L-B@U,U))
        cov+=(R*(1./inp.frames[j].invvar_nMgy2[sel]))@R.T
        if mode!="fixed":
            ext=out["external_sky_qa"][b]["grouping"]
            lab=ext["groups"];sel=lab>=0;ids=lab[sel]
            lo,hi=w["external_column_slices"][b]
            assert hi-lo==len(ext["counts"])
            U=A[:,lo+ids]/ext["counts"][ids]
            R=np.vstack((-B@U,U))
            cov+=(R*(1./inp.frames[j].invvar_nMgy2[sel]))@R.T
    np.testing.assert_allclose(p["joint_flux_parameter_covariance"],cov,rtol=1e-7,atol=1e-12)
    L=p["magnitude_color_jacobian"]
    np.testing.assert_allclose(p["magnitude_color_covariance"],L@p["flux_covariance_nMgy2"]@L.T)
    assert np.all(np.isfinite(p["magnitude_color_sigma"]))
    i=next(i for i,row in enumerate(p["magnitude_color_order"])
           if row["curve"]=="conditional_hybrid_total" and row["aperture_index"]==2 and row["quantity"]=="g-r")
    lo,hi=p["flux_curve_slices"]["conditional_hybrid_total"]
    f=p["flux_nMgy"][lo:hi].reshape(-1,2)[2]
    c=2.5/np.log(10.)
    expected=np.array([-c/f[0],c/f[1]])
    block=p["flux_covariance_nMgy2"][lo+4:lo+6,lo+4:lo+6]
    np.testing.assert_allclose(p["magnitude_color_sigma"][i]**2,expected@block@expected)
    assert p["relative_derivative_step_change"]<=.02


def test_reviewed_scene_photometric_white_without_model_total():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture()
    out=run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
            aperture_white_operands=True,score_response=True,photometric_white_covariance=True))
    p=out["photometric_white_covariance"]
    assert p["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    assert list(p["flux_curve_slices"])==["raw_observed","sky_corrected_observed","conditional_diffuse_observed"]
    assert p["relative_derivative_step_change"] is None
    np.testing.assert_array_equal(p["correction_parameter_response"],0.)
    V=out["aperture_white_operands"]["raw_white"]
    np.testing.assert_allclose(p["flux_covariance_nMgy2"],np.tile(V,(3,3)))


def test_reviewed_scene_photometric_white_requires_score():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture()
    with pytest.raises(WorkflowBlocked,match="COVARIANCE_RECIPE"):
        run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
                aperture_white_operands=True,photometric_white_covariance=True))


def test_reviewed_scene_photometric_white_blocks_unaccepted_score(monkeypatch):
    from lsbpipe.photometry import native_workflow as wf
    inp,args,_=_fixed_joint_scene_fixture()
    monkeypatch.setattr(wf,"_joint_fixed_score_response",
                       lambda *a,**kw:dict(status="BLOCKED_SCORE_HESSIAN"))
    out=wf.run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
                   aperture_white_operands=True,score_response=True,photometric_white_covariance=True))
    p=out["photometric_white_covariance"]
    assert p["status"]=="BLOCKED_SCORE_RESPONSE"
    assert "flux_covariance_nMgy2" not in p
    assert out["aperture_growth"]["raw_observed"] is not None

@pytest.mark.parametrize("mode",["scene_only","joint_point","free_holdout"])
def test_reviewed_scene_product_export(tmp_path,mode):
    import hashlib,io,json,zipfile,csv
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.annular_export import build_reviewed_scene_diagnostic,export_reviewed_scene_diagnostic
    free=mode=="free_holdout";full=mode!="scene_only"
    inp,args,_=_fixed_joint_scene_fixture("POINT" if mode=="joint_point" else None,joint=full,
                                            reference=(0.,0.,.78,22.) if free else None)
    if free:
        args["geometry_mode"]="SHARED_FREE";args["joint_sky"]["omit_quadrant"]=3
    if full:
        args.update(aperture_edges_arcsec=[0.,5.,10.,20.],model_aperture_correction=True,
                    aperture_white_operands=True,score_response=True,photometric_white_covariance=True)
    out=run_reviewed_fixed_scene(inp,**args)
    kw=dict(expected_review_sha256=inp.review_sha256,expected_recipe_sha256=out["recipe_sha256"])
    product=build_reviewed_scene_diagnostic(inp,out,**kw)
    s=product["summary"]
    assert s["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    assert not s["science_adopted"] and not s["covariance_calibrated"]
    path=tmp_path/"diagnostic.zip"
    manifest=export_reviewed_scene_diagnostic(path,inp,out,**kw)
    with zipfile.ZipFile(path) as f:
        assert f.testzip() is None
        assert set(f.namelist())==({"result.json","manifest.json","photometry.csv","arrays.npz"}
                                  if full else {"result.json","manifest.json"})
        for name,digest in manifest["files_sha256"].items():
            assert hashlib.sha256(f.read(name)).hexdigest()==digest
        assert json.loads(f.read("result.json"))==s
        if full:
            rows=list(csv.DictReader(io.StringIO(f.read("photometry.csv").decode())))
            assert len(rows)==16
            with np.load(io.BytesIO(f.read("arrays.npz")),allow_pickle=False) as a:
                np.testing.assert_array_equal(a["joint_flux_parameter_covariance"],
                     out["photometric_white_covariance"]["joint_flux_parameter_covariance"])
                assert not any("influence" in k or "groups" in k for k in a.files)
            assert rows[-1]["curve"]=="pure_model_total" and rows[-1]["semimajor_arcsec"]==""
        else:
            assert s["stage_status"]["aperture_growth"]=="NOT_REQUESTED"
    with pytest.raises(FileExistsError):
        export_reviewed_scene_diagnostic(path,inp,out,**kw)


def test_reviewed_scene_product_blocked_covariance(monkeypatch):
    from lsbpipe.photometry import native_workflow as wf
    from lsbpipe.photometry.annular_export import build_reviewed_scene_diagnostic
    inp,args,_=_fixed_joint_scene_fixture()
    monkeypatch.setattr(wf,"_joint_fixed_score_response",lambda *a,**k:dict(status="BLOCKED_SCORE_HESSIAN"))
    out=wf.run_reviewed_fixed_scene(inp,**dict(args,aperture_edges_arcsec=[0.,5.,10.,20.],
              aperture_white_operands=True,score_response=True,photometric_white_covariance=True))
    p=build_reviewed_scene_diagnostic(inp,out,expected_review_sha256=inp.review_sha256,
                                             expected_recipe_sha256=out["recipe_sha256"])
    assert p["summary"]["status"]=="PARTIAL_DIAGNOSTIC_NOT_ADOPTED"
    assert p["summary"]["stage_status"]["photometric_white_covariance"]=="BLOCKED_SCORE_RESPONSE"
    assert p["rows"] and all(r["g_conditional_white_sigma_nMgy"] is None for r in p["rows"])
    assert "joint_flux_parameter_covariance" not in p["arrays"]


@pytest.mark.parametrize("case",["stale","recipe","adopted","group","raw"])
def test_reviewed_scene_product_lineage_vetoes(case):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.annular_export import build_reviewed_scene_diagnostic
    inp,args,_=_fixed_joint_scene_fixture()
    out=run_reviewed_fixed_scene(inp,**args)
    kw=dict(expected_review_sha256=inp.review_sha256,expected_recipe_sha256=out["recipe_sha256"])
    if case=="stale":kw["expected_review_sha256"]="stale"
    elif case=="recipe":out["recipe"]["profile_outer"]=True
    elif case=="adopted":out["science_adopted"]=True
    elif case=="group":
        out["grouping"]["groups"]=out["grouping"]["groups"].copy()
        out["grouping"]["groups"][inp.common_support]=-1
    elif case=="raw":out["observed_raw_support_nMgy"]=out["observed_raw_support_nMgy"]+1.
    with pytest.raises((ValueError,AssertionError)):
        build_reviewed_scene_diagnostic(inp,out,**kw)

def _multibrick_sky_fixture(inp,*,overlap=False):
    from lsbpipe.photometry.native_workflow import ReviewedExternalSkyPiece,_external_spherical_coordinates
    from lsbpipe.photometry.contracts import NativeBandFrame
    from lsbpipe.photometry.radial_models import sersic_intensity
    from lsbpipe.scene import SceneState,MaskLayer,LayerKind
    truth=np.array([[.035,12.,.8],[.052,15.,.9]])
    pieces=[]
    for j,b in enumerate(inp.band_order):
        for brick,shift in (("0964p780",-60.),("0966p780",60.)):
            w=inp.frames[j].wcs
            w.wcs.crpix[0]+=shift
            shape=inp.frames[j].shape
            zero=np.zeros(shape)
            f=NativeBandFrame(zero,np.full(shape,1e8),np.ones(shape),np.zeros(shape,np.uint32),w,
                             release="dr9",region="south",brick=brick,band=b)
            pad=3
            e,n=_external_spherical_coordinates(f,inp.anchor_icrs,pad)
            a=e-.5;c=n+.75;pa=np.deg2rad(31.)
            radius=np.hypot(a*np.sin(pa)+c*np.cos(pa),(a*np.cos(pa)-c*np.sin(pa))/.72)
            nodes=np.arange(int(np.ceil(radius.max()/.25))+2)*.25
            im=fftconvolve(np.interp(radius,nodes,sersic_intensity(nodes,*truth[j])),
                           inp.psfs[j].kernel,mode="same")
            im+=.001+j*.002+e*.00002-n*.00003
            sl=np.s_[pad:-pad,pad:-pad]
            f=NativeBandFrame(im[sl],np.full(shape,1e8),np.ones(shape),np.zeros(shape,np.uint32),w,
                             release="dr9",region="south",brick=brick,band=b)
            safe=np.hypot(e[sl],n[sl])>34.
            if overlap:safe[:]=True
            grid=f.native_grid_fingerprint
            s=SceneState(inp.scenes[j].target_id,grid,b,shape,()).with_layer(
                         MaskLayer("sky",LayerKind.SKY_TRAIN,safe,grid,b))
            pieces.append(ReviewedExternalSkyPiece(f,s,inp.psfs[j],(f.native_input_sha256,grid),
                                                  inp.review_sha256,True))
    return tuple(pieces)


@pytest.mark.parametrize("mode",["galaxy","point","holdout"])
def test_reviewed_multibrick_sky(mode):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.annular_export import build_reviewed_scene_diagnostic
    inp,args,truth=_fixed_joint_scene_fixture("POINT" if mode=="point" else None,joint=True,
                                             reference=(0.,0.,.78,22.))
    pieces=_multibrick_sky_fixture(inp)
    args.update(geometry_mode="SHARED_FREE",external_sky_pieces=pieces,
                expected_external_sky_sha256=tuple(p.review_sha256 for p in pieces),
                aperture_edges_arcsec=[0.,5.,10.,20.],model_aperture_correction=True,
                aperture_white_operands=True,score_response=True,photometric_white_covariance=True)
    if mode=="holdout":args["joint_sky"]["omit_quadrant"]=3
    out=run_reviewed_fixed_scene(inp,**args)
    assert out["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    np.testing.assert_allclose(out["fit"]["parameters"],truth,rtol=1e-4,atol=1e-7)
    np.testing.assert_allclose(out["fitted_geometry_node"],[.5,-.75,.72,31.],atol=1e-4)
    np.testing.assert_allclose(out["fit"]["sky_coefficients_nMgy_pix"],
                         [[.001,.002,-.003],[.003,.002,-.003]],atol=1e-7)
    assert out["recipe"]["sky_mode"]=="JOINT_REVIEWED_NATIVE_SKY_PIECES"
    for b in inp.band_order:
        qa=out["external_sky_qa"][b];op=out["external_sky_operands"][b]
        assert len(qa["pieces"])==len(op["geometry_operators"])==2
        assert qa["full_target_hull"]
        assert qa["pieces"][1]["row_slice"][1]==len(op["data"])
        assert len({v["grid_id"] for v in qa["pieces"]})==2
    w=out["aperture_white_operands"];a=out["score_response"]
    assert a["status"]=="CONDITIONAL_SCORE_RESPONSE",a
    np.testing.assert_array_equal(a["influence"][:,~w["training_eligible_rows"]],0.)
    p=out["photometric_white_covariance"]
    assert p["status"]=="DIAGNOSTIC_NOT_ADOPTED",p
    # Independent native pixel covariance, separate per-piece arrays.
    from lsbpipe.photometry.native_workflow import _joint_reference_coordinates
    _,_,r=_joint_reference_coordinates(inp)
    A=a["influence"];B=p["correction_parameter_response"];D=p["raw_direct_response"]
    lab=out["grouping"]["groups"];counts=out["grouping"]["counts"]
    sel=lab>=0;ids=lab[sel];cov=np.zeros_like(p["joint_flux_parameter_covariance"])
    for j,b in enumerate(inp.band_order):
        L=np.zeros((6,len(ids)))
        for i,edge in enumerate((5.,10.,20.)):L[2*i+j]=r[sel]<edge
        U=A[:,2*ids+j]/counts[ids]
        R=np.vstack((D@L-B@U,U))
        cov+=(R*(1./inp.frames[j].invvar_nMgy2[sel]))@R.T
        offset=w["external_column_slices"][b][0]
        for item,piece in zip(out["external_sky_qa"][b]["pieces"],[v for v in pieces if v.frame.band==b]):
            ext=item["grouping"];m=ext["groups"]>=0;k=ext["groups"][m]
            U=A[:,offset+item["row_slice"][0]+k]/ext["counts"][k]
            R=np.vstack((-B@U,U))
            cov+=(R*(1./piece.frame.invvar_nMgy2[m]))@R.T
    np.testing.assert_allclose(p["joint_flux_parameter_covariance"],cov,rtol=1e-7,atol=1e-12)
    prod=build_reviewed_scene_diagnostic(inp,out,expected_review_sha256=inp.review_sha256,
                                              expected_recipe_sha256=out["recipe_sha256"])
    assert len(prod["summary"]["external_sky_qa"]["g"]["piece_evidence"])==2
    assert not prod["summary"]["science_adopted"]


@pytest.mark.parametrize("case",["stale","duplicate","overlap","fixed","extended","budget"])
def test_reviewed_multibrick_sky_vetoes(case):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    inp,args,_=_fixed_joint_scene_fixture("ELLIPTICAL_EXP" if case=="extended" else None,joint=True)
    pieces=_multibrick_sky_fixture(inp,overlap=case=="overlap")
    if case=="duplicate":pieces=(pieces[0],)+pieces
    args.update(geometry_mode="FIXED_REFERENCE" if case=="fixed" else "SHARED_FREE",
                external_sky_pieces=pieces,
                expected_external_sky_sha256=tuple(p.review_sha256 for p in pieces))
    if case=="stale":args["expected_external_sky_sha256"]=("stale",)
    if case=="budget":args["max_work_pixels"]=inp.region.size
    with pytest.raises(WorkflowBlocked) as err:
        run_reviewed_fixed_scene(inp,**args)
    assert err.value.stage==("SKY_LINEAGE" if case=="fixed" else "EXTERNAL_SKY")

@pytest.mark.parametrize("omit",[None,3])
def test_reviewed_multibrick_spatial_audit(omit):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.annular_export import build_reviewed_scene_diagnostic
    inp,args,_=_fixed_joint_scene_fixture("POINT",joint=True,reference=(0.,0.,.78,22.))
    pieces=_multibrick_sky_fixture(inp)
    args.update(geometry_mode="SHARED_FREE",external_sky_pieces=pieces,
                expected_external_sky_sha256=tuple(p.review_sha256 for p in pieces),
                aperture_edges_arcsec=[0.,5.,10.,20.],model_aperture_correction=True,
                aperture_white_operands=True,score_response=True,photometric_white_covariance=True)
    args["joint_sky"]["omit_quadrant"]=omit
    out=run_reviewed_fixed_scene(inp,**args)
    p=build_reviewed_scene_diagnostic(inp,out,expected_review_sha256=inp.review_sha256,
                       expected_recipe_sha256=out["recipe_sha256"],spatial_audit=True)
    audit=p["summary"]["spatial_audit"];a=p["arrays"]
    assert audit["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    assert audit["sky_omit_quadrant"]==omit
    from astropy.io.fits import Header
    from astropy.wcs import WCS
    w=WCS(Header.fromstring(audit["wcs_header"],sep="\n"))
    xy=np.array([[0.,0.],[36.,35.],[72.,70.]])
    np.testing.assert_allclose(w.all_pix2world(xy,0),
                        inp.frames[0].wcs.all_pix2world(xy,0),rtol=0,atol=1e-10)
    assert audit["all_target_pixels_training"] and not audit["independent_validation"]
    assert a["spatial_tile_pixel_counts"].sum()==inp.common_support.sum()
    np.testing.assert_allclose(a["spatial_tile_residual_nMgy"].sum(axis=(0,1)),
                         out["fit"]["residual_signed_nMgy"],atol=1e-9)
    np.testing.assert_allclose(a["spatial_sector_residual_nMgy"].sum(axis=1),
                np.diff(np.vstack([np.zeros(2),out["aperture_total"]["observed_diffuse_cumulative_nMgy"]-
                     out["aperture_total"]["model_observed_support_cumulative_nMgy"]]),axis=0),atol=1e-9)
    for b in inp.band_order:
        train=a["spatial_external_"+b+"_training"]
        assert np.array_equal(train,np.ones_like(train) if omit is None else a["spatial_external_"+b+"_quadrant"]!=omit)
        assert audit["external"][b]["n_test"]==int((~train).sum())
        if omit is not None:assert audit["external"][b]["n_test"]>0


def test_spatial_audit_requires_explicit_apertures():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.annular_export import build_reviewed_scene_diagnostic
    inp,args,_=_fixed_joint_scene_fixture()
    out=run_reviewed_fixed_scene(inp,**args)
    with pytest.raises(ValueError,match="requires explicit aperture edges"):
        build_reviewed_scene_diagnostic(inp,out,expected_review_sha256=inp.review_sha256,
                           expected_recipe_sha256=out["recipe_sha256"],spatial_audit=True)

def test_radial_split_exact_partition():
    from lsbpipe.photometry.native_workflow import _split_radial_groups
    from lsbpipe.photometry.spatial_inference import native_hybrid_scene_groups
    y,x=np.indices((17,19));r=np.hypot(x-9,y-8)
    support=r<8
    g=native_hybrid_scene_groups(support,r<2,x%2==0,origin=(0,0),
                        fine_tile_size=2,coarse_tile_size=5,grid_id="radial-test")
    p,keys=_split_radial_groups(g,support,r,[3.,5.,7.])
    np.testing.assert_array_equal(p["groups"]>=0,support)
    np.testing.assert_array_equal(keys[p["groups"][support],0],g["groups"][support])
    np.testing.assert_array_equal(keys[p["groups"][support],1],
                              np.searchsorted([3.,5.,7.],r[support],side="right"))
    assert len(p["counts"])>len(g["counts"])


def test_reviewed_radial_holdout_truth_and_no_full_fit_start(monkeypatch):
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene,run_reviewed_radial_holdout
    from lsbpipe.photometry import spatial_inference as si
    inp,args,truth=_fixed_joint_scene_fixture("POINT",joint=True,reference=(0.,0.,.78,22.))
    pieces=_multibrick_sky_fixture(inp)
    args.update(geometry_mode="SHARED_FREE",external_sky_pieces=pieces,
                expected_external_sky_sha256=tuple(p.review_sha256 for p in pieces))
    out=run_reviewed_fixed_scene(inp,**args)
    original=si.fit_conditional_joint_sky;calls=[]
    def spy(data,sigma,response,nodes,template,start,counts,core,X,sky,noise,degree,profile,**kw):
        calls.append((data.copy(),np.asarray(start).copy(),np.asarray(kw["reference_node"]).copy()))
        assert kw.get("geometry_start") is None and kw.get("omit") is None
        return original(data,sigma,response,nodes,template,start,counts,core,X,sky,noise,degree,profile,**kw)
    monkeypatch.setattr(si,"fit_conditional_joint_sky",spy)
    # Poison full-data fitted quantities; the audit must use only operands.
    out["fit"]={"status":"DIAGNOSTIC_NOT_ADOPTED","parameters":np.full((2,3),np.nan)}
    audit=run_reviewed_radial_holdout(inp,out,expected_review_sha256=inp.review_sha256,
              expected_recipe_sha256=out["recipe_sha256"],boundaries_arcsec=[10.,15.,20.],omit_intervals=[2])
    assert audit["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    assert len(calls)==len(audit["folds"])==2
    raw=np.asarray(audit["group_raw_mean_nMgy_pix"]);interval=np.asarray(audit["group_radial_interval"])
    for f,(data,start,node) in zip(audit["folds"],calls):
        train=np.asarray(f["training_rows"])
        np.testing.assert_array_equal(data,raw[train])
        np.testing.assert_array_equal(start,args["start"])
        np.testing.assert_array_equal(node,[0.,0.,.78,22.])
        np.testing.assert_allclose(f["parameters"],truth,rtol=1e-4,atol=1e-7)
        assert f["n_train_pixels"]+f["n_test_pixels"]==inp.common_support.sum()
        np.testing.assert_allclose(f["group_residual_nMgy_pix"],0.,atol=1e-7)
    np.testing.assert_array_equal(audit["folds"][1]["training_rows"],interval!=2)
    assert audit["folds"][1]["n_test"]>0
    assert not audit["full_data_fit_used_as_start"] and not audit["science_adopted"]

@pytest.mark.parametrize("family",["TYPE_II","TYPE_III","TRUNCATED_SERSIC","MONOTONE_LOG_SPLINE"])
def test_radial_holdout_family_profiles_and_integrals(family):
    from lsbpipe.photometry.radial_models import (radial_holdout_family_spec,
        radial_holdout_family_intensity,radial_holdout_family_total)
    start=np.array([[.03,12.,.8],[.05,14.,.9]])
    spec=radial_holdout_family_spec(family,start)
    p=np.asarray(spec["starts"][0][0])
    r=np.linspace(0,500,10001);v=radial_holdout_family_intensity(r,p,spec)
    assert np.isfinite(v).all() and np.all(v>=0)
    np.testing.assert_allclose(v[0],p[0],rtol=1e-12,atol=0.)
    assert np.all(np.diff(v)<=1e-14)
    total=radial_holdout_family_total(p,spec,axis_ratio=.7,pixel_area_arcsec2=1.)
    # Independent fine-grid numerical integral; not the fitted quadrature.
    integrand=r*v
    approx=2*np.pi*.7*np.sum(.5*(integrand[1:]+integrand[:-1])*np.diff(r))
    np.testing.assert_allclose(total,approx,rtol=2e-5)
    if family=="MONOTONE_LOG_SPLINE":
        p[1:]=1.5
        h=spec["reference_scale_arcsec"]/1.5
        np.testing.assert_allclose(radial_holdout_family_intensity(r,p,spec),p[0]*np.exp(-r/h),rtol=1e-12,atol=1e-15)
        np.testing.assert_allclose(radial_holdout_family_total(p,spec,axis_ratio=.7,pixel_area_arcsec2=1.),
                                    2*np.pi*.7*p[0]*h*h,rtol=1e-9)


@pytest.mark.parametrize("family",["TYPE_II","TYPE_III","TRUNCATED_SERSIC","MONOTONE_LOG_SPLINE"])
def test_conditional_radial_family_synthetic(family):
    from scipy.sparse import eye
    from lsbpipe.photometry.radial_models import radial_holdout_family_spec,radial_holdout_family_total
    from lsbpipe.photometry.spatial_inference import native_radial_family_prediction,fit_conditional_radial_family
    bands=("g","r");start=np.array([[.03,12.,.8],[.05,14.,.9]])
    spec=radial_holdout_family_spec(family,start);truth=np.asarray(spec["starts"][0])
    if family=="MONOTONE_LOG_SPLINE":truth[:,1:]=1.67834699
    node=np.array([.3,-.5,.73,31.]);reference=np.array([0.,0.,.78,22.])
    y,x=np.mgrid[-40.:41.:4.,-40.:41.:4.]
    x=x.ravel();y=y.ravel()
    keep=(np.hypot(x,y)<39.)&(np.abs(np.hypot(x,y)-24.)>2.)
    e,n=x[keep],y[keep]
    def op(e,n,grid):
        size=len(e)
        return dict(status="DIAGNOSTIC_NOT_ADOPTED",science_adopted=False,covariance_calibrated=False,
                    grid_id=grid,counts=np.ones(size,int),matrix=eye(size,format="csr"),
                    east_arcsec=e,north_arcsec=n,model_pixel_indices=np.arange(size),shape=(1,size))
    target=op(e,n,"target");X=np.column_stack((np.ones(len(e)),e/100,n/100))
    theta=np.linspace(0,2*np.pi,64,endpoint=False)
    e2,n2=85*np.cos(theta),85*np.sin(theta)
    E=np.column_stack((np.ones(len(theta)),e2/100,n2/100))
    c=np.array([[.001,.002,-.003],[.003,.001,-.002]])
    external={};data=[]
    for j,b in enumerate(bands):
        data.append(native_radial_family_prediction(target,truth[j],node,spec,grid_id="target")+X@c[j])
        ext=op(e2,n2,"external-"+b)
        external[b]=dict(data=native_radial_family_prediction(ext,truth[j],node,spec,grid_id=ext["grid_id"])+E@c[j],
                      variance=np.full(len(theta),1e-8),design=E,geometry_operators=[ext],full_target_hull=True)
    data=np.column_stack(data)
    fit=fit_conditional_radial_family(data,np.full_like(data,1e-4),dict.fromkeys(bands,target),None,
                target["counts"],X,external,start,np.zeros(2),reference,1.,bands,"plane",
                grid_id="target",family=family)
    assert fit["status"]=="DIAGNOSTIC_NOT_ADOPTED",fit
    np.testing.assert_allclose(fit["target_residual_nMgy_pix"],0.,atol=1e-7)
    np.testing.assert_allclose(fit["geometry_node"],node,atol=1e-3)
    np.testing.assert_allclose(fit["galaxy_total_nMgy"],
        [radial_holdout_family_total(p,spec,axis_ratio=node[2],pixel_area_arcsec2=1.) for p in truth],rtol=1e-4)
    assert fit["objective"]<1e-5 and not fit["science_adopted"]

def test_stratum_area_weights_preserve_subdivision_loss():
    from lsbpipe.photometry.native_workflow import _stratum_area_weights
    n=np.array([4,8,20]);s=np.array([0,1,1])
    m=np.array([1,3,2,6,10,10]);v=np.array([0,0,1,1,1,1])
    w=_stratum_area_weights(n,s,m,v)
    np.testing.assert_allclose(w,[.25,.75,1./7,3./7,5./7,5./7])
    old=_stratum_area_weights(n,s,n,s)
    loss=np.array([5.,12.,3.])
    np.testing.assert_allclose(w@np.repeat(loss,2),old@loss,rtol=1e-12)
    with pytest.raises(ValueError,match="area changed"):
        _stratum_area_weights(n,s,m+1,v)


def test_reviewed_grouping_audit_synthetic():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene,run_reviewed_grouping_audit
    inp,args,truth=_fixed_joint_scene_fixture("POINT",joint=True,reference=(0.,0.,.78,22.))
    pieces=_multibrick_sky_fixture(inp)
    args.update(geometry_mode="SHARED_FREE",external_sky_pieces=pieces,
                expected_external_sky_sha256=tuple(p.review_sha256 for p in pieces))
    out=run_reviewed_fixed_scene(inp,**args)
    k=2*args["fine_tile_size"]
    audit=run_reviewed_grouping_audit(inp,out,expected_review_sha256=inp.review_sha256,
        expected_recipe_sha256=out["recipe_sha256"],fine_mask=args["fine_mask"],
        catalogue_mask=args["catalogue_mask"],coarse_sizes=[k],boundaries_arcsec=[10.,15.,20.])
    assert audit["status"]=="DIAGNOSTIC_NOT_ADOPTED"
    assert audit["all_target_pixels_training"] and not audit["independent_validation"]
    for row in audit["trials"]:
        assert row["n_pixels"]==inp.common_support.sum()
        np.testing.assert_allclose(row["parameters"],truth,rtol=1e-4,atol=1e-7)
        np.testing.assert_allclose(row["common_group_residual_nMgy_pix"],0.,atol=1e-7)
        np.testing.assert_allclose(sum(row["area_weights"]),len(out["grouping"]["counts"]),rtol=1e-12)
    assert {r["weight_policy"] for r in audit["trials"]}=={"UNIT_GROUP","STRATUM_AREA"}
    assert len(audit["trials"])== (6 if k==args["coarse_tile_size"] else 8)

def test_reviewed_sbf_native_input_receipt():
    from lsbpipe.photometry.native_workflow import run_reviewed_fixed_scene
    from lsbpipe.photometry.sbf_diagnostic import build_reviewed_sbf_inputs
    inp,args,_=_fixed_joint_scene_fixture("POINT",joint=True,reference=(0.,0.,.78,22.))
    pieces=_multibrick_sky_fixture(inp)
    args.update(geometry_mode="SHARED_FREE",external_sky_pieces=pieces,
                expected_external_sky_sha256=tuple(p.review_sha256 for p in pieces))
    out=run_reviewed_fixed_scene(inp,**args)
    kw=dict(expected_review_sha256=inp.review_sha256,expected_recipe_sha256=out["recipe_sha256"])
    s,a=build_reviewed_sbf_inputs(inp,out,pieces,args["catalogue_mask"],**kw)
    assert s["status"]=="INPUT_DIAGNOSTIC_NOT_ADOPTED"
    assert not s["distance_measured"] and not s["external_controls_independent"]
    np.testing.assert_array_equal(a["target_common_support"],inp.common_support)
    for j,b in enumerate(inp.band_order):
        p="target_"+b+"_";mask=inp.common_support
        res=a[p+"image_nMgy"]-a[p+"convolved_model_nMgy"]-a[p+"compact_model_nMgy"]-a[p+"sky_model_nMgy"]
        np.testing.assert_allclose(res[mask],0.,atol=1e-7)
        assert s["aperture_spectra"][b]["5_20_reviewed"]["pixels"]>0
        np.testing.assert_array_equal(a[p+"psf_kernel"],inp.psfs[j].kernel)
    for v in s["sky_pieces"]:
        p=v["prefix"];mask=a[p+"safe"];lab=a[p+"fit_group_labels"]
        assert not np.any((lab>=0)&~mask)
        np.testing.assert_allclose(a[p+"residual_nMgy"][mask],0.,atol=1e-7)
    with pytest.raises(ValueError,match="catalogue stratum"):
        build_reviewed_sbf_inputs(inp,out,pieces,~args["catalogue_mask"],**kw)
