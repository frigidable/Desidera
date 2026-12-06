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
