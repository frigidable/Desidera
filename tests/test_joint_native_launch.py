import json
from types import SimpleNamespace

import numpy as np
import pytest

from lsbpipe.gui.joint_native_inputs import adapt_scene_band
from lsbpipe.gui.joint_launch import validate_launch_settings
from lsbpipe.photometry.contracts import NativeBandFrame
from lsbpipe.photometry.sky_masks import SkyMaskDraft, native_boolean_mask_sha256
from lsbpipe.scene import evaluate_mask, Operation


def scene_fixture():
    WCS=pytest.importorskip("astropy.wcs").WCS
    w=WCS(naxis=2)
    w.wcs.crpix=[11.,11.]
    w.wcs.crval=[96.,78.]
    w.wcs.cdelt=[-.262/3600,.262/3600]
    w.wcs.ctype=["RA---TAN","DEC--TAN"]
    shape=(21,21)
    im=np.ones(shape)*.01
    iv=np.ones(shape)*1e4
    nexp=np.ones(shape);nexp[0,0]=0
    bits=np.zeros(shape,dtype=np.uint32)
    f=NativeBandFrame(im,iv,nexp,bits,w,release="dr11",region="north",brick="0965p780",band="g")
    draft=SkyMaskDraft("fixture")
    key=("dr11","north","0965p780","g")
    hashes={k:"a"*64 for k in ("image","invvar","nexp","maskbits")}
    ds=dict(status="NATIVE_SCENE_CUTOUT_NOT_SCIENCE_ADOPTED",project_id="fixture",
        source_quartet_key=key,band="g",source="synthetic original fixture",
        loaded_target_icrs=(96.,78.),original_fits_sha256_local=hashes,
        original_fits_provenance_status="FULL_ORIGINAL_FITS_SHA256_VERIFIED_AT_SCENE_LOAD",
        image_unit_evidence="FITS_IMAGE_BUNIT_NANOMAGGIES_CONFIRMED",
        wcs=w,pixel_shape=shape,grid_fingerprint=f.native_grid_fingerprint,
        native_hard=~f.valid,data=dict(image=im,invvar=iv,nexp=nexp,maskbits=bits))
    auto=np.zeros(shape,dtype=bool);auto[4,5]=True
    manual=np.zeros(shape,dtype=bool)
    veto=np.zeros(shape,dtype=bool);veto[10,10]=True
    protected=np.zeros(shape,dtype=bool);protected[11,11]=True
    cm=dict(status="CATALOGUE_CONTAMINATION_MASK_NOT_ADOPTED",project_id="fixture",
        band="g",source_quartet_key=key,dataset_source=ds["source"],
        draft_digest=draft.digest,anchor_icrs=(96.,78.),catalog_sha256="b"*64,
        hard=~f.valid,auto_mask=auto,mask=auto.copy(),protected=protected,
        unresolved_target_overlap_sky_veto_mask=veto,
        effective_source_mask_sha256=native_boolean_mask_sha256(auto),
        manual_exclude_mask_sha256=native_boolean_mask_sha256(manual),
        unresolved_target_overlap_sky_veto_sha256=native_boolean_mask_sha256(veto))
    kernel=np.zeros((3,3));kernel[1,1]=1.
    psf=dict(project_id="fixture",dataset=key,review_band="g",
        status="EXPERIMENTAL_PSF_NOT_ADOPTED",restored_from_disk=True,source_hashes=hashes,
        recipe_sha256="c"*64,result=SimpleNamespace(kernel=kernel,lineage_id="d"*64,
            metrics={"catalog_selection_qa":{"catalog_source_sha256":"b"*64}}))
    kw=dict(project_id="fixture",source_triplet=key[:3],anchor_icrs=(96.,78.))
    return ds,draft,cm,psf,kw


def test_native_adapter_preserves_hard_and_sky_only_support():
    ds,draft,cm,psf,kw=scene_fixture()
    f,s,p,e=adapt_scene_band(ds,draft,cm,psf,**kw)
    v=evaluate_mask(s,f.image_nMgy,f.invvar_nMgy2,grid_id=f.native_grid_fingerprint,
                    operation=Operation.PHOTOMETRY,observation_valid=f.valid).valid
    assert not v[0,0] and not v[4,5]
    assert v[10,10] and v[11,11]
    assert e["n_sky_only_veto"]==1
    assert e["original_fits_sha256_local"]==ds["original_fits_sha256_local"]
    assert p.provenance["science_accepted"] is False
    assert not f.image_nMgy.flags.writeable
    with pytest.raises(ValueError,match="PSF-0"):
        adapt_scene_band(ds,draft,cm,dict(psf,source_hashes={}),**kw)
    with pytest.raises(ValueError,match="Stale"):
        adapt_scene_band(ds,draft,dict(cm,draft_digest="changed"),psf,**kw)
    with pytest.raises(ValueError,match="veto checksum"):
        adapt_scene_band(ds,draft,dict(cm,unresolved_target_overlap_sky_veto_sha256="changed"),psf,**kw)
    with pytest.raises(ValueError,match="grid fingerprint"):
        adapt_scene_band(dict(ds,grid_fingerprint="wrong"),draft,cm,psf,**kw)


def settings_fixture():
    # Explicit synthetic settings only, not general science defaults.
    h=dict(star_icrs=[96.,78.],core_arcsec=4,cutoff_arcsec=20,power=0,
           pivot_arcsec=8,galaxy_guard_arcsec=17,far_star_guard_arcsec=25,
           rays=[],block_size=3,minimum_block_fraction=.8,holdout_pa_deg=0,
           holdout_width_deg=90,buffer_deg=10,sky_degree=1)
    node=dict(east_arcsec=0,north_arcsec=0,q=.9,pa_deg=10)
    return dict(schema="desidera.joint-launch/1",bands=["g","r"],halo={"g":h,"r":dict(h)},
        geometry=dict(inner=node,outer=dict(node),transition_start=2,transition_end=10),
        annular=dict(ring_edges=list(range(0,14,2)),radial_nodes=list(range(121)),
                     n_sectors=4,ring_min=.7,cumulative_min=.7,sector_min=.5),
        covariance=dict(length_arcsec=5,mix=.5,minimum_control_tiles=8,clip_sigma=3),
        fit=dict(train_rings=[True]*5+[False],test_rings=[False]*5+[True],
                 initial=[[.06,3.5,.6],[.08,3.3,.65]],lower=[[.005,1,.3]]*2,
                 upper=[[.3,8,1.5]]*2),asymptotic=None)


def test_launch_settings_are_explicit_and_do_not_override_inputs():
    cfg=settings_fixture()
    parsed=validate_launch_settings(cfg)
    np.testing.assert_allclose(np.exp(parsed["fit"]["initial"]),np.ravel(cfg["fit"]["initial"]))
    assert parsed["geometry"].inner.q==.9
    with pytest.raises(ValueError):
        validate_launch_settings(dict(cfg,annular=dict(cfg["annular"],common_valid=True)))
    with pytest.raises(ValueError):
        validate_launch_settings(dict(cfg,fit=dict(cfg["fit"],test_rings=[True]*6)))
    with pytest.raises(ValueError):
        validate_launch_settings(dict(cfg,halo={"g":cfg["halo"]["g"]}))


def test_launch_empty_gui_has_no_run_or_export(tmp_path,monkeypatch):
    pytest.importorskip("PySide6")
    monkeypatch.setenv("QT_QPA_PLATFORM","offscreen")
    from PySide6.QtWidgets import QApplication
    from lsbpipe.gui.joint_launch_dialog import JointLaunchDialog
    app=QApplication.instance() or QApplication([])
    dialog=JointLaunchDialog(project_root=tmp_path,snapshot=("unused",),sga_prior=None,
                             current_snapshot=lambda:None)
    try:
        assert dialog.open_btn.isEnabled()
        assert not dialog.run_btn.isEnabled()
        assert not dialog.export_btn.isEnabled()
        assert not dialog.masks.isEnabled()
        dialog.show()
        dialog.resize(640,600)
        app.processEvents()
        assert dialog.open_btn.isVisible()
        assert dialog.status.isVisible()
    finally:
        dialog.reject()
        dialog.deleteLater()
        app.processEvents()


def test_settings_preflight_and_portable_roundtrip(tmp_path):
    from lsbpipe.gui.joint_launch import read_launch_settings, save_launch_settings
    cfg=settings_fixture()
    cfg["annular"]["radial_nodes"]=np.linspace(0,120,6001).tolist()
    p=tmp_path/"settings.json"
    save_launch_settings(p,cfg)
    assert read_launch_settings(p)["authored"]==cfg
    with pytest.raises(FileExistsError):
        save_launch_settings(p,cfg)
    assert read_launch_settings(p)["authored"]==cfg
    for invalid in (
        dict(cfg,covariance=dict(cfg["covariance"],mix=1.1)),
        dict(cfg,halo=dict(cfg["halo"],r=dict(cfg["halo"]["r"],block_size=4))),
        dict(cfg,annular=dict(cfg["annular"],ring_min=0)),
        dict(cfg,asymptotic={"aperture_count":7}),
    ):
        with pytest.raises(ValueError):
            save_launch_settings(tmp_path/"invalid.json",invalid)
    assert not (tmp_path/"invalid.json").exists()


def test_structured_editor_preserves_long_grid_and_band_order(tmp_path,monkeypatch):
    pytest.importorskip("PySide6")
    monkeypatch.setenv("QT_QPA_PLATFORM","offscreen")
    from PySide6.QtWidgets import QApplication
    from lsbpipe.gui.joint_settings_dialog import JointSettingsDialog
    app=QApplication.instance() or QApplication([])
    cfg=settings_fixture()
    cfg["bands"]=["r","g"]
    for k in ("initial","lower","upper"):
        cfg["fit"][k]=cfg["fit"][k][::-1]
    cfg["halo"]["r"]["rays"]=[{"pa_deg":12.5,"knots":[[5.,1.],[15.,.5]]}]
    cfg["annular"]["radial_nodes"]=np.linspace(0,120,6001).tolist()
    cfg["asymptotic"]={"aperture_count":6,"plateau_inner_count":5,
                       "fractional_tolerance":.02,"normal_multiplier":1.96}
    dialog=JointSettingsDialog(project_root=tmp_path,current_band="r",region="north")
    try:
        assert dialog.accepted_config is None
        assert "i" not in dialog._allowed
        dialog._use()
        assert dialog.accepted_config is None
        assert "Invalid settings" in dialog.status.text()
        dialog.set_config(cfg)
        assert dialog.config()==cfg
        nodes=dialog._fields[("annular","radial_nodes")][0]
        assert len(nodes.toPlainText())>32767
        nodes.setPlainText("120:6001")
        assert dialog.config()["annular"]["radial_nodes"]==cfg["annular"]["radial_nodes"]
        dialog.roles.setText("T T T T T T")
        dialog._use()
        assert dialog.accepted_config is None
        dialog.set_config(cfg)
        dialog.resize(640,600)
        dialog.show()
        app.processEvents()
        assert dialog.prepare_btn.isVisible()
        assert dialog.save_btn.isVisible()
        dialog._use()
        assert dialog.accepted_config==cfg
        assert not list(tmp_path.iterdir())  # Use does not save or launch anything.
    finally:
        dialog.reject()
        dialog.deleteLater()
        app.processEvents()


def test_comparison_ui_requires_mask_review_and_invalidates_previous_fit(tmp_path,monkeypatch):
    pytest.importorskip("PySide6")
    monkeypatch.setenv("QT_QPA_PLATFORM","offscreen")
    from PySide6.QtWidgets import QApplication
    from lsbpipe.gui.joint_launch_dialog import JointLaunchDialog
    from lsbpipe.gui.joint_launch import geometry_candidate_usable
    app=QApplication.instance() or QApplication([])
    dialog=JointLaunchDialog(project_root=tmp_path,snapshot=("synthetic-ui-only",),
                             sga_prior=None,current_snapshot=lambda:None)
    try:
        assert not dialog.compare_btn.isEnabled()
        assert not dialog.run_btn.isEnabled()
        dialog._session={}
        dialog._actions()
        assert not dialog.compare_btn.isEnabled()
        dialog.masks.setChecked(True)
        assert dialog.compare_btn.isEnabled()
        # Explicitly synthetic presentation fixture; no scientific computation.
        node=dict(east_arcsec=0.,north_arcsec=0.,q=.6,pa_deg=30.)
        geo=dict(inner=node,outer=dict(node),transition_start=4.,transition_end=16.)
        def candidate(rank,success=True,boundary=False):
            return dict(success=success,boundary=boundary,jacobian_rank_with_penalty=rank,
                        training_weighted_score=12.,holdout_weighted_score=5.,
                        regularization_penalty=0.,holdout_mae_by_band=np.array([.001,.002]),
                        geometry=geo)
        candidates={"fixed":candidate(6),"constant":candidate(10,boundary=True),
                    "variable":candidate(13)}
        result=dict(band_order=("g","r"),train=np.array([True,False]),
                    holdout=np.array([False,True]),candidates=candidates)
        assert geometry_candidate_usable(candidates["fixed"],"fixed",2)
        assert not geometry_candidate_usable(candidates["constant"],"constant",2)
        assert not geometry_candidate_usable(candidates["variable"],"variable",2)
        dialog._show_comparison(result)
        assert dialog.geometry_choice.count()==2
        assert dialog.geometry_choice.currentData() is None
        assert "CONSTANT — blocked" in dialog.comparison.toPlainText()
        assert not dialog.geometry.isChecked()
        dialog.geometry.setChecked(True)
        dialog._result={"synthetic":True}
        dialog._actions()
        assert dialog.export_btn.isEnabled()
        dialog.geometry_choice.setCurrentIndex(1)
        assert dialog.geometry_choice.currentData()=="fixed"
        assert not dialog.geometry.isChecked()
        assert dialog._result is None
        assert not dialog.export_btn.isEnabled()
        assert not dialog.run_btn.isEnabled()
        dialog.geometry.setChecked(True)
        assert dialog.run_btn.isEnabled()
        dialog.tabs.setCurrentIndex(2)
        dialog.resize(640,600)
        dialog.show()
        app.processEvents()
        assert dialog.compare_btn.isVisible()
        assert dialog.geometry_choice.isVisible()
    finally:
        dialog.reject()
        dialog.deleteLater()
        app.processEvents()
