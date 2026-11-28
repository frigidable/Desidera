"""Explicit staged joint diagnostic launch from the current project Scene."""
from __future__ import annotations

from concurrent.futures import ThreadPoolExecutor
import json
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt,QTimer
from PySide6.QtGui import QImage,QPixmap
from PySide6.QtWidgets import (
    QDialog,QLabel,QPushButton,QCheckBox,QPlainTextEdit,QVBoxLayout,QHBoxLayout,
    QFileDialog,QComboBox,QTabWidget,QScrollArea,QWidget,QSizePolicy,
)

from .joint_launch import (prepare_joint_launch, run_joint_launch, export_joint_launch,
                           compare_launch_geometry, geometry_candidate_usable)
from .joint_settings_dialog import JointSettingsDialog, GeometryComparisonSettingsDialog
from lsbpipe.photometry.native_annular_diagnostic import common_native_validity


def _mask_rgb(frame,scene):
    """Display-only native pixels and proposed exclusions, no photometric fill."""
    im=frame.image_nMgy
    valid=frame.valid
    good=im[valid]
    lo,hi=np.percentile(good,[5,99]) if len(good) else (0,1)
    gray=np.zeros(im.shape,dtype=np.uint8)
    gray[valid]=(255*np.clip((im[valid]-lo)/max(hi-lo,1e-15),0,1)).astype(np.uint8)
    rgb=np.repeat(gray[:,:,None],3,axis=2)
    rgb[~valid]=(195,65,80)
    for layer in scene.layers:
        if layer.kind.value=="target_protect":
            continue
        color=(205,145,55) if layer.name.startswith("diagnostic_star") else (128,85,180)
        rgb[layer.data&valid]=color
    return np.ascontiguousarray(rgb)


class JointLaunchDialog(QDialog):
    """Prepare, explicitly review, run, then separately export a new archive."""
    def __init__(self, *, project_root, snapshot, sga_prior, current_snapshot, parent=None):
        super().__init__(parent)
        self.setObjectName("joint_launch_dialog")
        self.setWindowTitle("Joint photometry · experimental run")
        self.resize(900,720)
        self._root=Path(project_root)
        self._snapshot=snapshot
        self._project_binding=None
        self._sga=sga_prior
        self._current_snapshot=current_snapshot
        self._session=None
        self._result=None
        self._future=None
        self._task=None
        self._last_settings=None
        self._comparison_settings=None
        self._prepared_summary=""
        self._executor=ThreadPoolExecutor(max_workers=1,thread_name_prefix="joint-native-run")
        self._timer=QTimer(self)
        self._timer.setInterval(100)
        self._timer.timeout.connect(self._poll)
        root=QVBoxLayout(self)
        heading=QLabel("Joint native annular photometry")
        heading.setStyleSheet("font-size: 19px; font-weight: 600;")
        root.addWidget(heading)
        note=QLabel("DIAGNOSTIC_NOT_ADOPTED · Local original FITS and saved PSF-0 only. "
                    "Configure the research settings, review proposed masks and geometry, then run.")
        note.setWordWrap(True)
        root.addWidget(note)
        self.open_btn=QPushButton("Configure and prepare…")
        self.open_btn.setObjectName("joint_launch_prepare")
        self.open_btn.clicked.connect(self._choose_settings)
        root.addWidget(self.open_btn,0,Qt.AlignLeft)
        self.status=QLabel("No prepared joint inputs.")
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        root.addWidget(self.status)
        tabs=QTabWidget()
        tabs.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Expanding)
        self.summary=QPlainTextEdit()
        self.summary.setReadOnly(True)
        self.summary.setAccessibleName("Prepared hypotheses, input provenance and fit report")
        tabs.addTab(self.summary,"Settings and QA")
        page=QWidget()
        lay=QVBoxLayout(page)
        legend=QLabel("Native pixel mask preview: red = hard invalid; purple = existing exclusions; "
                      "amber = proposed stellar core/rays. Sky-only vetoes remain out of photometric masks.")
        legend.setWordWrap(True)
        lay.addWidget(legend)
        self.band=QComboBox()
        self.band.setAccessibleName("Review proposed masks by band")
        self.band.currentIndexChanged.connect(self._show_mask)
        lay.addWidget(self.band)
        scroll=QScrollArea()
        scroll.setWidgetResizable(False)
        self.image=QLabel("No proposed masks.")
        self.image.setAlignment(Qt.AlignCenter)
        scroll.setWidget(self.image)
        lay.addWidget(scroll,1)
        tabs.addTab(page,"Proposed masks")
        self.tabs=tabs
        compare_page=QWidget()
        compare_layout=QVBoxLayout(compare_page)
        compare_note=QLabel("Compare candidates on identical native blocks. "
            "Held-out scores are conditional, not calibrated chi-square. "
            "The final ring holdout is not independent of geometry selection.")
        compare_note.setWordWrap(True)
        compare_layout.addWidget(compare_note)
        self.compare_btn=QPushButton("Configure and compare geometry…")
        self.compare_btn.setObjectName("joint_compare_geometry")
        self.compare_btn.clicked.connect(self._compare)
        compare_layout.addWidget(self.compare_btn,0,Qt.AlignLeft)
        self.comparison=QPlainTextEdit()
        self.comparison.setReadOnly(True)
        self.comparison.setAccessibleName("Geometry comparison scores and candidate parameters")
        self.comparison.setPlainText("No geometry comparison performed.")
        compare_layout.addWidget(self.comparison,1)
        self.geometry_choice=QComboBox()
        self.geometry_choice.setAccessibleName("Explicit geometry hypothesis for subsequent GLS")
        self.geometry_choice.addItem("Supplied geometry (not optimized)",None)
        self.geometry_choice.currentIndexChanged.connect(self._geometry_changed)
        compare_layout.addWidget(self.geometry_choice)
        tabs.addTab(compare_page,"Geometry comparison")
        root.addWidget(tabs,1)
        self.masks=QCheckBox("Confirm proposed masks for all selected bands")
        self.geometry=QCheckBox("Confirm explicit nested geometry and fit settings")
        for w in (self.masks,self.geometry):
            w.toggled.connect(self._actions)
            root.addWidget(w)
        self.run_btn=QPushButton("Run reviewed joint GLS")
        self.run_btn.setObjectName("joint_launch_run")
        self.run_btn.clicked.connect(self._run)
        self.publication=QCheckBox("Include six PNG/SVG figure pairs")
        self.publication.setChecked(True)
        self.export_btn=QPushButton("Export diagnostic ZIP…")
        self.export_btn.setObjectName("joint_launch_export")
        self.export_btn.clicked.connect(self._export)
        root.addWidget(self.run_btn,0,Qt.AlignLeft)
        root.addWidget(self.publication)
        footer=QHBoxLayout()
        footer.addWidget(self.export_btn)
        footer.addStretch(1)
        close=QPushButton("Close")
        close.clicked.connect(self.reject)
        footer.addWidget(close)
        root.addLayout(footer)
        self._actions()

    def _matches(self):
        from lsbpipe.surveys.object_projects import read_object_project
        snap=self._current_snapshot()
        if snap is None or snap[0]!=self._snapshot[0]:
            return False
        ds=self._snapshot[1]
        try:
            p=read_object_project(self._root)
        except (OSError,ValueError,KeyError,TypeError):
            return False
        binding=(p.project_id,p.data_root,tuple(p.selected_dataset[:3]) if p.selected_dataset else None,
                 p.field,p.target_radius_arcsec)
        if self._project_binding is None:
            self._project_binding=binding
        if binding!=self._project_binding:
            return False
        return bool(p.project_id==ds["project_id"] and p.selected_dataset
                    and tuple(p.selected_dataset[:3])==tuple(ds["source_quartet_key"][:3])
                    and p.field is not None
                    and (p.field.ra_deg,p.field.dec_deg)==tuple(ds["loaded_target_icrs"])
                    and p.target_radius_arcsec==self._snapshot[3]["target_protection_radius_arcsec"])

    def _actions(self,*_):
        busy=self._future is not None
        self.open_btn.setEnabled(not busy)
        ready=not busy and self._session is not None
        self.compare_btn.setEnabled(ready and self.masks.isChecked())
        self.geometry_choice.setEnabled(ready)
        self.masks.setEnabled(ready)
        self.geometry.setEnabled(ready)
        self.band.setEnabled(ready)
        self.run_btn.setEnabled(ready and self.masks.isChecked() and self.geometry.isChecked())
        self.export_btn.setEnabled(ready and self._result is not None
                                   and self.masks.isChecked() and self.geometry.isChecked())
        self.publication.setEnabled(ready and self._result is not None)

    def _submit(self,task,fn,*args,**kwargs):
        if self._future is not None:
            return
        if not self._matches():
            self.status.setText("Scene or project changed. Close and prepare a fresh session.")
            self._session=None
            self._result=None
            self._prepared_summary=""
            self.summary.clear()
            self._reset_comparison()
            self.image.clear()
            self.image.setText("Scene changed. No current proposed masks.")
            self._actions()
            return
        self._task=task
        self.status.setText(task+" in progress…")
        self._future=self._executor.submit(fn,*args,**kwargs)
        self._actions()
        self._timer.start()

    def _choose_settings(self):
        if not self._matches():
            self.status.setText("Current prepared Scene is required. Close and reopen after refreshing Scene.")
            self._session=None
            self._result=None
            self._prepared_summary=""
            self.summary.clear()
            self._reset_comparison()
            self.image.clear()
            self.image.setText("Scene changed. No current proposed masks.")
            self._actions()
            return
        _,ds,draft,cm=self._snapshot
        dialog=JointSettingsDialog(project_root=self._root,current_band=ds["band"],
            region=ds["source_quartet_key"][1],initial=self._last_settings,parent=self)
        try:
            if dialog.exec()!=QDialog.Accepted or dialog.accepted_config is None:
                return
            config=dialog.accepted_config
        finally:
            dialog.deleteLater()
        self._last_settings=config
        self._comparison_settings=None
        self._prepared_summary=""
        self._session=None;self._result=None
        self._reset_comparison()
        self.masks.setChecked(False);self.geometry.setChecked(False)
        self.band.clear();self.image.clear()
        self.image.setText("No proposed masks.")
        self.summary.clear()
        _,ds,draft,cm=self._snapshot
        self._submit("Prepare",prepare_joint_launch,self._root,ds,draft,cm,config,sga_prior=self._sga)

    def _show_mask(self,*_):
        if self._session is None or self.band.currentIndex()<0:
            return
        i=self.band.currentIndex()
        p=self._session["prepared"]
        rgb=_mask_rgb(p.frames[i],p.proposed_scenes[i])
        h,w,_=rgb.shape
        image=QImage(rgb.data,w,h,rgb.strides[0],QImage.Format_RGB888).copy()
        self.image.setPixmap(QPixmap.fromImage(image))
        self.image.resize(w,h)

    def _reset_comparison(self):
        self.geometry_choice.blockSignals(True)
        self.geometry_choice.clear()
        self.geometry_choice.addItem("Supplied geometry (not optimized)",None)
        self.geometry_choice.blockSignals(False)
        self.comparison.setPlainText("No geometry comparison performed.")
        self.geometry.setChecked(False)

    def _geometry_changed(self,*_):
        self._result=None
        self.summary.setPlainText(self._prepared_summary)
        self.geometry.setChecked(False)
        self.status.setText("Geometry changed. Review and confirm again before GLS.")
        self._actions()

    def _compare(self):
        if self._session is None or not self.masks.isChecked() or self._future is not None:
            return
        dialog=GeometryComparisonSettingsDialog(self._session,
            initial=self._comparison_settings,parent=self)
        try:
            if dialog.exec()!=QDialog.Accepted or dialog.accepted_config is None:
                return
            cfg=dialog.accepted_config
        finally:
            dialog.deleteLater()
        self._comparison_settings=cfg
        self._session.pop("geometry_comparison",None)
        self._result=None
        self.summary.setPlainText(self._prepared_summary)
        self._reset_comparison()
        self.comparison.setPlainText("Evaluating fixed, constant and variable candidates…")
        self._submit("Geometry",compare_launch_geometry,self._session,cfg,masks_confirmed=True)

    def _show_comparison(self,value):
        self._session["geometry_comparison"]=value
        lines=["DIAGNOSTIC_NOT_ADOPTED",
            "Fixed reference: supplied inner ellipse.",
            f"Eligible training blocks: {int(value['train'].sum())}",
            f"Eligible held-out blocks: {int(value['holdout'].sum())}",
            "Scores: weighted squared residuals, not calibrated chi-square.",
            "No automatic winner; rank includes regularization.",
            ""]
        for mode,row in value["candidates"].items():
            usable=geometry_candidate_usable(row,mode,len(value["band_order"]))
            lines.extend([f"{mode.upper()} — {'reviewable' if usable else 'blocked'}",
                f"Training score: {row['training_weighted_score']:.7g}",
                f"Held-out score: {row['holdout_weighted_score']:.7g}",
                f"Regularization: {row['regularization_penalty']:.7g}",
                f"Converged: {row['success']} | Boundary: {row['boundary']} | "
                f"Penalized Jacobian rank: {row['jacobian_rank_with_penalty']}",
                f"Held-out MAE by band [nMgy/pixel]: {row['holdout_mae_by_band']}",
                json.dumps(row["geometry"],indent=2), ""])
            if usable:
                self.geometry_choice.addItem(mode.capitalize()+" candidate",mode)
        self.comparison.setPlainText("\n".join(lines))
        self.geometry.setChecked(False)
        self.status.setText("Comparison complete. Select a geometry explicitly, then confirm before GLS.")

    def _run(self):
        if self._session is None or not(self.masks.isChecked() and self.geometry.isChecked()):
            return
        self._result=None
        self.summary.setPlainText(self._prepared_summary)
        self._submit("GLS",run_joint_launch,self._session,masks_confirmed=True,
                     geometry_confirmed=True,geometry_mode=self.geometry_choice.currentData())

    def _export(self):
        if self._result is None or not(self.masks.isChecked() and self.geometry.isChecked()):
            return
        path,_=QFileDialog.getSaveFileName(self,"Export new diagnostic archive",
                                          str(self._root/"joint-diagnostic.zip"),"ZIP (*.zip)")
        if path:
            self._submit("Export",export_joint_launch,path,self._session,self._result,
                         publication=self.publication.isChecked())

    def _poll(self):
        if self._future is None or not self._future.done():
            return
        self._timer.stop()
        future,task=self._future,self._task
        self._future=None
        try:
            value=future.result()
            if not self._matches():
                self._session=None;self._result=None
                self._prepared_summary=""
                self.summary.clear()
                self._reset_comparison()
                self.image.clear()
                self.image.setText("Scene changed. No current proposed masks.")
                raise ValueError("Scene or project changed; result not attached to current workspace")
            if task=="Prepare":
                self._session=value
                p=value["prepared"]
                common=common_native_validity(p.frames,p.proposed_scenes)
                report={"status":"DIAGNOSTIC_NOT_ADOPTED",
                        "common_valid_pixels":int(common.sum()),
                        "input_evidence":value["inputs"].evidence,
                        "settings":value["config"]["authored"],
                        "halo_qa":[{"band":f.band,"amplitude":h["amplitude"],
                                   "sky_coefficients":h["sky_coefficients"].tolist(),
                                   "holdout_rmse":h["holdout_rmse"]}
                                   for f,h in zip(p.frames,p.halo_fits)]}
                self._prepared_summary=json.dumps(report,indent=2,allow_nan=False)
                self.summary.setPlainText(self._prepared_summary)
                self.band.clear()
                for f in p.frames:
                    self.band.addItem(f.band.upper())
                self.status.setText("Prepared candidates. Inspect every band and confirm the hypotheses before GLS.")
            elif task=="Geometry":
                self._show_comparison(value)
            elif task=="GLS":
                self._result=value
                f=value["fit"]
                self.summary.appendPlainText(
                    f"\nSelected geometry: {f['native_launch_evidence']['selected_geometry']}\n"
                    f"Conditional fit χ²: {f['chi2']:.7g} / {f['dof']} dof\n"
                    f"Model extrapolations: {f['model_extrapolations']}\n"
                    "Not science-adopted. Export is a separate action.")
                self.status.setText("Diagnostic complete · conditional covariance, not calibrated.")
            else:
                self.status.setText("New diagnostic ZIP written. Scientific results remain unadopted.")
        except Exception as exc:
            if task=="Prepare":
                self._session=None
            if task=="GLS":
                self._result=None
            if task=="Geometry":
                self._reset_comparison()
                self.comparison.setPlainText("Comparison failed. Reconfigure or explicitly review the supplied geometry.")
            self.status.setText(f"{task} failed: {type(exc).__name__}: {exc}")
        self._actions()

    def done(self,result):
        # A running numerical worker cannot be forcibly terminated. Do
        # not close while an explicit export could still write its file.
        if self._future is not None and self._task=="Export":
            self.status.setText("Export is running; close after its result is available.")
            return
        self._timer.stop()
        if self._future is not None:
            self._future.cancel()
            self._future=None
        self._executor.shutdown(wait=False,cancel_futures=True)
        super().done(result)
