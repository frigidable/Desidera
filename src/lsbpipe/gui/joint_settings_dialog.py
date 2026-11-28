"""Research settings editor for the joint workflow; no numerical science defaults."""
from __future__ import annotations

import math
from pathlib import Path

import numpy as np
from PySide6.QtCore import Qt
from PySide6.QtWidgets import (
    QDialog, QFormLayout, QHBoxLayout, QLabel, QLineEdit, QPlainTextEdit,
    QPushButton, QScrollArea, QTabWidget, QVBoxLayout, QWidget, QFileDialog,
    QSizePolicy,
)

from .joint_launch import read_launch_settings, validate_launch_settings, save_launch_settings


HALO_FIELDS = (
    ("star_icrs", "Star ICRS: RA Dec [deg]", "pair"),
    ("core_arcsec", "Excluded stellar core [arcsec]", "float"),
    ("cutoff_arcsec", "Halo cutoff [arcsec]", "float"),
    ("pivot_arcsec", "Halo pivot [arcsec]", "float"),
    ("power", "Halo power index", "float"),
    ("galaxy_guard_arcsec", "Galaxy guard [arcsec]", "float"),
    ("far_star_guard_arcsec", "Far stellar guard [arcsec]", "float"),
    ("block_size", "Native block side [pixels]", "int"),
    ("minimum_block_fraction", "Minimum usable block fraction", "float"),
    ("holdout_pa_deg", "Held-out sector PA [deg]", "float"),
    ("holdout_width_deg", "Held-out sector full width [deg]", "float"),
    ("buffer_deg", "Sector buffer [deg]", "float"),
    ("sky_degree", "Sky degree (0 or 1)", "int"),
    ("rays", "Rays: PA ; distance width ; … (one per line; blank = none)", "rays"),
)
NODE_FIELDS = (
    ("east_arcsec", "East offset [arcsec]", "float"),
    ("north_arcsec", "North offset [arcsec]", "float"),
    ("q", "Axis ratio q", "float"),
    ("pa_deg", "Position angle [deg]", "float"),
)
ANN_FIELDS = (
    ("ring_edges", "Ring edges [arcsec]", "grid"),
    ("radial_nodes", "Model radial nodes [arcsec]", "grid"),
    ("n_sectors", "Number of angular sectors", "int"),
    ("ring_min", "Minimum ring coverage", "float"),
    ("cumulative_min", "Minimum cumulative coverage", "float"),
    ("sector_min", "Minimum sector coverage", "float"),
)
COV_FIELDS = (
    ("length_arcsec", "Correlation length [arcsec]", "float"),
    ("mix", "Correlated mixing fraction", "float"),
    ("minimum_control_tiles", "Minimum matched far-control tiles", "int"),
    ("clip_sigma", "Control clipping [sigma]", "float"),
)
PROFILE_FIELDS = (
    ("initial", "Initial: central nMgy/pixel, scale arcsec, n", "triple"),
    ("lower", "Lower bounds: same order", "triple"),
    ("upper", "Upper bounds: same order", "triple"),
)


def _tokens(value):
    return value.replace(",", " ").split()


def _float(value):
    x=float(value)
    if not math.isfinite(x):
        raise ValueError("Finite number required")
    return x


def _parse(value,kind):
    value=value.strip()
    if kind=="rays":
        out=[]
        for line in value.splitlines():
            parts=line.split(";")
            pa=_float(parts[0])
            knots=[_parse(p,"pair") for p in parts[1:]]
            if len(knots)<2:
                raise ValueError("Every ray requires at least two distance/full-width knots")
            out.append({"pa_deg":pa,"knots":knots})
        return out
    if not value:
        raise ValueError("Required field is empty")
    if kind=="float":
        return _float(value)
    if kind=="int":
        return int(value)
    if kind=="grid" and ":" in value:
        # Explicit maximum and number of nodes, including both endpoints.
        maximum,count=value.split(":")
        maximum=_float(maximum)
        count=int(count)
        if not 2<=count<=20001 or maximum<=0:
            raise ValueError("Grid syntax max:count requires positive max and 2–20001 nodes")
        return np.linspace(0.,maximum,count).tolist()
    values=[_float(v) for v in _tokens(value)]
    if kind in ("pair","triple") and len(values)!=(2 if kind=="pair" else 3):
        raise ValueError("Wrong number of entries")
    return values


def _format(value,kind):
    if kind=="rays":
        return "\n".join(" ; ".join([str(r["pa_deg"])]
                        +[" ".join(map(str,k)) for k in r["knots"]]) for r in value)
    if kind in ("grid","pair","triple"):
        return " ".join(map(str,value))
    return str(value)


class JointSettingsDialog(QDialog):
    """Edit/import/save portable settings, then explicitly accept for preparation."""

    def __init__(self, *, project_root, current_band, region, initial=None, parent=None):
        super().__init__(parent)
        self.setObjectName("joint_settings_dialog")
        self.setWindowTitle("Joint photometry · research settings")
        self.resize(900,690)
        self._root=Path(project_root)
        self._current_band=current_band
        self._allowed=tuple(b for b in ("g","r","i","z") if not (region=="north" and b=="i"))
        self.accepted_config=None
        self._fields={}
        root=QVBoxLayout(self)
        note=QLabel("Explicit research hypotheses, not calibrated defaults. "
                    f"Current Scene band: {current_band or 'none'}. "
                    "Include it in the ordered band list. Empty numerical fields must be completed.")
        note.setWordWrap(True)
        root.addWidget(note)
        row=QHBoxLayout()
        row.addWidget(QLabel("Band order"))
        self.bands=QLineEdit()
        self.bands.setPlaceholderText("e.g. g r (ordered)")
        self.bands.setAccessibleName("Ordered native bands")
        self.bands.textChanged.connect(self._update_band_tabs)
        row.addWidget(self.bands,1)
        root.addLayout(row)
        self.tabs=QTabWidget()
        self.tabs.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Expanding)
        root.addWidget(self.tabs,1)
        halo_page=QWidget()
        halo_layout=QVBoxLayout(halo_page)
        self.halo_tabs=QTabWidget()
        self.halo_tabs.setSizePolicy(QSizePolicy.Ignored,QSizePolicy.Expanding)
        halo_layout.addWidget(self.halo_tabs)
        for b in self._allowed:
            form=self._page(self.halo_tabs,b.upper())
            self._section(form,("halo",b),HALO_FIELDS)
        self.tabs.addTab(halo_page,"Star / sky")
        form=self._page(self.tabs,"Geometry")
        for endpoint in ("inner","outer"):
            self._section(form,("geometry",endpoint),NODE_FIELDS,heading=endpoint.capitalize()+" ellipse")
        self._section(form,("geometry",),(
            ("transition_start","Transition start [arcsec]","float"),
            ("transition_end","Transition end [arcsec]","float")))
        form=self._page(self.tabs,"Annuli / covariance")
        help_text=QLabel("Grids: enter explicit space-separated radii, or max:count "
                         "for a uniform grid from zero (count includes both endpoints). "
                         "All coverage fractions are between 0 and 1.")
        help_text.setWordWrap(True)
        form.addRow(help_text)
        self._section(form,("annular",),ANN_FIELDS)
        self._section(form,("covariance",),COV_FIELDS,heading="Conditional block covariance")
        form=self._page(self.tabs,"Fit / asymptote")
        self.roles=QLineEdit()
        self.roles.setPlaceholderText("T T T T H X …")
        self.roles.setAccessibleName("Ring roles T train, H holdout, X unused")
        form.addRow("Ring roles (T train, H holdout, X unused)",self.roles)
        self.profile_tabs=QTabWidget()
        for b in self._allowed:
            p=self._page(self.profile_tabs,b.upper())
            self._section(p,("fit",b),PROFILE_FIELDS)
        self.profile_tabs.setMinimumHeight(245)
        form.addRow(self.profile_tabs)
        self.asym_count=QLineEdit()
        self.asym_count.setPlaceholderText("Blank = no asymptotic calculation")
        form.addRow("Asymptotic aperture ring count",self.asym_count)
        self._section(form,("asymptotic",),(
            ("plateau_inner_count","Plateau inner ring count (optional)","int"),
            ("fractional_tolerance","Plateau fractional tolerance (optional)","float"),
            ("normal_multiplier","Plateau normal multiplier (optional)","float")))
        self.status=QLabel("Enter settings or import a previously saved configuration.")
        self.status.setWordWrap(True)
        self.status.setTextFormat(Qt.PlainText)
        root.addWidget(self.status)
        row=QHBoxLayout()
        self.import_btn=QPushButton("Import JSON…")
        self.import_btn.clicked.connect(self._import)
        row.addWidget(self.import_btn)
        self.save_btn=QPushButton("Save settings…")
        self.save_btn.clicked.connect(self._save)
        row.addWidget(self.save_btn)
        self.validate_btn=QPushButton("Validate")
        self.validate_btn.clicked.connect(self._validate)
        row.addWidget(self.validate_btn)
        row.addStretch(1)
        self.prepare_btn=QPushButton("Use settings")
        self.prepare_btn.setObjectName("joint_settings_use")
        self.prepare_btn.clicked.connect(self._use)
        row.addWidget(self.prepare_btn)
        close=QPushButton("Cancel")
        close.clicked.connect(self.reject)
        row.addWidget(close)
        root.addLayout(row)
        for widget,kind in self._fields.values():
            widget.textChanged.connect(self._dirty)
        self.roles.textChanged.connect(self._dirty)
        self.asym_count.textChanged.connect(self._dirty)
        self._update_band_tabs()
        if initial is not None:
            self.set_config(initial)

    def _page(self,tabs,title):
        scroll=QScrollArea()
        scroll.setWidgetResizable(True)
        page=QWidget()
        form=QFormLayout(page)
        form.setRowWrapPolicy(QFormLayout.WrapLongRows)
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        scroll.setWidget(page)
        tabs.addTab(scroll,title)
        return form

    def _section(self,form,path,fields,heading=None):
        if heading:
            label=QLabel(heading)
            label.setStyleSheet("font-weight: 600;")
            form.addRow(label)
        for key,label,kind in fields:
            widget=QPlainTextEdit() if kind in ("rays","grid") else QLineEdit()
            if kind in ("rays","grid"):
                widget.setMaximumHeight(100)
                if kind=="grid":
                    widget.setPlaceholderText("Explicit radii or max:count")
            widget.setAccessibleName(label)
            widget.setObjectName("joint_setting_"+"_".join(path+(key,)))
            self._fields[path+(key,)]=(widget,kind)
            form.addRow(label,widget)

    def _dirty(self,*_):
        self.accepted_config=None
        self.status.setText("Settings changed. Validate before preparation.")

    def _update_band_tabs(self,*_):
        if not hasattr(self,"profile_tabs"):
            return
        selected=set(_tokens(self.bands.text().lower()))
        for tabs in (self.halo_tabs,self.profile_tabs):
            for i,b in enumerate(self._allowed):
                tabs.setTabEnabled(i,b in selected)
        self._dirty()

    def _get(self,path):
        widget,kind=self._fields[path]
        raw=widget.toPlainText() if kind in ("rays","grid") else widget.text()
        try:
            return _parse(raw,kind)
        except (ValueError,TypeError,OverflowError) as exc:
            raise ValueError(" / ".join(path)+": "+str(exc)) from exc

    def _group(self,path,fields):
        return {k:self._get(path+(k,)) for k,_,_ in fields}

    def config(self):
        bands=_tokens(self.bands.text().lower())
        if (len(bands)<2 or len(set(bands))!=len(bands)
                or any(b not in self._allowed for b in bands)
                or self._current_band not in bands):
            raise ValueError("Choose at least two distinct available bands, including current Scene band")
        roles=_tokens(self.roles.text().upper())
        if not roles or any(r not in ("T","H","X") for r in roles):
            raise ValueError("Declare T, H or X for every ring, separated by spaces")
        fit={k:[self._get(("fit",b,k)) for b in bands] for k,_,_ in PROFILE_FIELDS}
        fit.update(train_rings=[v=="T" for v in roles],test_rings=[v=="H" for v in roles])
        asym=None
        opt=[self._fields[("asymptotic",k)][0].text().strip() for k in
             ("plateau_inner_count","fractional_tolerance","normal_multiplier")]
        if self.asym_count.text().strip():
            asym={"aperture_count":int(self.asym_count.text())}
            if any(opt):
                for k in ("plateau_inner_count","fractional_tolerance","normal_multiplier"):
                    asym[k]=self._get(("asymptotic",k))
        elif any(opt):
            raise ValueError("Plateau settings require an asymptotic aperture count")
        geo={e:self._group(("geometry",e),NODE_FIELDS) for e in ("inner","outer")}
        geo.update({k:self._get(("geometry",k)) for k in ("transition_start","transition_end")})
        config=dict(schema="desidera.joint-launch/1",bands=bands,
                    halo={b:self._group(("halo",b),HALO_FIELDS) for b in bands},
                    geometry=geo,annular=self._group(("annular",),ANN_FIELDS),
                    covariance=self._group(("covariance",),COV_FIELDS),fit=fit,asymptotic=asym)
        return validate_launch_settings(config)["authored"]

    def set_config(self,config):
        c=validate_launch_settings(config)["authored"]
        if self._current_band not in c["bands"] or any(b not in self._allowed for b in c["bands"]):
            raise ValueError("Imported bands do not match the current native Scene")
        # Populate only after validation, preserving exact band order.
        for widget,kind in self._fields.values():
            widget.clear()
        self.asym_count.clear()
        self.bands.setText(" ".join(c["bands"]))
        for path,(widget,kind) in self._fields.items():
            if path[0]=="fit":
                if path[1] not in c["bands"]:
                    continue
                val=c["fit"][path[2]][c["bands"].index(path[1])]
            else:
                val=c
                for k in path:
                    if not isinstance(val,dict) or k not in val:
                        val=None
                        break
                    val=val[k]
                if val is None:
                    continue
            formatted=_format(val,kind)
            if kind in ("rays","grid"):
                widget.setPlainText(formatted)
            else:
                widget.setText(formatted)
        self.roles.setText(" ".join("T" if t else "H" if h else "X"
                                  for t,h in zip(c["fit"]["train_rings"],c["fit"]["test_rings"])))
        if c["asymptotic"] is not None:
            self.asym_count.setText(str(c["asymptotic"]["aperture_count"]))
        self.status.setText("Configuration imported. Review or edit before using.")

    def _import(self):
        path,_=QFileDialog.getOpenFileName(self,"Import settings",str(self._root),"JSON (*.json)")
        if path:
            try:
                self.set_config(read_launch_settings(path)["authored"])
            except (OSError,ValueError,TypeError,KeyError,OverflowError) as exc:
                self.status.setText("Import failed: "+str(exc))

    def _validated(self):
        try:
            cfg=self.config()
        except (ValueError,TypeError,KeyError,OverflowError) as exc:
            self.status.setText("Invalid settings: "+str(exc))
            return None
        self.status.setText("Configuration validated. Native support and scientific gates are checked during preparation.")
        return cfg

    def _validate(self):
        self._validated()

    def _save(self):
        cfg=self._validated()
        if cfg is None:
            return
        path,_=QFileDialog.getSaveFileName(self,"Save new settings",str(self._root/"joint-settings.json"),"JSON (*.json)")
        if path:
            try:
                save_launch_settings(path,cfg)
                self.status.setText("New settings saved. No scientific calculation performed.")
            except (OSError,ValueError) as exc:
                self.status.setText("Save failed: "+str(exc))

    def _use(self):
        cfg=self._validated()
        if cfg is not None:
            self.accepted_config=cfg
            self.accept()


class GeometryComparisonSettingsDialog(QDialog):
    """Explicit geometry-only region, split and optimizer settings."""
    FIELDS=(
        ("region_inner_arcsec","Region inner radius [arcsec]","float"),
        ("region_outer_arcsec","Region outer radius [arcsec]","float"),
        ("holdout_pa_deg","Held-out sector PA [deg]","float"),
        ("holdout_width_deg","Held-out full width [deg]","float"),
        ("block_size","Native block side [pixels]","int"),
        ("buffer_tiles","Excluded buffer [tiles]","int"),
        ("min_block_fraction","Minimum usable block fraction","float"),
        ("block_scales","Block intensity scales [nMgy/pixel], in band order","grid"),
        ("midpoint_lower","Midpoint lower: east, north, q, PA","grid"),
        ("midpoint_upper","Midpoint upper: east, north, q, PA","grid"),
        ("delta_limits","Maximum endpoint differences: east, north, q, PA","grid"),
        ("delta_scales","Regularization scales: east, north, q, PA","grid"),
        ("max_nfev","Maximum function evaluations per candidate","int"),
    )

    def __init__(self,session,*,initial=None,parent=None):
        super().__init__(parent)
        self.setObjectName("joint_geometry_comparison_settings")
        self.setWindowTitle("Compare PSF-forward geometry")
        self.resize(680,640)
        self.session=session
        self.accepted_config=None
        self.fields={}
        root=QVBoxLayout(self)
        geo=session["config"]["geometry"]
        note=QLabel("Fixed reference = supplied inner ellipse. "
            "The same transition radii and profile bounds are used for all candidates. "
            "All bounds are explicit; offsets in arcsec, PA in degrees. "
            "Scores are conditional block scores, not calibrated chi-square.")
        note.setWordWrap(True)
        root.addWidget(note)
        identity=QLabel(f"Band order: {', '.join(f.band for f in session['inputs'].frames)} · "
            f"Transition: {geo.transition_start:g}–{geo.transition_end:g} arcsec")
        identity.setWordWrap(True)
        root.addWidget(identity)
        scroll=QScrollArea()
        scroll.setWidgetResizable(True)
        page=QWidget()
        form=QFormLayout(page)
        form.setRowWrapPolicy(QFormLayout.WrapLongRows)
        form.setFieldGrowthPolicy(QFormLayout.AllNonFixedFieldsGrow)
        for key,label,kind in self.FIELDS:
            field=QLineEdit()
            field.setObjectName("joint_geometry_"+key)
            field.setAccessibleName(label)
            if initial is not None:
                field.setText(_format(initial[key],kind))
            self.fields[key]=(field,kind)
            form.addRow(label,field)
        scroll.setWidget(page)
        root.addWidget(scroll,1)
        self.status=QLabel("Specify a predeclared split and regularization before evaluating any candidate.")
        self.status.setTextFormat(Qt.PlainText)
        self.status.setWordWrap(True)
        root.addWidget(self.status)
        actions=QHBoxLayout()
        actions.addStretch(1)
        self.run_btn=QPushButton("Evaluate candidates")
        self.run_btn.clicked.connect(self._use)
        actions.addWidget(self.run_btn)
        cancel=QPushButton("Cancel")
        cancel.clicked.connect(self.reject)
        actions.addWidget(cancel)
        root.addLayout(actions)

    def _use(self):
        from .joint_launch import validate_geometry_comparison
        try:
            cfg={}
            for key,(field,kind) in self.fields.items():
                try:
                    # Vector fields accept explicit numbers only, not radial-grid shorthand.
                    if kind=="grid" and ":" in field.text():
                        raise ValueError("Enter explicit vector values")
                    cfg[key]=_parse(field.text(),kind)
                except (ValueError,TypeError,OverflowError) as exc:
                    raise ValueError(key+": "+str(exc)) from exc
            self.accepted_config=validate_geometry_comparison(cfg,self.session)
        except (ValueError,TypeError,KeyError,OverflowError) as exc:
            self.status.setText("Invalid comparison settings: "+str(exc))
            return
        self.accept()
