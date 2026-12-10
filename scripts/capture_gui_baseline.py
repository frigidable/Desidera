"""Offline Qt screenshot baseline for the *existing* Survey Explorer UI.

Captures geometry and layout only. The remote Legacy Viewer is deliberately
NOT loaded and is never represented as real survey imagery.
Requires: pip install -e ".[gui]" (Windows CI sets QT_QPA_PLATFORM=offscreen).
"""
from __future__ import annotations

import argparse
import json
import os
import tempfile
from pathlib import Path
from offline_gui_fixture import (offline_legacy_viewer, apply_offline_state,
                                 make_synthetic_fits_view)

# Intentional: this is a deterministic noninteractive CI capture, NOT a
# replacement for real Windows/on-device Qt WebEngine validation.
os.environ.setdefault("QT_QPA_PLATFORM", "offscreen")
os.environ.setdefault("QTWEBENGINE_CHROMIUM_FLAGS", "--disable-gpu")
os.environ.setdefault("QT_QUICK_BACKEND", "software")

from PySide6.QtCore import QObject, QPoint, Qt, QSettings
from PySide6.QtTest import QTest
from PySide6.QtGui import QFont, QFontInfo, QFontDatabase
from PySide6.QtWidgets import QApplication, QGroupBox, QTableWidget

from lsbpipe.gui.survey_explorer import SurveyExplorer
from lsbpipe.gui.project_hub import ProjectHub, CreateProjectDialog
from lsbpipe.surveys.object_projects import create_object_project
from lsbpipe.surveys.legacy import SkyField


SIZES = ((1366, 768), (1600, 900), (1920, 1080))


def _bounds(widget, root):
    pos = widget.mapTo(root, QPoint(0, 0))
    rect = widget.rect()
    return {
        "x": pos.x(), "y": pos.y(),
        "width": rect.width(), "height": rect.height(),
        "visible": bool(widget.isVisible()),
    }


def _capture(window, app, outdir: Path, width: int, height: int, state: str):
    window.resize(width, height)
    window.show()
    for _ in range(8):
        app.processEvents()

    screenshot = outdir / f"survey_{state}_{width}x{height}.png"
    pixmap = window.grab()
    if pixmap.isNull() or not pixmap.save(str(screenshot), "PNG"):
        raise RuntimeError(f"Unable to capture Qt screenshot: {screenshot}")
    if (pixmap.width(), pixmap.height()) != (width, height):
        raise AssertionError(
            f"Window expanded beyond requested size for {state}: "
            f"requested {width}x{height}, captured "
            f"{pixmap.width()}x{pixmap.height()}")
    if screenshot.stat().st_size < 1024:
        raise RuntimeError(f"Screenshot appears truncated: {screenshot}")

    splitter = window.centralWidget()
    if splitter is None:
        raise RuntimeError("Survey Explorer has no central QWidget")
    widgets = {
        "search_button": window.search_btn,
        "target_form": window.findChild(QGroupBox),
        "brick_table": window.bricks,
        "file_table": window.files,
        "coverage_button": window.qa_btn,
        "download_button": window.download_btn,
        "web_viewer_placeholder": window.sky,
        "pinned_operation_status": window.status_footer,
        "science_qa_tab": window.science_qa,
        "science_qa_result": window.science_qa.result,
    }
    # The survey operational warning is a pinned footer and must never
    # disappear below the scrolling navigation controls at laptop sizes.
    footer = _bounds(window.status_footer, window)
    if (not footer["visible"] or footer["y"] < 0
            or footer["y"] + footer["height"] > height):
        raise AssertionError(
            f"{state} survey status footer clipped at {width}x{height}: "
            f"{footer}")
    viewer_share = _bounds(splitter.widget(1), window)["width"] / width
    if viewer_share < 0.55:
        raise AssertionError(
            f"{state} viewer insufficient at {width}x{height}: "
            f"{viewer_share:.1%} (minimum 55%)")
    visible_table_height = 0
    if state == "S2":  # explicit advanced file table
        table_bounds = _bounds(window.files, window)
        viewport_bounds = _bounds(window.data_scroll.viewport(), window)
        visible_table_height = max(
            0,
            min(table_bounds["y"] + table_bounds["height"],
                viewport_bounds["y"] + viewport_bounds["height"]) -
            max(table_bounds["y"], viewport_bounds["y"]))
        if visible_table_height < 105:
            raise AssertionError(
                f"{state} file-table viewport too small at "
                f"{width}x{height}: {visible_table_height}px visible "
                "(need table header and several files)")
        primary = _bounds(window.download_btn, window)
        if (not primary["visible"] or primary["y"] < 0 or
                primary["y"] + primary["height"] > height):
            raise AssertionError(
                f"{state} Download selected action is not reachable "
                f"within the {width}x{height} window: {primary}")
    if state in ("S4", "S6"):
        if window.inspector_tabs.currentWidget() is not window.science_qa:
            raise AssertionError("Science QA tab not selected")
        if not window.science_qa.result_summary.isVisible():
            raise AssertionError("Current QA outcome summary is not reachable")
        # Extra diagnostics and full receipts are intentionally behind
        # explicit disclosure. S4/S6 capture the expanded scientific mode,
        # while S5 captures the uncluttered ordinary FITS inspection.
        if state in ("S4", "S6"):
            window.science_qa.advanced_toggle.setChecked(True)
            window.science_qa.result_toggle.setChecked(True)
            for _ in range(3):
                app.processEvents()
            if not window.science_qa.result.isVisible():
                raise AssertionError("Expanded QA report was not reachable")
            expected = "compare" if state == "S6" else "square"
            if not window.science_qa.buttons[expected].isVisible():
                raise AssertionError(
                    f"{state} expanded QA action {expected!r} unreachable")
            if state == "S6" and (
                    not window.science_qa.north_directory.isVisible() or
                    not window.science_qa.south_directory.isVisible()):
                raise AssertionError(
                    "Separate original North/South inputs are unreachable")
    if state in ("S5", "S9"):
        if window.data_drawer.isVisible():
            raise AssertionError(
                "FITS viewer should not be squeezed by archive controls")
        if window.preview_tabs.currentWidget() is not window.fits_explorer:
            raise AssertionError("Native FITS Explorer is not visible")
        if not window.fits_explorer.layer.isVisible():
            raise AssertionError("Image-layer control is clipped or hidden")
        if window.fits_explorer.base_item.pixmap().isNull():
            raise AssertionError("Synthetic FITS image not rendered")
    report = {
        "state": state + "_offline_synthetic",
        "viewer_width_fraction": round(viewer_share, 4),
        "visible_file_table_height_px": visible_table_height,
        "capture_font_family": QFontInfo(app.font()).family(),
        "font_catalog_families": QFontDatabase.families()[:40],
        "size_requested_logical": [width, height],
        "screenshot": screenshot.name,
        "screenshot_px": [pixmap.width(), pixmap.height()],
        "screenshot_bytes": screenshot.stat().st_size,
        "github_sha": os.getenv("GITHUB_SHA"),
        "network_used": False,
        "viewer_content": (
            "SYNTHETIC_LOCAL_FITS_NOT_SURVEY_IMAGERY"
            if state in ("S5", "S9")
            else "BLANK_OFFLINE_PLACEHOLDER_NOT_SURVEY_IMAGERY"),
        "scientific_status": "NO_SCIENCE_RESULT",
        "science_workbench_visible": (
            window.inspector_tabs.currentWidget() is window.science_qa),
        "splitter": _bounds(splitter, window),
        "regions": {
            "control_panel": _bounds(splitter.widget(0), window),
            "viewer": _bounds(splitter.widget(1), window),
        },
        "widgets": {
            name: _bounds(widget, window)
            for name, widget in widgets.items() if widget is not None
        },
        "group_boxes": [
            {"title": box.title(), **_bounds(box, window)}
            for box in window.findChildren(QGroupBox)
        ],
        "tables": [
            {"columns": table.columnCount(), "rows": table.rowCount(),
             **_bounds(table, window)}
            for table in window.findChildren(QTableWidget)
        ],
    }
    (outdir / f"survey_{state}_{width}x{height}.json").write_text(
        json.dumps(report, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    return report


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--output-dir", default="gui-artifacts")
    args = parser.parse_args()
    outdir = Path(args.output_dir)
    outdir.mkdir(parents=True, exist_ok=True)

    app = QApplication.instance() or QApplication([])
    # The Windows offscreen QPA backend may report an EMPTY font database.
    # Register system fonts already installed on the CI machine (do not
    # redistribute fonts). This must precede any widget construction.
    windows_font_dir = Path(os.environ.get("WINDIR", "C:/Windows")) / "Fonts"
    loaded_fonts = []
    for filename in ("segoeui.ttf", "arial.ttf", "tahoma.ttf"):
        font_path = windows_font_dir / filename
        if font_path.is_file():
            font_id = QFontDatabase.addApplicationFont(str(font_path))
            if font_id >= 0:
                loaded_fonts.extend(QFontDatabase.applicationFontFamilies(font_id))
    fonts = set(QFontDatabase.families())
    preferred = next((name for name in (
        "Segoe UI", "Arial", "Tahoma", "DejaVu Sans")
        if name in fonts), app.font().family())
    app.setFont(QFont(preferred, 10))
    print(f"Qt capture font database: {len(fonts)} families; "
          f"registered: {loaded_fonts}; selected: {preferred!r}")
    # No Viewer navigation or archive activity from this controlled
    # capture process. The application source itself is NOT modified.
    reports = []
    # Isolate launcher registry even when this script runs outside pytest:
    # GUI evidence must NEVER alter the real user's recent-project index.
    os.environ["LSBPIPE_SESSION_DIR"] = str(outdir.resolve() / ".session")
    from lsbpipe.surveys.object_projects import library_index_path
    fixture_root = outdir.resolve() / "test-project"
    with offline_legacy_viewer():
        hub = ProjectHub()
        try:
            for w, h in SIZES:
                hub.resize(w, h)
                hub.show()
                app.processEvents()
                path = outdir / f"hub_empty_{w}x{h}.png"
                if not hub.grab().save(str(path), "PNG"):
                    raise RuntimeError(f"Could not capture {path}")
                reports.append({
                    "state": "H0_empty_library_offline", "screenshot": path.name,
                    "screenshot_bytes": path.stat().st_size,
                    "network_used": False, "scientific_status": "NO_SCIENCE_RESULT"})
            create_object_project(
                "UGC 2162 · synthetic library entry", fixture_root,
                field=SkyField(40.096208, 1.229250, 5.))
            hub.refresh()
            for w, h in SIZES:
                hub.resize(w, h)
                hub.show()
                app.processEvents()
                path = outdir / f"hub_recent_{w}x{h}.png"
                if not hub.grab().save(str(path), "PNG"):
                    raise RuntimeError(f"Could not capture {path}")
                reports.append({
                    "state": "H1_recent_project_offline",
                    "screenshot": path.name,
                    "screenshot_bytes": path.stat().st_size,
                    "network_used": False, "scientific_status": "NO_SCIENCE_RESULT"})
            # Filled-library composition: three explicit synthetic galaxy
            # projects (metadata only), no downloads or science runs.
            create_object_project(
                "Leo P · synthetic library entry",
                outdir.resolve() / "test-project-leop",
                field=SkyField(155.438, 18.088, 5.))
            create_object_project(
                "KDG 73 · synthetic library entry",
                outdir.resolve() / "test-project-kdg73",
                field=SkyField(163.1, 69.1, 5.))
            hub.refresh()
            for w, h in SIZES[:2]:
                hub.resize(w, h)
                hub.show()
                for _ in range(5):
                    app.processEvents()
                if hub.projects.count() != 3:
                    raise AssertionError("Multi-object Project Hub lacks three rows")
                path = outdir / f"hub_catalogue_3_SYNTHETIC_{w}x{h}.png"
                shot = hub.grab()
                if shot.isNull() or not shot.save(str(path), "PNG"):
                    raise RuntimeError(f"Cannot capture {path}")
                reports.append({
                    "state": "H6_three_synthetic_galaxy_projects",
                    "screenshot": path.name,
                    "screenshot_bytes": path.stat().st_size,
                    "projects": hub.projects.count(),
                    "network_used": False,
                    "scientific_status": "NO_SCIENCE_RESULT",
                })
            # Matched 3-galaxy baseline in the optional Qt Quick renderer.
            # The same live Widgets model, selection and status are reused;
            # no invented FITS imagery, QA or external catalogue evidence.
            from lsbpipe.gui.project_hub_qml import QmlProjectHubPreview
            qml = QmlProjectHubPreview(hub)
            selected_project_id = qml.bridge.selectedId
            preferences = QSettings("Desidera", "Desidera")
            earlier_theme = preferences.value("appearance/theme", None)
            try:
                for qml_mode in ("light", "dark"):
                    preferences.setValue("appearance/theme", qml_mode)
                    preferences.sync()
                    qml.sync()
                    if qml.bridge.selectedId != selected_project_id:
                        raise AssertionError(
                            "QML appearance switched selected galaxy UUID")
                    qml.resize(1366, 768)
                    qml.show()
                    for _ in range(22):
                        app.processEvents()
                    if (qml.model.rowCount() != hub.projects.count()
                            or qml.bridge.visibleCount != 3):
                        raise AssertionError(
                            "Qt Quick comparison lost saved project rows")
                    image = qml.grabWindow()
                    if image.isNull():
                        raise RuntimeError("Qt Quick failed to render offscreen")
                    if (image.width(), image.height()) != (1366, 768):
                        raise AssertionError(
                            f"QML viewport differs: {image.size()}")
                    path = outdir / (
                        f"hub_qml_3_SYNTHETIC_{qml_mode}_1366x768.png")
                    if not image.save(str(path), "PNG"):
                        raise RuntimeError(f"Could not capture {path}")
                    reports.append({
                        "state": "H7_qml_3_galaxy_comparison",
                        "appearance": qml_mode,
                        "screenshot": path.name,
                        "screenshot_bytes": path.stat().st_size,
                        "same_registry_as_widgets": True,
                        "network_used": False,
                        "scientific_status": "NO_SCIENCE_RESULT",
                        "physical_windows_gpu_verified": False,
                    })
                    # Evidence mode is part of the same Project Hub, not a
                    # second project window. The real on-device screenshot
                    # exposed hidden headers after disclosure; capture both.
                    inspector = qml.rootObject().findChild(
                        QObject, "qml_hub_inspector")
                    if inspector is None:
                        raise AssertionError("QML project inspector missing")
                    inspector.setProperty("detailsExpanded", True)
                    for _ in range(12):
                        app.processEvents()
                    if qml.bridge.selectedId != selected_project_id:
                        raise AssertionError(
                            "QML source details changed selected galaxy UUID")
                    details_image = qml.grabWindow()
                    if details_image.isNull():
                        raise RuntimeError("QML evidence mode not rendered")
                    details_path = outdir / (
                        f"hub_qml_3_SYNTHETIC_{qml_mode}_sources_1366x768.png")
                    if not details_image.save(str(details_path), "PNG"):
                        raise RuntimeError(
                            f"Cannot capture QML source details: {details_path}")
                    reports.append({
                        "state": "H8_qml_scientific_source_documentation",
                        "appearance": qml_mode,
                        "screenshot": details_path.name,
                        "screenshot_bytes": details_path.stat().st_size,
                        "same_registry_as_widgets": True,
                        "network_used": False,
                        "scientific_status": "NO_SCIENCE_RESULT",
                        "physical_windows_gpu_verified": False,
                    })
                    inspector.setProperty("detailsExpanded", False)
                    for _ in range(4):
                        app.processEvents()
            finally:
                qml.close()
                if earlier_theme is None:
                    preferences.remove("appearance/theme")
                else:
                    preferences.setValue("appearance/theme", earlier_theme)
                preferences.sync()
                from lsbpipe.gui.visual_theme import refresh_visual_tree
                refresh_visual_tree(hub)
            # Explicit light/dark UI render; not a physical OS theme test.
            settings = QSettings("Desidera", "Desidera")
            prior_mode = settings.value("appearance/theme", None)
            try:
                for mode in ("light", "dark"):
                    hub.appearance_actions[mode].trigger()
                    hub.resize(1366, 768)
                    hub.show()
                    for _ in range(5):
                        app.processEvents()
                    from lsbpipe.gui.visual_theme import theme_colors
                    if theme_colors(hub)["BG"] not in hub.styleSheet():
                        raise AssertionError("Theme CSS was not applied")
                    path = outdir / f"hub_recent_{mode}_theme_1366x768.png"
                    shot = hub.grab()
                    if shot.isNull() or not shot.save(str(path), "PNG"):
                        raise RuntimeError(f"Could not capture {path}")
                    reports.append({
                        "state": f"H5_recent_{mode}_theme_offline",
                        "screenshot": path.name,
                        "screenshot_bytes": path.stat().st_size,
                        "appearance": mode,
                        "physical_system_theme_tested": False,
                        "network_used": False,
                        "scientific_status": "NO_SCIENCE_RESULT",
                    })
            finally:
                if prior_mode is None:
                    settings.remove("appearance/theme")
                else:
                    settings.setValue("appearance/theme", prior_mode)
                settings.sync()
                from lsbpipe.gui.visual_theme import refresh_visual_tree
                refresh_visual_tree(hub)
            # Verify the real Project Hub remains readable with larger UI
            # text, without pretending to emulate physical monitor DPI.
            hub.setFont(QFont(preferred, 16))
            hub.resize(1366, 768)
            hub.show()
            app.processEvents()
            if (not hub.galaxy_card.open_button.isVisible()
                    or not hub.filter.isVisible()
                    or hub.galaxy_card.snapshot is None):
                raise AssertionError("High-font Hub lost the selected object")
            shot = hub.grab()
            path = outdir / "hub_recent_font16_1366x768.png"
            if shot.isNull() or not shot.save(str(path), "PNG"):
                raise RuntimeError(f"Could not capture {path}")
            reports.append({
                "state":"H4_recent_project_large_font_offline",
                "screenshot":path.name,
                "screenshot_bytes":path.stat().st_size,
                "font_points":16, "real_monitor_dpi_tested":False,
                "network_used":False,
                "scientific_status":"NO_SCIENCE_RESULT",
            })
        finally:
            hub.close()
        # Capture the real single-page creation form with synthetic input.
        # Do not press Create: screenshot capture may never mutate science data.
        wizard = CreateProjectDialog(
            default_root=outdir.resolve() / "fixture-new-projects")
        try:
            wizard.name.setText("Synthetic LSB galaxy")
            wizard.ra.setText("40.096208")
            wizard.dec.setText("+1.229250")
            wizard.show()
            for _ in range(4):
                app.processEvents()
            path = outdir / "hub_new_project_form.png"
            shot = wizard.grab()
            if shot.isNull() or not shot.save(str(path), "PNG"):
                raise RuntimeError(f"Could not capture {path}")
            reports.append({
                "state": "H2_new_project_form_offline",
                "screenshot": path.name,
                "screenshot_px": [shot.width(), shot.height()],
                "screenshot_bytes": path.stat().st_size,
                "network_used": False,
                "scientific_status": "NO_SCIENCE_RESULT",
                "project_created": False,
            })
            # High-font scenario tests scroll reachability, not physical
            # 150/200% Windows monitor DPI (those still need an on-device gate).
            wizard.setFont(QFont(preferred, 17))
            wizard.resize(500, 360)
            wizard.directory.setFocus()
            for _ in range(8):
                app.processEvents()
            wizard.form_scroll.ensureWidgetVisible(wizard.directory, 8, 10)
            app.processEvents()
            path = outdir / "hub_new_project_large_font_500x360.png"
            shot = wizard.grab()
            if (shot.isNull() or not shot.save(str(path), "PNG")
                    or (shot.width(), shot.height()) != (500, 360)):
                raise RuntimeError("High-font project dialog layout failed")
            reports.append({
                "state": "H3_new_project_large_font_offline",
                "screenshot": path.name,
                "screenshot_px": [shot.width(), shot.height()],
                "screenshot_bytes": path.stat().st_size,
                "font_point_size": 17,
                "network_used": False, "project_created": False,
                "scientific_status": "NO_SCIENCE_RESULT",
            })
        finally:
            wizard.close()
        # P0.5b Data Manager: synthetic native WCS headers only.
        # Never show this screenshot as evidence of real Legacy/HSC coverage.
        from astropy.io import fits
        from astropy.wcs import WCS
        import numpy as np
        from lsbpipe.gui.dataset_manager import DatasetManager
        from lsbpipe.surveys.dataset_registry import (
            register_external_fits, read_dataset_index)
        from lsbpipe.surveys.dataset_coverage import survey_coverage_footprints
        from lsbpipe.surveys.object_projects import read_object_project
        synthetic_project = read_object_project(fixture_root)
        for n, (provider, band, dx) in enumerate((
                ("SYNTHETIC HSC", "g", -45.),
                ("SYNTHETIC CFHT", "r", 50.))):
            wcs = WCS(naxis=2)
            wcs.wcs.crpix = [36., 36.]
            wcs.wcs.cdelt = [-2.5/3600, 2.5/3600]
            wcs.wcs.crval = [40.096208+dx/3600, 1.22925]
            wcs.wcs.ctype = ["RA---TAN", "DEC--TAN"]
            file = outdir / "synthetic-original-headers" / f"{n}-{band}.fits"
            file.parent.mkdir(exist_ok=True, parents=True)
            fits.PrimaryHDU(
                data=np.ones((72, 72), dtype=np.float32),
                header=wcs.to_header()).writeto(file, overwrite=True)
            register_external_fits(
                synthetic_project.root, file,
                provider=provider, band=band)
        manager = DatasetManager()
        try:
            manager.bind_project(
                synthetic_project, read_dataset_index(synthetic_project.root))
            manager.set_coverage(
                survey_coverage_footprints(synthetic_project.root))
            for width, height in ((1366, 768), (1600, 900)):
                manager.resize(width, height)
                manager.show()
                for _ in range(8):
                    app.processEvents()
                path = outdir / f"dataset_manager_SYNTHETIC_{width}x{height}.png"
                shot = manager.grab()
                if shot.isNull() or not shot.save(str(path), "PNG"):
                    raise RuntimeError(f"Unable to save {path}")
                reports.append({
                    "state": "DM1_synthetic_external_wcs_headers",
                    "screenshot": path.name,
                    "screenshot_px": [shot.width(), shot.height()],
                    "screenshot_bytes": path.stat().st_size,
                    "network_used": False,
                    "viewer_content": "SYNTHETIC_NOT_SURVEY_COVERAGE",
                    "scientific_status": "NO_SCIENCE_RESULT",
                })
        finally:
            manager.close()
        assert library_index_path().is_file()
    # Fresh widget instance for every state: no inadvertent selection/resize
    # carryover between screenshots, but all components are real Qt widgets.
    with offline_legacy_viewer():
        for state in ("S0", "S1", "S2", "S3", "S4", "S5", "S6"):
            window = SurveyExplorer()
            try:
                # Exercise the populated-state transition AFTER Qt has shown
                # the window, like a real user search (not before layout).
                window.show()
                for _ in range(4):
                    app.processEvents()
                apply_offline_state(window, state)
                for _ in range(4):
                    app.processEvents()
                for w, h in SIZES:
                    reports.append(_capture(
                        window, app, outdir, w, h, state))
                if state == "S5":
                    # The same *synthetic* native FITS, with a real keyboard
                    # step and non-color-only pixel category visible.
                    window.fits_explorer.layer.setCurrentIndex(
                        window.fits_explorer.layer.findData("quality"))
                    for w, h in SIZES[:2]:
                        window.resize(w, h)
                        window.show()
                        app.processEvents()
                        window.fits_explorer.view.setFocus()
                        # The exact same native pixel must be sampled at both
                        # UI sizes; each capture gets one fresh arrow step.
                        window.fits_explorer.view.clear_keyboard_pixel()
                        QTest.keyClick(window.fits_explorer.view, Qt.Key_Right)
                        app.processEvents()
                        width_px = int(
                            window.fits_explorer.scene.sceneRect().width())
                        height_px = int(
                            window.fits_explorer.scene.sceneRect().height())
                        target_x = (width_px - 1) // 2 + 1
                        target_y = height_px - 1 - (height_px - 1) // 2
                        if not window.fits_explorer.pixel_info.text().startswith(
                                f"Pixel ({target_x}, {target_y})"):
                            raise AssertionError(
                                "Window resizing changed the sampled FITS pixel")
                        if not window.fits_explorer.keyboard_cursor.isVisible():
                            raise AssertionError(
                                "FITS keyboard marker not visible after arrow")
                        if "QUALITY class" not in window.fits_explorer.pixel_quality.text():
                            raise AssertionError(
                                "FITS diagnostic text absent after key step")
                        reports.append(_capture(
                            window, app, outdir, w, h, "S9"))
            finally:
                window.close()
                app.processEvents()
    # S8: a deliberately long, offline-only status with its complete text open.
    # This checks the real left navigation at laptop sizes, without HTTP/FITS.
    with offline_legacy_viewer():
        window = SurveyExplorer(restore_session=False, launch_remote=False)
        try:
            window.show()
            window.message.setText(
                "SYNTHETIC STATUS (not a real archive failure). "
                "Original FITS were not modified. " * 8
            )
            window.message_details_btn.setChecked(True)
            for _ in range(6):
                app.processEvents()
            if (not window.full_message_box.isVisible() or
                    "SYNTHETIC STATUS" not in
                    window.full_message_box.toPlainText()):
                raise AssertionError("Complete accessible status not expanded")
            for w, h in SIZES:
                window.navigation_scroll.ensureWidgetVisible(
                    window.full_message_box, 6, 10)
                reports.append(_capture(
                    window, app, outdir, w, h, "S8"))
        finally:
            window.close()
            app.processEvents()
    # On-device reports revealed a second duplicated Galaxy Workspace
    # navigation strip and a long PSF control sheet. Capture the actual
    # embedded shell, not only the standalone Photometry widget.
    with tempfile.TemporaryDirectory(prefix="desidera-shell-ci-") as temp_dir:
        with offline_legacy_viewer():
            window = SurveyExplorer(restore_session=False, launch_remote=False)
            try:
                project = create_object_project(
                    "Synthetic shell galaxy", Path(temp_dir) / "shell_target",
                    field=SkyField(40.096208, 1.22925, 5.))
                window.attach_object_project(project)
                # Explicit synthetic on-screen status exercises the pinned
                # footer; no journal, local FITS or project file is written.
                window.message.setText(
                    "Synthetic prior interrupted operation (GUI capture): "
                    "inspect original QA before trusting historical outputs.")
                window.show()
                for _ in range(5):
                    app.processEvents()
                if window.preview_tabs.tabBar().isVisible():
                    raise AssertionError("Duplicate Galaxy Workspace tabs visible")
                if not window.remote_view_btn.isChecked():
                    raise AssertionError("Remote sky view is not the default")
                window.photometry_btn.click()
                for _ in range(5):
                    app.processEvents()
                if not window.photometry_btn.isChecked():
                    raise AssertionError("Photometry sidebar selection not active")
                if window.photometry_workspace.back_btn.isVisible():
                    raise AssertionError("Embedded duplicate Back action visible")
                for width, height in SIZES[:2]:
                    reports.append(_capture(
                        window, app, outdir, width, height,
                        "W0_embedded_photometry_SCIENCE_HOLD"))
                window.photometry_workspace.stage_tabs.setCurrentWidget(
                    window.photometry_workspace.scene_editor)
                for _ in range(5):
                    app.processEvents()
                for width, height in SIZES[:2]:
                    reports.append(_capture(
                        window, app, outdir, width, height,
                        "W1_embedded_scene_NO_FITS"))
            finally:
                window._returning_to_hub = True
                window.close()
                app.processEvents()
    # Synthetic three-band comparison at a realistic desktop viewport.
    # This fixture contains NO DESI pixels; it is strictly geometry evidence.
    with offline_legacy_viewer():
        window = SurveyExplorer(restore_session=False, launch_remote=False)
        try:
            images = {}
            for band in ("g", "r", "z"):
                fake = make_synthetic_fits_view()
                fake["band"] = band
                fake["source"] = f"DR9 north · 1544p465 · {band}"
                fake["data"]["image"] = (
                    fake["data"]["image"] * {"g": 0.75, "r": 1., "z": 1.3}[band])
                images[band] = fake
            window._multiband_ready({
                "status": "DIAGNOSTIC_NOT_ADOPTED",
                "datasets": images,
                "missing": {"i": "Synthetic missing band"},
            })
            window.preview_label.setText(
                "SYNTHETIC VISUAL FIXTURE · NO ORIGINAL SURVEY FITS")
            window.resize(1600, 900)
            window.show()
            import time
            for _ in range(500):
                app.processEvents()
                if (window.multiband_comparison._future is None and
                        all(not window.multiband_comparison.images[b]
                                .pixmap().isNull() for b in images)):
                    break
                time.sleep(0.01)
            if window.multiband_comparison._future is not None:
                raise AssertionError("Synthetic multi-band previews did not render")
            path = outdir / "multiband_synthetic_1600x900.png"
            shot = window.grab()
            if not shot.save(str(path), "PNG"):
                raise RuntimeError(f"Could not capture {path}")
            reports.append({
                "state": "S7_multiband_synthetic_not_original",
                "screenshot": path.name,
                "screenshot_px": [shot.width(), shot.height()],
                "screenshot_bytes": path.stat().st_size,
                "viewer_content": "SYNTHETIC_NOT_SURVEY_FITS",
                "network_used": False,
                "scientific_status": "NO_SCIENCE_RESULT",
            })
        finally:
            window.close()
            app.processEvents()
    # Existing joint diagnostic archive review: no real FITS or network.
    # This is an explicitly synthetic UI-format fixture, not a science run.
    from lsbpipe.gui.joint_archive_dialog import JointArchiveDialog
    import hashlib
    import io
    import zipfile
    import numpy as np
    with tempfile.TemporaryDirectory(prefix="desidera-joint-review-ci-") as tmp:
        root=Path(tmp)
        context=dict(project_id="offline-joint-review",source_triplet=("dr11","north","0965p780"),
                     target_icrs=(96.,78.),target_radius_arcsec=60.)
        bands=["g","r"]
        fit=dict(status="DIAGNOSTIC_NOT_ADOPTED",success=True,boundary=False,
                 band_order=bands,record_sha256=["a"*64,"b"*64],covariance_sha256="c"*64,
                 covariance_calibrated=False,train_rings=[True,False],test_rings=[False,True],
                 chi2=2.3,dof=1,covariance_source="SYNTHETIC GUI FIXTURE ONLY")
        csvtext="band,a_inner_arcsec,a_outer_arcsec,observed_nMgy,model_same_support_nMgy,conditional_sigma_nMgy,eligible,train,test\n"
        for b in bands:
            csvtext+=f"{b},0,5,2,2.1,0.2,True,True,False\n{b},5,10,-0.2,0.1,0.3,True,False,True\n"
        buf=io.BytesIO()
        np.savez_compressed(buf,fixture=np.arange(3))
        members={"rings.csv":csvtext.encode(),"fit.json":json.dumps(fit).encode(),
                 "arrays.npz":buf.getvalue()}
        manifest=dict(status="DIAGNOSTIC_NOT_ADOPTED",schema="desidera.annular-diagnostic/1",
                      band_order=bands,record_sha256=fit["record_sha256"],
                      covariance_sha256=fit["covariance_sha256"],covariance_calibrated=False,
                      full_geometry_containment_verified=False,
                      inputs=[dict(dataset_id=f"dr11/north/0965p780/{b}",native_input_sha256="d"*64,
                          grid_id="wcs-sha256:"+"e"*64,anchor_icrs=[96.,78.]) for b in bands],
                      files_sha256={k:hashlib.sha256(v).hexdigest() for k,v in members.items()})
        archive=root/"synthetic-review.zip"
        with zipfile.ZipFile(archive,"w") as z:
            for k,v in members.items():
                z.writestr(k,v)
            z.writestr("manifest.json",json.dumps(manifest))
        dialog=JointArchiveDialog(project_name="Synthetic review fixture — no science",
                                  project_root=root,context=context)
        def capture_review(state,width,height):
            dialog.resize(width,height)
            dialog.show()
            for _ in range(5):
                app.processEvents()
            shot=dialog.grab()
            path=outdir/f"joint_review_{state}_{width}x{height}.png"
            if ((shot.width(),shot.height())!=(width,height)
                    or not shot.save(str(path),"PNG") or path.stat().st_size<1024):
                raise AssertionError(f"Joint review screenshot failed: {state}")
            actions={name:_bounds(widget,dialog) for name,widget in
                     (("open",dialog.open_btn),("reopen",dialog.reopen_btn),
                      ("save",dialog.save_btn),("status",dialog.status))}
            if any(not a["visible"] or a["x"]<0 or a["y"]<0
                   or a["x"]+a["width"]>width or a["y"]+a["height"]>height for a in actions.values()):
                raise AssertionError(f"Joint review action clipped: {state}")
            reports.append(dict(state="joint_review_"+state,screenshot=path.name,
                screenshot_px=[shot.width(),shot.height()],screenshot_bytes=path.stat().st_size,
                viewer_content="SYNTHETIC_ARCHIVE_FORMAT_FIXTURE_NOT_SURVEY_FITS",
                network_used=False,scientific_status="NO_SCIENCE_RESULT",widgets=actions))
        try:
            capture_review("empty",900,650)
            dialog.start_load(archive)
            dialog._future.result(timeout=15)
            dialog._poll()
            if dialog.rings.rowCount()!=4:
                raise AssertionError("Synthetic archive review did not load")
            dialog.tabs.setCurrentIndex(1)
            capture_review("populated",900,650)
            capture_review("populated_narrow",640,480)
            dialog.start_load(root/"missing.zip")
            try:
                dialog._future.result(timeout=15)
            except FileNotFoundError:
                pass
            dialog._poll()
            if "Review failed" not in dialog.status.text():
                raise AssertionError("Missing review archive did not fail closed")
            capture_review("error",640,480)
        finally:
            dialog.reject()
            dialog.deleteLater()
            app.processEvents()
    # New launch empty state: no settings selected and no native I/O.
    from lsbpipe.gui.joint_launch_dialog import JointLaunchDialog
    with tempfile.TemporaryDirectory(prefix="desidera-joint-launch-ci-") as tmp:
        launch=JointLaunchDialog(project_root=tmp,snapshot=("offline-empty",),
            sga_prior=None,current_snapshot=lambda:None)
        try:
            launch.resize(900,720)
            launch.show()
            for _ in range(5):
                app.processEvents()
            shot=launch.grab()
            path=outdir/"joint_launch_empty_900x720.png"
            if ((shot.width(),shot.height())!=(900,720) or not shot.save(str(path),"PNG")
                    or path.stat().st_size<1024):
                raise AssertionError("Joint launch empty screenshot failed")
            actions={k:_bounds(w,launch) for k,w in (
                ("prepare",launch.open_btn),("run",launch.run_btn),("export",launch.export_btn))}
            if any(not v["visible"] or v["x"]<0 or v["y"]<0
                   or v["x"]+v["width"]>900 or v["y"]+v["height"]>720 for v in actions.values()):
                raise AssertionError("Joint launch actions clipped")
            if launch.run_btn.isEnabled() or launch.export_btn.isEnabled():
                raise AssertionError("Empty launch must not allow science actions")
            reports.append(dict(state="joint_launch_empty",screenshot=path.name,
                screenshot_px=[shot.width(),shot.height()],screenshot_bytes=path.stat().st_size,
                viewer_content="NO_NATIVE_INPUT",network_used=False,
                scientific_status="NO_SCIENCE_RESULT",widgets=actions))
        finally:
            launch.reject()
            launch.deleteLater()
            app.processEvents()
    # Explicit science settings editor, no native pixels or project I/O.
    from lsbpipe.gui.joint_settings_dialog import JointSettingsDialog
    with tempfile.TemporaryDirectory(prefix="desidera-joint-settings-ci-") as tmp:
        editor=JointSettingsDialog(project_root=tmp,current_band="r",region="north")
        try:
            editor.bands.setText("g r")
            for tab,name,width,height in (
                (0,"star_sky",900,690),(1,"geometry",900,690),
                (2,"covariance_narrow",640,600),(3,"fit_narrow",640,600)):
                editor.tabs.setCurrentIndex(tab)
                editor.resize(width,height)
                editor.show()
                for _ in range(5):
                    app.processEvents()
                shot=editor.grab()
                path=outdir/f"joint_settings_{name}_{width}x{height}.png"
                if ((shot.width(),shot.height())!=(width,height) or not shot.save(str(path),"PNG")
                        or path.stat().st_size<1024):
                    raise AssertionError("Joint settings screenshot failed")
                actions={k:_bounds(w,editor) for k,w in (
                    ("import",editor.import_btn),("save",editor.save_btn),
                    ("validate",editor.validate_btn),("use",editor.prepare_btn))}
                if any(not v["visible"] or v["x"]<0 or v["y"]<0
                       or v["x"]+v["width"]>width or v["y"]+v["height"]>height for v in actions.values()):
                    raise AssertionError("Joint settings actions clipped")
                reports.append(dict(state="joint_settings_"+name,screenshot=path.name,
                    screenshot_px=[shot.width(),shot.height()],screenshot_bytes=path.stat().st_size,
                    viewer_content="EMPTY_RESEARCH_FIELDS_NO_NATIVE_INPUT",network_used=False,
                    scientific_status="NO_SCIENCE_RESULT",widgets=actions))
        finally:
            editor.reject()
            editor.deleteLater()
            app.processEvents()
    # Geometry comparison: explicitly synthetic presentation fixture.
    # No model fitting or FITS I/O occurs in this capture.
    from lsbpipe.gui.joint_launch_dialog import JointLaunchDialog
    with tempfile.TemporaryDirectory(prefix="desidera-geometry-ui-") as tmp:
        dialog=JointLaunchDialog(project_root=tmp,snapshot=("synthetic-ui-only",),
            sga_prior=None,current_snapshot=lambda:None)
        try:
            dialog._session={}
            dialog.masks.setChecked(True)
            node=dict(east_arcsec=0.,north_arcsec=0.,q=.6,pa_deg=30.)
            geo=dict(inner=node,outer=dict(node),transition_start=4.,transition_end=16.)
            def candidate(rank,score,held,penalty,boundary=False):
                return dict(success=True,boundary=boundary,jacobian_rank_with_penalty=rank,
                            training_weighted_score=score,holdout_weighted_score=held,
                            regularization_penalty=penalty,
                            holdout_mae_by_band=np.array([.001,.002]),geometry=geo)
            dialog._show_comparison(dict(band_order=("g","r"),train=np.array([True,False]),
                holdout=np.array([False,True]),candidates={
                    "fixed":candidate(6,12.,5.,0.),
                    "constant":candidate(10,10.,4.,0.,True),
                    "variable":candidate(14,8.,3.,.1)}))
            dialog.tabs.setCurrentIndex(2)
            for width,height in ((900,720),(640,600)):
                dialog.resize(width,height)
                dialog.show()
                for _ in range(5):
                    app.processEvents()
                shot=dialog.grab()
                path=outdir/f"joint_geometry_comparison_{width}x{height}.png"
                if ((shot.width(),shot.height())!=(width,height) or not shot.save(str(path),"PNG")
                        or path.stat().st_size<1024):
                    raise AssertionError("Joint geometry screenshot failed")
                actions={k:_bounds(w,dialog) for k,w in (
                    ("compare",dialog.compare_btn),("choice",dialog.geometry_choice),
                    ("run",dialog.run_btn))}
                if any(not v["visible"] or v["x"]<0 or v["y"]<0
                       or v["x"]+v["width"]>width or v["y"]+v["height"]>height for v in actions.values()):
                    raise AssertionError("Joint geometry actions clipped")
                if dialog.run_btn.isEnabled():
                    raise AssertionError("Geometry confirmation must be explicit")
                reports.append(dict(state="joint_geometry_comparison",screenshot=path.name,
                    screenshot_px=[shot.width(),shot.height()],screenshot_bytes=path.stat().st_size,
                    viewer_content="SYNTHETIC_PRESENTATION_FIXTURE_NOT_FITTED_DATA",network_used=False,
                    scientific_status="NO_SCIENCE_RESULT",widgets=actions))
        finally:
            dialog.reject()
            dialog.deleteLater()
            app.processEvents()
    index = {
        "evidence_level": "E1_CAPTURED_NOT_VISUALLY_REVIEWED",
        "screens": reports,
        "limitations": [
            "WebEngine intentionally replaced by a blank local offline placeholder",
            "All catalog and product S1–S6 data are synthetic fixtures",
            "S4–S6 are mock UI content; no original FITS are opened",
            "S5 FITS raster is artificial and cannot support scientific conclusions",
            "S7 band comparison is synthetic and contains no original survey pixels",
            "S9 keyboard pixel inspection uses synthetic native-grid FITS only",
            "S8 status is synthetic and does not represent a real failure",
            "Offscreen Qt capture cannot verify real monitor / DPI rendering",
            "This job does not certify accessibility or scientific validity",
        ],
    }
    (outdir / "manifest.json").write_text(
        json.dumps(index, ensure_ascii=False, indent=2) + "\n",
        encoding="utf-8",
    )
    print(f"Offline GUI capture: {len(reports)} screenshots in {outdir}")
    for report in reports:
        print(report["screenshot"], report["screenshot_bytes"], "bytes")
    # Explicit Qt destruction matters on Windows offscreen runner. Returning
    # while still retaining closed WebEngine/graphics widgets can provoke
    # interpreter-shutdown errors AFTER all 31 files have been written.
    import gc
    for widget in (window, manager, wizard, hub):
        widget.close()
        widget.deleteLater()
    app.closeAllWindows()
    app.processEvents()
    del window, manager, wizard, hub
    gc.collect()
    app.processEvents()
    print("Qt capture cleanup complete")
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
