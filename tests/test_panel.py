import os
import sys
import time

import numpy as np
import pytest

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
sys.path.insert(0, ROOT)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from conftest import GRAPHICA_AVAILABLE, requires_graphica  # noqa: E402
from synthetic import mzml_text, run_scans, write_mzml  # noqa: E402

if GRAPHICA_AVAILABLE:
    from PySide6.QtWidgets import QApplication

    from graphica.plugin.testing import FakePluginContext

pytestmark = requires_graphica

FAKE_MSCONVERT = '''\
import os, sys
args = sys.argv[1:]
out = os.path.join(args[args.index("-o") + 1], args[args.index("--outfile") + 1])
here = os.path.dirname(os.path.abspath(__file__))
if os.path.exists(os.path.join(here, "fail")):
    print("fake failure"); sys.exit(3)
with open(os.path.join(here, "calls.txt"), "a") as f:
    f.write(" ".join(args[1:]) + "\\n")
with open(os.path.join(here, "payload.mzML"), encoding="utf-8") as f:
    text = f.read()
with open(out, "w", encoding="utf-8") as f:
    f.write(text)
'''


def _wait(condition, timeout=20.0):
    end = time.monotonic() + timeout
    while not condition():
        QApplication.processEvents()
        if time.monotonic() > end:
            raise AssertionError("時間内に終わりませんでした")
        time.sleep(0.02)


@pytest.fixture
def ctx(tmp_path):
    return FakePluginContext(plugin_name="mass_spec", data_dir=str(tmp_path / "data"),
                             color_cycle=["#1f77b4", "#ff7f0e", "#2ca02c"])


@pytest.fixture
def panel(ctx):
    from mass_spec.panel import MassSpecPanel
    p = MassSpecPanel(ctx)
    p.resize(800, 1100)
    yield p
    p.close()
    p.deleteLater()


@pytest.fixture
def mzml(tmp_path):
    return write_mzml(tmp_path / "sample.mzML", run_scans(n=10))


def _open_all(panel, path):
    """開いてから全範囲を試料にする(開いた直後は範囲なし)。"""
    run = panel.open_mzml(path)
    panel.reset_sample_range()
    return run


def _calculate(panel, formula="C6H12O6", preset=0, extra=""):
    w = panel.calc_window
    w.formula_edit.setText(formula)
    w.preset_combo.setCurrentIndex(preset)
    w.extra_edit.setText(extra)
    panel.run_calculation()


def test_menu_bar_and_toolbar(panel):
    titles = [a.text() for a in panel.menu_bar.actions()]
    assert titles == ["ファイル", "表示", "解析", "転送", "ヘルプ"]
    assert panel.pane_count() == 3 and panel.pane_spin.value() == 3
    assert panel.splitter.count() == 3


def test_open_shows_the_tic_and_no_spectrum_until_a_range_is_chosen(panel, mzml):
    run = panel.open_mzml(mzml)
    assert run is not None and panel.run_list.count() == 1
    assert panel.spectrum is None and panel.tic_plot.ranges["sample"] is None
    assert panel.spectrum_header.plain == "スペクトル"
    panel.reset_sample_range()
    assert panel.run_list.currentItem().text() == "sample" and "10 スキャン" in panel.run_list.currentItem().toolTip()
    assert panel.range_window.sample_from.value() == pytest.approx(0.0)
    assert panel.range_window.sample_to.value() == pytest.approx(9 / 60, abs=1e-3)
    assert panel.spectrum is not None and panel.spectrum["provenance"]["scans"] == 10


def test_sample_and_background_ranges_subtract(panel, mzml):
    _open_all(panel, mzml)
    panel._on_tic_range_changed("sample", 3 / 60, 6 / 60)
    with_bg_peak = panel.spectrum["y"].max()
    panel._on_tic_range_changed("background", 0.0, 2 / 60)
    s = panel.spectrum
    assert "背景" in s["name"] and s["provenance"]["background_scans"] == 3
    near_300 = np.abs(s["mz"] - 300.0) < 0.05
    assert s["y"][near_300].max() == pytest.approx(0.0, abs=1e-6)
    assert s["y"].max() == pytest.approx(with_bg_peak, rel=0.01)
    assert panel.range_window.bg_from.value() == pytest.approx(0.0) and panel.range_window.bg_to.value() == pytest.approx(2 / 60, abs=1e-3)
    panel.settings_window.subtract_check.setChecked(False)
    assert "背景" not in panel.spectrum["name"]


def test_clicking_a_scan_selects_that_scan(panel, mzml):
    _open_all(panel, mzml)
    panel._on_scan_clicked(4.2 / 60)
    assert panel.spectrum["provenance"]["scans"] == 1
    assert panel.range_window.sample_from.value() == pytest.approx(4 / 60, abs=1e-3)


def test_calculation_window_matches_and_overlays(panel, mzml):
    _open_all(panel, mzml)
    panel._on_tic_range_changed("sample", 3 / 60, 6 / 60)
    _calculate(panel)
    header, rows = panel.calc_rows()
    na = [r for r in rows if r[0] == "[M+Na]+" and r[1] == "M"][0]
    assert na[-1] == "検出" and na[3]
    assert {r[-1] for r in rows if r[0] == "[M+H]+"} == {"未検出"}
    assert panel.calc_window.table.rowCount() == len(rows)
    assert "C6H12O6" in panel.calc_window.summary.text()


def test_calculation_without_a_measurement(panel, ctx):
    _calculate(panel)
    header, rows = panel.calc_rows()
    assert rows and all(r[-1] == "計算のみ" for r in rows)
    panel.transfer_calculation()
    assert all(d.plot_type == "Stick" for d in ctx.datasets())
    assert len(ctx.datasets()) == 5


def test_formula_errors_are_reported(panel, ctx):
    _calculate(panel, formula="C6H12Qq")
    assert ctx.messages[-1][0] == "error" and "元素記号" in ctx.messages[-1][2]


def test_spectrum_copies_into_panes(panel, mzml):
    _open_all(panel, mzml)
    panel.copy_spectrum_to_pane()
    panel._on_scan_clicked(4 / 60)
    panel.copy_spectrum_to_pane()
    assert [p.item["kind"] for p in panel.panes[:2]] == ["measured", "measured"]
    assert panel.panes[2].item is None
    assert "10" not in panel.panes[1].item["name"] or panel.panes[1].item["provenance"]["scans"] == 1
    panel.copy_spectrum_to_pane(2)
    assert panel.first_empty_pane() is None
    panel.copy_spectrum_to_pane()                 # 空きがなければ枠を1つ増やす
    assert panel.pane_count() == 4 and panel.panes[3].item is not None
    panel.set_pane_count(8)
    for i in range(4, 8):
        panel.copy_spectrum_to_pane(i)
    panel.copy_spectrum_to_pane()                 # 上限まで埋まっていればお知らせ
    assert panel.pane_count() == 8 and "すべて使われています" in panel.ctx.messages[-1][2]


def test_found_patterns_fill_panes_and_one_item_per_pane(panel, mzml):
    _open_all(panel, mzml)
    panel._on_tic_range_changed("sample", 3 / 60, 6 / 60)
    _calculate(panel, extra="[M+H]+")
    panel.calc_window.table.selectRow(2 * 4)   # [M+Na]+ の M の行(正の標準は 1 付加イオン 2 行: M・M+1)
    panel.pattern_to_pane("[M+Na]+", 0)
    item = panel.panes[0].item
    assert item["kind"] == "calc" and "[M+Na]+" in item["name"]
    assert panel.panes[1].item is None
    panel.calc_window.table.selectRow(0)  # [M+H]+ の行(未検出でも計算パターンは出せる)
    panel.calc_window._send_selected_to_pane()   # 枠を選ばず、空いている枠(2番目)に入る
    assert "[M+H]+" in panel.panes[1].item["name"]


def test_pane_count_spin(panel, mzml):
    _open_all(panel, mzml)
    panel.copy_spectrum_to_pane(0)
    panel.pane_spin.setValue(5)
    assert panel.pane_count() == 5
    panel.pane_spin.setValue(1)
    assert panel.pane_count() == 1 and panel.panes[0].item is not None
    assert panel.settings["pane_count"] == 1


def test_sync_mode_links_only_the_panes(panel, mzml):
    _open_all(panel, mzml)
    panel.copy_spectrum_to_pane(0)
    panel.copy_spectrum_to_pane(1)
    panel.panes[0].set_view((200.0, 250.0))
    assert panel.panes[1].ax.get_xlim() == pytest.approx((200.0, 250.0))
    assert panel.spectrum_plot.ax.get_xlim() != pytest.approx((200.0, 250.0))
    panel.sync_check.setChecked(False)
    panel.panes[0].set_view((210.0, 220.0))
    assert panel.panes[1].ax.get_xlim() == pytest.approx((200.0, 250.0))
    panel.sync_check.setChecked(True)
    assert panel.panes[1].ax.get_xlim() == pytest.approx((210.0, 220.0))


def test_a_new_pane_item_follows_the_synced_range(panel, mzml):
    _open_all(panel, mzml)
    panel.copy_spectrum_to_pane(0)
    panel.panes[0].set_view((200.0, 250.0))
    panel.copy_spectrum_to_pane(1)
    assert panel.panes[1].ax.get_xlim() == pytest.approx((200.0, 250.0))


def test_transfers_add_datasets_with_labels_colors_and_subplot(panel, mzml, ctx):
    _open_all(panel, mzml)
    panel._on_tic_range_changed("sample", 3 / 60, 6 / 60)
    panel.settings_window.subplot_spin.setValue(2)
    panel.settings_window.mz_decimals_spin.setValue(2)
    panel.transfer_tic()
    panel.transfer_spectrum()
    panel.transfer_centroid()
    panel.transfer_centroid(labels_only=True)
    _calculate(panel)
    panel.transfer_calculation()
    datasets = ctx.datasets()
    assert [d.plot_type for d in datasets] == ["Line", "Line", "Stick", "Stick", "Line", "Stick"]
    assert all(d.subplot_target == 1 for d in datasets)
    assert all(d.color.startswith("#") and len(d.color) == 7 for d in datasets)
    tic, spectrum, centroid, labels, calc_profile, calc_sticks = datasets
    assert list(tic.df.columns) == ["時間 (min)", "TIC"]
    assert len(spectrum.df) < len(panel.spectrum["mz"])  # 0 の区間を詰めている
    labeled = [t for t in centroid.df["ラベル"] if t]
    assert labeled and all(len(t.split(".")[1]) == 2 for t in labeled)
    assert labels.linewidth == 0 and labels.show_point_labels
    assert "[M+Na]+" in calc_sticks.name
    assert ctx.undo_descriptions[0].startswith("[MS]")


def test_pane_contents_can_be_transferred(panel, mzml, ctx):
    _open_all(panel, mzml)
    panel._on_tic_range_changed("sample", 3 / 60, 6 / 60)
    panel.copy_spectrum_to_pane(0)
    _calculate(panel)
    panel.pattern_to_pane("[M+Na]+", 0)  # 枠 1 を計算パターンで置き換える
    panel.copy_spectrum_to_pane(1)
    panel.transfer_pane(panel.panes[0])
    panel.transfer_pane(panel.panes[1])
    names = [d.name for d in ctx.datasets()]
    assert any("[M+Na]+" in n for n in names)
    measured = ctx.datasets()[-1].df["m/z"]
    assert measured.min() < 151 and measured.max() > 449  # 実測は全範囲を送る


def test_view_only_transfer_crops_the_spectrum(panel, mzml, ctx):
    _open_all(panel, mzml)
    panel.spectrum_plot.set_view((200.0, 250.0), (0, 100))
    panel.settings_window.view_only_check.setChecked(True)
    panel.transfer_spectrum()
    mz = ctx.datasets()[-1].df["m/z"]
    assert mz.min() >= 200.0 and mz.max() <= 250.0


def test_settings_persist_between_panels(ctx, mzml):
    from mass_spec.panel import MassSpecPanel
    first = MassSpecPanel(ctx)
    first.settings_window.mz_decimals_spin.setValue(3)
    first.settings_window.label_mode_combo.setCurrentIndex(1)
    first.settings_window.view_only_check.setChecked(True)
    first.pane_spin.setValue(4)
    first.sync_check.setChecked(False)
    first.close()
    second = MassSpecPanel(ctx)
    assert second.settings_window.mz_decimals_spin.value() == 3
    assert second.settings["label_mode"] == "none" and second.spectrum_plot.label_mode == "none"
    assert second.spectrum_plot.label_format.mz_decimals == 3
    assert second.panes[0].label_format.mz_decimals == 3
    assert second.settings_window.view_only_check.isChecked()
    assert second.pane_count() == 4 and not second.sync_check.isChecked()
    second.close()


def _fake_d(tmp_path, fail=False):
    d = tmp_path / "measure.d"
    d.mkdir()
    (d / "analysis.baf").write_bytes(b"raw")
    (d / "__main__.py").write_text(FAKE_MSCONVERT, encoding="utf-8")
    (d / "payload.mzML").write_text(mzml_text(run_scans(n=4)), encoding="utf-8")
    if fail:
        (d / "fail").write_text("")
    return d


def test_open_d_converts_once_then_uses_the_cache(panel, ctx, tmp_path):
    # Python にフォルダを渡すと __main__.py が動くので、偽の msconvert として使う
    panel.settings["msconvert_path"] = sys.executable
    d = _fake_d(tmp_path)
    panel.open_d(str(d))
    assert panel.progress_row.isVisibleTo(panel.window_) and panel.cancel_action.isEnabled()
    assert "変換中" in panel.progress_label.text()
    _wait(lambda: panel._process is None)
    assert not panel.progress_row.isVisibleTo(panel.window_)
    assert panel.run_list.count() == 1
    assert panel.run_list.currentItem().text() == "measure"
    calls = (d / "calls.txt").read_text().splitlines()
    assert len(calls) == 1 and "--zlib" in calls[0]
    cache = os.path.join(ctx.data_dir, "mzml_cache")
    assert [f for f in os.listdir(cache) if f.endswith(".mzML")]
    assert not [f for f in os.listdir(cache) if f.endswith(".part")]
    panel.open_d(str(d))
    assert panel._process is None and panel.run_list.count() == 2
    assert len((d / "calls.txt").read_text().splitlines()) == 1


def test_failed_conversion_reports_the_output(panel, ctx, tmp_path):
    panel.settings["msconvert_path"] = sys.executable
    panel.open_d(str(_fake_d(tmp_path, fail=True)))
    _wait(lambda: panel._process is None)
    kind, _title, text = ctx.messages[-1]
    assert kind == "error" and "終了コード 3" in text and "fake failure" in text
    cache = os.path.join(ctx.data_dir, "mzml_cache")
    assert os.listdir(cache) == []


def test_open_d_rejects_other_folders_and_missing_msconvert(panel, ctx, tmp_path, monkeypatch):
    panel.open_d(str(tmp_path))
    assert "フォルダではありません" in ctx.messages[-1][2]
    from mass_spec import convert
    monkeypatch.setattr(convert, "find_msconvert", lambda configured=None: None)
    asked = []
    monkeypatch.setattr(panel, "ask_msconvert", lambda explain=True: asked.append(True))
    panel.open_d(str(_fake_d(tmp_path)))
    assert asked and panel._process is None


def test_broken_mzml_is_reported(panel, ctx, tmp_path):
    bad = tmp_path / "bad.mzML"
    bad.write_text("<mzML>", encoding="utf-8")
    assert panel.open_mzml(str(bad)) is None
    assert ctx.messages[-1][0] == "error"


def test_register_adds_panel_and_help(tmp_path):
    from graphica.plugin.testing import FakeGraphicaPluginAPI

    from mass_spec import HELP_MENU, PANEL_NAME, register
    api = FakeGraphicaPluginAPI(plugin_name="mass_spec")
    register(api)
    assert PANEL_NAME in api.panels
    ctx = FakePluginContext(plugin_name="mass_spec", data_dir=str(tmp_path))
    action = next(a for a in api.menu_actions if a.text == HELP_MENU)
    action.callback(ctx)
    assert "MS ビューアを開く" in ctx.messages[-1][2]
    widget = api.panels[PANEL_NAME]["widget_factory"](ctx)
    assert widget.run_list.count() == 0
    widget.close()


def test_range_fields_live_in_the_detail_window(panel, mzml):
    _open_all(panel, mzml)
    w = panel.range_window
    assert not w.isVisible() and w.parent() is panel
    w.sample_from.setValue(3 / 60)
    w.sample_to.setValue(6 / 60)
    panel.compute_spectrum()
    assert panel.spectrum["provenance"]["scans"] == 4
    assert panel.tic_plot.ranges["sample"] == pytest.approx((3 / 60, 6 / 60))
    panel.reset_sample_range()
    assert panel.spectrum["provenance"]["scans"] == 10
    assert w.sample_to.value() == pytest.approx(9 / 60, abs=1e-3)


def test_run_list_checks_toggle_tics_and_click_focuses(panel, tmp_path):
    from PySide6.QtCore import Qt
    first = panel.open_mzml(write_mzml(tmp_path / "pos.mzML", run_scans(n=10)))
    second = panel.open_mzml(write_mzml(tmp_path / "neg.mzML", run_scans(n=6), polarity="negative"))
    assert panel.run_list.count() == 2 and panel.current_run() is second
    assert first.color != second.color and first.color.startswith("#")
    assert len(panel.tic_plot.lines) == 2
    assert panel.tic_header.plain == "クロマトグラム - neg: TIC −"
    assert panel.spectrum_header.plain == "スペクトル"
    panel.run_list.item(0).setCheckState(Qt.CheckState.Unchecked)
    assert len(panel.tic_plot.lines) == 1
    panel.run_list.setCurrentRow(0)
    assert panel.current_run() is first
    panel.reset_sample_range()
    assert panel.spectrum["run"] is first and panel.spectrum["provenance"]["scans"] == 10
    assert panel.tic_header.plain == "クロマトグラム - pos: TIC +"
    assert panel.pane_header.plain == "比較スペクトル"
    panel.close_current_run()
    assert panel.run_list.count() == 1 and panel.current_run() is second
    panel.close_current_run()
    assert panel.spectrum is None and panel.tic_header.plain == "クロマトグラム"


def test_viewer_lives_in_its_own_window(panel, mzml):
    _open_all(panel, mzml)
    assert panel.content.window() is panel.window_ and panel.window_.isWindow()
    panel.open_window()
    assert panel.window_.isVisible()
    panel.window_.close()
    assert not panel.window_.isVisible()
    panel.open_window()
    assert panel.window_.isVisible() and panel.spectrum is not None and panel.run_list.count() == 1
    menus = [a.text() for a in panel.menu_bar.actions()[1].menu().actions()]
    assert not any("ドック" in m for m in menus)

def test_title_labels_show_name_and_detail(panel, mzml):
    _open_all(panel, mzml)
    assert panel.tic_header.plain == "クロマトグラム - sample: TIC +"
    assert "●" in panel.tic_header.text()
    assert panel.spectrum_header.plain.startswith("スペクトル - sample ")


def test_open_menu_opens_this_tabs_viewer_as_a_window(tmp_path):
    from graphica.plugin.testing import FakeGraphicaPluginAPI

    from mass_spec import OPEN_MENU, PANEL_NAME, register
    api = FakeGraphicaPluginAPI(plugin_name="mass_spec")
    register(api)
    open_action = next(a for a in api.menu_actions if a.text == OPEN_MENU)
    lonely = FakePluginContext(plugin_name="mass_spec", data_dir=str(tmp_path / "a"))
    open_action.callback(lonely)
    assert lonely.messages[-1][0] == "error"
    ctx = FakePluginContext(plugin_name="mass_spec", data_dir=str(tmp_path / "b"))
    other_ctx = FakePluginContext(plugin_name="mass_spec", data_dir=str(tmp_path / "c"))
    viewer = api.panels[PANEL_NAME]["widget_factory"](ctx)
    other = api.panels[PANEL_NAME]["widget_factory"](other_ctx)
    open_action.callback(ctx)
    assert viewer.window_.isVisible()
    assert not other.window_.isVisible()
    viewer.close()
    other.close()


def test_showing_the_panel_does_not_open_the_window(panel):
    # パネルは左端の帯の「プラグイン」ページに入る。ページを選んだだけではウィンドウを出さない
    panel.show()
    for _ in range(5):
        QApplication.processEvents()
    assert panel.isVisible() and not panel.window_.isVisible()
    panel.open_button.click()
    assert panel.window_.isVisible()


def test_page_fits_the_plugin_page_width(panel, mzml):
    from PySide6.QtWidgets import QVBoxLayout, QWidget
    page = QWidget()
    page.setFixedWidth(280)      # 本体の「プラグイン」ページの幅
    QVBoxLayout(page).addWidget(panel)
    run = panel.open_mzml(mzml)
    run.display_name = "a_very_long_measurement_name_without_any_spaces_20261024_negative_mode_001"
    panel._refresh_page()
    page.show()
    for _ in range(5):
        QApplication.processEvents()
    assert panel.width() <= 280
    assert panel.page_current.full_text() == run.display_name
    assert "…" in panel.page_current.text() and panel.page_current.width() <= panel.width()
    assert panel.open_button.width() <= panel.width()
    page.close()


def test_page_summarizes_the_viewer(panel, mzml):
    form = panel.page_form
    assert panel.page_runs.text().startswith("なし")
    assert not form.isRowVisible(panel.page_current) and not form.isRowVisible(panel.page_calc)
    panel.open_mzml(mzml)
    assert panel.page_runs.text() == "1 件" and panel.page_current.full_text() == "sample"
    assert form.isRowVisible(panel.page_current) and "正イオン" in panel.page_current.toolTip()
    assert panel.page_range.text().startswith("未選択")
    panel._on_tic_range_changed("sample", 3 / 60, 6 / 60)
    assert panel.page_range.text() == "0.05–0.10 min、4 スキャン"
    assert panel.page_calc.full_text() == "—"
    _calculate(panel)
    assert panel.page_calc.full_text().startswith("C6H12O6  一致 ") and panel.page_calc.full_text().endswith("/5")
    panel.open_mzml(mzml, display_name="second")
    assert panel.page_runs.text() == "2 件" and panel.page_runs.toolTip() == "sample\nsecond"
    panel.close_current_run()
    panel.close_current_run()
    assert panel.page_runs.text().startswith("なし") and not form.isRowVisible(panel.page_range)


def test_transfers_are_announced_with_a_toast(panel, mzml, monkeypatch):
    from graphica.plugin import ui
    shown = []
    monkeypatch.setattr(ui, "show_toast", lambda widget, text: shown.append((widget, text)))
    _open_all(panel, mzml)
    panel.transfer_tic()
    assert shown and shown[-1][1].startswith("プロットに追加しました: ") and shown[-1][0] is not None

def test_open_d_reads_baf_directly_without_msconvert(panel, ctx, tmp_path):
    from synthetic_baf import peaks_profile, write_baf_d
    d = _fake_d(tmp_path)   # 偽の msconvert も置くが、呼ばれないことを確かめる
    write_baf_d(d, [(t, 1, peaks_profile(3000), 10.0 * t) for t in (1000, 2000, 3000)])
    panel.settings["msconvert_path"] = sys.executable
    panel.open_d(str(d))
    assert panel._process is None and panel.run_list.count() == 1
    assert not (d / "calls.txt").exists()
    assert panel.current_run().path == str(d) and len(panel.current_run().tics()) == 3
    assert panel.run_list.currentItem().text() == "measure"


def test_open_d_falls_back_to_msconvert_for_other_formats(panel, ctx, tmp_path):
    from synthetic_baf import write_baf_d
    d = _fake_d(tmp_path)
    write_baf_d(d, [(1000, 1, [0, 1, 0], 1.0)], declare=False)
    panel.settings["msconvert_path"] = sys.executable
    panel.open_d(str(d))
    assert "msconvert" in panel.last_status
    _wait(lambda: panel._process is None)
    assert (d / "calls.txt").exists() and panel.run_list.count() == 1


def test_baf_importer_returns_the_tic(tmp_path):
    from synthetic_baf import peaks_profile, write_baf_d

    from mass_spec.analyzer import load_baf_file
    d = write_baf_d(tmp_path / "x.d", [(t, 1, peaks_profile(3000), 5.0) for t in (1000, 2000)])
    frame = load_baf_file(os.path.join(d, "analysis.baf"))
    assert list(frame.columns) == ["時間 (min)", "TIC"] and len(frame) == 2
    bad = write_baf_d(tmp_path / "y.d", [(1000, 1, [0, 1], 1.0)], declare=False)
    with pytest.raises(ValueError, match="msconvert"):
        load_baf_file(os.path.join(bad, "analysis.baf"))


def test_old_label_mode_setting_falls_back_to_percent(ctx):
    import json
    os.makedirs(ctx.data_dir, exist_ok=True)
    with open(os.path.join(ctx.data_dir, "settings.json"), "w", encoding="utf-8") as f:
        json.dump({"label_mode": "top", "label_top_n": 10}, f)
    from mass_spec.settings import load_settings
    settings = load_settings(ctx.data_dir)
    assert settings["label_mode"] == "percent" and settings["label_percent"] == 20.0


def test_plugin_windows_do_not_keep_the_app_running(panel):
    from PySide6.QtCore import Qt
    for window in (panel.window_, panel.calc_window, panel.settings_window, panel.range_window):
        assert not window.testAttribute(Qt.WidgetAttribute.WA_QuitOnClose)


def test_transferred_centroid_labels_only_signal_heads(panel, ctx, tmp_path):
    from synthetic import gaussian_peaks, tof_grid
    grid = tof_grid(400.0, 600.0)
    y = gaussian_peaks(grid, [450.0, 451.00335, 452.0067, 500.0], [100.0, 40.0, 25.0, 60.0], 12000)
    path = write_mzml(tmp_path / "iso.mzML", [(0.0, grid, y), (1.0, grid, y)])
    _open_all(panel, path)
    panel.transfer_centroid()
    labels = [t for t in ctx.datasets()[-1].df["ラベル"] if t]
    assert [t[:5] for t in labels] == ["450.0", "500.0"]


def test_menu_bar_stays_inside_the_viewer_window(panel):
    assert not panel.menu_bar.isNativeMenuBar()


def test_viewer_follows_the_theme(panel, mzml, monkeypatch):
    """本体で明暗を替えると(パレットが替わる知らせが届くと)、グラフと題名の色を今のテーマに合わせ直す。"""
    from matplotlib.colors import to_hex
    from PySide6.QtCore import QEvent

    from graphica.plugin import ui
    _open_all(panel, mzml)
    dark = {"surface": "#181B1F", "text_primary": "#E6E9EC", "text_muted": "#69737B", "accent": "#5FB6BE",
            "text_secondary": "#A0A9B1"}
    monkeypatch.setattr(ui, "theme_color", lambda name: dark[name])
    for widget in (panel.tic_plot, panel.spectrum_plot, panel.tic_header):
        QApplication.sendEvent(widget, QEvent(QEvent.Type.PaletteChange))
    assert panel.tic_plot.foreground == "#e6e9ec"
    assert to_hex(panel.spectrum_plot.figure.get_facecolor()) == "#181b1f"
    assert to_hex(panel.spectrum_plot._line.get_color()) == "#e6e9ec"
    assert to_hex(panel.tic_plot._patches["sample"].get_facecolor()) == "#5fb6be"
    assert "#69737b" in panel.tic_header.text()


def _polarity_switching_mzml(tmp_path):
    from synthetic import gaussian_peaks, tof_grid
    grid = tof_grid(150.0, 450.0)
    pos = gaussian_peaks(grid, [350.0], [1000.0], 12000)
    neg = gaussian_peaks(grid, [250.0], [600.0], 12000)
    polarities = ["positive", "negative"] * 4
    scans = [(float(k), grid, pos if p == "positive" else neg) for k, p in enumerate(polarities)]
    path = write_mzml(tmp_path / "pn.mzML", scans, polarity=polarities)
    # 強度は 32 bit で書くので、正解も 32 bit に丸めた最大
    return path, float(np.float32(pos).max()), float(np.float32(neg).max())


def test_polarity_switching_run_averages_one_polarity(panel, tmp_path):
    """M-3: 正負を切り替えた測定は、片方の極性のスキャンだけを平均する。既定は範囲で多い方(同数なら正)。"""
    path, pos_max, neg_max = _polarity_switching_mzml(tmp_path)
    _open_all(panel, path)
    s = panel.spectrum
    assert s["provenance"]["scans"] == 4 and s["provenance"]["polarity"] == 1
    assert s["y"].max() == pytest.approx(pos_max, rel=1e-6)              # 半分にならない
    assert s["y"][np.abs(s["mz"] - 250.0) < 0.05].max() == 0.0           # 負のピークが混ざらない
    assert "正イオン" in panel.spectrum_header.plain
    assert panel.polarity_menu.isEnabled()
    panel.set_polarity(-1)
    s = panel.spectrum
    assert s["provenance"]["scans"] == 4 and s["provenance"]["polarity"] == -1
    assert s["y"].max() == pytest.approx(neg_max, rel=1e-6)
    assert "負イオン" in panel.spectrum_header.plain
    # 背景も同じ極性のスキャンだけ
    panel._on_tic_range_changed("background", 0.0, 1 / 60)
    assert panel.spectrum["provenance"]["background_scans"] == 1
    assert panel.spectrum["y"].max() == pytest.approx(0.0, abs=1e-6)


def test_single_polarity_run_has_no_polarity_choice(panel, mzml):
    _open_all(panel, mzml)
    assert not panel.polarity_menu.isEnabled()
    assert panel.spectrum["provenance"]["scans"] == 10


def test_coarse_profile_file_is_matched_as_profile(panel, tmp_path):
    """M-4: 間隔 0.1、半値幅 0.7 の波形(四重極を想定)。ファイルの「波形」の記載で扱う。"""
    from synthetic import gaussian_peaks
    from mass_spec.chemistry import ion_pattern, parse_adduct, parse_formula
    grid = np.arange(150.0, 450.0, 0.1)
    pattern = ion_pattern(parse_formula("C6H12O6"), parse_adduct("[M+Na]+"))
    y = gaussian_peaks(grid, pattern.mz, pattern.relative * 10.0, 203.0 / 0.7)
    path = write_mzml(tmp_path / "q.mzML", [(0.0, grid, y), (1.0, grid, y)], profile=True)
    _open_all(panel, path)
    assert len(panel.spectrum["peaks"]) <= 6
    _calculate(panel)
    header, rows = panel.calc_rows()
    na = [r for r in rows if r[0] == "[M+Na]+" and r[1] == "M"][0]
    assert na[-1] == "検出"


def test_calculation_only_rows_name_peaks_from_the_true_monoisotopic_peak(panel):
    """M-5: 「計算のみ」の表でも、C14H4Br14O [M]-• の 1296.879 は M+4。"""
    _calculate(panel, formula="C14H4Br14O", preset=2, extra="[M]-•")
    header, rows = panel.calc_rows()
    row = [r for r in rows if r[0] == "[M]-•" and abs(float(r[2]) - 1296.879) < 0.001][0]
    assert row[1] == "M+4" and row[-1] == "計算のみ"


def test_split_centroid_peaks_are_reported_in_the_header(panel, tmp_path):
    """分解能の低い棒のデータ(30 ppm ばらつく)は、既定の 10 ppm では割れるので見出しで知らせる。幅を広げると消える。"""
    rng = np.random.default_rng(5)
    scans = []
    for k in range(10):
        mz = np.array([300.0 * (1 + rng.normal(0, 30e-6)), 400.0 * (1 + rng.normal(0, 30e-6))])
        scans.append((float(k), mz, np.array([1000.0, 500.0])))
    _open_all(panel, write_mzml(tmp_path / "c.mzML", scans, profile=False))
    assert panel.spectrum["centroid"] and panel.spectrum["split_suspected"]
    assert "まとめきれていない" in panel.spectrum_header.plain
    panel.settings_window.merge_ppm_spin.setValue(200.0)
    assert not panel.spectrum["split_suspected"]
    assert "まとめきれていない" not in panel.spectrum_header.plain
    np.testing.assert_allclose(np.sort(panel.spectrum["y"]), [500.0, 1000.0], rtol=1e-6)
