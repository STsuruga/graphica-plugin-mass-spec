import os
import sys

import numpy as np
import pytest

sys.path.insert(0, os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))

from mass_spec.mzml import MzmlError, read_mzml  # noqa: E402
from mass_spec.spectra import (  # noqa: E402
    LabelFormat, Peak, average_spectrum, compact_zeros, find_peaks, is_centroid_like,
    select_label_peaks, subtract_background,
)
from synthetic import gaussian_peaks, mzml_text, run_scans, tof_grid, write_mzml  # noqa: E402


@pytest.mark.parametrize("options", [
    {},
    {"mz_dtype": "<f4", "int_dtype": "<f8"},
    {"compress": False},
    {"indexed": True},
    {"param_group": True},
    {"time_unit": "minute"},
])
def test_read_mzml_variants(tmp_path, options):
    scans = run_scans(n=4)
    if options.get("time_unit") == "minute":
        scans = [(t / 60.0, mz, y) for t, mz, y in scans]
    path = write_mzml(tmp_path / "a.mzML", scans, **options)
    run = read_mzml(path)
    assert run.name == "a"
    assert len(run.scans) == 4
    np.testing.assert_allclose(run.times(), [0, 1 / 60, 2 / 60, 3 / 60], atol=1e-9)
    assert run.polarity() == 1
    mz, y = run.scans[2].arrays()
    rtol = 1e-6 if options.get("mz_dtype") == "<f4" else 1e-12
    np.testing.assert_allclose(mz, scans[2][1], rtol=rtol)
    np.testing.assert_allclose(y, scans[2][2], rtol=1e-6)
    assert run.scans[0].centroid is False


def test_read_mzml_polarity_and_computed_tic(tmp_path):
    scans = run_scans(n=3)
    run = read_mzml(write_mzml(tmp_path / "n.mzML", scans, polarity="negative", with_tic=False, profile=False))
    assert run.polarity() == -1
    assert run.scans[0].centroid is True
    assert run.tics()[0] == pytest.approx(np.sum(scans[0][2]), rel=1e-5)


def test_read_mzml_rejects_numpress_and_garbage(tmp_path):
    text = mzml_text(run_scans(n=1)).replace("MS:1000574", "MS:1002312", 1)
    path = tmp_path / "np.mzML"
    path.write_text(text, encoding="utf-8")
    with pytest.raises(MzmlError, match="numpress"):
        read_mzml(str(path))
    bad = tmp_path / "bad.mzML"
    bad.write_text("<mzML><run>", encoding="utf-8")
    with pytest.raises(MzmlError):
        read_mzml(str(bad))


def test_scans_in_range_and_progress(tmp_path):
    calls = []
    run = read_mzml(write_mzml(tmp_path / "r.mzML", run_scans(n=120)), progress=lambda a, b: calls.append((a, b)))
    assert calls[-1] == (120, 120)
    assert [s.index for s in run.scans_in_range(3 / 60, 6 / 60)] == [3, 4, 5, 6]
    assert run.nearest_scan(4.4 / 60).index == 4


def test_average_spectrum_by_index_despite_small_grid_shifts(tmp_path):
    run = read_mzml(write_mzml(tmp_path / "r.mzML", run_scans(n=10)))
    mz, y = average_spectrum(run.scans_in_range(3 / 60, 6 / 60))
    grid = tof_grid(150.0, 450.0)
    assert len(mz) == len(grid)
    np.testing.assert_allclose(mz, grid, rtol=1e-6)
    _bg_mz, bg_y = average_spectrum(run.scans_in_range(0, 2 / 60))
    assert y.max() > bg_y.max() * 5


class _Scan:
    """arrays() と、mzML の記載(centroid・極性)だけを持つスキャン。"""

    def __init__(self, mz, y, centroid=None, polarity=1):
        self._a = (np.asarray(mz, float), np.asarray(y, float))
        self.centroid = centroid
        self.polarity = polarity

    def arrays(self):
        return self._a


def _sticks(peaks, **kwargs):
    return _Scan(list(peaks), list(peaks.values()), **kwargs)


def test_average_spectrum_of_profiles_on_other_grids():
    """格子が違う波形は、どのスキャンの点も落とさずに平均する。範囲の外は 0 とみなす。"""
    mz, y = average_spectrum([_Scan([1, 2, 3], [0, 2, 0], centroid=False),
                              _Scan([1.5, 2.5], [4, 4], centroid=False)])
    # 和集合の格子。1 本目は直線でつなぐ(1.5 と 2.5 で 1)。2 本目は 1.5〜2.5 の区間の外を、
    # 間隔 1 つ分の先に省かれた 0 があるとして直線で下げる(1 と 3 で 2)
    np.testing.assert_allclose(mz, [1, 1.5, 2, 2.5, 3])
    np.testing.assert_allclose(y, [(0 + 2) / 2, (1 + 4) / 2, (2 + 4) / 2, (1 + 4) / 2, (0 + 2) / 2])
    with pytest.raises(ValueError):
        average_spectrum([])


@pytest.mark.parametrize("flag", [True, None])
def test_average_of_centroid_scans_keeps_every_stick(flag):
    """M-1: 棒の間を直線でつながない。最初のスキャンに無い棒も残す(点検の報告の再現)。"""
    a = _sticks({200: 50, 300: 1000, 300.5: 5, 301: 200}, centroid=flag)
    b = _sticks({200: 50, 300: 1000, 301: 200, 400: 800}, centroid=flag)
    mz, y = average_spectrum([a, b])
    expected = {200: 50, 300: 1000, 300.5: 2.5, 301: 200, 400: 400}  # 手で: 2スキャンの和 ÷ 2
    np.testing.assert_allclose(mz, list(expected))
    np.testing.assert_allclose(y, list(expected.values()))


def test_average_of_centroid_scans_merges_jitter_within_10_ppm():
    """スキャンごとに数 ppm ずれる棒は1本にまとめる。m/z は強度の重み付き平均、高さは和 ÷ スキャン数。"""
    shifts = [-4, -2, 0, 1, 3, 4]          # ppm
    heights = [90, 100, 110, 100, 95, 105]
    scans = [_sticks({500.0 * (1 + d * 1e-6): h, 600.0: 10}, centroid=True) for d, h in zip(shifts, heights)]
    scans.append(_sticks({600.0: 10}, centroid=True))   # 500 が無いスキャン
    mz, y = average_spectrum(scans)
    weighted = sum(500.0 * (1 + d * 1e-6) * h for d, h in zip(shifts, heights)) / sum(heights)
    np.testing.assert_allclose(mz, [weighted, 600.0], rtol=1e-12)
    np.testing.assert_allclose(y, [sum(heights) / 7, 10.0])


def test_average_of_one_centroid_scan_keeps_close_sticks_apart():
    scan = _sticks({500.0: 10, 500.003: 20, 700.0: 5}, centroid=True)   # 500 と 500.003 は 6 ppm
    mz, y = average_spectrum([scan])
    np.testing.assert_allclose(mz, [500.0, 500.003, 700.0])
    np.testing.assert_allclose(y, [10, 20, 5])


def test_merge_width_of_centroid_sticks_can_be_changed():
    a = _sticks({500.0: 100}, centroid=True)
    b = _sticks({500.01: 100}, centroid=True)    # 20 ppm 離れている
    assert len(average_spectrum([a, b])[0]) == 2
    mz, y = average_spectrum([a, b], merge_ppm=30.0)
    np.testing.assert_allclose(mz, [500.005])
    np.testing.assert_allclose(y, [100.0])


def test_centroid_sticks_are_taken_within_the_width_around_the_strong_stick():
    """強い棒を起点に、中心から ±10 ppm の中の棒をまとめる。外の棒は別の棒になる。"""
    ppm_height = [(-8.0, 50.0), (0.0, 100.0), (8.0, 50.0), (16.0, 20.0)]
    scans = [_sticks({500.0 * (1 + d * 1e-6): h}, centroid=True) for d, h in ppm_height]
    mz, y = average_spectrum(scans)
    # 手で: -8・0・+8 の重み付き平均は 0 ppm、16 ppm(中心から外)は別
    np.testing.assert_allclose(mz, [500.0, 500.0 * (1 + 16e-6)], rtol=1e-12)
    np.testing.assert_allclose(y, [200.0 / 4, 20.0 / 4])


def _noisy_scans(rng, n_scans, sd_ppm, n_noise, peaks=((300.0, 1000.0),)):
    scans = []
    for _ in range(n_scans):
        mz = [c * (1 + rng.normal(0, sd_ppm * 1e-6)) for c, _h in peaks] + list(rng.uniform(290, 310, n_noise))
        y = [h for _c, h in peaks] + list(rng.uniform(1, 10, n_noise))
        scans.append(_Scan(mz, y, centroid=True))
    return scans


def test_noise_sticks_do_not_split_or_join_the_peak():
    """近くに雑音の棒(高さ 1〜10)があっても、ピークは1本のまま。雑音はピークに足されない。"""
    rng = np.random.default_rng(7)
    for _ in range(20):
        scans = _noisy_scans(rng, 50, 3.0, 60)
        mz, y = average_spectrum(scans)
        peak_mz = np.array([s.arrays()[0][0] for s in scans])
        i = int(np.argmax(y))
        assert y[i] == pytest.approx(1000.0, rel=1e-12)              # 全スキャンの 1000 だけの平均
        assert mz[i] == pytest.approx(peak_mz.mean(), rel=1e-12)      # 高さが同じなので単純平均
        assert np.sort(y)[-2] <= 10.0                                 # 割れた残りが無い


def test_two_close_peaks_wider_apart_than_the_width_stay_apart():
    """15 ppm 離れた2本(幅 10 ppm より広い)は、ずれがあっても混ぜない。"""
    rng = np.random.default_rng(3)
    scans = _noisy_scans(rng, 50, 2.0, 0, peaks=((500.0, 1000.0), (500.0 * (1 + 15e-6), 300.0)))
    mz, y = average_spectrum(scans)
    np.testing.assert_allclose(y, [1000.0, 300.0])
    np.testing.assert_allclose(mz, [500.0, 500.0 * (1 + 15e-6)], atol=500.0 * 1e-6)


def test_scan_order_does_not_change_the_average():
    rng = np.random.default_rng(11)
    scans = _noisy_scans(rng, 30, 4.0, 40)
    mz, y = average_spectrum(scans)
    for _ in range(3):
        shuffled = [scans[i] for i in rng.permutation(len(scans))]
        mz2, y2 = average_spectrum(shuffled)
        np.testing.assert_array_equal(mz2, mz)
        np.testing.assert_array_equal(y2, y)


def test_split_peak_is_reported_when_the_width_is_too_narrow():
    """30 ppm ばらつく棒(分解能の低い装置)は 10 ppm では割れるので知らせる。幅を広げれば1本になり、知らせない。"""
    from mass_spec.spectra import average_with_info
    rng = np.random.default_rng(5)
    scans = _noisy_scans(rng, 10, 30.0, 0)
    _mz, y, info = average_with_info(scans)
    assert info["centroid"] and info["split_suspected"] and y.max() < 1000.0
    mz, y, info = average_with_info(scans, merge_ppm=150.0)
    assert not info["split_suspected"]
    np.testing.assert_allclose(y, [1000.0])
    # ばらつきが小さく、雑音があるだけなら知らせない
    _mz, _y, info = average_with_info(_noisy_scans(rng, 10, 2.0, 60))
    assert not info["split_suspected"]


def test_jittered_centroid_scans_give_one_stick_per_peak():
    """スキャンごとのずれが標準偏差 3 ppm でも、ピーク 1 つは棒 1 本(高さは半分に割れない)。"""
    rng = np.random.default_rng(1)
    centers = np.array([150.0, 151.003, 300.0, 600.0, 900.0, 1200.0])
    scans = [_sticks(dict(zip(centers * (1 + rng.normal(0, 3e-6, len(centers))), [100.0] * len(centers))),
                     centroid=True) for _ in range(50)]
    mz, y = average_spectrum(scans)
    assert len(mz) == len(centers)
    np.testing.assert_allclose(mz, centers, rtol=3e-6)
    np.testing.assert_allclose(y, 100.0)


def _zero_suppressed(grid, y, shift_ppm=0.0):
    keep = y > 0
    return _Scan(grid[keep] * (1 + shift_ppm * 1e-6), y[keep], centroid=False)


def test_average_of_zero_suppressed_profiles_keeps_peaks_missing_from_the_first_scan():
    """M-2: 0 の点を省いた波形。試料が2スキャン目から出ても消さない。0 を省かずに平均した値と同じになる。"""
    grid = tof_grid(150.0, 450.0)
    background = gaussian_peaks(grid, [300.0], [50.0], 12000)
    ion = gaussian_peaks(grid, [350.0], [1000.0], 12000)
    full = [background + (ion if k >= 1 else 0.0) for k in range(5)]
    expected = np.mean(full, axis=0)            # 0 を省かない平均(正解)
    mz, y = average_spectrum([_zero_suppressed(grid, f) for f in full])
    index = np.searchsorted(grid, mz)
    np.testing.assert_allclose(grid[index], mz, rtol=1e-12)
    np.testing.assert_allclose(y, expected[index], rtol=1e-9, atol=1e-9)
    peaks = find_peaks(mz, y, min_height=1.0, centroid=False)
    top = max(peaks, key=lambda p: p.height)
    assert top.mz == pytest.approx(350.0, abs=350.0 * 2e-6)
    assert top.height == pytest.approx(800.0, rel=0.01)   # 4/5 × 1000(頂点は補間)


def test_average_of_zero_suppressed_profiles_on_drifting_grids():
    """格子がスキャンごとに数 ppm ずれ、0 も省いた波形(FT の装置の mzML など)。"""
    grid = tof_grid(300.0, 400.0)
    scans = []
    for k in range(5):
        shifted = grid * (1 + 3.0 * k * 1e-6)    # 格子だけをずらす。ピークの位置は 350 のまま
        y = gaussian_peaks(shifted, [320.0], [100.0], 12000)
        if k >= 1:
            y = y + gaussian_peaks(shifted, [350.0], [1000.0], 12000)
        keep = y > 0
        scans.append(_Scan(shifted[keep], y[keep], centroid=False))
    mz, y = average_spectrum(scans)
    assert len(mz) < 1.5 * len(grid)             # スキャンの数だけ点が増えない
    peaks = find_peaks(mz, y, min_height=1.0, centroid=False)
    big = max(peaks, key=lambda p: p.height)
    assert big.mz == pytest.approx(350.0, abs=350.0 * 3e-6)
    assert big.height == pytest.approx(800.0, rel=0.03)
    small = max((p for p in peaks if abs(p.mz - 320.0) < 0.1), key=lambda p: p.height)
    assert small.height == pytest.approx(100.0, rel=0.03)
    # 2つのピークの間(どのスキャンも 0)に値を作らない
    between = (mz > 330.0) & (mz < 345.0)
    assert not np.any(y[between] > 0)


def test_coarse_profile_from_the_file_is_not_treated_as_centroid(tmp_path):
    """M-4: 間隔 0.1、半値幅 0.7 の波形(四重極を想定)。ファイルの「波形」の記載を使う。"""
    from mass_spec import spectra
    grid = np.arange(400.0, 600.0, 0.1)
    y = gaussian_peaks(grid, [500.0], [1000.0], 500.0 / 0.7)
    run = read_mzml(write_mzml(tmp_path / "q.mzML", [(0.0, grid, y)], profile=True))
    scans = run.ms1_scans()
    centroid = spectra.scans_are_centroid(scans)
    assert centroid is False
    mz, yy = average_spectrum(scans)
    peaks = find_peaks(mz, yy, min_height=1.0, centroid=centroid)
    assert len(peaks) == 1
    assert peaks[0].mz == pytest.approx(500.0, abs=0.01)
    assert peaks[0].fwhm == pytest.approx(0.7, rel=0.05)


def test_centroid_flag_comes_from_the_file_then_from_the_spacing(tmp_path):
    from mass_spec import spectra
    grid = tof_grid(150.0, 450.0)
    assert spectra.scans_are_centroid([_Scan(grid, grid * 0, centroid=True)]) is True
    assert spectra.scans_are_centroid([_Scan([100.0, 101.0, 105.0], [1, 1, 1], centroid=False)]) is False
    # 記載が無ければ点の間隔で決める
    assert spectra.scans_are_centroid([_Scan(grid, grid * 0)]) is False
    assert spectra.scans_are_centroid([_Scan([100.0, 101.0, 105.0], [1, 1, 1])]) is True


def test_scans_of_one_polarity():
    """M-3: 正負を切り替えた測定は、片方の極性のスキャンだけを平均する。"""
    from mass_spec import spectra
    scans = [_Scan([1.0], [1.0], polarity=p) for p in (1, -1, 1, -1, 1)]
    assert spectra.majority_polarity(scans) == 1
    assert spectra.majority_polarity(scans[1:4]) == -1
    assert spectra.majority_polarity(scans[:2]) == 1          # 同数なら正
    assert [s.polarity for s in spectra.scans_of_polarity(scans, -1)] == [-1, -1]
    assert spectra.scans_of_polarity(scans, 0) == scans         # 0 は分けない


def test_subtract_background_of_centroid_sticks():
    from mass_spec import spectra
    mz = np.array([300.0, 400.0, 500.0])
    y = np.array([100.0, 50.0, 30.0])
    bg_mz = np.array([300.0 * (1 + 3e-6), 450.0])   # 300 は 3 ppm ずれて同じ棒、450 は試料に無い
    bg_y = np.array([40.0, 999.0])
    np.testing.assert_allclose(spectra.subtract_background(mz, y, bg_mz, bg_y, centroid=True), [60, 50, 30])


def test_subtract_background_does_not_bridge_omitted_zeros():
    """背景が 0 を省いた波形でも、省いた区間に値を作らない。"""
    grid = tof_grid(300.0, 400.0)
    bg = gaussian_peaks(grid, [320.0, 380.0], [100.0, 100.0], 12000)
    bg[bg < 5.0] = 0.0      # 裾を切った波形。省いた区間の両端は 5 前後
    keep = bg > 0
    sample = gaussian_peaks(grid, [350.0], [500.0], 12000) + bg
    result = subtract_background(grid, sample, grid[keep], bg[keep])
    np.testing.assert_allclose(result, sample - bg, atol=1e-9)


def test_subtract_background_and_clip():
    mz = np.array([1.0, 2.0, 3.0])
    np.testing.assert_allclose(subtract_background(mz, [5, 1, 3], mz, [1, 2, 1]), [4, 0, 2])
    np.testing.assert_allclose(subtract_background(mz, [5, 1, 3], mz, [1, 2, 1], clip_negative=False), [4, -1, 2])
    # 背景の点の続く区間の外は、間隔 1 つ分の先の 0 へ直線で下げ、それより外は 0
    np.testing.assert_allclose(subtract_background(mz, [5, 1, 3], [0.5, 1.5], [2, 2]), [3, 0, 3])
    np.testing.assert_allclose(subtract_background(mz, [5, 1, 3], [0.5, 1.0], [2, 2]), [3, 1, 3])


def test_compact_zeros_keeps_the_shape():
    mz = np.arange(10.0)
    y = np.array([0, 0, 0, 1, 2, 0, 0, 0, 0, 0.0])
    cx, cy = compact_zeros(mz, y)
    np.testing.assert_array_equal(cx, [0, 2, 3, 4, 5, 9])
    np.testing.assert_allclose(np.interp(mz, cx, cy), y)


def test_find_peaks_on_a_coarse_tof_grid():
    grid = tof_grid(400.0, 600.0)
    centers = [450.123456, 500.2, 550.3]
    y = gaussian_peaks(grid, centers, [100.0, 50.0, 10.0], 12000)
    peaks = find_peaks(grid, y, min_height=1.0)
    assert len(peaks) == 3
    for p, c in zip(peaks, centers):
        assert (p.mz - c) / c * 1e6 == pytest.approx(0.0, abs=1.0)
        assert p.resolution == pytest.approx(12000, rel=0.15)
    assert peaks[0].height == pytest.approx(100.0, rel=0.02)


def test_find_peaks_treats_sparse_data_as_centroid():
    mz = np.array([100.0, 101.0, 102.0, 150.0])
    y = np.array([10.0, 5.0, 0.0, 3.0])
    assert is_centroid_like(mz, y)
    peaks = find_peaks(mz, y)
    assert [p.mz for p in peaks] == [100.0, 101.0, 150.0]


def test_select_label_peaks():
    peaks = [Peak(100.0, 10, 0.01, 0), Peak(100.02, 9, 0.01, 1), Peak(200.0, 5, 0.01, 2),
             Peak(300.0, 1, 0.01, 3), Peak(400.0, 0.1, 0.01, 4)]
    assert [p.mz for p in select_label_peaks(peaks, top_n=3)] == [100.0, 200.0, 300.0]
    assert [p.mz for p in select_label_peaks(peaks, top_n=None, min_relative=20)] == [100.0, 200.0]
    assert [p.mz for p in select_label_peaks(peaks, x_range=(150, 450), top_n=1)] == [200.0]
    assert [p.mz for p in select_label_peaks(peaks, top_n=1, pinned=[399.9])] == [100.0, 400.0]


def test_label_format():
    assert LabelFormat(mz_decimals=2).label(523.24512) == "523.25"
    assert LabelFormat(mz_decimals=4, intensity="relative").label(523.24512, 50, 200) == "523.2451 (25.0%)"
    assert LabelFormat(mz_decimals=1, intensity="absolute", intensity_decimals=2).label(1.0, 12345, 1) == "1.0 (1.23e+04)"
    assert LabelFormat(ppm_decimals=2).ppm(-1.234) == "-1.23 ppm"


def test_isotope_clusters_group_signals():
    from mass_spec.spectra import cluster_heads, isotope_clusters
    peaks = [Peak(450.0, 100, 0.05, 0), Peak(451.0034, 30, 0.05, 1), Peak(452.0068, 5, 0.05, 2),
             Peak(500.0, 60, 0.05, 3), Peak(500.30, 50, 0.05, 4),             # 0.3 離れは別のシグナル
             Peak(600.0, 40, 0.05, 5), Peak(600.5017, 45, 0.05, 6),           # 2 価の同位体
             Peak(700.0, 50, 0.05, 7), Peak(701.998, 49, 0.05, 8)]            # Br の M+2
    groups = [[p.mz for p in c] for c in isotope_clusters(peaks)]
    assert groups == [[450.0, 451.0034, 452.0068], [500.0], [500.30], [600.0, 600.5017], [700.0, 701.998]]
    assert [p.mz for p in cluster_heads(peaks)] == [450.0, 500.0, 500.30, 600.5017, 700.0]
