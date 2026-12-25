"""スペクトルの平均・背景の差し引き・ピーク検出・ラベル。GUI にも Graphica 本体にも依存しない。"""
from bisect import bisect_left, bisect_right
from dataclasses import dataclass

import numpy as np

# 点の番号ごとに平均してよい、スキャン間の m/z の格子のずれの上限(ppm)。
# micrOTOF の実測では 0.4 ppm 以下で、点の間隔(約 20 ppm)より十分小さい。
GRID_TOLERANCE_PPM = 2.0
# 半値を探す片側の点数の上限。micrOTOF の profile では半値全幅は 2〜6 点。上限が無いと、
# 持ち上がったベースライン上の極大ごとに数万点を歩いて、読み込みが 10 秒を超えた。
FWHM_SEARCH_POINTS = 100
# 棒(centroid)のスキャンを平均するとき、同じピークとしてまとめる幅(ppm)。2026-12-25 にユーザーと決めた既定。
# 強い棒から順に起点にし、中心から ±この幅の中で、各スキャンから1本ずつ取ってまとめる。
# TOF の棒のスキャンごとのずれ(標準偏差 2〜3 ppm)はまとまり、1 Da 離れた同位体はまとまらない。
CENTROID_MERGE_PPM = 10.0
# まとめた後、強い棒(最大のこの割合以上)のすぐ近く(±この倍の幅)に、別のスキャンだけから来たそれなりの棒
# (強い棒のこの割合以上)が残っていれば、1つのピークがまとめきれずに割れた疑いとして知らせる。
SPLIT_STRONG_FRACTION = 0.05
SPLIT_NEIGHBOR_WIDTHS = 3.0
SPLIT_NEIGHBOR_FRACTION = 0.02
# 中心を取り直す回数の上限
MERGE_RECENTER = 10
# 波形の点の間隔が、近くの典型的な間隔のこの倍より広ければ、0 の点が省かれた区間とみなす。
GAP_FACTOR = 2.5
# 典型的な間隔(中央値)をとる、前後の点の数。
SPACING_WINDOW = 21


def scans_are_centroid(scans):
    """スキャンが棒(centroid)か。mzML の「centroid / profile」の記載を使い、記載が無いときだけ点の間隔で決める。"""
    flags = {getattr(s, "centroid", None) for s in scans}
    if flags == {True}:
        return True
    if flags == {False}:
        return False
    for scan in scans:
        mz, y = scan.arrays()
        if len(mz):
            return is_centroid_like(mz, y)
    return False


def majority_polarity(scans):
    """スキャンで多い方の極性(+1 / -1)。同数なら +1。極性の記載が無ければ 0。"""
    pos = sum(1 for s in scans if getattr(s, "polarity", 0) == 1)
    neg = sum(1 for s in scans if getattr(s, "polarity", 0) == -1)
    if pos == 0 and neg == 0:
        return 0
    return 1 if pos >= neg else -1


def scans_of_polarity(scans, polarity):
    """polarity(+1 / -1)のスキャンだけ。0 なら分けない。"""
    if not polarity:
        return list(scans)
    return [s for s in scans if getattr(s, "polarity", 0) == polarity]


def average_spectrum(scans, centroid=None, merge_ppm=CENTROID_MERGE_PPM):
    """スキャンの平均スペクトル (m/z, 強度)。中身は average_with_info を見る。"""
    mz, y, _info = average_with_info(scans, centroid, merge_ppm)
    return mz, y


def average_with_info(scans, centroid=None, merge_ppm=CENTROID_MERGE_PPM):
    """スキャンの平均スペクトル (m/z, 強度, 情報)。centroid が None ならスキャンの記載(無ければ点の間隔)で決める。

    - 波形(profile): 点数が同じで格子のずれが小さければ点の番号ごとに平均する。そうでなければ、全スキャンの点を
      合わせた格子で平均する。各スキャンは点の続く区間の中だけ直線でつなぎ、区間の外(省かれた 0 や測定範囲の外)は 0。
    - 棒(centroid): 強い棒から順に起点にし、中心から ±merge_ppm の中で各スキャンからいちばん強い棒を1本ずつ取って
      まとめる(中心は取った棒の重み付き平均に取り直す)。m/z は強度で重み付けした平均、強度は和 ÷ スキャン数。
      棒の間を直線でつながない。
    情報: {"centroid": 棒か, "split_suspected": 棒のとき、1つのピークがまとめきれずに割れた疑いがあるか}。
    """
    if not scans:
        raise ValueError("平均するスキャンがありません")
    arrays = [tuple(np.asarray(a, dtype=float) for a in scan.arrays()) for scan in scans]
    if centroid is None:
        centroid = scans_are_centroid(scans)
    if centroid:
        mz, y, split = _average_sticks(arrays, merge_ppm)
        return mz, y, {"centroid": True, "split_suspected": split}
    mz, y = _average_profiles(arrays)
    return mz, y, {"centroid": False, "split_suspected": False}


def _same_grid(mz, ref_mz):
    return (len(mz) == len(ref_mz) and len(mz) > 0
            and np.max(np.abs(mz - ref_mz) / ref_mz) * 1e6 <= GRID_TOLERANCE_PPM)


def _average_profiles(arrays):
    ref_mz, ref_y = arrays[0]
    if all(_same_grid(mz, ref_mz) for mz, _y in arrays[1:]):
        # 同じ格子(micrOTOF の .d など)。点の番号ごとに平均する
        mz_sum = ref_mz.copy()
        y_sum = ref_y.copy()
        for mz, y in arrays[1:]:
            mz_sum += mz
            y_sum += y
        return mz_sum / len(arrays), y_sum / len(arrays)
    spacing = _spacing_model(max(arrays, key=lambda a: len(a[0]))[0])
    grid = _merged_grid([mz for mz, _y in arrays], spacing)
    total = np.zeros(len(grid))
    for mz, y in arrays:
        total += resample_profile(grid, mz, y, spacing)
    return grid, total / len(arrays)


def _spacing_model(mz):
    """m/z ごとの典型的な点の間隔を返す関数。点の続く区間が多数派なら、省かれた区間の影響を受けない(中央値)。"""
    mz = np.asarray(mz, dtype=float)
    if len(mz) < 2:
        return lambda x: np.full(np.shape(x), np.inf)
    d = np.diff(mz)
    centers = (mz[1:] + mz[:-1]) / 2
    if len(d) >= SPACING_WINDOW:
        half = SPACING_WINDOW // 2
        padded = np.pad(d, half, mode="edge")
        typical = np.median(np.lib.stride_tricks.sliding_window_view(padded, SPACING_WINDOW), axis=1)
    else:
        typical = np.full(len(d), np.median(d))
    return lambda x: np.interp(x, centers, typical)


def _merged_grid(mz_list, spacing):
    """全スキャンの点を合わせた格子。間隔の半分より近い点(同じ位置の点、少しずれた格子)は1点にまとめる。"""
    points = np.sort(np.concatenate([m for m in mz_list if len(m)]))
    if len(points) == 0:
        return points
    half = 0.5 * spacing(points)
    gap = np.diff(points)
    starts = np.r_[True, gap >= half[1:]]
    group = np.cumsum(starts) - 1
    # 鎖のようにつながって間隔の半分より長くなったまとまりは、始まりからの距離で分ける
    first = points[starts][group]
    sub = np.floor((points - first) / half).astype(np.int64)
    key = group.astype(np.int64) * (int(sub.max()) + 1) + sub
    _uniq, inverse, counts = np.unique(key, return_inverse=True, return_counts=True)
    return np.bincount(inverse, weights=points) / counts


def resample_profile(grid, mz, y, spacing=None):
    """波形を grid の上の値にする。点の続く区間の中は直線でつなぐ。

    0 の点を省いた波形とみなし、区間の端の先には、典型的な間隔 1 つ分の先に省かれた 0 の点があるとして
    直線で 0 へ下げる。それより外(省かれた区間の中、測定範囲の外)は 0。
    """
    grid = np.asarray(grid, dtype=float)
    mz = np.asarray(mz, dtype=float)
    y = np.asarray(y, dtype=float)
    out = np.zeros(len(grid))
    if len(mz) == 0 or len(grid) == 0:
        return out
    if spacing is None:
        spacing = _spacing_model(mz)
    if len(mz) > 1:
        gap = np.diff(mz) > GAP_FACTOR * spacing((mz[1:] + mz[:-1]) / 2)
        i = np.clip(np.searchsorted(mz, grid, side="right") - 1, 0, len(mz) - 2)
        inside = (grid >= mz[i]) & (grid <= mz[i + 1]) & ~gap[i]
        out[inside] = np.interp(grid[inside], mz, y)
    else:
        inside = grid == mz[0]
        out[inside] = y[0]
    rest = ~inside
    if np.any(rest):
        g = grid[rest]
        j = np.searchsorted(mz, g)
        left = np.clip(j - 1, 0, len(mz) - 1)
        right = np.clip(j, 0, len(mz) - 1)
        nearest = np.where(np.abs(g - mz[left]) <= np.abs(mz[right] - g), left, right)
        step = spacing(mz[nearest])
        with np.errstate(invalid="ignore", divide="ignore"):
            weight = np.clip(1.0 - np.abs(g - mz[nearest]) / step, 0.0, 1.0)
        out[rest] = np.where(np.isfinite(weight), weight, 0.0) * y[nearest]
    return out


def _merge_sticks(mz, y, scan_id, merge_ppm):
    """m/z の昇順の棒をまとめ、まとまりの番号(棒ごと)を返す。

    隣との間が merge_ppm より広いところで区切った区間は互いに影響しないので、区間ごとに処理する。
    同じスキャンの棒が無く、幅が merge_ppm 以内の区間はそのまま1つのまとまり。それ以外は _merge_greedy。
    """
    n = len(mz)
    if n == 0:
        return np.zeros(0, dtype=np.int64)
    rel = merge_ppm * 1e-6
    starts = np.r_[True, np.diff(mz) > rel * mz[1:]]
    bounds = np.r_[np.nonzero(starts)[0], n]
    group = np.cumsum(starts) - 1
    first = bounds[:-1]
    last = bounds[1:] - 1
    simple = (mz[last] - mz[first]) <= rel * mz[first]
    order = np.lexsort((scan_id, group))
    dup = (group[order][1:] == group[order][:-1]) & (scan_id[order][1:] == scan_id[order][:-1])
    simple[group[order][1:][dup]] = False
    result = group.astype(np.int64).copy()
    next_id = len(first)
    for g in np.nonzero(~simple)[0]:
        lo, hi = bounds[g], bounds[g + 1]
        local = _merge_greedy(mz[lo:hi], y[lo:hi], scan_id[lo:hi], rel)
        # 区間の最初のまとまりは番号 g をそのまま使い、残りに新しい番号を付ける
        result[lo:hi] = np.where(local == 0, g, next_id + local - 1)
        next_id += int(local.max())
    _keys, inverse = np.unique(result, return_inverse=True)
    return inverse


def _merge_greedy(mz, y, scan_id, rel):
    """強い棒から順に起点にし、中心から ±rel(相対)の中で、まだ使っていない棒を各スキャンから1本ずつ取る。

    各スキャンからは、いちばん強い棒(同じ強さなら中心に近い棒)を取る。取った棒の重み付き平均を中心にして
    取り直す。取り直しで起点が窓から外れたら、起点は次の回にもう一度起点にする。
    スキャンの順番には左右されない(同じ強さの起点は m/z の小さい方から)。
    窓の中の棒は数本なので、numpy ではなく素の Python で回す(numpy の呼び出しの手間の方が大きい)。
    """
    mzl, yl, sl = mz.tolist(), y.tolist(), scan_id.tolist()
    assigned = [-1] * len(mzl)
    cluster = 0
    for seed in np.lexsort((mz, -y)).tolist():
        while assigned[seed] < 0:
            center = mzl[seed]
            picked = None
            for _ in range(MERGE_RECENTER):
                best = {}
                for i in range(bisect_left(mzl, center * (1 - rel)), bisect_right(mzl, center * (1 + rel))):
                    if assigned[i] >= 0:
                        continue
                    b = best.get(sl[i])
                    if b is None or yl[i] > yl[b] or (yl[i] == yl[b] and abs(mzl[i] - center) < abs(mzl[b] - center)):
                        best[sl[i]] = i
                if not best:
                    break
                picked = list(best.values())
                weight = sum(yl[i] for i in picked)
                new_center = sum(mzl[i] * yl[i] for i in picked) / weight if weight > 0 else center
                moved = abs(new_center - center)
                center = new_center
                if moved <= center * rel * 1e-3:
                    break
            if picked is None:
                picked = [seed]
            for i in picked:
                assigned[i] = cluster
            cluster += 1
    return np.array(assigned, dtype=np.int64)


def _split_suspected(center, total, group, scan_id, merge_ppm):
    """強いまとまりのすぐ近くに、別のスキャンだけから来たそれなりのまとまりがあるか(1つのピークが割れた疑い)。"""
    if len(total) < 2 or np.max(total) <= 0:
        return False
    order = np.argsort(group, kind="stable")
    sorted_scans = scan_id[order]
    cuts = np.r_[0, np.nonzero(np.diff(group[order]))[0] + 1, len(order)]
    cache = {}

    def scans_of(c):
        if c not in cache:
            cache[c] = set(sorted_scans[cuts[c]:cuts[c + 1]].tolist())
        return cache[c]

    by_mz = np.argsort(center)
    sorted_center = center[by_mz]
    for c in np.nonzero(total >= SPLIT_STRONG_FRACTION * np.max(total))[0]:
        width = SPLIT_NEIGHBOR_WIDTHS * merge_ppm * 1e-6 * center[c]
        lo, hi = np.searchsorted(sorted_center, [center[c] - width, center[c] + width])
        for other in by_mz[lo:hi]:
            if other == c or total[other] < SPLIT_NEIGHBOR_FRACTION * total[c]:
                continue
            if not (scans_of(c) & scans_of(other)):
                return True
    return False


def _average_sticks(arrays, merge_ppm):
    n = len(arrays)
    mz = np.concatenate([a[0] for a in arrays]) if arrays else np.zeros(0)
    y = np.concatenate([a[1] for a in arrays]) if arrays else np.zeros(0)
    scan_id = np.concatenate([np.full(len(a[0]), i) for i, a in enumerate(arrays)])
    keep = y != 0
    mz, y, scan_id = mz[keep], y[keep], scan_id[keep]
    order = np.lexsort((scan_id, y, mz))
    mz, y, scan_id = mz[order], y[order], scan_id[order]
    group = _merge_sticks(mz, y, scan_id, merge_ppm)
    if len(group) == 0:
        return np.zeros(0), np.zeros(0), False
    total = np.bincount(group, weights=y)
    weighted = np.bincount(group, weights=y * mz)
    plain = np.bincount(group, weights=mz) / np.bincount(group)
    with np.errstate(invalid="ignore", divide="ignore"):
        center = np.where(total > 0, weighted / np.where(total > 0, total, 1.0), plain)
    split = n > 1 and _split_suspected(center, total, group, scan_id, merge_ppm)
    by_mz = np.argsort(center, kind="stable")
    return center[by_mz], total[by_mz] / n, bool(split)


def subtract_background(mz, y, bg_mz, bg_y, clip_negative=True, centroid=False, merge_ppm=CENTROID_MERGE_PPM):
    """背景のスペクトルを試料に合わせて引く。

    波形は背景を試料の格子に合わせる(点の続く区間の外は 0)。棒は merge_ppm 以内でいちばん近い背景の棒を引く。
    """
    mz, y, bg_mz, bg_y = (np.asarray(a, dtype=float) for a in (mz, y, bg_mz, bg_y))
    if centroid:
        bg = np.zeros(len(mz))
        if len(bg_mz) and len(mz):
            order = np.argsort(bg_mz)
            bmz, by = bg_mz[order], bg_y[order]
            j = np.searchsorted(bmz, mz)
            left = np.clip(j - 1, 0, len(bmz) - 1)
            right = np.clip(j, 0, len(bmz) - 1)
            nearest = np.where(np.abs(mz - bmz[left]) <= np.abs(bmz[right] - mz), left, right)
            close = np.abs(bmz[nearest] - mz) <= mz * merge_ppm * 1e-6
            bg[close] = by[nearest][close]
    elif len(bg_mz) == len(mz) and np.allclose(bg_mz, mz, rtol=GRID_TOLERANCE_PPM * 1e-6, atol=0):
        bg = bg_y
    else:
        bg = resample_profile(mz, bg_mz, bg_y)
    result = y - bg
    if clip_negative:
        result = np.clip(result, 0.0, None)
    return result


def compact_zeros(mz, y):
    """0 が続く区間の内側の点を省く(ピークの裾の 0 は残す)。線で描いた形は変わらない。"""
    y = np.asarray(y)
    if len(y) < 3:
        return np.asarray(mz), y
    zero = y == 0
    inner = zero.copy()
    inner[1:] &= zero[:-1]
    inner[:-1] &= zero[1:]
    inner[0] = inner[-1] = False
    keep = ~inner
    return np.asarray(mz)[keep], y[keep]


@dataclass
class Peak:
    mz: float           # 頂点の m/z(ガウスの3点補間)
    height: float       # 頂点の強度
    fwhm: float         # 半値全幅(求められなければ nan)
    index: int          # 元の配列での最大点の番号

    @property
    def resolution(self):
        return self.mz / self.fwhm if self.fwhm and np.isfinite(self.fwhm) and self.fwhm > 0 else float("nan")


def is_centroid_like(mz, y):
    """棒のスペクトル(点の間隔がピークの幅より広い)らしいか。"""
    mz = np.asarray(mz, dtype=float)
    if len(mz) < 3:
        return True
    rel = np.diff(mz) / mz[1:]
    return float(np.median(rel)) > 1e-4


def _apex(mz, y, i):
    """最大点とその両隣から、ガウス(対数の放物線)で頂点を補間する。"""
    if 0 < i < len(y) - 1 and y[i - 1] > 0 and y[i + 1] > 0 and y[i] > 0:
        a, b, c = np.log(y[i - 1]), np.log(y[i]), np.log(y[i + 1])
        denom = a - 2 * b + c
        if denom < 0:
            offset = 0.5 * (a - c) / denom
            if abs(offset) <= 1:
                step = (mz[i + 1] - mz[i - 1]) / 2
                x = mz[i] + offset * step
                h = np.exp(b - 0.25 * (a - c) * offset)
                return float(x), float(h)
    return float(mz[i]), float(y[i])


def _fwhm(mz, y, i, height, max_points=FWHM_SEARCH_POINTS):
    """半値全幅。半値まで下がらないピーク(持ち上がったベースライン上など)は nan。"""
    half = height / 2.0
    lo = i
    while lo > 0 and y[lo] > half and i - lo < max_points:
        lo -= 1
    hi = i
    while hi < len(y) - 1 and y[hi] > half and hi - i < max_points:
        hi += 1
    if y[lo] > half or y[hi] > half:
        return float("nan")
    left = np.interp(half, [y[lo], y[lo + 1]], [mz[lo], mz[lo + 1]])
    right = np.interp(half, [y[hi], y[hi - 1]], [mz[hi], mz[hi - 1]])
    return float(right - left)


def find_peaks(mz, y, min_height=0.0, centroid=None):
    """ピークの一覧(m/z の昇順)。centroid が None なら点の間隔から判断する(ファイルの記載があれば渡す)。"""
    mz = np.asarray(mz, dtype=float)
    y = np.asarray(y, dtype=float)
    if len(mz) == 0:
        return []
    if centroid is None:
        centroid = is_centroid_like(mz, y)
    if centroid:
        idx = np.nonzero((y > 0) & (y >= min_height))[0]
        return [Peak(float(mz[i]), float(y[i]), float("nan"), int(i)) for i in idx]
    if len(y) < 3:
        return []
    # 頂点が平らな場合も1つのピークにするため、左は >、右は >= で比べる
    core = (y[1:-1] > y[:-2]) & (y[1:-1] >= y[2:]) & (y[1:-1] > 0) & (y[1:-1] >= min_height)
    peaks = []
    for i in np.nonzero(core)[0] + 1:
        x, h = _apex(mz, y, i)
        peaks.append(Peak(x, h, _fwhm(mz, y, i, y[i]), int(i)))
    return peaks


def centroid_arrays(peaks):
    return (np.array([p.mz for p in peaks], dtype=float),
            np.array([p.height for p in peaks], dtype=float))


def select_label_peaks(peaks, x_range=None, top_n=10, min_relative=None, min_separation_ppm=500.0, pinned=()):
    """ラベルを付けるピーク。表示範囲の中で強い順に選び、近すぎるものは強い方を残す。

    top_n と min_relative(表示範囲の最大に対する %)はどちらか一方でも両方でもよい。pinned の m/z に最も近いピークは必ず入れる。
    """
    candidates = [p for p in peaks if x_range is None or x_range[0] <= p.mz <= x_range[1]]
    if not candidates:
        return []
    base = max(p.height for p in candidates)
    ordered = sorted(candidates, key=lambda p: p.height, reverse=True)
    chosen = []
    for target in pinned:
        near = min(candidates, key=lambda p: abs(p.mz - target))
        if near not in chosen:
            chosen.append(near)
    for p in ordered:
        if top_n is not None and len(chosen) >= top_n + len(pinned):
            break
        if min_relative is not None and p.height < base * min_relative / 100.0:
            break
        if any(abs(p.mz - q.mz) / q.mz * 1e6 < min_separation_ppm for q in chosen):
            continue
        chosen.append(p)
    return sorted(chosen, key=lambda p: p.mz)


ISOTOPE_SPACING = 1.00335


def isotope_clusters(peaks, charges=(1, 2, 3), tolerance=0.015, tolerance_ppm=10.0):
    """m/z の差が同位体の間隔(n × 1.003 / z、n = 1, 2)で続くピークを1つのシグナルにまとめる。

    n = 2 は M+1 がしきい値より小さい Cl・Br の M+2 のため。隣り合うピークどうしだけを比べる。
    """
    clusters = []
    for p in sorted(peaks, key=lambda q: q.mz):
        if clusters:
            last = clusters[-1][-1]
            gap = p.mz - last.mz
            tol = tolerance + last.mz * tolerance_ppm * 1e-6
            if any(abs(gap - n * ISOTOPE_SPACING / z) <= tol for z in charges for n in (1, 2)):
                clusters[-1].append(p)
                continue
        clusters.append([p])
    return clusters


def cluster_heads(peaks, **kwargs):
    """各シグナルでいちばん強いピーク。"""
    return [max(c, key=lambda p: p.height) for c in isotope_clusters(peaks, **kwargs)]


@dataclass
class LabelFormat:
    mz_decimals: int = 4
    intensity: str = "none"     # "none" / "relative" / "absolute"
    intensity_decimals: int = 1
    ppm_decimals: int = 1

    def mz(self, value):
        return f"{value:.{self.mz_decimals}f}"

    def ppm(self, value):
        return f"{value:+.{self.ppm_decimals}f} ppm"

    def label(self, mz, height=None, base=None):
        text = self.mz(mz)
        if self.intensity == "relative" and height is not None and base:
            text += f" ({height / base * 100:.{self.intensity_decimals}f}%)"
        elif self.intensity == "absolute" and height is not None:
            text += f" ({height:.{max(self.intensity_decimals, 1)}e})"
        return text
