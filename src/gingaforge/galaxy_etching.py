# Copyright (C) 2026 東京大学地文研究会天文部; GPL-2.0-or-later
"""Gaiaの局所光量を、最小径・金属幅を満たす円形穴、または開口率の画像にする。

穴は個々の恒星ではなく局所的な合計光量の標本。全穴を同じ直径にし、
固定ピッチの候補格子の一部を選ぶことで、原板全体の最小金属幅を保証する。
OHP印刷用の画像（階調・点描）では、セルの必要穴面積をセル面積で割った開口率を、
プリンターの画素に合わせた解像度で描く。
Gaiaの集計ビンの光量は、原板上でビンとセルが重なる面積に比例して分配する。
背景の差し引きや端のフェードなどの光の仕上げは、原板へ分ける前に sky_light で済ませる。
"""

from collections import defaultdict
from array import array
from dataclasses import dataclass
from functools import lru_cache
import math
import random

import numpy as np

from .config import etching_prefix, positive_number
from .models import SpherePosition


def _overlaps(start, end, cell):
    """区間と幅cellのセルの重なりを ``(セル番号, 区間に対する割合)`` で返す。幅0の区間は点として扱う。"""
    low, high = sorted((start, end))
    # セル境界にごく近い端は丸め誤差とみなし、隣のセルにわずかな光量を作らない。
    first = math.floor(low / cell + 1e-9)
    last = max(first, math.ceil(high / cell - 1e-9) - 1)
    if first == last:
        return ((first, 1.),)
    pieces = [(i, min(high, (i + 1) * cell) - max(low, i * cell)) for i in range(first, last + 1)]
    total = sum(length for _, length in pieces)
    return [(i, length / total) for i, length in pieces]


def _bilinear(grid, rows, cols):
    """格子点の値 grid を、行・列の位置 rows・cols（格子点の番号、小数可）で双線形補間する。格子の外は0。"""
    padded = np.pad(grid, 1)
    rows = np.clip(np.asarray(rows, float) + 1, 0, padded.shape[0] - 1)
    cols = np.clip(np.asarray(cols, float) + 1, 0, padded.shape[1] - 1)
    r0 = np.minimum(np.floor(rows).astype(int), padded.shape[0] - 2)
    c0 = np.minimum(np.floor(cols).astype(int), padded.shape[1] - 2)
    dr, dc = (rows - r0)[:, None], (cols - c0)[None, :]
    return ((1 - dr) * ((1 - dc) * padded[np.ix_(r0, c0)] + dc * padded[np.ix_(r0, c0 + 1)])
            + dr * ((1 - dc) * padded[np.ix_(r0 + 1, c0)] + dc * padded[np.ix_(r0 + 1, c0 + 1)]))


def soft_limit(fraction):
    """必要な開口率を100%までに収める。50%まではそのまま、その上は傾きをそろえて100%へなめらかに近づける。

    100%で切り捨てると、いて座などの明るい所が一様な白になって濃淡が消えるため。
    """
    fraction = np.asarray(fraction, float)
    return np.where(fraction > .5, 1. - .5 * np.exp(1. - 2. * fraction), fraction)


def gray_pixels(fraction):
    """開口率（0〜1）を8ビットの階調にする。255が光を通す。"""
    return np.rint(255 * np.clip(fraction, 0, 1)).astype(np.uint8)


def dither_pixels(fraction):
    """開口率（0〜1）を、蛇行順の Floyd–Steinberg 誤差拡散で 0 / 255 の点にする。255が光を通す。

    各画素の誤差を、進む向きの隣へ7、下の行の後ろ・真下・前へ3・5・1の重みで配り、局所的な光量の誤差を点1個分以内に保つ。
    誤差は開口率が0でない画素だけへ配る（重みはその画素の分で割り直す）。背景を引いて黒くした所や枠の外など光のない所に
    点を打たず、光のある所の誤差は画像の端でも捨てない。打たれずに残るのは、最後の行の誤差だけ。
    8ビットに丸めてから拡散すると暗い部分の階調が粗くなるため、浮動小数点のまま扱う。

    点を打つしきい値は、暗い所ほど0.5より下げ、明るい所ほど上げる。一律に0.5とすると、暗い所では点を打つまでに
    1画素あたり平均で点0.2個分ほどの誤差がたまる。そのため画像の始めの数行〜数十行が空になり、たまった分が
    最後の数行に集まって、原板の境目に暗い線と明るい線が並ぶ。下げる量は、たまる誤差の平均がほぼ0になるように決めた。
    """
    height, width = fraction.shape
    darkness = 1. - 2. * fraction
    thresholds = .5 - .38 * darkness * np.abs(darkness)
    pixels = np.zeros((height, width), np.uint8)
    lit = (fraction > 0).tolist()
    following = fraction[0].tolist()
    for row in range(height):
        current, here = following, lit[row]
        if row + 1 < height:
            following, below = fraction[row + 1].tolist(), lit[row + 1]
        else:
            following, below = [0.] * width, [False] * width
        if not any(here):
            continue
        dots, threshold = [0] * width, thresholds[row].tolist()
        step = 1 if row % 2 == 0 else -1
        for x in (range(width) if step == 1 else range(width - 1, -1, -1)):
            value = current[x]
            if value >= threshold[x]:
                dots[x] = 255
                value -= 1.
            if not value:
                continue
            ahead, behind = x + step, x - step
            right = 7 if 0 <= ahead < width and here[ahead] else 0
            right_below = 1 if 0 <= ahead < width and below[ahead] else 0
            straight_below = 5 if below[x] else 0
            left_below = 3 if 0 <= behind < width and below[behind] else 0
            total = right + right_below + straight_below + left_below
            if not total:
                continue
            share = value / total
            if right:
                current[ahead] += right * share
            if right_below:
                following[ahead] += right_below * share
            if straight_below:
                following[x] += straight_below * share
            if left_below:
                following[behind] += left_below * share
        pixels[row] = dots
    return pixels


class _Holes:
    """大量の穴を座標配列で保持し、``(dir, index, x, y)`` として返す。"""
    def __init__(self):
        self.coordinates = array("d")

    def append(self, x, y, region):
        self.coordinates.extend((x, y, region))

    def __len__(self):
        return len(self.coordinates) // 3

    def __iter__(self):
        for i in range(0, len(self.coordinates), 3):
            x, y, region = self.coordinates[i:i + 3]
            yield (*divmod(int(region), 2), x, y)


RENDERS = ("holes", "gray", "dither")


@dataclass(frozen=True)
class EtchingSettings:
    min_diameter_mm: float = 0.02
    min_web_mm: float = 0.02
    cell_mm: float = 0.2
    flux_gain: float = 1.
    seed: int = 0
    scale: float = 1.
    # 描き方。holes: 円形の穴、gray: 開口率の階調画像、dither: 開口率を誤差拡散した点の画像。
    render: str = "holes"
    raster_dpi: float = 1200.
    # 隣り合う原板の像をドームで重ねる銀経の幅（度）。0なら重ねない。
    overlap_deg: float = 0.

    @classmethod
    def from_properties(cls, props):
        prefix = etching_prefix(props)
        diameter = positive_number(props, f"{prefix}.min-hole-diameter-mm", .02)
        web = positive_number(props, f"{prefix}.min-web-mm", .02)
        cell = positive_number(props, f"{prefix}.cell-size-mm", .2)
        gain = positive_number(props, f"{prefix}.flux-gain", 1.)
        scale = positive_number(props, "scale", 1.)
        try:
            seed = int(props.get(f"{prefix}.seed", 0))
        except (ValueError, TypeError) as exc:
            raise ValueError(f"{prefix}.seed: 整数を指定してください。") from exc
        render = props.get(f"{prefix}.render", "holes").strip().lower()
        if render not in RENDERS:
            raise ValueError(f"{prefix}.render: {'・'.join(RENDERS)} のいずれかを指定してください。")
        dpi = positive_number(props, f"{prefix}.raster-dpi", 1200.)
        if not 72 <= dpi <= 2400:
            raise ValueError(f"{prefix}.raster-dpi: 72以上2400以下にしてください。")
        # 穴の候補格子の制約。画像では穴を使わないため検査しない。
        if render == "holes" and cell < diameter + web:
            raise ValueError(f"{prefix}.cell-size-mm は最小穴径＋最小金属幅以上にしてください。")
        if render == "holes" and cell / (diameter + web) > 100:
            raise ValueError("1セルの候補点が多すぎます。cell-size-mm / (穴径+金属幅) <= 100 としてください。")
        overlap = positive_number(props, f"{prefix}.overlap-deg", 0., allow_zero=True)
        if overlap > 20:
            raise ValueError(f"{prefix}.overlap-deg: 20度以下にしてください。")
        return cls(diameter, web, cell, gain, seed, scale, render, dpi, overlap)


class EtchingBuilder:
    def __init__(self, transformer, settings, frame_radius, plates=None):
        """半径 frame_radius の円形枠の内側に穴・画像を置く。

        plates: 穴・画像を作る原板 ``(出力位置, 番号)`` の集合。Noneなら全原板。
        """
        self.transformer = transformer
        self.regions = [region for region in range(len(transformer.LONGITUDE_REGIONS))
                        if plates is None or divmod(region, 2) in plates]
        self.units = {divmod(region, 2) for region in self.regions}
        self.settings = settings
        self.radius = settings.min_diameter_mm * settings.scale / 2
        # 最終寸法における丸め誤差も安全側へ寄せる。
        self.pitch = (settings.min_diameter_mm + settings.min_web_mm) * settings.scale * (1 + 1e-10)
        self.sites_per_side = max(1, math.floor(settings.cell_mm * settings.scale / self.pitch + 1e-8))
        # 穴はセルを候補格子の整数倍にそろえる。画像には候補格子がないため、セル幅をそのまま使う。
        self.cell = (self.sites_per_side * self.pitch if settings.render == "holes"
                     else settings.cell_mm * settings.scale)
        self.quantum_area = math.pi * self.radius ** 2
        self.reference_area = math.pi * transformer.radius ** 2 * settings.flux_gain
        self.frame_radius = frame_radius
        # 各セルに必要な開口面積（mm²）。キーは (出力位置, 番号, セルのx番号, y番号)。
        self.cells = defaultdict(float)
        # 隣り合うビンが共有する角は1回だけ計算する。ビンを銀経の順に足すと、直前の列の角が残っている。
        self._plate_corner = lru_cache(maxsize=1 << 13)(self._plate_corner)

    def add_sample(self, position, relative_flux):
        """点 ``position`` の光量を、その点を含むセルに加える。"""
        if not math.isfinite(relative_flux) or relative_flux < 0:
            raise ValueError("光量は有限の非負値が必要です。")
        for unit, weight in self._units_of(*position.to_galactic()):
            pp = self.transformer.transform_unit(position, *unit)
            key = (*unit, math.floor(pp.xmm / self.cell), math.floor(pp.ymm / self.cell))
            self.cells[key] += self.reference_area * relative_flux * weight

    def add_bin(self, lon_min, lon_max, lat_min, lat_max, relative_flux):
        """銀経・銀緯の範囲（度）に一様に広がる光量を、原板上で重なる面積に比例してセルへ分配する。

        ビンの中心1点に置くと、ビンとセルの大きさの比が整数でないため、セルごとに入る
        ビンの数が変わり（例えば4個と5個）、一様な空にも格子状の縞が出る。
        原板上のビンの像は、各辺の両端の平均で決まる長方形とみなす（ビンが小さいので近似の誤差は小さい）。
        原板を重ねる範囲では、両方の原板へ合計1の重みで分ける。
        """
        if not math.isfinite(relative_flux) or relative_flux < 0:
            raise ValueError("光量は有限の非負値が必要です。")
        for unit, weight in self._units_of((lon_min + lon_max) / 2, (lat_min + lat_max) / 2):
            (x00, y00), (x10, y10), (x01, y01), (x11, y11) = (
                self._plate_corner(unit, lon, lat) for lat in (lat_min, lat_max) for lon in (lon_min, lon_max))
            area = self.reference_area * relative_flux * weight
            for ix, x_fraction in _overlaps((x00 + x10) / 2, (x01 + x11) / 2, self.cell):
                for iy, y_fraction in _overlaps((y00 + y01) / 2, (y10 + y11) / 2, self.cell):
                    self.cells[(*unit, ix, iy)] += area * x_fraction * y_fraction

    def _units_of(self, longitude, latitude):
        """銀経・銀緯（度）を写す原板のうち、作るものと光量の重み。"""
        return [(unit, weight) for unit, weight in
                self.transformer.units_of_galactic(longitude, latitude, self.settings.overlap_deg) if unit in self.units]

    def _plate_corner(self, unit, longitude, latitude):
        """銀経・銀緯（度）の点の原板座標。"""
        pp = self.transformer.transform_unit(SpherePosition.from_galactic(longitude, latitude), *unit)
        return pp.xmm, pp.ymm

    def mean_open_fraction(self, region):
        """範囲 ``(銀経の下端, 上端, 銀緯の下端, 上端)``（度）の平均の開口率。作らない原板にかかる範囲ならNone。

        0.1度おきの点を担当する原板で、その点を含むセルの開口率（頭打ちの後の値）を平均する。
        """
        lon_min, lon_max, lat_min, lat_max = region
        fractions = []
        for lon in np.arange(lon_min + .05, lon_max, .1).tolist():
            for lat in np.arange(lat_min + .05, lat_max, .1).tolist():
                unit = self.transformer.unit_of_galactic(lon, lat)
                if unit not in self.units:
                    return None
                x, y = self._plate_corner(unit, lon, lat)
                fractions.append(self.cells.get((*unit, math.floor(x / self.cell), math.floor(y / self.cell)), 0.)
                                 / self.cell ** 2)
        limited = np.minimum(fractions, 1.) if self.settings.render == "holes" else soft_limit(fractions)
        return float(limited.mean())

    def _candidates(self, unit, ix, iy):
        n = self.sites_per_side
        for j in range(n):
            y = (iy * n + j + .5) * self.pitch
            for i in range(n):
                x = (ix * n + i + .5) * self.pitch
                # 枠外で穴が切れたり、周囲の金属幅が不足するのを避ける。
                margin = self.radius + self.settings.min_web_mm * self.settings.scale
                if math.hypot(x, y) + margin > self.frame_radius:
                    continue
                sp = self.transformer.inverse_transform_unit(x, y, *unit)
                if unit not in dict(self._units_of(*sp.to_galactic())):
                    continue
                yield x, y

    def build(self):
        """穴と、原板ごとの ``{plate, holes, requested_area_mm2, capacity_loss_area_mm2}`` を返す。"""
        holes, plates = _Holes(), []
        for region in self.regions:
            unit = divmod(region, 2)
            rng = random.Random(self.settings.seed + region)
            # 蛇行順の誤差繰越。各セルの誤差は最小穴1個未満、原板全体では半個以内。
            keys = sorted((key for key in self.cells if key[:2] == unit),
                          key=lambda key: (key[3], key[2] if key[3] % 2 == 0 else -key[2]))
            carry = .5
            requested = achievable = 0.
            hole_count = 0
            for key in keys:
                area = self.cells[key]
                requested += area
                candidates = list(self._candidates(unit, key[2], key[3]))
                target = min(area / self.quantum_area, len(candidates))
                achievable += target * self.quantum_area
                number = min(len(candidates), math.floor(target + carry))
                carry += target - number
                rng.shuffle(candidates)
                for x, y in candidates[:number]:
                    holes.append(x, y, region)
                hole_count += number
            plates.append({
                "plate": ("N" if unit[0] == 0 else "S") + str(unit[1]),
                "holes": hole_count, "requested_area_mm2": requested,
                "capacity_loss_area_mm2": max(0., requested - achievable),
            })
        return holes, plates

    def build_raster(self):
        """開口率の画像と、原板ごとの ``{plate, max_open_fraction, open_area_mm2, requested_area_mm2,
        capacity_loss_area_mm2}`` を返す。

        画像は ``(dir, index, pixels, left, top, width, height)`` で、pixels は raster-dpi の uint8（255が光を通す）、
        left・top は原板中心から画像の左上まで、width・height は画像の大きさ（mm）。
        開口率はセルの必要面積をセル面積で割り、``soft_limit`` で100%までに収めた値。収めて減った分を容量不足とする。
        画素の値は、セル中心の開口率を画素中心で双線形補間する。補間の山はセル1個分の面積を持つため、
        画像をセルの範囲から半セル広げて置けば、開口面積の合計は補間の前後で変わらない。
        """
        pixel = 25.4 / self.settings.raster_dpi
        cell_area = self.cell ** 2
        images, plates = [], []
        for region in self.regions:
            unit = divmod(region, 2)
            keys = [key for key in self.cells if key[:2] == unit]
            item = {"plate": ("N" if unit[0] == 0 else "S") + str(unit[1]), "max_open_fraction": 0.,
                    "open_area_mm2": 0., "requested_area_mm2": 0., "capacity_loss_area_mm2": 0.}
            plates.append(item)
            if not keys:
                continue
            ix = np.array([key[2] for key in keys])
            iy = np.array([key[3] for key in keys])
            area = np.array([self.cells[key] for key in keys])
            x0, y0 = ix.min(), iy.min()
            grid = np.zeros((iy.max() - y0 + 1, ix.max() - x0 + 1))
            limited = soft_limit(area / cell_area)
            grid[iy - y0, ix - x0] = limited
            left, top = (x0 - .5) * self.cell, (y0 - .5) * self.cell
            nx = math.ceil((grid.shape[1] + 1) * self.cell / pixel)
            ny = math.ceil((grid.shape[0] + 1) * self.cell / pixel)
            x = left + (np.arange(nx) + .5) * pixel
            y = top + (np.arange(ny) + .5) * pixel
            fraction = _bilinear(grid, (y - top) / self.cell - 1, (x - left) / self.cell - 1)
            fraction[np.hypot(x[None, :], y[:, None]) > self.frame_radius] = 0.
            pixels = (dither_pixels if self.settings.render == "dither" else gray_pixels)(fraction)
            images.append((*unit, pixels, left, top, nx * pixel, ny * pixel))
            item.update(max_open_fraction=float(grid.max()),
                        open_area_mm2=float(pixels.sum(dtype=np.int64)) / 255 * pixel ** 2,
                        requested_area_mm2=float(area.sum()),
                        capacity_loss_area_mm2=float(np.maximum(area - limited * cell_area, 0.).sum()))
        return images, plates
