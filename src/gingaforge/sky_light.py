# Copyright (C) 2026 東京大学地文研究会天文部; GPL-2.0-or-later
"""Gaiaの光量の地図を、原板に写す空の光に仕上げる。

原板へ分ける前に空の地図の上で計算するので、原板の境目で明るさが食い違わず、作らない原板があっても結果は変わらない。
地図は ``[銀緯, 銀経]`` の配列で、銀経は320度から0度を通って120度まで、銀緯は-20度から20度まで。

1. 星の光: G帯の光量を、星の色を使って、V帯や暗い所で働く目（暗所視）の明るさに直す。
2. 拡散光: 星の光が塵で散乱された光を、ぼかした星の光の一定割合として足す。
3. 背景の差し引き: 天の川の外側にあたる明るさを引き、明るい所の明るさが変わらないように戻す。
4. 細かい構造: 数度より細かい明暗を、暗い星だけの光の明暗に置き換える。
5. 端のフェード: 担当領域の端へ向けて光量を0にする。
"""

from dataclasses import dataclass
import math

import numpy as np

from .config import etching_prefix, positive_number
from .galaxy_geometry import LATITUDE_LIMIT, SKY_LONGITUDES

# 明るさの測り方と、光量の地図の列。
BANDS = {"scotopic": "flux_scotopic", "v": "flux_v", "g": "flux"}
# 拡散光を作るときに星の光をぼかす標準偏差（度）。
DIFFUSE_SIGMA_DEG = 3.
# 背景より明るいかを決めるときに空をぼかす標準偏差（度）。1個の星や細い構造だけで判定が変わらないようにする。
SMOOTHING_SIGMA_DEG = .6
# 空全体で暗い方からこの割合（%）にあたる明るさを、背景とみなす。2026年に投影機へ実装した版と同じ値。
# V帯の星の光で約22.6等/平方秒角になり、Pannekoekの眼視観測で天の川の外縁とされた明るさ（22.58等）にほぼ一致する。
BACKGROUND_PERCENTILE = 40.
# 空全体で暗い方からこの割合（%）にあたる明るい所は、背景を引いても明るさを変えない。
# gaia-ohp.properties の設定で、原板ごとの開口面積が2026年の実装版とほぼ同じになるように決めた値。
BRIGHT_PERCENTILE = 92.
# 細かい構造に使う暗い星の光で、暗い方からこの割合（%）にあたる明るさを黒とする。暗黒帯の芯が灰色に浮かないようにする。
STRUCTURE_BLACK_PERCENTILE = 1.

# 見え方を確かめる場所 ``(銀経の下端, 上端, 銀緯の下端, 上端)``（度）。先頭を明るさの基準にする。
CHECK_REGIONS = {
    "はくちょう座の星の雲": (64., 76., 2., 6.),
    "いて座の星の雲": (0., 3., -5., -2.),
    "いて座のM24付近": (12., 14., -2., -1.),
    "たて座の星の雲": (25., 29., -4., -2.),
    "わし座の南側": (28., 36., -6., -2.),
    "わし座の暗黒帯": (28., 36., 2., 6.),
    "はくちょう座の暗黒帯": (78., 86., 0., 3.),
    "北の石炭袋": (90., 94., 2., 5.),
    "ケフェウス座": (100., 105., 0., 4.),
}


@dataclass(frozen=True)
class LightSettings:
    band: str = "scotopic"
    # 拡散光の、星の光に対する割合。推定の光なので、指定がなければ足さない。
    diffuse_fraction: float = 0.
    # 背景を引く量。1なら背景の明るさをそのまま引き、0なら引かない。
    background_subtract: float = 0.
    # 銀経120度・320度と、銀緯±20度へ光量を落とすフェードの幅（度）。0ならフェードしない。
    fade_width_deg: float = 0.
    fade_latitude_width_deg: float = 0.
    # この幅（度）より細かい明暗を、暗い星だけの光から取る。0なら全部の星の光をそのまま使う。
    structure_scale_deg: float = 0.

    @classmethod
    def from_properties(cls, props):
        prefix = etching_prefix(props)
        band = props.get(f"{prefix}.band", "scotopic").strip().lower()
        if band not in BANDS:
            raise ValueError(f"{prefix}.band: {'・'.join(BANDS)} のいずれかを指定してください。")
        return cls(band, *(positive_number(props, f"{prefix}.{key}", 0., allow_zero=True) for key in (
            "diffuse-fraction", "background-subtract", "fade.width-deg", "fade.latitude-width-deg",
            "structure-scale-deg")))


@dataclass(frozen=True)
class SkyLight:
    """仕上げた空の光。明るさの単位は、基準等級の星が1平方度あたり何個分か。"""
    sky: np.ndarray  # 差し引き・フェードの前の明るさ（星の光と拡散光の合計）
    plate: np.ndarray  # 原板に写す明るさ
    black_level: float  # 差し引いた明るさ

    def bins(self):
        """光のあるビンを ``(銀経の下端, 上端, 銀緯の下端, 上端, 光量)`` で、銀経の順に返す。角度は度。"""
        longitudes, latitudes = (edges.tolist() for edges in _edges(self.plate.shape))
        for i, column in enumerate((self.plate * _solid_angle(self.plate.shape)).T.tolist()):
            for j, flux in enumerate(column):
                if flux > 0:
                    yield longitudes[i], longitudes[i + 1], latitudes[j], latitudes[j + 1], flux


def _edges(shape):
    """地図のビンの境目 ``(銀経, 銀緯)``（度）。"""
    return (np.linspace(*SKY_LONGITUDES, shape[1] + 1),
            np.linspace(-LATITUDE_LIMIT, LATITUDE_LIMIT, shape[0] + 1))


def _solid_angle(shape):
    """ビンの立体角（平方度）。銀緯だけで決まるので ``[銀緯, 1]`` の配列で返す。"""
    longitudes, latitudes = _edges(shape)
    return ((longitudes[1] - longitudes[0]) * np.degrees(np.diff(np.sin(np.radians(latitudes)))))[:, None]


def _blur(grid, sigma_deg):
    """標準偏差 sigma_deg（度）のガウス関数でぼかす。地図の端では、地図の中だけの重み付き平均にする。"""
    sigma = sigma_deg * grid.shape[0] / (2 * LATITUDE_LIMIT)

    def weights(size):
        w = np.exp(-.5 * (np.subtract.outer(np.arange(size), np.arange(size)) / sigma) ** 2)
        return w / w.sum(axis=1, keepdims=True)

    return weights(grid.shape[0]) @ grid @ weights(grid.shape[1]).T


def star_light(gaia, band):
    """各ビンの星の光量を band の明るさに直す。

    色の分からない星は、同じビンの星の平均の色とみなす。色の分かる星が1つもないビンでは、空全体の平均の色とみなす。
    """
    flux, colored, weighted = gaia["flux"], gaia["flux_color"], gaia[BANDS[band]]
    if band == "g":
        return flux
    average = weighted.sum() / colored.sum() if colored.any() else 1.
    return flux * np.divide(weighted, colored, out=np.full(flux.shape, average), where=colored > 0)


def subtract_background(brightness, amount):
    """背景の明るさの amount 倍を引き、``(残りの明るさ, 引いた明るさ)`` を返す。

    引いた残りの割合は、ぼかした明るさから決めて、元の明るさに掛ける。背景より暗い所では、明るい星も含めて0になる。
    天の川まで暗くならないよう、BRIGHT_PERCENTILE の明るさが引く前と同じになる倍率を、空全体に一律に掛ける。
    """
    if not amount:
        return brightness, 0.
    smooth = _blur(brightness, SMOOTHING_SIGMA_DEG)
    background, bright = np.percentile(smooth, [BACKGROUND_PERCENTILE, BRIGHT_PERCENTILE]).tolist()
    black = amount * background
    if black >= bright:
        raise ValueError("背景の差し引き: 引く明るさが、天の川の明るい所の明るさ以上です。background-subtract を下げてください。")
    gain = np.divide(np.maximum(smooth - black, 0.), smooth, out=np.zeros(smooth.shape), where=smooth > 0)
    return brightness * gain * bright / (bright - black), black


def replace_structure(brightness, faint, scale_deg):
    """brightness の scale_deg（度）より細かい明暗を、暗い星だけの光 faint の明暗に置き換える。

    暗い星は数が多いので粒に見えず、多くは塵の雲より遠くにあるので、暗黒帯がくっきり写る。
    scale_deg の幅でならした明るさは brightness とほぼ同じに保つので、天の川の明るさの配分と外側の黒さは変わらない。
    """
    structure = np.maximum(faint - np.percentile(faint, STRUCTURE_BLACK_PERCENTILE), 0.)
    if not structure.any():
        raise ValueError("細かい構造に使う暗い星の光がありません。galaxy.gaia.structure-limit を faint-limit より小さくしてください。")
    broad = _blur(structure, scale_deg)
    return structure * np.divide(_blur(brightness, scale_deg), broad, out=np.zeros(broad.shape), where=broad > 0)


def fade_gain(distance, width):
    """担当領域の端から distance（度）離れた所の光量に掛ける倍率。端で0、width 以上離れると1。

    t をフェード内の位置（0〜1）として smoothstep(t)³ とする。smoothstep で両端の傾きを0にし、
    フェードの始まりと終わりに境目が見えないようにする。見た目の明るさは光量のほぼ3乗根に比例する
    （CIE明度 L*、暗所のスティーブンスのべき法則）ため、3乗すると、光量ではなく見た目の明るさが
    smoothstep で変わる。光量に比例させて下げると、0の手前まで明るく見えて端が切れたように見える。
    """
    distance = np.asarray(distance, float)
    if not width:
        return np.ones(distance.shape)
    t = np.clip(distance / width, 0., 1.)
    return (t * t * (3. - 2. * t)) ** 3


def finish_light(gaia, settings):
    """光量の地図 gaia（``gaia_catalog.load_sky`` の戻り値）を settings に従って仕上げ、SkyLight を返す。"""
    shape = gaia["flux"].shape
    stars = star_light(gaia, settings.band) / _solid_angle(shape)
    sky = stars + settings.diffuse_fraction * _blur(stars, DIFFUSE_SIGMA_DEG) if settings.diffuse_fraction else stars
    plate, black = subtract_background(sky, settings.background_subtract)
    if settings.structure_scale_deg:
        plate = replace_structure(plate, gaia["flux_faint"] / _solid_angle(shape), settings.structure_scale_deg)
    longitudes, latitudes = ((edges[:-1] + edges[1:]) / 2 for edges in _edges(shape))
    west, east = SKY_LONGITUDES
    # フェードは差し引きの後に掛ける。先に掛けると、暗くした端が背景の明るさに混ざる。
    plate = (plate * fade_gain(np.minimum(longitudes - west, east - longitudes), settings.fade_width_deg)
             * fade_gain(LATITUDE_LIMIT - np.abs(latitudes), settings.fade_latitude_width_deg)[:, None])
    return SkyLight(sky, plate, black)


def mean_brightness(brightness, region):
    """明るさの地図の、範囲 ``(銀経の下端, 上端, 銀緯の下端, 上端)``（度）の平均。"""
    step = 2 * LATITUDE_LIMIT / brightness.shape[0]
    start = round((region[0] - SKY_LONGITUDES[0]) % 360. / step)
    columns = slice(start, start + round((region[1] - region[0]) / step))
    rows = slice(round((region[2] + LATITUDE_LIMIT) / step), round((region[3] + LATITUDE_LIMIT) / step))
    return float(np.average(brightness[rows, columns].mean(axis=1), weights=_solid_angle(brightness.shape)[rows, 0]))


def surface_magnitude(brightness, reference, band):
    """明るさ（reference 等の星が1平方度あたり何個分か）を、1平方秒角あたりの等級に直す。0以下は無限大（真っ暗）。

    暗所視とV帯の重みは BP−RP = 1 の星で1なので、その星の V − G = 0.214（Riello et al. 2021 の変換式）を足す。
    """
    if brightness <= 0:
        return math.inf
    return reference + (0. if band == "g" else .214) - 2.5 * math.log10(brightness / 3600. ** 2)
