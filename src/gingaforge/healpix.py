# Copyright (C) 2026 東京大学地文研究会天文部; GPL-2.0-or-later
"""空の区画（HEALPix）の番号と、その区画にある天体のGaiaの番号の範囲を求める。

HEALPixは、天球を同じ広さの12個の面に分け、面を縦横2つずつに分けていく区切り方。分けた回数をレベルと呼ぶ。
区画の番号は NESTED 方式で、区画 n を分けた4つの区画の番号は 4n〜4n+3 になる。
Gaiaの天体の番号 source_id は、天体があるレベル12の区画（赤道座標）の番号に 2^35 を掛けた値から始まる。
そのため、番号の範囲を指定すると、1つの区画の天体だけを速く取り出せる。
参考: Górski et al. (2005, ApJ 622, 759)、https://healpix.sourceforge.io/
"""

import numpy as np

from .models import _GALACTIC_AXES

SOURCE_ID_LEVEL = 12
_SOURCE_ID_SHIFT = 35


def _spread_bits(value):
    """2進数の各桁の間に0を1つずつ挟む。"""
    return sum(((value >> bit) & 1) << (2 * bit) for bit in range(SOURCE_ID_LEVEL))


def block_number(longitude, latitude, level):
    """銀経・銀緯（度、同じ形の配列でもよい）の点がある区画の番号。level は 0〜12。"""
    lon, lat = np.radians(longitude), np.radians(latitude)
    galactic = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat) + 0. * lon])
    x, y, z = np.einsum("ij,i...->j...", [[axis.x, axis.y, axis.z] for axis in _GALACTIC_AXES], galactic)
    size = 1 << level  # 面の1辺にある区画の数
    turn = np.arctan2(y, x) * 2 / np.pi % 4.  # 赤経。90度を1とする
    whole = lambda value: np.floor(value).astype(np.int64)

    # 赤道の側（|sin 赤緯| <= 2/3）。右上がりと右下がりの線の、何本目の間にあるかで決まる。
    rising, falling = whole(size * (.5 + turn - .75 * z)), whole(size * (.5 + turn + .75 * z))
    face_rising, face_falling = rising >> level, falling >> level
    face = np.where(face_rising == face_falling, face_rising % 4 + 4,
                    np.where(face_rising < face_falling, face_rising % 4, face_falling % 4 + 8))
    column, row = falling % size, size - 1 - rising % size

    # 極の側。面の中での位置を、極からの距離で測る。
    quarter = np.minimum(whole(turn), 3)
    reach = size * np.sqrt(3. * (1. - np.abs(z)))
    ahead, behind = (np.minimum(whole(part * reach), size - 1) for part in (turn - quarter, 1. - turn + quarter))
    polar, north = np.abs(z) > 2 / 3, z >= 0
    face = np.where(polar, np.where(north, quarter, quarter + 8), face)
    column = np.where(polar, np.where(north, size - 1 - behind, ahead), column)
    row = np.where(polar, np.where(north, size - 1 - ahead, behind), row)
    return (face << (2 * level)) + _spread_bits(column) + 2 * _spread_bits(row)


def source_id_range(level, number):
    """区画にある天体の source_id の範囲 ``(始め, 終わり)``。終わりは含まない。"""
    shift = _SOURCE_ID_SHIFT + 2 * (SOURCE_ID_LEVEL - level)
    return int(number) << shift, (int(number) + 1) << shift
