# Copyright (C) 2026 東京大学地文研究会天文部; GPL-2.0-or-later
"""Gaia DR3の光量の地図を取得して読む。ネットワーク取得は明示指定時だけ行う。

ESA TAPで銀経・銀緯ビンごとに集計した光量をキャッシュし、検証してから読み込む。
集計は恒星数ではなく SUM(10**(-0.4*(G-reference)))。暗い星だけの合計も一緒に取り、暗黒帯などの細かい構造に使う。
星の色（BP−RP）の重みを付けた合計は、暗い所で働く目（暗所視）やV帯の明るさに直すために使う。
参考: https://www.cosmos.esa.int/web/gaia-users/archive/programmatic-access
"""

from concurrent.futures import ThreadPoolExecutor
import csv
import gzip
import hashlib
import json
import math
import os
from pathlib import Path
import ssl
import tempfile
import time
import urllib.error
import urllib.parse
import urllib.request
import xml.etree.ElementTree as ET
from dataclasses import dataclass

import numpy as np

from .config import positive_number
from .galaxy_geometry import LATITUDE_LIMIT, SKY_LONGITUDES

TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
# 1回に集計する区画の大きさ（度）と、同時に実行するジョブの数。
# 匿名のジョブは約60秒で打ち切られるため、空を小さく分ける。それでも打ち切られた区画は自動で2つに分ける。
TILE_DEG = 10
PARALLEL_JOBS = 4

# G帯の光量を、星の色 C = BP−RP から別の感度の明るさに直す重み exp(a0 + a1 C + a2 C² + a3 C³ + a4 C⁴) の a1〜a4。
# Masana et al. (2021, MNRAS 501, 5443) の表1。a0 は、C = 1 の星の重みが1になるように決める。
COLOR_WEIGHTS = {
    "flux_scotopic": (-.201, -.2284, .02308, -8.216e-4),
    "flux_v": (.02864, -.20573, .017942, -5.444e-4),
}
# flux: 全天体のG帯の光量、flux_faint: そのうち structure-limit より暗い天体の分、flux_color: 色の分かる天体の分、
# ほか: 色の分かる天体に重みを付けた合計。
FLUX_COLUMNS = ("flux", "flux_faint", "flux_color", *COLOR_WEIGHTS)
CSV_COLUMNS = ["l", "b", "source_count", *FLUX_COLUMNS]


class _TimeLimitExceeded(RuntimeError):
    """ESA側の実行時間の制限で、ジョブが打ち切られた。"""


@dataclass(frozen=True)
class GaiaSettings:
    path: Path
    bright: float = 7.5
    faint: float = 21.0
    reference: float = 7.5
    sky_step: float = 0.1
    # この等級より暗い星の光を、細かい構造のために別に集計する。
    structure: float = 17.0

    @classmethod
    def from_properties(cls, props, config_directory):
        path = Path(props.get("galaxy.gaia.input", "source/gaia"))
        if not path.is_absolute():
            path = Path(config_directory) / path
        bright = positive_number(props, "galaxy.gaia.bright-limit", 7.5, allow_zero=True)
        faint = positive_number(props, "galaxy.gaia.faint-limit", 21.)
        reference = positive_number(props, "galaxy.gaia.reference-magnitude", 7.5, allow_zero=True)
        step = positive_number(props, "galaxy.gaia.sky-bin-deg", 0.1)
        if not bright < faint <= 21 or reference > 21:
            raise ValueError("Gaia等級は 0 <= bright-limit < faint-limit <= 21 としてください。")
        structure = positive_number(props, "galaxy.gaia.structure-limit", min(max(17., bright), faint), allow_zero=True)
        if not bright <= structure <= faint:
            raise ValueError("galaxy.gaia.structure-limit: bright-limit 以上、faint-limit 以下にしてください。")
        if not 0.05 <= step <= 1. or not math.isclose(round(TILE_DEG / step) * step, TILE_DEG):
            raise ValueError(f"galaxy.gaia.sky-bin-deg: {TILE_DEG}度を等分する0.05〜1度を指定してください。")
        return cls(path, bright, faint, reference, step, structure)

    @property
    def shape(self):
        """光量の地図の ``(銀緯のビン数, 銀経のビン数)``。"""
        return (round(2 * LATITUDE_LIMIT / self.sky_step),
                round((SKY_LONGITUDES[1] - SKY_LONGITUDES[0]) / self.sky_step))

    def tiles(self):
        """空全体を重なりなく覆う区画 ``(銀経のビンの始め, 終わり, 銀緯のビンの始め, 終わり)`` のリスト。終わりは含まない。"""
        rows, columns = self.shape
        size = round(TILE_DEG / self.sky_step)
        return [(i, i + size, j, j + size) for i in range(0, columns, size) for j in range(0, rows, size)]

    def tile_edges(self, tile):
        """区画の ``(銀経の下端, 上端, 銀緯の下端, 上端)``（度）。銀経は0度以上、360度以下。"""
        i0, i1, j0, j1 = tile
        start = SKY_LONGITUDES[0] + i0 * self.sky_step
        turn = 360. if start >= 360. - 1e-9 else 0.
        return tuple(round(edge, 9) + 0. for edge in (
            start - turn, SKY_LONGITUDES[0] + i1 * self.sky_step - turn,
            j0 * self.sky_step - LATITUDE_LIMIT, j1 * self.sky_step - LATITUDE_LIMIT))

    def provenance(self):
        return {
            "format_version": 3, "catalogue": "gaiadr3.gaia_source",
            "bright_exclusive": self.bright, "faint_inclusive": self.faint, "structure_exclusive": self.structure,
            "reference_magnitude": self.reference, "sky_bin_deg": self.sky_step,
            "longitudes": list(SKY_LONGITUDES), "latitude_limit": LATITUDE_LIMIT,
            "color_weights": {name: list(weights) for name, weights in COLOR_WEIGHTS.items()},
        }


def build_query(settings, tile):
    """区画の全該当星の光量を、天球上のビンごとに集計する。TOP・ランダムな間引きは使わない。"""
    step = settings.sky_step
    lon_min, lon_max, lat_min, lat_max = settings.tile_edges(tile)
    flux = f"POWER(10.0, -0.4 * (phot_g_mean_mag - {settings.reference:.12g}))"
    weighted = "".join(
        f",\nSUM({flux} * EXP({-sum(weights):.9g}"
        + "".join(f" {weight:+.9g} * POWER(bp_rp, {power})" for power, weight in enumerate(weights, 1))
        + f")) AS {name}" for name, weights in COLOR_WEIGHTS.items())
    return (
        f"SELECT FLOOR(l / {step:.12g}) AS lon_bin, FLOOR((b + {LATITUDE_LIMIT:.12g}) / {step:.12g}) AS lat_bin,\n"
        f"COUNT(*) AS source_count, SUM({flux}) AS flux,\n"
        # 等級の差は100より小さいので、CEILING は structure-limit より暗い天体で1、ほかの天体で0になる。
        f"SUM({flux} * CEILING((phot_g_mean_mag - {settings.structure:.12g}) / 100.0)) AS flux_faint,\n"
        # 色のない天体は bp_rp がNULLなので、和に入らない。
        f"SUM({flux} + 0 * bp_rp) AS flux_color{weighted}\n"
        "FROM gaiadr3.gaia_source\n"
        f"WHERE l >= {lon_min:.12g} AND l < {lon_max:.12g} AND b >= {lat_min:.12g} AND b < {lat_max:.12g}\n"
        f"AND phot_g_mean_mag > {settings.bright:.12g} AND phot_g_mean_mag <= {settings.faint:.12g}\n"
        "GROUP BY lon_bin, lat_bin"
    )


def file_sha256(path):
    digest = hashlib.sha256()
    with open(path, "rb") as stream:
        for chunk in iter(lambda: stream.read(1024 * 1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def load_sky(settings):
    """キャッシュを確かめて、光量の地図 ``{列名: [銀緯, 銀経] の配列}`` を返す。

    銀経は320度から0度を通って120度まで、銀緯は-20度から20度までを、集計幅ごとに並べる。
    列は FLUX_COLUMNS。manifestの条件・チェックサムと、区画が空全体をちょうど1回ずつ覆うことを照合する。
    """
    path = settings.path
    manifest_path = path / "manifest.json"
    if not manifest_path.is_file():
        raise FileNotFoundError(
            f"Gaiaキャッシュがありません: {path}\n"
            "同じ設定で --download-gaia を付けて実行してください。"
        )
    manifest = json.loads(manifest_path.read_text(encoding="utf-8"))
    if manifest.get("selection") != settings.provenance() or not manifest.get("complete"):
        raise ValueError("Gaiaキャッシュの等級・集計幅・領域・形式が設定と一致しません。--download-gaia で再取得してください。")
    covered = np.zeros(settings.shape, int)
    for entry in manifest["files"]:
        i0, i1, j0, j1 = entry["bins"]
        covered[j0:j1, i0:i1] += 1
        if file_sha256(path / entry["name"]) != entry["sha256"]:
            raise ValueError(f"Gaiaキャッシュのチェックサムが一致しません: {entry['name']}")
    if not (covered == 1).all():
        raise ValueError("Gaiaキャッシュの区画が、空全体をちょうど1回ずつ覆っていません。")
    sky = {name: np.zeros(settings.shape) for name in FLUX_COLUMNS}
    for entry in manifest["files"]:
        i0, i1, j0, j1 = entry["bins"]
        with gzip.open(path / entry["name"], "rt", encoding="utf-8") as stream:
            header, *lines = stream.read().splitlines()
        if header.split(",") != CSV_COLUMNS:
            raise ValueError("Gaia集計CSVの列が不正です。")
        if not lines:
            continue
        lon, lat, _, *fluxes = np.loadtxt(lines, delimiter=",", ndmin=2).T
        if not np.isfinite(fluxes).all() or np.min(fluxes) < 0 or not (fluxes[0] > 0).all():
            raise ValueError("Gaia集計CSVに不正な光量があります。")
        i = np.floor((lon - SKY_LONGITUDES[0]) % 360. / settings.sky_step).astype(int)
        j = np.floor((lat + LATITUDE_LIMIT) / settings.sky_step).astype(int)
        if not ((i0 <= i) & (i < i1) & (j0 <= j) & (j < j1)).all():
            raise ValueError("Gaia集計CSVの座標が区画の外です。")
        for name, values in zip(FLUX_COLUMNS, fluxes):
            sky[name][j, i] = values
    return sky


def _request(url, data=None):
    if data is not None:
        data = urllib.parse.urlencode(data).encode("ascii")
    context = ssl.create_default_context()
    # python.org版macOS Pythonで既定CAファイルが未配置の場合も、検証を無効化しない。
    if ssl.get_default_verify_paths().cafile is None and Path("/etc/ssl/cert.pem").is_file():
        context.load_verify_locations("/etc/ssl/cert.pem")
    request = urllib.request.Request(url, data=data, headers={"User-Agent": "python-urllib"})
    for wait in (5, 15, None):
        try:
            return urllib.request.urlopen(request, timeout=60, context=context)
        except OSError as exc:
            # 一時的な通信エラーとサーバー側のエラー（5xx）だけ、間を置いてやり直す。
            if wait is None or (isinstance(exc, urllib.error.HTTPError) and exc.code < 500):
                raise
            time.sleep(wait)


def _download_votable(query, target, maxrec):
    """非同期ジョブで集計し、結果のVOTableを target に保存してジョブのURLを返す。"""
    with _request(TAP_URL + "/async", {
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable_plain",
        "QUERY": query, "MAXREC": str(maxrec), "PHASE": "RUN",
    }) as response:
        job = response.geturl().rstrip("/")
    if not job.startswith(TAP_URL + "/async/"):
        raise RuntimeError("ESA TAPがジョブURLを返しませんでした。")
    deadline = time.monotonic() + 1800
    while time.monotonic() < deadline:
        with _request(job + "/phase") as response:
            phase = response.read().decode().strip()
        if phase == "COMPLETED":
            break
        if phase == "ABORTED":
            raise _TimeLimitExceeded(f"Gaia TAP ABORTED: {job}")
        if phase == "ERROR":
            with _request(job + "/error") as response:
                detail = response.read(4000).decode(errors="replace")
            raise RuntimeError(f"Gaia TAP {phase}: {detail}")
        time.sleep(5)
    else:
        raise TimeoutError(f"Gaiaジョブが30分で完了しませんでした: {job}")
    with _request(job + "/results/result") as response, open(target, "wb") as out:
        for chunk in iter(lambda: response.read(1024 * 1024), b""):
            out.write(chunk)
    return job


def _color_sum(text):
    """色の分かる天体が1つもないビンの合計は、空欄かNaNで返る。0とみなす。"""
    value = float(text or 0.)
    return 0. if math.isnan(value) else value


def _votable_to_csv(source, target, settings, tile):
    """集計結果のVOTableを確かめてCSVに直し、``(ビン数, 天体数)`` を返す。

    TAPのOVERFLOW/ERRORを検出し、途中までのデータを完成品として使わない。
    """
    step = settings.sky_step
    i0, i1, j0, j1 = tile
    first_lon, turn = round(SKY_LONGITUDES[0] / step), round(360 / step)
    fields, statuses = [], []
    rows = stars = 0
    seen = set()
    with gzip.open(target, "wt", encoding="utf-8", newline="") as out:
        writer = csv.writer(out)
        writer.writerow(CSV_COLUMNS)
        for event, element in ET.iterparse(source, events=("end",)):
            tag = element.tag.rsplit("}", 1)[-1]
            if tag == "FIELD":
                fields.append(element.attrib.get("name", "").lower())
            elif tag == "INFO" and element.attrib.get("name") == "QUERY_STATUS":
                status = element.attrib.get("value", "").upper()
                statuses.append(status)
                if status != "OK":
                    raise RuntimeError(f"Gaia TAP {status}: {element.text or ''}")
            elif tag in {"BINARY", "BINARY2", "FITS"}:
                raise RuntimeError("TABLEDATA形式のVOTableが必要です。")
            elif tag == "TR":
                record = dict(zip(fields, [child.text for child in element]))
                lon_value, lat_value = float(record["lon_bin"]), float(record["lat_bin"])
                if not lon_value.is_integer() or not lat_value.is_integer():
                    raise ValueError("Gaia集計ビン番号が整数ではありません。")
                lon_bin, lat_bin = int(lon_value), int(lat_value)
                if (lon_bin, lat_bin) in seen:
                    raise ValueError("Gaia集計セルが重複しています。")
                seen.add((lon_bin, lat_bin))
                count, flux = int(record["source_count"]), float(record["flux"])
                colored = [_color_sum(record[name]) for name in FLUX_COLUMNS[1:]]
                if not (i0 <= (lon_bin - first_lon) % turn < i1 and j0 <= lat_bin < j1 and count > 0
                        and math.isfinite(flux) and flux > 0 and all(0 <= x < math.inf for x in colored)):
                    raise ValueError("Gaia TAPから不正な集計セルが返されました。")
                writer.writerow([f"{(lon_bin + .5) * step:.10g}", f"{(lat_bin + .5) * step - LATITUDE_LIMIT:.10g}",
                                 count, *(f"{x:.8g}" for x in (flux, *colored))])
                rows += 1
                stars += count
                element.clear()
    if not statuses or any(s != "OK" for s in statuses):
        raise RuntimeError("Gaia TAPの完了ステータスを確認できません。")
    if set(fields) != {"lon_bin", "lat_bin", *CSV_COLUMNS[2:]}:
        raise RuntimeError("Gaia TAPの列が想定と異なります。")
    return rows, stars


def _tile_name(tile):
    return "tile-" + "-".join(map(str, tile))


def _cached_tile(settings, tile):
    """取得済みで、照会とチェックサムが一致する区画の情報。なければNone。"""
    path, meta_path = (settings.path / (_tile_name(tile) + suffix) for suffix in (".csv.gz", ".json"))
    if path.exists() and meta_path.exists():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if meta.get("query") == build_query(settings, tile) and meta.get("sha256") == file_sha256(path):
            return meta
    return None


def _split_tile(settings, tile):
    """区画を長い方の辺で2つに分ける。1度四方以下の区画は分けず、空のリストを返す。"""
    i0, i1, j0, j1 = tile
    if max(i1 - i0, j1 - j0) * settings.sky_step <= 1 + 1e-9:
        return []
    if i1 - i0 >= j1 - j0:
        middle = (i0 + i1) // 2
        return [(i0, middle, j0, j1), (middle, i1, j0, j1)]
    middle = (j0 + j1) // 2
    return [(i0, i1, j0, middle), (i0, i1, middle, j1)]


def _partly_cached(settings, tile):
    """区画か、それを分けた区画のどれかを取得済みならTrue。"""
    return (_cached_tile(settings, tile) is not None
            or any(_partly_cached(settings, half) for half in _split_tile(settings, tile)))


def _fetch_tile(settings, tile):
    """区画を取得し、manifestに書く情報のリストを返す。打ち切られたら2つに分けて取得する。"""
    cached = _cached_tile(settings, tile)
    if cached:
        return [cached]
    halves = _split_tile(settings, tile)
    # 前回の実行で分けて取得した区画は、分ける前の大きさでは試さない。
    if not any(_partly_cached(settings, half) for half in halves):
        try:
            return [_download_tile(settings, tile)]
        except _TimeLimitExceeded:
            if not halves:
                raise
    return [entry for half in halves for entry in _fetch_tile(settings, half)]


def _download_tile(settings, tile):
    name, query = _tile_name(tile), build_query(settings, tile)
    path = settings.path / (name + ".csv.gz")
    with tempfile.TemporaryDirectory(dir=settings.path) as temp:
        xml_path, csv_path = Path(temp) / "result.xml", Path(temp) / path.name
        maxrec = (tile[1] - tile[0]) * (tile[3] - tile[2]) + 10
        job = _download_votable(query, xml_path, maxrec)
        rows, stars = _votable_to_csv(xml_path, csv_path, settings, tile)
        meta = {"name": path.name, "bins": list(tile), "query": query, "job": job, "rows": rows, "stars": stars,
                "sha256": file_sha256(csv_path)}
        os.replace(csv_path, path)
    (settings.path / (name + ".json")).write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return meta


def download_gaia(settings):
    """空を区画に分けて取得する。条件が同じで検証済みの区画は再利用する。"""
    directory = settings.path
    directory.mkdir(parents=True, exist_ok=True)
    tiles, entries = settings.tiles(), []
    print(f"Gaiaの光量を取得します（{len(tiles)}区画、同時に{PARALLEL_JOBS}つずつ）。", flush=True)
    with ThreadPoolExecutor(PARALLEL_JOBS) as pool:
        for number, (tile, found) in enumerate(zip(tiles, pool.map(lambda t: _fetch_tile(settings, t), tiles)), 1):
            entries += found
            lon_min, lon_max, lat_min, lat_max = settings.tile_edges(tile)
            print(f"  {number}/{len(tiles)} 銀経{lon_min:g}〜{lon_max:g}度・銀緯{lat_min:g}〜{lat_max:g}度: "
                  f"{sum(entry['stars'] for entry in found):,}天体", flush=True)
    manifest = {"complete": True, "selection": settings.provenance(), "files": entries}
    partial = directory / "manifest.json.part"
    partial.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    os.replace(partial, directory / "manifest.json")
