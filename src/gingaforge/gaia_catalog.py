# Copyright (C) 2026 東京大学地文研究会天文部; GPL-2.0-or-later
"""Gaia DR4の光量の地図を取得して読む。ネットワーク取得は明示指定時だけ行う。

ESA TAPで銀経・銀緯ビンごとに集計した光量をキャッシュし、検証してから読み込む。
空は、Gaiaの天体の番号の順に並んだ区画（HEALPix）に分けて取得する。1つのビンが複数の区画にまたがるときは、読み込むときに足し合わせる。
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
from functools import lru_cache

import numpy as np

from .config import positive_number
from .galaxy_geometry import LATITUDE_LIMIT, SKY_LONGITUDES
from .healpix import block_number, source_id_range

TAP_URL = "https://gea.esac.esa.int/tap-server/tap"
# 1回に集計する区画のHEALPixのレベル（3で約54平方度）と、同時に実行するジョブの数。
# 匿名のジョブは約60秒で打ち切られる。打ち切られた区画（星の多い所など）は、後で自動で4つずつに分け、
# SMALLEST_BLOCK_LEVEL（約0.2平方度）まで小さくする。はじめから小さく分けると、照会の数が増えて長くかかる。
BLOCK_LEVEL = 3
SMALLEST_BLOCK_LEVEL = 7
PARALLEL_JOBS = 6
# 1回の照会で受け取る行数の上限（匿名の照会の上限）。結果は0.05度ごとでも約23,000行だが、上限を小さくしてはいけない。
# 小さくすると、ESAのデータベースが少しの行だけを返すのに向いた遅い読み方を選び、時間切れになりやすい（2026年12月に比べた）。
MAX_ROWS = 3000000
# 通信のエラーとESA側のエラー（混雑など）のとき、やり直すまでに待つ時間（秒）。
RETRY_WAITS = (5, 15, 60, 180)
# この等級までは、確かな天体の表（gaia_source）にも入っている天体だけを数える。明るい星のすぐそばには、1〜5回しか検出されていない
# 像のかけらが、偽の印なしで載っているため。これより暗い星は、混んだ所では多くが gaia_source に入っていないので、全部数える。
RELIABLE_LIMIT = 19.0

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


class _JobFailed(RuntimeError):
    """ESA側でジョブがエラーになった。"""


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
        if not 0.05 <= step <= 1. or not math.isclose(round(10 / step) * step, 10):
            raise ValueError("galaxy.gaia.sky-bin-deg: 10度を等分する0.05〜1度を指定してください。")
        return cls(path, bright, faint, reference, step, structure)

    @property
    def shape(self):
        """光量の地図の ``(銀緯のビン数, 銀経のビン数)``。"""
        return (round(2 * LATITUDE_LIMIT / self.sky_step),
                round((SKY_LONGITUDES[1] - SKY_LONGITUDES[0]) / self.sky_step))

    def provenance(self):
        return {
            "format_version": 4, "catalogue": "gaiadr4.all_source_astrometry, gaiadr4.all_source_photometry",
            "bright_exclusive": self.bright, "faint_inclusive": self.faint, "structure_exclusive": self.structure,
            "reliable_only_to": RELIABLE_LIMIT,
            "reference_magnitude": self.reference, "sky_bin_deg": self.sky_step,
            "longitudes": list(SKY_LONGITUDES), "latitude_limit": LATITUDE_LIMIT,
            "color_weights": {name: list(weights) for name, weights in COLOR_WEIGHTS.items()},
        }


@lru_cache(maxsize=1)
def _smallest_blocks():
    """空全体（銀経320度〜0度〜120度、銀緯±20度）にかかる、最も小さい区画の番号の配列。小さい順。

    空全体より0.5度広い範囲にかかる区画を全部入れるので、端の区画を落とさない。範囲の外の天体は、照会で除く。
    """
    longitudes = np.arange(SKY_LONGITUDES[0] - .5, SKY_LONGITUDES[1] + .6, .1)
    latitudes = np.arange(-LATITUDE_LIMIT - .5, LATITUDE_LIMIT + .6, .1)
    return np.unique(block_number(*np.meshgrid(longitudes, latitudes), SMALLEST_BLOCK_LEVEL))


def sky_blocks():
    """空全体を覆う、はじめに取得する大きさの区画 ``(レベル, 番号)`` のリスト。"""
    numbers = np.unique(_smallest_blocks() >> 2 * (SMALLEST_BLOCK_LEVEL - BLOCK_LEVEL))
    return [(BLOCK_LEVEL, number) for number in numbers.tolist()]


def _split_block(block):
    """区画を同じ広さの4つに分け、空全体にかかるものだけを返す。"""
    level, parent = block
    numbers = _smallest_blocks() >> 2 * (SMALLEST_BLOCK_LEVEL - level - 1)
    return [(level + 1, number) for number in np.unique(numbers[numbers >> 2 == parent]).tolist()]


def _covers_sky(blocks):
    """区画が、空全体をちょうど1回ずつ覆うか。"""
    size = {level: 4 ** (SMALLEST_BLOCK_LEVEL - level) for level, _ in blocks}
    covered = np.concatenate([np.arange(size[level]) + size[level] * number for level, number in blocks])
    return len(np.unique(covered)) == len(covered) and np.isin(_smallest_blocks(), covered).all()


def build_query(settings, block):
    """区画 ``(レベル, 番号)`` の全該当星の光量を、天球上のビンごとに集計する。TOP・ランダムな間引きは使わない。"""
    step = settings.sky_step
    first, last = source_id_range(*block)
    flux = f"POWER(10.0, -0.4 * (g - {settings.reference:.12g}))"
    weighted = "".join(
        f",\nSUM({flux} * EXP({-sum(weights):.9g}"
        + "".join(f" {weight:+.9g} * POWER(bp_rp, {power})" for power, weight in enumerate(weights, 1))
        + f")) AS {name}" for name, weights in COLOR_WEIGHTS.items())
    return (
        f"SELECT FLOOR(l / {step:.12g}) AS lon_bin, FLOOR((b + {LATITUDE_LIMIT:.12g}) / {step:.12g}) AS lat_bin,\n"
        f"COUNT(*) AS source_count, SUM({flux}) AS flux,\n"
        # 等級の差は100より小さいので、CEILING は structure-limit より暗い天体で1、ほかの天体で0になる。
        f"SUM({flux} * CEILING((g - {settings.structure:.12g}) / 100.0)) AS flux_faint,\n"
        # 色のない天体は bp_rp がNULLなので、和に入らない。
        f"SUM({flux} + 0 * bp_rp) AS flux_color{weighted}\n"
        "FROM (\n"
        # 測光の表にG等級のない天体（混んだ所の暗い星など）は、位置の表にあるおよその等級を使う。
        "SELECT a.l, a.b, COALESCE(p.phot_g_mean_mag, a.raw_g_mean_mag) AS g, p.bp_rp, a.in_gaia_source\n"
        "FROM gaiadr4.all_source_astrometry AS a\n"
        "JOIN gaiadr4.all_source_photometry AS p ON a.source_id = p.source_id\n"
        # 両方の表を番号の範囲で絞る。片方だけでは、もう片方の表を全部読むことになり、時間切れになる。
        f"WHERE a.source_id >= {first} AND a.source_id < {last} AND p.source_id >= {first} AND p.source_id < {last}\n"
        f"AND (a.l >= {SKY_LONGITUDES[0]:.12g} OR a.l < {SKY_LONGITUDES[1] - 360.:.12g})\n"
        f"AND a.b >= {-LATITUDE_LIMIT:.12g} AND a.b < {LATITUDE_LIMIT:.12g}\n"
        # 偽の天体らしいもの（明るい星の回折像、1回しか検出されていないもの、太陽系の天体など）を除く。
        "AND a.spurious_class = 0\n"
        # 1つの星が2つの番号で載っているときは、残す方の番号だけを数える。
        "AND (a.astrometric_duplicate_source_id IS NULL OR a.astrometric_duplicate_source_id = a.source_id)\n"
        ") AS stars\n"
        f"WHERE g > {settings.bright:.12g} AND g <= {settings.faint:.12g}\n"
        f"AND (in_gaia_source = 'true' OR g > {RELIABLE_LIMIT:.12g})\n"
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
    区画の境目のビンは複数の区画に分かれて入っているので、足し合わせる。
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
    for entry in manifest["files"]:
        if file_sha256(path / entry["name"]) != entry["sha256"]:
            raise ValueError(f"Gaiaキャッシュのチェックサムが一致しません: {entry['name']}")
    if not _covers_sky([entry["block"] for entry in manifest["files"]]):
        raise ValueError("Gaiaキャッシュの区画が、空全体をちょうど1回ずつ覆っていません。")
    rows, columns = settings.shape
    sky = {name: np.zeros(settings.shape) for name in FLUX_COLUMNS}
    for entry in manifest["files"]:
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
        if not ((i < columns) & (0 <= j) & (j < rows)).all():
            raise ValueError("Gaia集計CSVの座標が担当領域の外です。")
        for name, values in zip(FLUX_COLUMNS, fluxes):
            np.add.at(sky[name], (j, i), values)
    return sky


def _request(url, data=None):
    if data is not None:
        data = urllib.parse.urlencode(data).encode("ascii")
    context = ssl.create_default_context()
    # python.org版macOS Pythonで既定CAファイルが未配置の場合も、検証を無効化しない。
    if ssl.get_default_verify_paths().cafile is None and Path("/etc/ssl/cert.pem").is_file():
        context.load_verify_locations("/etc/ssl/cert.pem")
    request = urllib.request.Request(url, data=data, headers={"User-Agent": "python-urllib"})
    for wait in (*RETRY_WAITS, None):
        try:
            return urllib.request.urlopen(request, timeout=60, context=context)
        except OSError as exc:
            # 一時的な通信エラーとサーバー側のエラー（5xx。混雑で断られたときを含む）だけ、間を置いてやり直す。
            if wait is None or (isinstance(exc, urllib.error.HTTPError) and exc.code < 500):
                raise
            time.sleep(wait)


def _download_votable(query, target):
    """非同期ジョブで集計し、結果のVOTableを target に保存してジョブのURLを返す。"""
    with _request(TAP_URL + "/async", {
        "REQUEST": "doQuery", "LANG": "ADQL", "FORMAT": "votable_plain",
        "QUERY": query, "MAXREC": str(MAX_ROWS), "PHASE": "RUN",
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
            raise _JobFailed(f"Gaia TAP {phase}: {detail}")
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


def _votable_to_csv(source, target, settings):
    """集計結果のVOTableを確かめてCSVに直し、``(ビン数, 天体数)`` を返す。

    TAPのOVERFLOW/ERRORを検出し、途中までのデータを完成品として使わない。
    """
    step = settings.sky_step
    lat_bins, lon_bins = settings.shape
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
                if not ((lon_bin - first_lon) % turn < lon_bins and 0 <= lat_bin < lat_bins and count > 0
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


def _block_name(block):
    return "block-" + "-".join(map(str, block))


def _cached_block(settings, block):
    """取得済みで、照会とチェックサムが一致する区画の情報。なければNone。"""
    path, meta_path = (settings.path / (_block_name(block) + suffix) for suffix in (".csv.gz", ".json"))
    if path.exists() and meta_path.exists():
        meta = json.loads(meta_path.read_text(encoding="utf-8"))
        if meta.get("query") == build_query(settings, block) and meta.get("sha256") == file_sha256(path):
            return meta
    return None


def _pieces(settings, block):
    """区画を覆う区画のリスト。前の実行で小さく分けて取得したものがあれば、同じ分け方にする。"""
    if block[0] >= SMALLEST_BLOCK_LEVEL or _cached_block(settings, block):
        return [block]
    pieces = [piece for part in _split_block(block) for piece in _pieces(settings, part)]
    return pieces if any(_cached_block(settings, piece) for piece in pieces) else [block]


def _fetch_block(settings, block):
    """区画を取得し、manifestに書く情報を返す。取得済みなら通信しない。ESA側で打ち切られたらNone。

    ジョブのエラーは一時的なことが多い（ESAのデータベースの接続の不足など）ので、間を置いてやり直す。
    """
    for wait in (*RETRY_WAITS, None):
        try:
            return _cached_block(settings, block) or _download_block(settings, block)
        except _TimeLimitExceeded:
            return None
        except _JobFailed:
            if wait is None:
                raise
            print(f"  区画{'-'.join(map(str, block))}: Archive側のエラー（{wait}秒後にやり直す）", flush=True)
            time.sleep(wait)


def _download_block(settings, block):
    name, query = _block_name(block), build_query(settings, block)
    path = settings.path / (name + ".csv.gz")
    with tempfile.TemporaryDirectory(dir=settings.path) as temp:
        xml_path, csv_path = Path(temp) / "result.xml", Path(temp) / path.name
        job = _download_votable(query, xml_path)
        rows, stars = _votable_to_csv(xml_path, csv_path, settings)
        meta = {"name": path.name, "block": list(block), "query": query, "job": job, "rows": rows, "stars": stars,
                "sha256": file_sha256(csv_path)}
        os.replace(csv_path, path)
    (settings.path / (name + ".json")).write_text(json.dumps(meta, indent=2) + "\n", encoding="utf-8")
    return meta


def download_gaia(settings):
    """空を区画に分けて取得する。条件が同じで検証済みの区画は再利用する。

    打ち切られた区画は、ほかの区画を全部試してから、4つに分けて取り直す。
    星が多いために打ち切られたときは分けることで、Archiveが混んでいたときは時間を置くことで、取れるようになる。
    """
    directory = settings.path
    directory.mkdir(parents=True, exist_ok=True)
    blocks, entries = [piece for block in sky_blocks() for piece in _pieces(settings, block)], []
    print(f"Gaiaの光量を取得します（{len(blocks)}区画、同時に{PARALLEL_JOBS}つずつ）。"
          "途中で止めても、もう一度実行すると続きから取得します。", flush=True)
    while blocks:
        aborted = []
        with ThreadPoolExecutor(PARALLEL_JOBS) as pool:
            results = [pool.submit(_fetch_block, settings, block) for block in blocks]
            try:
                for number, (block, result) in enumerate(zip(blocks, results), 1):
                    entry = result.result()
                    (aborted if entry is None else entries).append(block if entry is None else entry)
                    print(f"  {number}/{len(blocks)} 区画{'-'.join(map(str, block))}: "
                          + ("時間切れ（後で取り直す）" if entry is None else f"{entry['stars']:,}天体"), flush=True)
            except BaseException:
                # 残りの区画を始めずに終える。取得済みの区画は、次に実行したときに使う。
                pool.shutdown(cancel_futures=True)
                raise
        if any(level >= SMALLEST_BLOCK_LEVEL for level, _ in aborted):
            raise RuntimeError("最も小さく分けた区画も、Gaia Archiveの時間切れで取得できませんでした。混雑しているときは、"
                               "時間を置いてもう一度実行してください。取得済みの区画は再利用します。")
        blocks = [part for block in aborted for part in _split_block(block)]
        if blocks:
            print(f"時間切れになった{len(aborted)}区画を、4つずつに分けて取り直します。", flush=True)
    entries.sort(key=lambda entry: source_id_range(*entry["block"]))
    manifest = {"complete": True, "selection": settings.provenance(), "files": entries}
    partial = directory / "manifest.json.part"
    partial.write_text(json.dumps(manifest, indent=2) + "\n", encoding="utf-8")
    os.replace(partial, directory / "manifest.json")
