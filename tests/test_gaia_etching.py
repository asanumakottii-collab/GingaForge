import base64
from collections import Counter
import csv
from dataclasses import replace
import gzip
from io import BytesIO
import json
import math
from pathlib import Path
import re
import tempfile
import unittest
import urllib.error
import xml.etree.ElementTree as ET
from io import StringIO
from unittest.mock import patch

from gingaforge import gaia_catalog
from gingaforge.gaia_catalog import (BLOCK_LEVEL, COLOR_WEIGHTS, CSV_COLUMNS, FLUX_COLUMNS, SMALLEST_BLOCK_LEVEL, GaiaSettings,
                                     build_query, download_gaia, file_sha256, load_sky, sky_blocks, _request, _TimeLimitExceeded,
                                     _votable_to_csv)
from gingaforge.galaxy_etching import EtchingBuilder, EtchingSettings, dither_pixels, soft_limit
from gingaforge.gaia_etch import GalaxyTransformer, main
from gingaforge.healpix import block_number, source_id_range
from gingaforge.models import SpherePosition
from gingaforge.sky_light import CHECK_REGIONS, LightSettings, finish_light, _solid_angle
import numpy as np
from PIL import Image


def position(lon, lat=0.):
    return SpherePosition.from_galactic(lon, lat)


def lens_at_projector(horizontal=0., vertical=0., lens=50.):
    """ドームと投影機の位置を10^9倍にし、レンズ中心を投影機中心とみなせる変換（円筒投影の半径は約 lens mm）。"""
    k = 1e9
    return GalaxyTransformer(.1, 6500. * k, horizontal * k, vertical * k, 0., lens)


def write_files(directory, contents):
    """``{ファイル名: [(銀経, 銀緯, 天体数, 光量, ...), ...]}`` の集計CSVを書き、``{ファイル名: チェックサム}`` を返す。"""
    for name, rows in contents.items():
        with gzip.open(Path(directory) / name, "wt", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(CSV_COLUMNS)
            writer.writerows(rows)
    return {name: file_sha256(Path(directory) / name) for name in contents}


def write_cache(directory, cells, settings=None):
    """``[(銀経, 銀緯, 光量, 天体数), ...]`` から検証可能なGaiaキャッシュを作る。

    全部のビンを1つ目の区画に入れ、ほかの区画は空にする。
    どの星も BP−RP = 1 で structure-limit より暗い（どの列も同じ値になる）とする。
    """
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    settings = settings or GaiaSettings(directory)
    sums = write_files(directory, {
        "cells.csv.gz": [[l, b, count, *[flux] * len(FLUX_COLUMNS)] for l, b, flux, count in cells], "empty.csv.gz": []})
    names = ["cells.csv.gz", *["empty.csv.gz"] * (len(sky_blocks()) - 1)]
    manifest = {"complete": True, "selection": settings.provenance(),
                "files": [{"name": name, "block": list(block), "sha256": sums[name]}
                          for name, block in zip(names, sky_blocks())]}
    (directory / "manifest.json").write_text(json.dumps(manifest))
    return directory


def whole_sky(brightness):
    """空全体の1度のビンの ``[(銀経, 銀緯, 光量, 天体数), ...]``。brightness(銀経, 銀緯) は1平方度あたりの明るさ。"""
    areas = _solid_angle((40, 160))[:, 0].tolist()
    return [(lon % 360., lat - 19.5, brightness(lon % 360., lat - 19.5) * areas[lat], 1)
            for lon in np.arange(320.5, 480.).tolist() for lat in range(40)]


class EtchingTests(unittest.TestCase):
    def setUp(self):
        self.t = GalaxyTransformer(.1, 6500., 0., 0., 50., 19.)
        self.settings = EtchingSettings()

    def test_inverse_projection_with_offset(self):
        for horizontal, vertical in ((0., 0.), (355., 200.)):
            transformer = GalaxyTransformer(.1, 6500., horizontal, vertical, 50., 19.)
            for lon in (0., 30., 39.9, 40., 79.9, 80., 119., 320., 330., 359.9):
                for lat in (-20., 0., 20.):
                    sp = position(lon, lat)
                    pp = transformer.transform(sp)
                    back = transformer.inverse_transform_unit(pp.xmm, pp.ymm, pp.dir, pp.index)
                    actual_l, actual_b = back.to_galactic()
                    self.assertAlmostEqual(0., (actual_l - lon + 180) % 360 - 180, places=9)
                    self.assertAlmostEqual(lat, actual_b, places=9)

    def test_sixteen_faint_stars_combine_to_one_manufacturable_hole(self):
        builder = EtchingBuilder(self.t, self.settings, 69.25)
        # 基準穴の面積の1/100が最小穴。さらに1/16の星を16個。
        for _ in range(16):
            builder.add_sample(position(60.01, .01), .01 / 16)
        holes, plates = builder.build()
        self.assertEqual(1, len(holes))
        self.assertAlmostEqual(.02, 2 * builder.radius)
        self.assertEqual([1, 0, 0, 0], [p["holes"] for p in plates])

    def test_flux_sum_and_spacing_across_adjacent_cells(self):
        builder = EtchingBuilder(self.t, self.settings, 69.25)
        for ix in range(-2, 3):
            for iy in range(-2, 3):
                sp = self.t.inverse_transform_unit((ix + .5) * builder.cell,
                                                   (iy + .5) * builder.cell, 0, 0)
                builder.add_sample(sp, .023)
        holes, plates = builder.build()
        self.assertEqual(58, len(holes))  # 25 * 2.3 最小穴相当を四捨五入
        points = [(x, y) for _, _, x, y in holes]
        for i, first in enumerate(points):
            for second in points[i + 1:]:
                distance = math.hypot(first[0] - second[0], first[1] - second[1])
                self.assertGreaterEqual(distance - 2 * builder.radius + 1e-12, .02)
        self.assertAlmostEqual(0., plates[0]["capacity_loss_area_mm2"])

    def test_saturation_is_reported_and_not_spilled_to_dark_cells(self):
        builder = EtchingBuilder(self.t, self.settings, 69.25)
        builder.add_sample(position(60.01, .01), 100.)
        holes, plates = builder.build()
        self.assertEqual(25, len(holes))
        self.assertGreater(plates[0]["capacity_loss_area_mm2"], 0)
        self.assertEqual(1, len({(math.floor(x / builder.cell), math.floor(y / builder.cell))
                                 for _, _, x, y in holes}))

    def test_determinism_and_parameter_changes(self):
        def run(props):
            settings = EtchingSettings.from_properties(props)
            builder = EtchingBuilder(self.t, settings, 69.25)
            builder.add_sample(position(60.01, .01), .2)
            return builder, list(builder.build()[0])
        _, first = run({})
        _, second = run({})
        self.assertEqual(first, second)
        builder, wider = run({"galaxy.etch.min-hole-diameter-mm": ".04"})
        self.assertEqual(5, len(wider))
        self.assertTrue(math.isclose(builder.radius, .02))

    def test_final_dimensions_follow_scale(self):
        settings = EtchingSettings.from_properties({"scale": "2"})
        builder = EtchingBuilder(GalaxyTransformer(.2, 13000., 0., 0., 100., 38.), settings, 69.25)
        builder.add_sample(position(60.01, .01), .1)
        holes, _ = builder.build()
        self.assertEqual(10, len(holes))
        self.assertTrue(math.isclose(builder.radius / settings.scale, .01))
        self.assertAlmostEqual(.08, builder.pitch)  # (穴径 + 金属幅) * scale

    def test_outside_regions_and_physical_frame(self):
        builder = EtchingBuilder(self.t, self.settings, .1)
        builder.add_sample(position(150.), 1.)
        builder.add_sample(position(60., 21.), 1.)
        builder.add_sample(position(60., 10.), 1.)
        builder.add_sample(position(60.01, .01), .1)
        holes, plates = builder.build()
        self.assertEqual({(0, 0)}, {key[:2] for key in builder.cells})
        self.assertGreater(plates[0]["capacity_loss_area_mm2"], 0)
        self.assertTrue(all(max(abs(x), abs(y)) + builder.radius + .02 <= .1 for _, _, x, y in holes))

    def test_circular_frame_keeps_holes_inside_circle(self):
        # 直径10 mmの円。外接正方形の角に当たる光も足すが、円の外には穴を置かない。
        builder = EtchingBuilder(self.t, self.settings, 5.)
        for lon in range(55, 66):
            for lat in range(-5, 6):
                builder.add_sample(position(lon + .01, lat + .01), 1.)
        holes = list(builder.build()[0])
        margin = builder.radius + .02
        self.assertTrue(holes)
        self.assertTrue(all(math.hypot(x, y) + margin <= 5. for _, _, x, y in holes))

    def test_four_units_do_not_share_rounding_or_flux(self):
        builder = EtchingBuilder(self.t, self.settings, 69.25)
        for lon in (20.01, 60.01, 100.01, 340.01):
            builder.add_sample(position(lon, .01), .006)
        holes, plates = builder.build()
        self.assertEqual(4, len(holes))
        self.assertEqual([1] * 4, [p["holes"] for p in plates])

    @staticmethod
    def uniform_sky(builders, lon, lat, add_point=None):
        """銀経・銀緯の下端から0.1度のビンを200 x 60個敷き詰め、各ビンに光量1を置く。"""
        for i in range(200):
            for j in range(60):
                edges = (lon + .1 * i, lon + .1 * (i + 1), lat + .1 * j, lat + .1 * (j + 1))
                for builder in builders:
                    if builder is add_point:
                        builder.add_sample(position((edges[0] + edges[1]) / 2, (edges[2] + edges[3]) / 2), 1.)
                    else:
                        builder.add_bin(*edges, 1.)
        return 200 * 60

    @staticmethod
    def per_solid_angle(builder):
        """セルの光量を、セルが写る空の広さで割ったもの（平らな原板では端ほど空が原板上で広がる）。"""
        def solid_angle(dir_, index, ix, iy):
            center, right, below = (builder.transformer.inverse_transform_unit(
                (ix + dx) * builder.cell, (iy + dy) * builder.cell, dir_, index).to_vector(1.)
                for dx, dy in ((.5, .5), (1.5, .5), (.5, 1.5)))
            normal = right.minus(center).cross(below.minus(center))
            return math.sqrt(normal.dot(normal))
        return {key: value / solid_angle(*key) for key, value in builder.cells.items()}

    @staticmethod
    def largest_step_between_neighbours(cells):
        """光量のあるセル（端の3列・3行を除く）で、銀経方向に隣り合うセルの光量の比の最大のずれ。"""
        ixs, iys = sorted({k[2] for k in cells}), sorted({k[3] for k in cells})
        unit = next(iter(cells))[:2]
        worst = 0.
        for ix in ixs[3:-3]:
            column = [cells.get((*unit, ix, iy)) for iy in iys[3:-3]]
            worst = max(worst, *(abs(b / a - 1) for a, b in zip(column, column[1:]) if a and b))
        return worst

    def test_uniform_sky_bins_fill_cells_without_moire(self):
        # 0.1度のビンは原板上で約0.087 mm。0.4 mmのセルには4個または5個ずつ入るので、
        # ビンの中心1点に光量を置くと、一様な空でも隣のセルと5/4倍違う縞ができる。
        settings = EtchingSettings(cell_mm=.4)
        area = EtchingBuilder(lens_at_projector(), settings, 69.25)
        point = EtchingBuilder(lens_at_projector(), settings, 69.25)
        count = self.uniform_sky((area, point), 50., -3., add_point=point)
        self.assertAlmostEqual(1., sum(area.cells.values()) / (count * area.reference_area), places=12)
        self.assertAlmostEqual(.25, self.largest_step_between_neighbours(point.cells), places=9)
        # セルの立体角は差分による近似なので、その誤差（1e-4程度）は残る。縞の0.25よりずっと小さい。
        self.assertLess(self.largest_step_between_neighbours(self.per_solid_angle(area)), 1e-3)
        # 銀緯方向も含め、内側のセルは写る空の広さあたり同じ光量。
        inner = [v for (_, _, ix, iy), v in self.per_solid_angle(area).items() if -5 <= ix <= 4 and -20 <= iy <= 19]
        self.assertLess(max(inner) / min(inner), 1.01)

    def test_uniform_sky_bins_with_projector_offset(self):
        transformer = lens_at_projector(355., 200.)
        area = EtchingBuilder(transformer, EtchingSettings(cell_mm=.4), 69.25)
        point = EtchingBuilder(transformer, EtchingSettings(cell_mm=.4), 69.25)
        count = self.uniform_sky((area, point), 90., 10., add_point=point)
        self.assertEqual({(0, 1)}, {key[:2] for key in area.cells})
        self.assertAlmostEqual(1., sum(area.cells.values()) / (count * area.reference_area), places=12)
        self.assertGreater(self.largest_step_between_neighbours(point.cells), .2)
        self.assertLess(self.largest_step_between_neighbours(self.per_solid_angle(area)), .005)

    def test_bin_is_split_by_overlap_area(self):
        builder = EtchingBuilder(lens_at_projector(), EtchingSettings(cell_mm=.4), 69.25)
        # 原板中心（セルの角）をまたぐビン。レンズ中心がドーム中心なら、平らな原板では
        # x = L tan b / cos(l - 60度)、y = -L tan(l - 60度)。ビンの像は各辺の両端の平均の長方形とみなす。
        builder.add_bin(59.96, 60.06, -.04, .06, 1.)
        tan, cos = (lambda f: lambda degrees: f(math.radians(degrees)))(math.tan), (lambda d: math.cos(math.radians(d)))
        edge = lambda b: (tan(b) / cos(-.04) + tan(b) / cos(.06)) / 2
        x_fraction = {-1: -edge(-.04) / (edge(.06) - edge(-.04)), 0: edge(.06) / (edge(.06) - edge(-.04))}
        y_fraction = {-1: tan(.06) / (tan(.04) + tan(.06)), 0: tan(.04) / (tan(.04) + tan(.06))}
        expected = {(0, 0, ix, iy): x_fraction[ix] * y_fraction[iy] for ix in (-1, 0) for iy in (-1, 0)}
        self.assertEqual(set(expected), set(builder.cells))
        for key, fraction in expected.items():
            self.assertAlmostEqual(fraction, builder.cells[key] / builder.reference_area, places=9)

    def test_bins_outside_regions_degenerate_and_invalid(self):
        builder = EtchingBuilder(self.t, self.settings, 69.25)
        builder.add_bin(150., 150.1, 0., .1, 1.)
        builder.add_bin(60., 60.1, 20.5, 20.6, 1.)
        self.assertEqual({}, dict(builder.cells))
        # 幅0のビンは、点として1つのセルに入る。
        builder.add_bin(60., 60.1, 20., 20., 1.)
        self.assertEqual(1, len(builder.cells))
        self.assertAlmostEqual(builder.reference_area, sum(builder.cells.values()))
        with self.assertRaises(ValueError):
            builder.add_bin(60., 60.1, 0., .1, -1.)

    def test_invalid_manufacturing_settings_fail(self):
        for key, value in (("galaxy.etch.min-hole-diameter-mm", "0"),
                           ("galaxy.etch.min-web-mm", "-1"),
                           ("galaxy.etch.flux-gain", "nan"),
                           ("scale", "inf"), ("galaxy.etch.seed", "1.2"),
                           ("galaxy.etch.cell-size-mm", ".01"),
                           ("galaxy.etch.overlap-deg", "-1"),
                           ("galaxy.etch.overlap-deg", "21")):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                EtchingSettings.from_properties({key: value})

    def test_ohp_prefix_is_same_settings_as_etch_prefix(self):
        etch = EtchingSettings.from_properties({"galaxy.etch.cell-size-mm": ".4", "galaxy.etch.overlap-deg": "2"})
        ohp = EtchingSettings.from_properties({"galaxy.ohp.cell-size-mm": ".4", "galaxy.ohp.overlap-deg": "2"})
        self.assertEqual(etch, ohp)
        with self.assertRaisesRegex(ValueError, "galaxy.ohp.seed"):
            EtchingSettings.from_properties({"galaxy.ohp.seed": "1.2"})
        with self.assertRaisesRegex(ValueError, "どちらか一方"):
            EtchingSettings.from_properties({"galaxy.etch.seed": "1", "galaxy.ohp.seed": "2"})

    def test_overlap_weights_cross_over_smoothly_and_sum_to_one(self):
        units = lambda lon, overlap: self.t.units_of_galactic(lon, 3., overlap)
        # 重なりが0なら、担当の原板だけ。
        for lon in (320., 359.99, 0., 39.99, 40., 79.99, 80., 119.99):
            self.assertEqual([(self.t.unit_of_galactic(lon, 3.), 1.)], units(lon, 0.))
        self.assertEqual([], units(120., 4.))
        self.assertEqual([], self.t.units_of_galactic(60., 20.1, 4.))
        for boundary, before, after in ((0., (1, 1), (1, 0)), (40., (1, 0), (0, 0)), (80., (0, 0), (0, 1))):
            with self.subTest(boundary=boundary):
                shares = []
                for offset in np.linspace(-2.5, 2.5, 51):
                    found = dict(units(boundary + offset, 4.))
                    self.assertLessEqual(found.keys(), {before, after})
                    self.assertAlmostEqual(1., sum(found.values()))
                    shares.append(found.get(after, 0.))
                # 幅4度なら、境目の両側2度ずつで入れ替わる。境目では半分ずつ。
                self.assertEqual(([0.] * 5, [1.] * 5), (shares[:5], shares[-5:]))
                self.assertAlmostEqual(.5, shares[25])
                self.assertTrue(all(0 <= b - a < .04 for a, b in zip(shares, shares[1:])))
        # 担当領域全体の両端の銀経120度・320度は、隣の原板がないので広げない。
        self.assertEqual([((0, 1), 1.)], units(119.9, 4.))
        self.assertEqual([((1, 1), 1.)], units(320.1, 4.))

    def test_overlap_shares_light_between_two_plates(self):
        settings = EtchingSettings(cell_mm=.4, flux_gain=.5, overlap_deg=4.)
        builder = EtchingBuilder(self.t, settings, 69.25)
        plain = EtchingBuilder(self.t, EtchingSettings(cell_mm=.4, flux_gain=.5), 69.25)
        for lon in np.arange(34., 46., .5):
            for lat in np.arange(-3., 3., .5):
                for target in (builder, plain):
                    target.add_bin(lon, lon + .5, lat, lat + .5, .06)
        totals = [{unit: sum(v for k, v in found.cells.items() if k[:2] == unit) for unit in ((0, 0), (1, 0))}
                  for found in (builder, plain)]
        # 光量の合計は変わらず、両方の原板が境目の向こう側まで写す。
        self.assertAlmostEqual(sum(totals[1].values()), sum(totals[0].values()))
        self.assertAlmostEqual(totals[0][0, 0], totals[0][1, 0], places=9)
        for unit, beyond, inside in (((1, 0), 41.75, 38.), ((0, 0), 38.25, 42.)):
            edge, limit, start = (self.t.transform_unit(position(lon), *unit).ymm for lon in (40., beyond, inside))
            holes = [y for dir_, index, x, y in builder.build()[0] if (dir_, index) == unit]
            past = [y for y in holes if (y - edge) * (limit - edge) > 0]
            self.assertGreater(len(past), 10)
            self.assertTrue(all(abs(y - edge) < abs(limit - edge) * 1.2 for y in past))
            self.assertFalse([y for dir_, index, x, y in plain.build()[0]
                              if (dir_, index) == unit and (y - edge) * (limit - edge) > 0])
        # 片方の原板だけを作っても、その原板に写す光は同じ。
        single = EtchingBuilder(self.t, settings, 69.25, {(1, 0)})
        for lon in np.arange(34., 46., .5):
            for lat in np.arange(-3., 3., .5):
                single.add_bin(lon, lon + .5, lat, lat + .5, .06)
        self.assertEqual({k: v for k, v in builder.cells.items() if k[:2] == (1, 0)}, dict(single.cells))

    def faded_edge_builder(self, **settings):
        """銀経120度へ向けて15度の幅で暗くした、一様な空の N1。"""
        sky = {name: 1e-3 * _solid_angle((80, 320)) * np.ones((80, 320)) for name in FLUX_COLUMNS}
        builder = EtchingBuilder(self.t, EtchingSettings(cell_mm=.4, flux_gain=80., **settings), 69.25, {(0, 1)})
        for sky_bin in finish_light(sky, LightSettings(fade_width_deg=15.)).bins():
            builder.add_bin(*sky_bin)
        return builder

    def test_fade_with_holes_and_gray_output(self):
        edge, inner, other = (self.t.transform_unit(position(lon), 0, 1).ymm for lon in (120., 105., 80.))
        holes, _ = self.faded_edge_builder().build()
        self.assertGreater(len(holes), 0)
        self.assertEqual(0, sum(1 for _, _, _, y in holes if abs(y - edge) < abs(inner - edge) * .1))

        builder = self.faded_edge_builder(render="gray", raster_dpi=300.)
        images, _ = builder.build_raster()
        self.assertEqual([(0, 1)], [image[:2] for image in images])
        _, _, pixels, _, top, _, height = images[0]
        rows = top + (np.arange(pixels.shape[0]) + .5) * height / pixels.shape[0]
        lit = rows[pixels.any(axis=1)]
        # 120度の側（y が小さい側）は開口が途切れ、80度の側は端まで光がある。
        self.assertGreater(lit.min(), edge + .1)
        self.assertAlmostEqual(other, lit.max(), delta=2 * builder.cell)

    def test_render_settings(self):
        self.assertEqual(("holes", 1200.), (self.settings.render, self.settings.raster_dpi))
        gray = EtchingSettings.from_properties({"galaxy.ohp.render": "Gray", "galaxy.ohp.raster-dpi": "600"})
        self.assertEqual(("gray", 600.), (gray.render, gray.raster_dpi))
        # 画像には穴の候補格子がないため、穴径＋金属幅（0.04 mm）より細かいセルも使える。
        fine = {"galaxy.ohp.cell-size-mm": ".03"}
        with self.assertRaisesRegex(ValueError, "cell-size-mm"):
            EtchingSettings.from_properties(fine)
        self.assertEqual(.03, EtchingSettings.from_properties({**fine, "galaxy.ohp.render": "dither"}).cell_mm)
        builder = EtchingBuilder(self.t, EtchingSettings(cell_mm=.13, render="gray"), 69.25)
        self.assertAlmostEqual(.13, builder.cell)
        for key, value in (("render", "stipple"), ("raster-dpi", "50"), ("raster-dpi", "4800"), ("raster-dpi", "x")):
            with self.subTest(key=key, value=value), self.assertRaisesRegex(ValueError, f"galaxy.ohp.{key}"):
                EtchingSettings.from_properties({f"galaxy.ohp.{key}": value})

    def raster_of_uniform_sky(self, render):
        """一様な空（銀経50〜70度、銀緯±3度）の N0 の画像と集計、内側の画素を返す。"""
        transformer = lens_at_projector()
        builder = EtchingBuilder(transformer, EtchingSettings(cell_mm=.13, flux_gain=.1, render=render,
                                                              raster_dpi=600), 69.25)
        self.uniform_sky((builder,), 50., -3.)
        images, plates = builder.build_raster()
        self.assertEqual([(0, 0)], [image[:2] for image in images])
        _, _, pixels, left, top, width, height = images[0]
        pixel = 25.4 / 600
        self.assertEqual((round(height / pixel), round(width / pixel)), pixels.shape)
        x = left + (np.arange(pixels.shape[1]) + .5) * pixel
        y = top + (np.arange(pixels.shape[0]) + .5) * pixel
        # データの端（銀経50・70度、中央の銀緯±3度。平らな原板では銀緯の端は両端ほど外に広がる）からセル3個分より内側。
        y_edge = abs(transformer.transform(position(70., 0.)).ymm)
        x_edge = abs(transformer.transform(position(60., 3.)).xmm)
        margin = 3 * builder.cell
        inner = np.ix_(np.abs(y) < y_edge - margin, np.abs(x) < x_edge - margin)
        return pixels, plates[0], pixels[inner]

    def test_gray_raster_of_uniform_sky_is_uniform_and_keeps_light(self):
        pixels, plate, inner = self.raster_of_uniform_sky("gray")
        # ビン（約0.087 mm）とセル（0.13 mm）の比が整数でなくても、縞は出ない（隣り合う画素の差は階調1段以内）。
        # 平らな原板では空が端ほど広く写るため、開口率は端に向かってなめらかに少し下がる。
        self.assertLessEqual(np.abs(np.diff(inner.astype(int), axis=0)).max(), 1)
        self.assertLessEqual(np.abs(np.diff(inner.astype(int), axis=1)).max(), 1)
        self.assertAlmostEqual(.4, inner.mean() / 255, delta=.05)
        self.assertAlmostEqual(1., plate["open_area_mm2"] / plate["requested_area_mm2"], delta=.005)
        self.assertAlmostEqual(0., plate["capacity_loss_area_mm2"])
        self.assertGreaterEqual(plate["capacity_loss_area_mm2"], 0.)
        self.assertAlmostEqual(inner.max() / 255, plate["max_open_fraction"], delta=.01)

    def test_dither_raster_of_uniform_sky_keeps_light(self):
        pixels, plate, inner = self.raster_of_uniform_sky("dither")
        _, _, gray_inner = self.raster_of_uniform_sky("gray")
        self.assertEqual({0, 255}, set(np.unique(pixels).tolist()))
        self.assertAlmostEqual(gray_inner.mean() / 255, (inner == 255).mean(), delta=.005)
        self.assertAlmostEqual(1., plate["open_area_mm2"] / plate["requested_area_mm2"], delta=.005)

    def test_soft_limit_keeps_differences_in_bright_clouds(self):
        need = np.linspace(0., 4., 401)
        limited = soft_limit(need)
        # 50%までは必要な開口率のまま。その上は100%を超えず、明るい所ほど必ず大きいので、濃淡が残る。
        np.testing.assert_array_equal(need[:51], limited[:51])
        self.assertTrue((np.diff(limited) > 0).all())
        self.assertTrue((limited <= need).all())
        self.assertLess(limited[-1], 1.)
        # 折れ目がない。頭打ちの始まりの前後で、傾きがほとんど変わらない。
        self.assertAlmostEqual(1., (limited[52] - limited[51]) / .01, delta=.05)
        # 100%で切り捨てると同じ白になる、必要な開口率 1.0 と 1.5 の差。
        self.assertAlmostEqual(.816, float(soft_limit(1.)), places=3)
        self.assertAlmostEqual(.932, float(soft_limit(1.5)), places=3)

    def test_mean_open_fraction_uses_the_printed_brightness(self):
        """見え方の表の開口率は、画像では頭打ちの後の値、穴では100%で切った値。"""
        for render, expected in (("gray", soft_limit), ("dither", soft_limit), ("holes", lambda x: min(x, 1.))):
            for need in (.3, .8, 1.6):
                with self.subTest(render=render, need=need):
                    builder = EtchingBuilder(self.t, EtchingSettings(render=render), 69.25)
                    x, y = (math.floor(value / builder.cell) for value in builder._plate_corner((0, 0), 60.05, .05))
                    builder.cells.clear()
                    for ix in range(x - 3, x + 4):
                        for iy in range(y - 3, y + 4):
                            builder.cells[0, 0, ix, iy] = need * builder.cell ** 2
                    self.assertAlmostEqual(float(expected(need)), builder.mean_open_fraction((60., 60.1, 0., .1)))

    def test_raster_saturation_is_clipped_and_not_spilled(self):
        builder = EtchingBuilder(self.t, EtchingSettings(cell_mm=.2, render="gray", raster_dpi=600), 69.25)
        builder.add_sample(position(60.05, .05), 1e4)
        builder.add_sample(position(61.05, .05), .01)
        images, plates = builder.build_raster()
        plate = plates[0]
        self.assertEqual(1., plate["max_open_fraction"])
        self.assertAlmostEqual(plate["requested_area_mm2"] - builder.cell ** 2 - builder.reference_area * .01,
                               plate["capacity_loss_area_mm2"])
        _, _, pixels, left, top, _, _ = images[0]
        pixel = 25.4 / 600
        # 明るいセルの中心（.1, -.1）。画素の中心はセルの中心と一致しないため、補間で少し暗くなる。
        row, col = int((-.1 - top) / pixel), int((.1 - left) / pixel)
        self.assertGreater(pixels[row, col], 200)
        self.assertEqual(pixels.max(), pixels[row - 1:row + 2, col - 1:col + 2].max())
        # 飽和した光は、暗いセルへ移さない。
        far = builder.transformer.transform(position(61.05, .05))
        row, col = int((far.ymm - top) / pixel), int((far.xmm - left) / pixel)
        self.assertLess(pixels[row, col], 20)

    def test_dither_pixels(self):
        quarter = dither_pixels(np.full((60, 80), .25))
        self.assertAlmostEqual(.25, (quarter == 255).mean(), delta=.005)
        np.testing.assert_array_equal(quarter, dither_pixels(np.full((60, 80), .25)))
        self.assertFalse(dither_pixels(np.zeros((5, 7))).any())
        self.assertTrue((dither_pixels(np.ones((5, 7))) == 255).all())
        # 暗い所でも、点の数は光量の合計に近い。8ビットに丸めると 0.001 は0になり、点が1つも打たれない。
        for value in (.003, .001):
            faint = dither_pixels(np.full((1000, 100), value))
            self.assertAlmostEqual(value * faint.size, (faint == 255).sum(), delta=4)

    def test_dither_does_not_draw_lines_at_the_edges(self):
        """画像の始めが暗く、終わりが明るくなると、原板の境目に線が出る。

        1列あたりの過不足は点0.08個分まで。しきい値が一律に0.5なら、どの開口率でも0.1〜0.2個分になる。
        """
        for value in (.01, .02, .04, .08):
            with self.subTest(value=value):
                rows = round(2 / value)
                density = (dither_pixels(np.full((2 * rows + 60, 200), value)) == 255).mean(axis=1)
                self.assertAlmostEqual(value * rows, density[:rows].sum(), delta=.08)
                self.assertAlmostEqual(value * rows, density[-rows:].sum(), delta=.08)
        # 光のない所（開口率0）へ誤差を配らないので、明るい四角の外に点がなく、四角の中の光も減らない。
        square = np.zeros((50, 60))
        square[10:30, 20:45] = .1
        dots = dither_pixels(square) == 255
        self.assertFalse(dots[square == 0].any())
        self.assertAlmostEqual(.1 * 20 * 25, dots.sum(), delta=1)


class GaiaInputTests(unittest.TestCase):
    def test_missing_cache_is_reported(self):
        with tempfile.TemporaryDirectory() as directory:
            with self.assertRaisesRegex(FileNotFoundError, "--download-gaia"):
                load_sky(GaiaSettings(Path(directory)))

    def test_invalid_settings_fail(self):
        for values in ({"bright-limit": "21"}, {"faint-limit": "21.5"}, {"reference-magnitude": "22"},
                       {"sky-bin-deg": ".04"}, {"sky-bin-deg": "2"}, {"sky-bin-deg": ".3"},
                       {"structure-limit": "7"}, {"structure-limit": "21.5"}, {"structure-limit": "x"}):
            with self.subTest(values=values), self.assertRaises(ValueError):
                GaiaSettings.from_properties({f"galaxy.gaia.{k}": v for k, v in values.items()}, Path("unused"))
        self.assertEqual(GaiaSettings(Path("unused/source/gaia")), GaiaSettings.from_properties({}, Path("unused")))
        # 指定がなければ17等。取得する等級の範囲がそれより狭ければ、範囲の中に収める。
        for bright, faint, expected in (("7.5", "21", 17.), ("7.5", "15", 15.), ("18", "21", 18.)):
            self.assertEqual(expected, GaiaSettings.from_properties(
                {"galaxy.gaia.bright-limit": bright, "galaxy.gaia.faint-limit": faint}, Path("unused")).structure)

    def test_blocks_cover_the_sky_and_its_edges_exactly_once(self):
        ranges = sorted(source_id_range(*block) for block in sky_blocks())
        self.assertTrue(all(first[1] <= second[0] for first, second in zip(ranges, ranges[1:])))
        starts, ends = np.array(ranges).T
        # 担当領域の端から0.4度外側までの、どこにある星も、どれか1つの区画の番号の範囲に入る。
        longitudes, latitudes = np.meshgrid(np.linspace(319.6, 480.4, 1609), np.linspace(-20.4, 20.4, 409))
        ids = block_number(longitudes, latitudes, 12) << 35
        found = np.searchsorted(starts, ids, side="right") - 1
        self.assertTrue(((found >= 0) & (ids < ends[found])).all())
        # 担当領域は6271平方度。区画1つは約54平方度なので、余分に照会する区画は端の周りだけ。
        self.assertEqual(154, len(ranges))

    def test_queries_use_flux_and_color_without_sampling(self):
        settings = GaiaSettings(Path("unused"))
        queries = [build_query(settings, block) for block in sky_blocks()]
        self.assertEqual(len(sky_blocks()), len(set(queries)))
        for query in queries:
            self.assertIn("SUM(POWER(10.0, -0.4 * (g - 7.5))) AS flux,", query)
            self.assertIn("COUNT(*)", query)
            self.assertNotIn("TOP", query)
            self.assertIn("g > 7.5 AND g <= 21", query)
            self.assertIn("(a.l >= 320 OR a.l < 120)", query)
            self.assertIn("a.b >= -20 AND a.b < 20", query)
        # 2つの表のどちらも、番号の範囲で絞る。
        query = build_query(settings, (5, 7195))
        for table in "ap":
            self.assertIn(f"{table}.source_id >= 4050424914866339840 AND {table}.source_id < 4050987864819761152", query)

    def test_queries_leave_out_false_and_repeated_sources(self):
        query = build_query(GaiaSettings(Path("unused")), sky_blocks()[0])
        self.assertIn("a.spurious_class = 0", query)
        self.assertIn("(a.astrometric_duplicate_source_id IS NULL OR a.astrometric_duplicate_source_id = a.source_id)", query)
        # 明るい星のまわりの像のかけらを数えないように、19等までは確かな天体だけにする。
        chosen = re.search(r"g <= 21\nAND \((.*)\)\nGROUP", query)[1]
        self.assertEqual("in_gaia_source = 'true' OR g > 19", chosen)
        self.assertIn("a.in_gaia_source\nFROM gaiadr4.all_source_astrometry AS a", query)
        # 測光の表に等級のない星も、およその等級で数える。
        self.assertIn("COALESCE(p.phot_g_mean_mag, a.raw_g_mean_mag) AS g", query)

    def test_faint_star_light_is_selected_by_magnitude(self):
        for limit in (17., 15.5):
            query = build_query(GaiaSettings(Path("unused"), structure=limit), (4, 1000))
            factor = re.search(r"SUM\(POWER\(10\.0, -0\.4 \* \(g - 7\.5\)\) \* (CEILING\(.*\))\) AS flux_faint", query)[1]
            chosen = lambda magnitude: eval(factor, {"CEILING": math.ceil, "g": magnitude})
            # 限界等級ちょうどの星は含まず、少しでも暗い星は含む。
            self.assertEqual([0, 0, 1, 1], [chosen(g) for g in (7.51, limit, limit + 1e-6, 21.)])

    def test_color_weights_are_one_at_color_one(self):
        # Masana et al. (2021) の表1の定数項と一致し、BP−RP = 1 の星の重みが1になる。
        for name, constant in (("flux_scotopic", .40714), ("flux_v", .15969)):
            self.assertAlmostEqual(constant, -sum(COLOR_WEIGHTS[name]), places=4)
            query = build_query(GaiaSettings(Path("unused")), (4, 1000))
            exponent = re.search(r"EXP\((.*?)\)\) AS " + name, query.replace("\n", " ").split("AS flux_color")[1]
                                 if name == "flux_scotopic" else query.split("AS flux_scotopic")[1].replace("\n", " "))[1]
            weight = lambda color: math.exp(eval(re.sub(r"POWER\(bp_rp, (\d)\)", rf"({color})**\1", exponent)))
            self.assertAlmostEqual(1., weight(1.), places=6)
            # 赤い星ほど、暗い所で働く目には暗い。V帯との差も赤い星で開く。
            self.assertLess(weight(3.), weight(2.))
            self.assertLess(weight(2.), 1.)
        self.assertLess(sum(w * 2 ** i for i, w in enumerate(COLOR_WEIGHTS["flux_scotopic"], 1)),
                        sum(w * 2 ** i for i, w in enumerate(COLOR_WEIGHTS["flux_v"], 1)))

    @staticmethod
    def votable(rows, status="OK"):
        """``[(銀経のビン番号, 銀緯のビン番号, 天体数, 光量, 暗い星の分, 色の分かる分, 暗所視, V), ...]`` のVOTable。"""
        names = ("lon_bin", "lat_bin", "source_count", *FLUX_COLUMNS)
        return ('<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE>'
                '<INFO name="QUERY_STATUS" value="OK"/><TABLE>'
                + "".join(f'<FIELD name="{name}"/>' for name in names) + "<DATA><TABLEDATA>"
                + "".join("<TR>" + "".join(f"<TD>{value}</TD>" for value in row) + "</TR>" for row in rows)
                + f'</TABLEDATA></DATA></TABLE><INFO name="QUERY_STATUS" value="{status}"/></RESOURCE></VOTABLE>')

    def convert(self, directory, rows, status="OK", name="block.csv.gz"):
        source, target = Path(directory) / "data.xml", Path(directory) / name
        source.write_text(self.votable(rows, status))
        return _votable_to_csv(source, target, GaiaSettings(Path(directory))), target

    def test_votable_overflow_never_accepted_as_complete(self):
        with tempfile.TemporaryDirectory() as directory, self.assertRaisesRegex(RuntimeError, "OVERFLOW"):
            self.convert(directory, [("300.0", "200.0", 16, *[.01] * 5)], "OVERFLOW")

    def test_votable_with_bad_bins_is_rejected(self):
        good = ("300.0", "200.0", 16, *[.01] * 5)
        for rows, message in (([good, good], "重複"),
                              ([("300.5", *good[1:])], "整数"),
                              ([("1200.0", *good[1:])], "不正"),  # 担当領域の外（銀経120度）
                              ([("3199.0", *good[1:])], "不正"),  # 担当領域の外（銀経319.9度）
                              ([(good[0], "400.0", *good[2:])], "不正"),  # 担当領域の外（銀緯）
                              ([(good[0], "-1.0", *good[2:])], "不正"),
                              ([(*good[:3], 0, *good[4:])], "不正"),
                              ([(*good[:4], -.01, *good[5:])], "不正")):
            with (self.subTest(rows=rows), tempfile.TemporaryDirectory() as directory,
                  self.assertRaisesRegex(ValueError, message)):
                self.convert(directory, rows)

    def test_verified_cache_and_selection_mismatch(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            settings = GaiaSettings(directory)
            # 銀経30.05度・銀緯0.05度。隣のビンには色の分かる天体がなく、色の付いた合計は空欄やNaNで返る。
            counts, target = self.convert(directory, [("300.0", "200.0", 16, .01, .002, .008, .006, .007),
                                                      ("301.0", "200.0", 2, .003, "0.0", "", "NaN", "")])
            self.assertEqual((2, 18), counts)
            # 区画の境目にある同じビンの星が、隣の区画からも返る。
            _, neighbour = self.convert(directory, [("300.0", "200.0", 4, .03, .01, .02, .01, .01)], name="next.csv.gz")
            sums = {**write_files(directory, {"empty.csv.gz": []}),
                    **{path.name: file_sha256(path) for path in (target, neighbour)}}
            names = [target.name, neighbour.name, *["empty.csv.gz"] * (len(sky_blocks()) - 2)]
            files = [{"name": name, "block": list(block), "sha256": sums[name]}
                     for name, block in zip(names, sky_blocks())]

            def write(files, **changes):
                (directory / "manifest.json").write_text(json.dumps(
                    {"complete": True, "selection": settings.provenance(), "files": files, **changes}))

            write(files)
            sky = load_sky(settings)
            self.assertEqual(set(FLUX_COLUMNS), set(sky))
            self.assertEqual({(400, 1600)}, {grid.shape for grid in sky.values()})
            np.testing.assert_allclose([sky[name][200, 700] for name in FLUX_COLUMNS], [.04, .012, .028, .016, .017])
            self.assertEqual([.003, 0., 0., 0., 0.], [sky[name][200, 701] for name in FLUX_COLUMNS])
            self.assertEqual(2, np.count_nonzero(sky["flux"]))
            for changed in ({"faint": 18}, {"structure": 16.}):
                with self.subTest(changed=changed), self.assertRaisesRegex(ValueError, "--download-gaia"):
                    load_sky(GaiaSettings(directory, **changed))
            # 1つの区画（銀河中心のある所）を4つに分けて取ったものは、4つそろっていれば使える。
            number = int(block_number(0., 0., BLOCK_LEVEL))
            whole = next(entry for entry in files if entry["block"][1] == number)
            others = [entry for entry in files if entry is not whole]
            parts = [{**whole, "block": [BLOCK_LEVEL + 1, 4 * number + part]} for part in range(4)]
            write([*others, *parts])
            np.testing.assert_array_equal(sky["flux"], load_sky(settings)["flux"])
            # 区画が足りない・重なっている・取得の途中のデータは使わない。
            for changed, changes, message in ((others, {}, "1回ずつ"),
                                              ([*files, whole], {}, "1回ずつ"),
                                              ([*files, parts[0]], {}, "1回ずつ"),
                                              ([*others, *parts[1:]], {}, "1回ずつ"),
                                              (files, {"complete": False}, "--download-gaia")):
                write(changed, **changes)
                with self.subTest(message=message), self.assertRaisesRegex(ValueError, message):
                    load_sky(settings)
            write(files)
            target.write_bytes(b"broken")
            with self.assertRaisesRegex(ValueError, "チェックサム"):
                load_sky(settings)

    def test_cache_outside_the_sky_or_without_light_is_rejected(self):
        with tempfile.TemporaryDirectory() as directory:
            settings = GaiaSettings(Path(directory))
            for cell in ((130.05, .05, .01, 1), (30.05, 20.05, .01, 1), (30.05, .05, -.01, 1), (30.05, .05, 0., 1)):
                write_cache(directory, [cell], settings)
                with self.subTest(cell=cell), self.assertRaises(ValueError):
                    load_sky(settings)

    def fake_archive(self, queries, too_large):
        """1度ごとのビンの4隅の近くに1天体ずつ、合わせて光量 1 + 銀経 + (銀緯+20)/100 を置いたESAの代わり。

        区画の番号の範囲に入る天体だけを集計して返す。too_large(レベル, 番号) なら時間切れにする。
        """
        corners = np.array([.1, .9])
        lon, lat = (grid.ravel() for grid in np.meshgrid((np.arange(320, 480)[:, None] + corners).ravel() % 360,
                                                         (np.arange(-20, 20)[:, None] + corners).ravel()))
        ids = block_number(lon, lat, 12) << 35

        def download(query, target):
            queries.append(query)
            first, last = map(int, re.search(r"a\.source_id >= (\d+) AND a\.source_id < (\d+)", query).groups())
            level = 12 - (int(math.log2(last - first)) - 35) // 2
            if too_large(level, first >> (35 + 2 * (12 - level))):
                raise _TimeLimitExceeded("Gaia TAP ABORTED")
            inside = (first <= ids) & (ids < last)
            stars = Counter(zip(np.floor(lon[inside]).astype(int).tolist(), np.floor(lat[inside]).astype(int).tolist()))
            Path(target).write_text(self.votable([
                (l, b + 20, count, *[count / 4 * (1 + l + (b + 20) / 100)] * len(FLUX_COLUMNS))
                for (l, b), count in stars.items()]))
            return "https://example.invalid/job"
        return patch.object(gaia_catalog, "_download_votable", download)

    def test_download_splits_blocks_that_time_out_and_reuses_them(self):
        with tempfile.TemporaryDirectory() as directory, patch("sys.stdout", new_callable=StringIO) as stdout:
            settings = GaiaSettings(Path(directory) / "new" / "gaia", sky_step=1.)
            # 銀河中心のある区画だけ、はじめの大きさでも、4つに分けた大きさでも時間切れになる。
            crowded = [(level, int(block_number(0., 0., level))) for level in (BLOCK_LEVEL, BLOCK_LEVEL + 1)]
            total, queries = len(sky_blocks()), []
            with self.fake_archive(queries, lambda *block: block in crowded):
                download_gaia(settings)
                # ほかの区画を全部試した後で4つに分ける。そのうち1つは、さらに4つに分ける。
                self.assertEqual(total + 4 + 4, len(queries))
                for (level, number), tried in zip(crowded, (queries[total:total + 4], queries[total + 4:])):
                    self.assertEqual({build_query(settings, (level + 1, 4 * number + part)) for part in range(4)}, set(tried))
                self.assertIn(f"{total}/{total}", stdout.getvalue())
                self.assertEqual(2, stdout.getvalue().count("時間切れになった1区画を、4つずつに分けて"))
                # 区画の境目で分かれたビンも、足し合わせると元の光量になる。
                first = load_sky(settings)
                expected = 1 + np.arange(320, 480) % 360 + np.arange(40)[:, None] / 100
                for name in FLUX_COLUMNS:
                    np.testing.assert_allclose(first[name], expected, rtol=1e-6)
                # 取得済みなら通信しない。時間切れになった大きさも試し直さない。
                queries.clear()
                download_gaia(settings)
                self.assertEqual([], queries)
                # 1つ壊れたら、その区画だけ取り直す。
                files = json.loads((settings.path / "manifest.json").read_text())["files"]
                self.assertEqual(total - 1 + 3 + 4, len(files))
                (settings.path / files[5]["name"]).write_bytes(b"broken")
                download_gaia(settings)
                self.assertEqual([files[5]["query"]], queries)
                np.testing.assert_array_equal(first["flux"], load_sky(settings)["flux"])

    def test_download_can_continue_after_an_interruption(self):
        with tempfile.TemporaryDirectory() as directory, patch("sys.stdout", new_callable=StringIO):
            settings = GaiaSettings(Path(directory), sky_step=1.)
            total, queries, bad = len(sky_blocks()), [], sky_blocks()[100]
            # 1つの区画が時間切れになり、分けた区画の1つでは通信のエラーになって、途中で止まる。
            broken = build_query(settings, (bad[0] + 1, 4 * bad[1] + 1))
            with self.fake_archive(queries, lambda *block: block == bad):
                download = gaia_catalog._download_votable

                def fail_once(query, target):
                    if query == broken and queries.count(broken) == 0:
                        queries.append(query)
                        raise OSError("disconnected")
                    return download(query, target)

                with patch.object(gaia_catalog, "_download_votable", fail_once):
                    with self.assertRaisesRegex(OSError, "disconnected"):
                        download_gaia(settings)
                    self.assertFalse((settings.path / "manifest.json").exists())
                    # 前の実行で分けた区画は、分けた大きさのまま続きから取得する。
                    queries.append("2回目")
                    download_gaia(settings)
            again = queries[queries.index("2回目") + 1:]
            self.assertIn(broken, again)
            self.assertNotIn(build_query(settings, bad), again)
            self.assertLessEqual(len(again), 4)
            self.assertEqual(total + 3, len(json.loads((settings.path / "manifest.json").read_text())["files"]))
            load_sky(settings)

    def test_download_gives_up_when_the_smallest_block_times_out(self):
        with tempfile.TemporaryDirectory() as directory, patch("sys.stdout", new_callable=StringIO):
            settings = GaiaSettings(Path(directory), sky_step=1.)
            queries, bad = [], int(block_number(0., 0., BLOCK_LEVEL))
            with self.fake_archive(queries, lambda level, number: number >> 2 * (level - BLOCK_LEVEL) == bad):
                with self.assertRaisesRegex(RuntimeError, "もう一度実行"):
                    download_gaia(settings)
            # ほかの区画は全部取得しておく。途中までの取得を、完成したキャッシュとして残さない。
            self.assertEqual(len(sky_blocks()) + sum(4 ** times for times in range(1, SMALLEST_BLOCK_LEVEL - BLOCK_LEVEL + 1)),
                             len(queries))
            self.assertFalse((settings.path / "manifest.json").exists())

    def test_download_tries_again_when_a_job_fails(self):
        error, settings, block = gaia_catalog._JobFailed("Gaia TAP ERROR: no connection"), GaiaSettings(Path("unused")), (3, 100)
        for failures in (0, 2, 4, 5):
            with (self.subTest(failures=failures), patch("time.sleep") as sleep, patch("sys.stdout", new_callable=StringIO),
                  patch.object(gaia_catalog, "_download_block", side_effect=[*[error] * failures, "entry"])):
                if failures < 5:
                    self.assertEqual("entry", gaia_catalog._fetch_block(settings, block))
                else:
                    # 何度やり直しても直らなければ、エラーの内容を示して止める。
                    with self.assertRaisesRegex(RuntimeError, "no connection"):
                        gaia_catalog._fetch_block(settings, block)
                self.assertEqual(min(failures, 4), sleep.call_count)

    def test_job_ends_as_a_result_a_time_limit_or_an_error(self):
        url = gaia_catalog.TAP_URL + "/async/1"
        with tempfile.TemporaryDirectory() as directory, patch("time.sleep"):
            target = Path(directory) / "result.xml"
            for phase, failure in (("COMPLETED", None), ("ABORTED", _TimeLimitExceeded), ("ERROR", gaia_catalog._JobFailed)):
                pages = {"/phase": iter([b"QUEUED", b"EXECUTING", phase.encode()]), "/results/result": iter([b"<table/>"]),
                         "/error": iter([b"no connection"])}

                def request(address, data=None):
                    response = BytesIO(b"" if data else next(pages[address.removeprefix(url)]))
                    response.geturl = lambda: url
                    return response

                with self.subTest(phase=phase), patch.object(gaia_catalog, "_request", request):
                    if failure:
                        with self.assertRaisesRegex(failure, "no connection" if phase == "ERROR" else url):
                            gaia_catalog._download_votable("SELECT 1", target)
                    else:
                        self.assertEqual(url, gaia_catalog._download_votable("SELECT 1", target))
                        self.assertEqual("<table/>", target.read_text())

    def test_request_is_anonymous_and_retries_only_temporary_errors(self):
        def error(code):
            return urllib.error.HTTPError("https://example.invalid", code, "error", {}, None)
        for failures, calls in (([], 1), ([urllib.error.URLError("reset"), error(503)], 3), ([error(400)], 1),
                                ([error(500)] * 5, 5)):
            with (self.subTest(failures=failures), patch("time.sleep"),
                  patch("urllib.request.urlopen", side_effect=[*failures, "response"]) as urlopen):
                if calls > len(failures):
                    self.assertEqual("response", _request("https://example.invalid", {"QUERY": "x"}))
                else:
                    with self.assertRaises(urllib.error.HTTPError):
                        _request("https://example.invalid", {"QUERY": "x"})
                self.assertEqual(calls, urlopen.call_count)
                self.assertEqual({"User-agent": "python-urllib"}, urlopen.call_args.args[0].headers)


class GaiaCommandTests(unittest.TestCase):
    def config_and_input(self, directory):
        directory = Path(directory)
        write_cache(directory / "gaia", [(60.05, .05, .01, 1)])
        config = directory / "galaxy.properties"
        config.write_text("galaxy.gaia.input=gaia\ncolor.invert=yes\n")
        return config

    def test_real_svg_pipeline_has_no_prompts(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.config_and_input(directory)
            with (patch("builtins.input", side_effect=AssertionError("unexpected prompt")),
                  patch("sys.stdout", new_callable=StringIO)):
                self.assertEqual(0, main(["-svg", "-f", str(config)]))
            output = Path(directory) / "output" / "galaxy" / "inverted"
            pages = sorted(output.glob("*.svg"))
            self.assertEqual(1, len(pages))
            self.assertEqual(pages, sorted(output.iterdir()))
            holes = [c for c in ET.parse(pages[0]).getroot().findall("{http://www.w3.org/2000/svg}circle")
                     if not c.get("stroke")]
            self.assertGreater(len(holes), 0)
            self.assertTrue(all(math.isclose(float(c.attrib["r"][:-2]), .01) for c in holes))

    def test_missing_input_does_not_overwrite_existing_output(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.config_and_input(directory)
            output = Path(directory) / "output" / "galaxy" / "inverted"
            output.mkdir(parents=True)
            sentinel = output / "galaxy-0.svg"
            sentinel.write_text("existing plate")
            (Path(directory) / "gaia" / "manifest.json").unlink()
            with patch("sys.stdout", new_callable=StringIO), patch("sys.stderr", new_callable=StringIO):
                self.assertEqual(2, main(["-f", str(config)]))
            self.assertEqual("existing plate", sentinel.read_text())

    def test_pdf_pipeline(self):
        from pypdf import PdfReader
        with tempfile.TemporaryDirectory() as directory:
            config = self.config_and_input(directory)
            with patch("sys.stdout", new_callable=StringIO):
                self.assertEqual(0, main(["-PDF", "-f", str(config)]))
            pages = sorted((Path(directory) / "output" / "galaxy" / "inverted").glob("*.pdf"))
            self.assertEqual(1, len(pages))
            self.assertEqual(["N1", "N0", "S0", "S1"], PdfReader(pages[0]).pages[0].extract_text().split())
            self.assertEqual(pages, sorted((Path(directory) / "output" / "galaxy" / "inverted").iterdir()))

    def column_config(self, directory, settings):
        directory = Path(directory)
        write_cache(directory / "gaia", [(60.05, .05, .05, 1), (340.05, .05, .05, 1)])
        config = directory / "galaxy.properties"
        config.write_text("galaxy.gaia.input=gaia\ncolor.invert=yes\nplate.frame-diameter=22\n"
                          "galaxy.etch.flux-gain=1\n" + settings)
        return config

    def test_columns_side_by_side_with_changed_settings(self):
        from pypdf import PdfReader
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "column.count=2\ncolumn.2.galaxy.etch.flux-gain=2\n")
            with patch("sys.stdout", new_callable=StringIO) as stdout:
                self.assertEqual(0, main(["-f", str(config)]))
            self.assertIn("列2: galaxy.etch.flux-gain = 2", stdout.getvalue())
            output = Path(directory) / "output" / "galaxy" / "inverted"
            # 上から N1・N0・S0・S1 の1組を2列並べ、1用紙に収める。
            self.assertEqual(["galaxy-0.svg", "galaxy.pdf"], sorted(p.name for p in output.iterdir()))
            text = PdfReader(output / "galaxy.pdf").pages[0].extract_text()
            for label in ("#1", "(no changes)", "#2", "galaxy.etch.flux-gain = 2", "N0 #1", "S1 #2"):
                self.assertIn(label, text)
            svg = ET.parse(output / "galaxy-0.svg").getroot()
            namespace = "{http://www.w3.org/2000/svg}"
            texts = [element.text for element in svg.iter(namespace + "text")]
            self.assertEqual(["#1", "(no changes)", "#2", "galaxy.etch.flux-gain = 2"], texts[:4])
            self.assertEqual(8, sum(" #" in t for t in texts))
            # 左の列は x < 105 mm、右の列は x > 105 mm。光量倍率2の右の列は穴が約2倍。
            sides = Counter(float(c.attrib["cx"][:-2]) > 105 for c in svg.iter(namespace + "circle"))
            self.assertGreater(sides[False], 0)
            self.assertAlmostEqual(2., sides[True] / sides[False], delta=.2)

    def test_single_column_output_is_unchanged(self):
        with tempfile.TemporaryDirectory() as directory:
            plain, counted = (self.column_config(Path(directory) / name, settings)
                              for name, settings in (("plain", ""), ("counted", "column.count=1\n")))
            with patch("sys.stdout", new_callable=StringIO):
                self.assertEqual(0, main(["-svg", "-f", str(plain)]))
                self.assertEqual(0, main(["-svg", "-f", str(counted)]))
            pages = [config.parent / "output" / "galaxy" / "inverted" / "galaxy-0.svg" for config in (plain, counted)]
            self.assertEqual(pages[0].read_text(), pages[1].read_text())
            texts = [e.text for e in ET.parse(pages[0]).getroot().iter("{http://www.w3.org/2000/svg}text")]
            self.assertEqual(["N1", "N0", "S0", "S1"], texts)

    def test_rows_copy_all_columns(self):
        from pypdf import PdfReader
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "column.count=2\ncolumn.2.galaxy.etch.flux-gain=2\nplate.repeat=2\n"
                                                   "plate.select=N0,N1\n")
            with patch("sys.stdout", new_callable=StringIO):
                self.assertEqual(0, main(["-f", str(config)]))
            output = Path(directory) / "output" / "galaxy" / "inverted"
            self.assertEqual(["galaxy-0.svg", "galaxy.pdf"], sorted(p.name for p in output.iterdir()))
            self.assertEqual(8, PdfReader(output / "galaxy.pdf").pages[0].extract_text().count(" #"))
            svg = ET.parse(output / "galaxy-0.svg").getroot()
            namespace = "{http://www.w3.org/2000/svg}"
            texts = [element.text for element in svg.iter(namespace + "text")]
            # 見出しは用紙の上に1回。原板名は2列×2回×2枚。
            self.assertEqual(["#1", "(no changes)", "#2", "galaxy.etch.flux-gain = 2"], texts[:4])
            self.assertEqual(sorted([f"{name} #{column}" for name in ("N0", "N1") for column in (1, 2)] * 2),
                             sorted(texts[4:]))
            # 上半分の1回目を148.5 mm下へずらすと、下半分の2回目に一致する。
            circles = [(float(c.attrib["cx"][:-2]), float(c.attrib["cy"][:-2]), c.attrib["r"])
                       for c in svg.iter(namespace + "circle")]
            first = sorted((x, round(y, 6), r) for x, y, r in circles if y < 148.5)
            second = sorted((x, round(y - 148.5, 6), r) for x, y, r in circles if y >= 148.5)
            self.assertGreater(len(first), 4)
            self.assertEqual(first, second)

    def test_rows_of_images_are_copies(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "galaxy.etch.render=gray\nplate.repeat=2\nplate.select=N0,S1\n")
            with patch("sys.stdout", new_callable=StringIO):
                self.assertEqual(0, main(["-svg", "-f", str(config)]))
            svg = Path(directory) / "output" / "galaxy" / "inverted" / "galaxy-0.svg"
            images = self.svg_images(svg)
            self.assertEqual(4, len(images))
            np.testing.assert_array_equal(images[0][1], images[1][1])
            np.testing.assert_array_equal(images[2][1], images[3][1])
            namespace = "{http://www.w3.org/2000/svg}"
            texts = [e for e in ET.parse(svg).getroot().iter(namespace + "text")]
            # 選んだ順を2回繰り返す。
            positions = sorted((float(e.attrib["y"][:-2]), e.text) for e in texts)
            self.assertEqual(["N0", "S1", "N0", "S1"], [text for _, text in positions])

    def test_one_row_output_is_unchanged(self):
        with tempfile.TemporaryDirectory() as directory:
            plain, counted = (self.column_config(Path(directory) / name, "plate.select=N0,N1\n" + settings)
                              for name, settings in (("plain", ""), ("counted", "plate.repeat=1\n")))
            with patch("sys.stdout", new_callable=StringIO):
                self.assertEqual(0, main(["-svg", "-f", str(plain)]))
                self.assertEqual(0, main(["-svg", "-f", str(counted)]))
            pages = [config.parent / "output" / "galaxy" / "inverted" / "galaxy-0.svg" for config in (plain, counted)]
            self.assertEqual(pages[0].read_text(), pages[1].read_text())

    def test_invalid_column_settings_fail_before_output(self):
        cases = (
            ("column.count=0\n", "column.count"),
            ("column.count=two\n", "column.count"),
            ("column.count=2\ncolumn.3.galaxy.etch.flux-gain=2\n", "1〜2"),
            ("column.count=2\ncolumn.x.galaxy.etch.flux-gain=2\n", "列番号"),
            ("column.count=2\ncolumn.2.galaxy.etch.flux-gian=2\n", "列の指定なし"),
            ("column.count=2\ncolumn.2.plate.frame-diameter=10\n", "全列共通"),
            ("column.count=2\ncolumn.2.color.invert=no\n", "全列共通"),
            ("column.count=2\ncolumn.2.plate.select=N0\n", "全列共通"),
            ("plate.repeat=2\ncolumn.count=2\ncolumn.2.plate.repeat=1\n", "全列共通"),
            ("plate.repeat=0\n", "plate.repeat"),
            ("plate.repeat=two\n", "plate.repeat"),
            ("plate.per-column=-1\n", "plate.per-column"),
            # 全原板を2回繰り返すと1列に8枚で、1枚は 297 / 8 = 37.125 mmまで。
            ("plate.repeat=2\nplate.frame-diameter=40\n", "plate.frame-diameter"),
            ("plate.select=N0,X1\n", "plate.select"),
            ("plate.select=\n", "plate.select"),
            ("plate.select=N0,N0\n", "2回"),
            ("plate.row=2\n", "plate.row は廃止"),
            ("plate.column=1\n", "plate.column は廃止"),
            ("row.count=2\n", "row.count は廃止"),
            ("galaxy.etch.milky-way=yes\n", "galaxy.etch.background-subtract"),
            ("galaxy.etch.milky-way.gamma=1\n", "galaxy.etch.milky-way.gamma は廃止"),
            ("galaxy.etch.band=red\n", "galaxy.etch.band"),
            ("column.count=2\ncolumn.2.galaxy.etch.flux-gain=2\ncolumn.02.galaxy.etch.flux-gain=3\n", "重複"),
            ("column.count=2\ncolumn.2.galaxy.etch.flux-gain=-1\n", "列2: galaxy.etch.flux-gain"),
            ("column.count=2\ngalaxy.gaia.faint-limit=17\ncolumn.2.galaxy.gaia.faint-limit=16\n",
             "galaxy.gaia.input"),
            # 原板が列の幅（210 mm ÷ 列の数）に収まらない。
            ("column.count=10\n", "plate.frame-diameter"),
            ("column.count=4\nplate.frame-diameter=60\n", "plate.frame-diameter"),
            # 原板は収まるが、列の見出しが一番上の原板名と重なる。
            ("column.count=2\nplate.frame-diameter=60\ncolumn.2.galaxy.etch.flux-gain=2\n", "列の見出し"),
        )
        for settings, message in cases:
            with (self.subTest(settings=settings), tempfile.TemporaryDirectory() as directory,
                  patch("sys.stdout", new_callable=StringIO), patch("sys.stderr", new_callable=StringIO) as stderr):
                config = self.column_config(directory, settings)
                self.assertEqual(2, main(["-f", str(config)]))
                self.assertIn(message, stderr.getvalue())
                self.assertFalse((Path(directory) / "output").exists())

    @staticmethod
    def svg_images(path):
        """SVGの画像を ``(x mm, 画素の配列)`` で返す。"""
        found = []
        for element in ET.parse(path).getroot().iter("{http://www.w3.org/2000/svg}image"):
            data = element.attrib["{http://www.w3.org/1999/xlink}href"].removeprefix("data:image/png;base64,")
            found.append((float(element.attrib["x"][:-2]), np.asarray(Image.open(BytesIO(base64.b64decode(data))))))
        return found

    def test_columns_mix_holes_and_images(self):
        from pypdf import PdfReader
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "galaxy.etch.render=holes\ncolumn.count=2\n"
                                                   "column.2.galaxy.etch.render=gray\n")
            with patch("sys.stdout", new_callable=StringIO) as stdout:
                self.assertEqual(0, main(["-mirrored", "-f", str(config)]))
            self.assertIn("1200 dpi の階調の画像", stdout.getvalue())
            output = Path(directory) / "output" / "galaxy" / "inverted"
            svg = output / "galaxy-0.svg"
            holes = [c for c in ET.parse(svg).getroot().iter("{http://www.w3.org/2000/svg}circle")
                     if not c.get("stroke") and c.get("fill") == "white"]
            self.assertGreater(len(holes), 0)
            self.assertTrue(all(float(c.attrib["cx"][:-2]) < 105 for c in holes))
            # 光のある N0 と S1 だけに、右の列の画像がある。黒地に白で、光の所が明るい。
            images = self.svg_images(svg)
            self.assertEqual(2, len(images))
            self.assertTrue(all(x > 105 and pixels.max() > 0 and pixels.min() == 0 for x, pixels in images))
            pages = PdfReader(output / "galaxy.pdf").pages
            self.assertEqual([2, 2], [len(page.images) for page in pages])

    def test_normal_color_images_are_black_on_white(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "galaxy.etch.render=dither\n")
            config.write_text(config.read_text().replace("color.invert=yes", "color.invert=no"))
            with patch("sys.stdout", new_callable=StringIO):
                self.assertEqual(0, main(["-svg", "-f", str(config)]))
            images = self.svg_images(Path(directory) / "output" / "galaxy" / "normal" / "galaxy-0.svg")
            self.assertEqual(2, len(images))
            for _, pixels in images:
                self.assertEqual({0, 255}, set(np.unique(pixels).tolist()))
                self.assertGreater((pixels == 255).mean(), .9)

    def test_selected_plates_keep_position_and_content(self):
        with tempfile.TemporaryDirectory() as directory:
            settings = "galaxy.gaia.sky-bin-deg=1\ngalaxy.etch.background-subtract=1\ngalaxy.etch.render=gray\n"
            everything = self.column_config(Path(directory) / "all", settings)
            selected = self.column_config(Path(directory) / "selected", settings + "plate.select = N0, N1\n")
            # S1 と S0 の暗い所（小さな星雲のほか）が背景になる。S1・S0 を除いて計算すると、引く量が増えて N0 の画像が変わる。
            sky = whole_sky(lambda lon, lat: .5 if 335. < lon < 340. and abs(lat) < 3. else
                            .1 if lon >= 320. or lon < 32. else .4 + .02 * lat)
            for config in (everything, selected):
                write_cache(config.parent / "gaia", sky, GaiaSettings(config.parent / "gaia", sky_step=1.))
            with patch("sys.stdout", new_callable=StringIO) as stdout:
                self.assertEqual(0, main(["-svg", "-f", str(everything)]))
                self.assertIn("背景の差し引き: 0.1（7.5等星換算/平方度", stdout.getvalue())
                stdout.truncate(0)
                self.assertEqual(0, main(["-svg", "-f", str(selected)]))
            self.assertIn("N0:", stdout.getvalue())
            self.assertNotIn("S1:", stdout.getvalue())
            namespace = "{http://www.w3.org/2000/svg}"
            pages = [config.parent / "output" / "galaxy" / "inverted" / "galaxy-0.svg"
                     for config in (everything, selected)]
            roots = [ET.parse(page).getroot() for page in pages]
            self.assertEqual(["N0", "N1"], [e.text for e in roots[1].iter(namespace + "text")])
            frames = [[c.attrib for c in root.iter(namespace + "circle") if c.get("stroke")] for root in roots]
            self.assertEqual([4, 2], [len(f) for f in frames])
            # 全原板で作ったときの N0・N1 の画像と、S1 の光も含めて決めた背景の明るさまで含めて同じ。
            images = [self.svg_images(page) for page in pages]
            self.assertEqual([4, 2], [len(found) for found in images])
            for expected, found in zip(images[0], images[1]):
                self.assertGreater(found[1].max(), 0)
                self.assertTrue(np.array_equal(expected[1], found[1]))

    def test_per_column_splits_pages_in_select_order(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.config_and_input(directory)
            write_cache(Path(directory) / "gaia", [(60.05, .05, .01, 1), (20.05, .05, .01, 1)])
            for settings, pages in (("plate.select=N1,N0,S0\nplate.per-column=2\n", [["N1", "N0"], ["S0"]]),
                                    ("plate.select=S0\nplate.per-column=1\n", [["S0"]]),
                                    ("plate.select=N0,S0\n", [["N0", "S0"]])):
                with self.subTest(settings=settings):
                    config.write_text("galaxy.gaia.input=gaia\ncolor.invert=yes\n" + settings)
                    output = Path(directory) / "output" / "galaxy" / "inverted"
                    for page in output.glob("*"):
                        page.unlink()
                    with patch("sys.stdout", new_callable=StringIO):
                        self.assertEqual(0, main(["-svg", "-f", str(config)]))
                    found = sorted(output.iterdir())
                    self.assertEqual([f"galaxy-{i}.svg" for i in range(len(pages))], [p.name for p in found])
                    self.assertEqual(pages, [[e.text for e in ET.parse(p).getroot().iter("{http://www.w3.org/2000/svg}text")]
                                             for p in found])

    def test_visibility_table_compares_sky_and_plates(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "galaxy.gaia.sky-bin-deg=1\ngalaxy.etch.background-subtract=1\n"
                                                   "galaxy.etch.render=gray\nplate.select=N0,N1\n")
            # 背景10、天の川50、いて座の側90（7.5等の星が1平方度あたり何個分か）。
            sky = whole_sky(lambda lon, lat: 10. if abs(lat) > 9 else 90. if lon < 20 or lon > 340 else 50.)
            write_cache(Path(directory) / "gaia", sky, GaiaSettings(Path(directory) / "gaia", sky_step=1.))
            with patch("sys.stdout", new_callable=StringIO) as stdout:
                self.assertEqual(0, main(["-svg", "-f", str(config)]))
            rows = {name: next(line.split() for line in stdout.getvalue().splitlines() if line.endswith("  " + name))
                    for name in CHECK_REGIONS}
            # 25.496 − 2.5 log10(50) = 21.25等。背景10を引くので、原板では (90 − 10) / (50 − 10) = 2倍になる。
            self.assertEqual(["21.25", "1.00", "1.00"], rows["はくちょう座の星の雲"][:3])
            self.assertEqual(["1.80", "2.00", "-"], rows["いて座の星の雲"][1:4])
            self.assertEqual("1.00", rows["ケフェウス座"][2])
            self.assertRegex(rows["ケフェウス座"][3], r"^\d+%$")

    def test_columns_with_the_same_settings_are_computed_once(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "column.count=3\ncolumn.2.galaxy.etch.flux-gain=2\n"
                                                   "galaxy.etch.render=gray\n")
            with patch("sys.stdout", new_callable=StringIO) as stdout:
                self.assertEqual(0, main(["-svg", "-f", str(config)]))
            self.assertEqual(1, stdout.getvalue().count("設定が同じ列の原板を使います"))
            self.assertEqual(1, stdout.getvalue().count("光量を読み込んでいます"))
            images = self.svg_images(Path(directory) / "output" / "galaxy" / "inverted" / "galaxy-0.svg")
            self.assertEqual(6, len(images))
            columns = [[pixels for x, pixels in images if left <= x < left + 70] for left in (0, 70, 140)]
            self.assertEqual([2, 2, 2], [len(column) for column in columns])
            for first, second, third in zip(*columns):
                np.testing.assert_array_equal(first, third)
                self.assertGreater(second.max(), first.max())

    def test_default_outputs_svg_and_pdf(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.config_and_input(directory)
            with patch("sys.stdout", new_callable=StringIO):
                self.assertEqual(0, main(["-f", str(config)]))
            output = Path(directory) / "output" / "galaxy" / "inverted"
            self.assertEqual(["galaxy-0.svg", "galaxy.pdf"], sorted(p.name for p in output.iterdir()))

    def test_mirrored_outputs_svg_and_pdf_too(self):
        from pypdf import PdfReader
        with tempfile.TemporaryDirectory() as directory:
            config = self.config_and_input(directory)
            with patch("sys.stdout", new_callable=StringIO):
                self.assertEqual(0, main(["-mirrored", "-f", str(config)]))
            output = Path(directory) / "output" / "galaxy" / "inverted"
            self.assertEqual(["galaxy-0.svg", "galaxy.pdf"], sorted(p.name for p in output.iterdir()))
            self.assertEqual(2, len(PdfReader(output / "galaxy.pdf").pages))


class BundledConfigTests(unittest.TestCase):
    def test_bundled_gaia_configs_are_valid(self):
        """同梱の設定ファイルが、生成の前の検査（列の設定・見出しの大きさを含む）を通る。"""
        from gingaforge.config import PROJECT_ROOT, load_properties
        from gingaforge.gaia_etch import (_column_headings, _column_properties, _init_galaxy_transformer,
                                          _init_plate_writer, _plate_order)
        ohp = LightSettings("v", 0., 1., 15., 5., 8.)
        expected = {
            "gaia-etch.properties": [("holes", .05, LightSettings("scotopic", .3))],
            "gaia-ohp.properties": [("gray", .7, ohp)] * 3,
            # どの列も背景を引く。ドームに一様な光は足さないので、天の川の外側が明るくなる版は入れない。
            "gaia-ohp-test.properties": [("gray", .7, replace(ohp, structure_scale_deg=scale)) for scale in (4., 8., 40.)],
        }
        orders = {"gaia-etch.properties": [(0, 1), (0, 0)]}
        for name, columns in expected.items():
            with self.subTest(name=name):
                path = PROJECT_ROOT / name
                props = load_properties(path)
                found = _column_properties(props)
                settings = [(EtchingSettings.from_properties(column), LightSettings.from_properties(column))
                            for _, column in found]
                self.assertEqual(columns, [(etching.render, etching.flux_gain, light) for etching, light in settings])
                self.assertEqual({0.}, {etching.overlap_deg for etching, _ in settings})
                for _, column in found:
                    self.assertEqual(GaiaSettings(path.parent / "source" / "gaia"),
                                     GaiaSettings.from_properties(column, path.parent))
                    _init_galaxy_transformer(column)
                _init_plate_writer(props, path, column_headings=_column_headings([change for change, _ in found]))
                self.assertEqual(orders.get(name, [(0, 1), (0, 0), (1, 0)]), _plate_order(props))

    def test_ohp_test_print_differs_only_in_columns(self):
        """試し刷りの設定が、列ごとの指定のほかは gaia-ohp.properties と同じ。"""
        from gingaforge.config import PROJECT_ROOT, load_properties
        plain, test = ({key: value for key, value in load_properties(PROJECT_ROOT / name).items()
                        if not key.startswith("column.")} for name in ("gaia-ohp.properties", "gaia-ohp-test.properties"))
        self.assertEqual(plain, test)


if __name__ == "__main__":
    unittest.main()
