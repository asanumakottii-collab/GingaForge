import base64
import csv
import gzip
from io import BytesIO
import json
import math
from pathlib import Path
import tempfile
import unittest
import xml.etree.ElementTree as ET
from io import StringIO
from unittest.mock import patch

from gingaforge.gaia_catalog import (GaiaSettings, build_queries, iter_flux_bins, iter_flux_samples,
                          _votable_to_csv, file_sha256)
from gingaforge.gaia_ohp import GalaxyTransformer, main
from gingaforge.galaxy_plate import PlateBuilder, PlateSettings, dither_pixels, fade_gain
from gingaforge.models import SpherePosition
import numpy as np
from PIL import Image


def position(lon, lat=0.):
    return SpherePosition.from_galactic(lon, lat)


def lens_at_projector(horizontal=0., vertical=0., lens=50.):
    """ドームと投影機の位置を10^9倍にし、レンズ中心を投影機中心とみなせる変換（円筒投影の半径は約 lens mm）。"""
    k = 1e9
    return GalaxyTransformer(.1, 6500. * k, horizontal * k, vertical * k, 0., lens)


def write_cache(directory, cells, settings=None):
    """``{領域番号: [(銀経, 銀緯, 光量, 天体数), ...]}`` から検証可能なGaiaキャッシュを作る。"""
    directory = Path(directory)
    directory.mkdir(parents=True, exist_ok=True)
    settings = settings or GaiaSettings(directory)
    regions = GalaxyTransformer.LONGITUDE_REGIONS
    files = []
    for index in range(len(regions)):
        path = directory / f"region-{index}.csv.gz"
        with gzip.open(path, "wt", newline="") as stream:
            writer = csv.writer(stream)
            writer.writerow(["l", "b", "relative_flux", "source_count"])
            writer.writerows(cells.get(index, []))
        files.append({"name": path.name, "sha256": file_sha256(path)})
    manifest = {"complete": True, "files": files,
                "selection": settings.provenance(regions, GalaxyTransformer.LATITUDE_LIMIT)}
    (directory / "manifest.json").write_text(json.dumps(manifest))
    return directory


class PlateTests(unittest.TestCase):
    def setUp(self):
        self.t = GalaxyTransformer(.1, 6500., 0., 0., 50., 19.)
        self.settings = PlateSettings()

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

    def test_final_dimensions_follow_scale(self):
        def run(scale):
            settings = PlateSettings.from_properties({"scale": str(scale)})
            transformer = GalaxyTransformer(.1 * scale, 6500. * scale, 0., 0., 50. * scale, 19. * scale)
            builder = PlateBuilder(transformer, settings, 69.25)
            builder.add_sample(position(60.01, .01), .1)
            return builder, builder.build_raster()[1][0]
        (plain, small), (doubled, large) = run(1), run(2)
        self.assertAlmostEqual(.2, plain.cell)
        self.assertAlmostEqual(.4, doubled.cell)  # セル幅 * scale
        # 面積はすべて4倍になり、開口率は変わらない。
        self.assertAlmostEqual(4., large["requested_area_mm2"] / small["requested_area_mm2"])
        self.assertAlmostEqual(small["max_open_fraction"], large["max_open_fraction"])

    def test_outside_regions_and_physical_frame(self):
        builder = PlateBuilder(self.t, self.settings, .1)
        builder.add_sample(position(150.), 1.)
        builder.add_sample(position(60., 21.), 1.)
        builder.add_sample(position(60., 10.), 1.)
        builder.add_sample(position(60.01, .01), 1.)
        self.assertEqual({(0, 0)}, {key[:2] for key in builder.cells})
        images, _ = builder.build_raster()
        self.assertEqual([(0, 0)], [image[:2] for image in images])
        distances = self.lit_distances(images[0])
        self.assertGreater(len(distances), 0)
        self.assertLessEqual(distances.max(), .1)

    @staticmethod
    def lit_distances(image):
        """画像の光のある画素の、原板中心からの距離（mm）。"""
        _, _, pixels, left, top, width, height = image
        rows, cols = np.nonzero(pixels)
        return np.hypot(left + (cols + .5) * width / pixels.shape[1], top + (rows + .5) * height / pixels.shape[0])

    def test_circular_frame_keeps_light_inside_circle(self):
        # 直径7 mmの円。外接正方形の角に当たる光も足すが、円の外は光を通さない。
        images = {}
        for radius in (3.5, 69.25):
            builder = PlateBuilder(self.t, self.settings, radius)
            builder.add_bin(50., 70., -10., 10., 100.)
            images[radius] = self.lit_distances(builder.build_raster()[0][0])
        self.assertGreater(images[69.25].max(), 4.5)
        self.assertGreater(images[3.5].max(), 3.4)
        self.assertLessEqual(images[3.5].max(), 3.5)

    def test_four_units_do_not_share_flux(self):
        builder = PlateBuilder(self.t, self.settings, 69.25)
        fluxes = {(1, 0): .006, (0, 0): .012, (0, 1): .018, (1, 1): .024}
        for lon, flux in zip((20.01, 60.01, 100.01, 340.01), fluxes.values()):
            builder.add_sample(position(lon, .01), flux)
        images, plates = builder.build_raster()
        self.assertEqual(["N0", "N1", "S0", "S1"], [plate["plate"] for plate in plates])
        self.assertEqual([(0, 0), (0, 1), (1, 0), (1, 1)], [image[:2] for image in images])
        for image, plate in zip(images, plates):
            self.assertAlmostEqual(fluxes[image[:2]] * builder.reference_area, plate["requested_area_mm2"])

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
        return {key: value / builder._solid_angle_deg2(key[:2], *key[2:]) for key, value in builder.cells.items()}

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
        settings = PlateSettings(cell_mm=.4)
        area = PlateBuilder(lens_at_projector(), settings, 69.25)
        point = PlateBuilder(lens_at_projector(), settings, 69.25)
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
        area = PlateBuilder(transformer, PlateSettings(cell_mm=.4), 69.25)
        point = PlateBuilder(transformer, PlateSettings(cell_mm=.4), 69.25)
        count = self.uniform_sky((area, point), 90., 10., add_point=point)
        self.assertEqual({(0, 1)}, {key[:2] for key in area.cells})
        self.assertAlmostEqual(1., sum(area.cells.values()) / (count * area.reference_area), places=12)
        self.assertGreater(self.largest_step_between_neighbours(point.cells), .2)
        self.assertLess(self.largest_step_between_neighbours(self.per_solid_angle(area)), .005)

    def test_bin_is_split_by_overlap_area(self):
        builder = PlateBuilder(lens_at_projector(), PlateSettings(cell_mm=.4), 69.25)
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
        builder = PlateBuilder(self.t, self.settings, 69.25)
        builder.add_bin(150., 150.1, 0., .1, 1.)
        builder.add_bin(60., 60.1, 20.5, 20.6, 1.)
        self.assertEqual({}, dict(builder.cells))
        # 銀緯20度ちょうどの天体だけを集計した幅0のビンは、点として1つのセルに入る。
        builder.add_bin(60., 60.1, 20., 20., 1.)
        self.assertEqual(1, len(builder.cells))
        self.assertAlmostEqual(builder.reference_area, sum(builder.cells.values()))
        with self.assertRaises(ValueError):
            builder.add_bin(60., 60.1, 0., .1, -1.)

    def test_invalid_plate_settings_fail(self):
        for key, value in (("galaxy.ohp.flux-gain", "nan"), ("scale", "inf"),
                           ("galaxy.ohp.cell-size-mm", "0"),
                           ("galaxy.ohp.milky-way.black-percentile", "-1"),
                           ("galaxy.ohp.milky-way.black-percentile", "95"),
                           ("galaxy.ohp.milky-way.anchor-percentile", "101"),
                           ("galaxy.ohp.milky-way.gamma", "0"),
                           ("galaxy.ohp.milky-way.smoothing-mm", "-1"),
                           ("galaxy.ohp.milky-way.smoothing-mm", "100")):
            with self.subTest(key=key, value=value), self.assertRaises(ValueError):
                PlateSettings.from_properties({key: value})

    def milky_way_builder(self, **settings):
        # 原板上 ±8 mm の範囲を使うので、空の角度が小さく済む原板とレンズの距離50 mmで調べる。
        transformer = lens_at_projector()
        builder = PlateBuilder(transformer, PlateSettings(**settings), 69.25)
        # 銀緯方向(x)に明るさが落ちる帯と、外側の明るい星1つ。
        for ix in range(-20, 20):
            for iy in range(-10, 10):
                x = (ix + .5) * builder.cell
                flux = .02 + .1 * math.exp(-(x / 1.5) ** 2) + (.4 if (ix, iy) == (-18, 0) else 0.)
                builder.add_sample(transformer.inverse_transform_unit(x, (iy + .5) * builder.cell, 0, 0), flux)
        return builder

    def test_milky_way_enhancement_darkens_background_and_keeps_band(self):
        linear_builder = self.milky_way_builder()
        linear_images, linear_plates = linear_builder.build_raster()
        builder = self.milky_way_builder(milky_way=True)
        images, plates = builder.build_raster()

        def column(found):
            """銀緯方向に並ぶセルの列ごとの、画素の値の合計。"""
            (_, _, pixels, left, _, width, _), = found
            cells = np.floor((left + (np.arange(pixels.shape[1]) + .5) * width / pixels.shape[1]) / builder.cell)
            return {ix: int(pixels[:, cells == ix].sum()) for ix in range(-20, 20)}
        linear, enhanced = column(linear_images), column(images)
        outside = [*range(-20, -14), *range(15, 20)]  # 明るい星の列 -18 を含む
        self.assertTrue(all(linear[ix] > 0 for ix in outside))
        self.assertEqual(0, sum(enhanced[ix] for ix in outside))
        self.assertGreaterEqual(enhanced[-1] + enhanced[0], linear[-1] + linear[0])
        info = builder.milky_way
        self.assertEqual(5, info["smoothing_window_cells"])
        self.assertLess(info["black_level"], info["anchor_level"])
        self.assertGreater(info["dark_cells"], 0)
        plate = plates[0]
        self.assertAlmostEqual(linear_plates[0]["requested_area_mm2"], plate["linear_area_mm2"])
        self.assertLess(plate["requested_area_mm2"], plate["linear_area_mm2"])
        self.assertIsNone(linear_builder.milky_way)

    def test_milky_way_enhancement_settings_and_uniform_input(self):
        settings = PlateSettings.from_properties({"galaxy.ohp.milky-way": "yes",
                                                    "galaxy.ohp.milky-way.gamma": "2"})
        self.assertTrue(settings.milky_way)
        self.assertEqual(2., settings.milky_way_gamma)
        self.assertFalse(PlateSettings.from_properties({}).milky_way)
        builder = PlateBuilder(self.t, settings, 69.25)
        builder.add_sample(position(60.01, .01), .2)
        with self.assertRaisesRegex(ValueError, "黒点と基準点が一致"):
            builder.build_raster()

    def test_fade_settings(self):
        self.assertEqual(0., PlateSettings.from_properties({}).fade_width_deg)
        self.assertEqual(15., PlateSettings.from_properties({"galaxy.ohp.fade.width-deg": "15"}).fade_width_deg)
        with self.assertRaisesRegex(ValueError, "galaxy.ohp.fade.width-deg"):
            PlateSettings.from_properties({"galaxy.ohp.fade.width-deg": "-1"})

    def test_fade_gain_reaches_zero_at_both_longitudes_and_rises_smoothly(self):
        self.assertEqual(0., fade_gain(120., 15.))
        self.assertEqual(0., fade_gain(320., 15.))
        self.assertEqual(1., fade_gain(105., 15.))
        self.assertEqual(1., fade_gain(335., 15.))
        self.assertEqual(1., fade_gain(0., 15.))
        self.assertEqual(1., fade_gain(240., 15.))
        # 両端で同じ形。広いフェードが0度をまたいでも連続する。
        self.assertAlmostEqual(fade_gain(100., 40.), fade_gain(340., 40.))
        self.assertAlmostEqual(fade_gain(355., 130.), fade_gain(355. - 360., 130.))
        gains = [fade_gain(120. - width, 15.) for width in np.linspace(0., 15., 151)]
        self.assertTrue(all(a < b for a, b in zip(gains, gains[1:])))
        # 見た目の明るさ（光量の3乗根）がフェードの中央で半分。両端には折れ目がない。
        self.assertAlmostEqual(.5, fade_gain(112.5, 15.) ** (1 / 3))
        self.assertLess(gains[1] - gains[0], 1e-5)
        self.assertLess(gains[-1] - gains[-2], .01)

    def uniform_band_builder(self, lon_start, lon_end, **settings):
        builder = PlateBuilder(self.t, PlateSettings(cell_mm=.4, **settings), 69.25)
        for lon in np.arange(lon_start, lon_end, .5):
            for lat in np.arange(-5., 5., .5):
                builder.add_bin(lon, lon + .5, lat, lat + .5, 1e-3 * (1 + abs(lat)))
        return builder

    def test_fade_leaves_inside_alone_and_closes_the_edge(self):
        plain = self.uniform_band_builder(80., 120.)._cells_to_place()
        builder = self.uniform_band_builder(80., 120., fade_width_deg=15.)
        faded = builder._cells_to_place()
        self.assertEqual(plain.keys(), faded.keys())
        for key, area in plain.items():
            center = self.t.inverse_transform_unit((key[2] + .5) * builder.cell, (key[3] + .5) * builder.cell, *key[:2])
            lon = center.to_galactic()[0]
            self.assertAlmostEqual(area * fade_gain(lon, 15.), faded[key])
            if lon < 105.:
                self.assertEqual(area, faded[key])
            if lon > 119.8:
                self.assertLess(faded[key], area * 1e-6)
        # 強調前の光量（linear）は変えない。
        self.assertEqual(sum(plain.values()), sum(builder.cells.values()))

    def test_fade_of_selected_plate_keeps_milky_way_levels(self):
        settings = dict(milky_way=True, milky_way_smoothing_mm=.4)
        plain = self.uniform_band_builder(80., 120., **settings)
        faded = self.uniform_band_builder(80., 120., fade_width_deg=15., **settings)
        plain._cells_to_place(), faded._cells_to_place()
        self.assertEqual(plain.milky_way, faded.milky_way)

    def test_fade_closes_the_edge_of_the_image(self):
        edge = self.t.transform_unit(position(120.), 0, 1).ymm
        builder = self.uniform_band_builder(80., 120., render="gray", raster_dpi=300., flux_gain=20., fade_width_deg=15.)
        images, plates = builder.build_raster()
        dir_, index, pixels, left, top, width, height = images[0]
        self.assertEqual((0, 1), (dir_, index))
        self.assertLess(plates[1]["requested_area_mm2"], plates[1]["linear_area_mm2"])
        rows = top + (np.arange(pixels.shape[0]) + .5) * height / pixels.shape[0]
        lit = rows[pixels.any(axis=1)]
        # 120度の側（y が小さい側）は開口が途切れ、80度の側は端まで光がある。
        self.assertGreater(lit.min(), edge + .1)
        self.assertLess(lit.max(), self.t.transform(position(80.)).ymm + 2 * builder.cell)
        self.assertGreater(lit.max(), self.t.transform(position(80.)).ymm - 2 * builder.cell)

    def test_render_settings(self):
        self.assertEqual(("gray", 1200.), (self.settings.render, self.settings.raster_dpi))
        self.assertEqual(self.settings, PlateSettings.from_properties({}))
        gray = PlateSettings.from_properties({"galaxy.ohp.render": "Gray", "galaxy.ohp.raster-dpi": "600"})
        self.assertEqual(("gray", 600.), (gray.render, gray.raster_dpi))
        self.assertEqual(.03, PlateSettings.from_properties({"galaxy.ohp.cell-size-mm": ".03"}).cell_mm)
        builder = PlateBuilder(self.t, PlateSettings(cell_mm=.13, render="gray"), 69.25)
        self.assertAlmostEqual(.13, builder.cell)
        for key, value in (("render", "stipple"), ("raster-dpi", "50"), ("raster-dpi", "4800"), ("raster-dpi", "x")):
            with self.subTest(key=key, value=value), self.assertRaisesRegex(ValueError, f"galaxy.ohp.{key}"):
                PlateSettings.from_properties({f"galaxy.ohp.{key}": value})

    def raster_of_uniform_sky(self, render):
        """一様な空（銀経50〜70度、銀緯±3度）の N0 の画像と集計、内側の画素を返す。"""
        transformer = lens_at_projector()
        builder = PlateBuilder(transformer, PlateSettings(cell_mm=.13, flux_gain=.1, render=render,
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
        self.assertAlmostEqual(plate["requested_area_mm2"], plate["linear_area_mm2"])
        self.assertEqual(0., plate["capacity_loss_area_mm2"])
        self.assertAlmostEqual(inner.max() / 255, plate["max_open_fraction"], delta=.01)

    def test_dither_raster_of_uniform_sky_keeps_light(self):
        pixels, plate, inner = self.raster_of_uniform_sky("dither")
        _, _, gray_inner = self.raster_of_uniform_sky("gray")
        self.assertEqual({0, 255}, set(np.unique(pixels).tolist()))
        self.assertAlmostEqual(gray_inner.mean() / 255, (inner == 255).mean(), delta=.005)
        self.assertAlmostEqual(1., plate["open_area_mm2"] / plate["requested_area_mm2"], delta=.005)

    def test_raster_saturation_is_clipped_and_not_spilled(self):
        builder = PlateBuilder(self.t, PlateSettings(cell_mm=.2, render="gray", raster_dpi=600), 69.25)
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
            self.assertAlmostEqual(value * faint.size, (faint == 255).sum(), delta=1)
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
                list(iter_flux_samples(GaiaSettings(Path(directory)), ((0, 60),), 20))

    def test_queries_use_flux_and_disjoint_regions_without_sampling(self):
        queries = build_queries(GaiaSettings(Path("unused")), GalaxyTransformer.LONGITUDE_REGIONS, 20)
        self.assertEqual(4, len(queries))
        for query in queries:
            self.assertIn("SUM(POWER(10.0, -0.4", query)
            self.assertIn("COUNT(*)", query)
            self.assertNotIn("TOP", query)
        self.assertIn("l >= 0 AND l < 40", queries[2])

    def votable(self, status="OK"):
        return ('<VOTABLE xmlns="http://www.ivoa.net/xml/VOTable/v1.3"><RESOURCE>'
                '<INFO name="QUERY_STATUS" value="OK"/><TABLE>'
                + ''.join(f'<FIELD name="{name}"/>' for name in
                          ("lon_bin", "lat_bin", "source_count", "relative_flux"))
                + '<DATA><TABLEDATA><TR><TD>300.0</TD><TD>900.0</TD><TD>16</TD><TD>0.01</TD>'
                  '</TR></TABLEDATA></DATA></TABLE>'
                + f'<INFO name="QUERY_STATUS" value="{status}"/></RESOURCE></VOTABLE>')

    def test_votable_overflow_never_accepted_as_complete(self):
        with tempfile.TemporaryDirectory() as directory:
            source, target = Path(directory) / "data.xml", Path(directory) / "data.csv.gz"
            source.write_text(self.votable("OVERFLOW"))
            with self.assertRaises(RuntimeError):
                _votable_to_csv(source, target, GaiaSettings(Path(directory)), (0, 60), 20)

    def test_verified_cache_and_selection_mismatch(self):
        with tempfile.TemporaryDirectory() as directory:
            directory = Path(directory)
            source, target = directory / "data.xml", directory / "region-0.csv.gz"
            source.write_text(self.votable())
            settings = GaiaSettings(directory)
            self.assertEqual((1, 16), _votable_to_csv(source, target, settings, (0, 60), 20))
            manifest = {"complete": True, "selection": settings.provenance(((0, 60),), 20),
                        "files": [{"name": target.name, "sha256": file_sha256(target)}]}
            (directory / "manifest.json").write_text(json.dumps(manifest))
            samples = list(iter_flux_samples(settings, ((0, 60),), 20))
            self.assertEqual(1, len(samples))
            self.assertAlmostEqual(30.05, samples[0][0].to_galactic()[0])
            self.assertAlmostEqual(.01, samples[0][1])
            with self.assertRaises(ValueError):
                list(iter_flux_samples(GaiaSettings(directory, faint=18), ((0, 60),), 20))
            target.write_bytes(b"broken")
            with self.assertRaises(ValueError):
                list(iter_flux_samples(settings, ((0, 60),), 20))

    def test_cache_bins_restore_edges_including_clipped_latitude(self):
        regions = GalaxyTransformer.LONGITUDE_REGIONS
        cases = (
            # 0.1度：通常のビンと、銀緯20度ちょうどの天体だけを集計した幅0のビン。
            (.1, [(30.05, .05), (30.05, -19.95), (30.05, 20.)],
             [(30., 30.1, 0., .1), (30., 30.1, -20., -19.9), (30., 30.1, 20., 20.)]),
            # 0.12度：ビンの格子が銀緯±20度にそろわず、両端のビンが切り詰められる。
            (.12, [(30.06, .06), (30.06, -19.96), (30.06, 19.96)],
             [(30., 30.12, 0., .12), (30., 30.12, -20., -19.92), (30., 30.12, 19.92, 20.)]),
        )
        for step, centres, expected in cases:
            with self.subTest(step=step), tempfile.TemporaryDirectory() as directory:
                settings = GaiaSettings(Path(directory), sky_step=step)
                write_cache(directory, {0: [(l, b, .01, 1) for l, b in centres]}, settings)
                bins = list(iter_flux_bins(settings, regions, 20))
                self.assertEqual(len(expected), len(bins))
                for actual, edges in zip(bins, expected):
                    for value, edge in zip(actual, edges):
                        self.assertAlmostEqual(edge, value, places=9)
                    self.assertAlmostEqual(.01, actual[4])


class GaiaCommandTests(unittest.TestCase):
    def config_and_input(self, directory):
        directory = Path(directory)
        write_cache(directory / "gaia", {0: [(60.05, .05, .01, 1)]})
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
            (_, pixels), = self.svg_images(pages[0])
            self.assertGreater(pixels.max(), 0)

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
        write_cache(directory / "gaia", {0: [(60.05, .05, .05, 1)], 3: [(340.05, .05, .05, 1)]})
        config = directory / "galaxy.properties"
        config.write_text("galaxy.gaia.input=gaia\ncolor.invert=yes\nplate.frame-diameter=22\n"
                          "galaxy.ohp.flux-gain=1\n" + settings)
        return config

    def test_columns_side_by_side_with_changed_settings(self):
        from pypdf import PdfReader
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "column.count=2\ncolumn.2.galaxy.ohp.flux-gain=2\n")
            with patch("sys.stdout", new_callable=StringIO) as stdout:
                self.assertEqual(0, main(["-f", str(config)]))
            self.assertIn("列2: galaxy.ohp.flux-gain = 2", stdout.getvalue())
            output = Path(directory) / "output" / "galaxy" / "inverted"
            # 上から N1・N0・S0・S1 の1組を2列並べ、1用紙に収める。
            self.assertEqual(["galaxy-0.svg", "galaxy.pdf"], sorted(p.name for p in output.iterdir()))
            text = PdfReader(output / "galaxy.pdf").pages[0].extract_text()
            for label in ("#1", "(no changes)", "#2", "galaxy.ohp.flux-gain = 2", "N0 #1", "S1 #2"):
                self.assertIn(label, text)
            svg = ET.parse(output / "galaxy-0.svg").getroot()
            namespace = "{http://www.w3.org/2000/svg}"
            texts = [element.text for element in svg.iter(namespace + "text")]
            self.assertEqual(["#1", "(no changes)", "#2", "galaxy.ohp.flux-gain = 2"], texts[:4])
            self.assertEqual(8, sum(" #" in t for t in texts))
            # 左の列は x < 105 mm、右の列は x > 105 mm。光量倍率2の右の列は開口面積が約2倍。
            sides = [[int(pixels.sum()) for x, pixels in self.svg_images(output / "galaxy-0.svg") if (x > 105) == right]
                     for right in (False, True)]
            self.assertEqual([2, 2], [len(side) for side in sides])
            self.assertAlmostEqual(2., sum(sides[1]) / sum(sides[0]), delta=.2)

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
            config = self.column_config(directory, "column.count=2\ncolumn.2.galaxy.ohp.flux-gain=2\nplate.repeat=2\n"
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
            self.assertEqual(["#1", "(no changes)", "#2", "galaxy.ohp.flux-gain = 2"], texts[:4])
            self.assertEqual(sorted([f"{name} #{column}" for name in ("N0", "N1") for column in (1, 2)] * 2),
                             sorted(texts[4:]))
            # 上半分の1回目を148.5 mm下へずらすと、下半分の2回目に一致する。
            shapes = [(float(c.attrib["cx"][:-2]), float(c.attrib["cy"][:-2]), c.attrib["r"])
                      for c in svg.iter(namespace + "circle")]
            shapes += [(float(e.attrib["x"][:-2]), float(e.attrib["y"][:-2]), e.attrib["{http://www.w3.org/1999/xlink}href"])
                       for e in svg.iter(namespace + "image")]
            first = sorted((x, round(y, 6), content) for x, y, content in shapes if y < 148.5)
            second = sorted((x, round(y - 148.5, 6), content) for x, y, content in shapes if y >= 148.5)
            # 2列 × 2枚の枠と、光のある N0 の切り抜きの円・画像が2列分。
            self.assertEqual(8, len(first))
            self.assertEqual(first, second)

    def test_rows_of_images_are_copies(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "galaxy.ohp.render=gray\nplate.repeat=2\nplate.select=N0,S1\n")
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
            ("column.count=2\ncolumn.3.galaxy.ohp.flux-gain=2\n", "1〜2"),
            ("column.count=2\ncolumn.x.galaxy.ohp.flux-gain=2\n", "列番号"),
            ("column.count=2\ncolumn.2.galaxy.ohp.flux-gian=2\n", "列の指定なし"),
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
            ("column.count=2\ncolumn.2.galaxy.ohp.flux-gain=2\ncolumn.02.galaxy.ohp.flux-gain=3\n", "重複"),
            ("column.count=2\ncolumn.2.galaxy.ohp.flux-gain=-1\n", "列2: galaxy.ohp.flux-gain"),
            ("galaxy.ohp.render=holes\n", "galaxy.ohp.render"),
            ("galaxy.plate.flux-gain=2\n", "galaxy.plate.flux-gain は使えません"),
            ("column.count=2\ngalaxy.gaia.faint-limit=17\ncolumn.2.galaxy.gaia.faint-limit=16\n",
             "galaxy.gaia.input"),
            # 原板が列の幅（210 mm ÷ 列の数）に収まらない。
            ("column.count=10\n", "plate.frame-diameter"),
            ("column.count=4\nplate.frame-diameter=60\n", "plate.frame-diameter"),
            # 原板は収まるが、列の見出しが一番上の原板名と重なる。
            ("column.count=2\nplate.frame-diameter=60\ncolumn.2.galaxy.ohp.flux-gain=2\n", "列の見出し"),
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

    def test_columns_mix_gray_and_dither(self):
        from pypdf import PdfReader
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "galaxy.ohp.render=gray\ncolumn.count=2\n"
                                                   "column.2.galaxy.ohp.render=dither\n")
            with patch("sys.stdout", new_callable=StringIO) as stdout:
                self.assertEqual(0, main(["-mirrored", "-f", str(config)]))
            self.assertIn("1200 dpi の階調の画像", stdout.getvalue())
            self.assertIn("1200 dpi の点描（誤差拡散）の画像", stdout.getvalue())
            output = Path(directory) / "output" / "galaxy" / "inverted"
            # 光のある N0 と S1 だけに画像がある。黒地に白で、右の列だけが 0 / 255 の点になる。
            images = self.svg_images(output / "galaxy-0.svg")
            self.assertEqual([False, False, True, True], sorted(x > 105 for x, _ in images))
            for x, pixels in images:
                self.assertEqual(x > 105, set(np.unique(pixels).tolist()) == {0, 255})
                self.assertGreater(pixels.max(), 0)
            pages = PdfReader(output / "galaxy.pdf").pages
            self.assertEqual([4, 4], [len(page.images) for page in pages])

    def test_normal_color_images_are_black_on_white(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.column_config(directory, "galaxy.ohp.render=dither\n")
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
            settings = "galaxy.ohp.milky-way=yes\ngalaxy.ohp.render=gray\n"
            everything = self.column_config(Path(directory) / "all", settings)
            selected = self.column_config(Path(directory) / "selected", settings + "plate.select = N0, N1\n")
            # S1 は暗くても黒点・基準点に効くので、S1 を除いて計算すると N0 の画像が変わる。
            sky = {region: [(start + i * .1, -.95 + j * .1, flux * (1 + (i + j) % 5), 1)
                            for i in range(40) for j in range(20)]
                   for region, start, flux in ((0, 58.05, .05), (3, 338.05, .005))}
            for config in (everything, selected):
                write_cache(config.parent / "gaia", sky)
            with patch("sys.stdout", new_callable=StringIO) as stdout:
                self.assertEqual(0, main(["-svg", "-f", str(everything)]))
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
            # 全原板の N0 の画像と、S1 の光を含めて決めた黒点・基準点も含めて同じ。
            images = [self.svg_images(page) for page in pages]
            self.assertEqual(1, len(images[1]))
            self.assertTrue(np.array_equal(images[0][0][1], images[1][0][1]))

    def test_per_column_splits_pages_in_select_order(self):
        with tempfile.TemporaryDirectory() as directory:
            config = self.config_and_input(directory)
            write_cache(Path(directory) / "gaia", {0: [(60.05, .05, .01, 1)], 2: [(20.05, .05, .01, 1)]})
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
    def test_bundled_config_is_valid(self):
        """同梱の設定ファイルが、生成の前の検査（列の設定・見出しの大きさを含む）を通る。"""
        from gingaforge.config import PROJECT_ROOT, load_properties
        from gingaforge.gaia_ohp import (_column_headings, _column_properties, _init_galaxy_transformer,
                                         _init_plate_writer, _plate_order)
        path = PROJECT_ROOT / "gaia-ohp.properties"
        props = load_properties(path)
        found = _column_properties(props)
        settings = [PlateSettings.from_properties(column) for _, column in found]
        self.assertEqual([("gray", .7, True, 15.)] * 3,
                         [(s.render, s.flux_gain, s.milky_way, s.fade_width_deg) for s in settings])
        for _, column in found:
            GaiaSettings.from_properties(column, path.parent)
            _init_galaxy_transformer(column)
        _init_plate_writer(props, path, column_headings=_column_headings([change for change, _ in found]))
        self.assertEqual([(0, 1), (0, 0), (1, 0)], _plate_order(props))


if __name__ == "__main__":
    unittest.main()
