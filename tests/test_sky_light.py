import math
import unittest

import numpy as np

from gingaforge.galaxy_etching import EtchingBuilder, EtchingSettings
from gingaforge.galaxy_geometry import LATITUDE_LIMIT, SKY_LONGITUDES, GalaxyTransformer
from gingaforge.models import SpherePosition
from gingaforge.sky_light import (CHECK_REGIONS, DIFFUSE_SIGMA_DEG, LightSettings, _blur, _solid_angle, fade_gain,
                                  finish_light, mean_brightness, replace_structure, star_light, subtract_background,
                                  surface_magnitude)

# 1度のビンの地図。行は銀緯-20度から、列は銀経320度から。
SHAPE = (40, 160)
LATITUDES = np.arange(-19.5, 20.)
LONGITUDES = np.arange(320.5, 480.)


def gaia_map(flux, **columns):
    """光量の地図。指定のない列は、BP−RP = 1 の暗い星だけの空（どの列も同じ値）とみなす。"""
    return {name: columns.get(name, flux) for name in ("flux", "flux_faint", "flux_color", "flux_scotopic", "flux_v")}


def map_of(brightness):
    """明るさ（1平方度あたり）の地図になるような、光量の地図。"""
    return gaia_map(brightness * _solid_angle(brightness.shape))


class SettingsTests(unittest.TestCase):
    def test_both_prefixes_and_defaults(self):
        self.assertEqual(LightSettings("scotopic", 0., 0., 0., 0.), LightSettings.from_properties({}))
        values = {"band": "V", "diffuse-fraction": ".3", "background-subtract": "1.3",
                  "fade.width-deg": "15", "fade.latitude-width-deg": "5", "structure-scale-deg": "4"}
        for prefix in ("galaxy.etch", "galaxy.ohp"):
            self.assertEqual(LightSettings("v", .3, 1.3, 15., 5., 4.), LightSettings.from_properties(
                {f"{prefix}.{key}": value for key, value in values.items()}))

    def test_invalid_settings_fail(self):
        for key, value in (("band", "photopic"), ("diffuse-fraction", "-.1"), ("background-subtract", "nan"),
                           ("fade.width-deg", "-1"), ("fade.latitude-width-deg", "x"), ("structure-scale-deg", "-4")):
            with self.subTest(key=key), self.assertRaisesRegex(ValueError, f"galaxy.ohp.{key}"):
                LightSettings.from_properties({f"galaxy.ohp.{key}": value})
        with self.assertRaisesRegex(ValueError, "どちらか一方"):
            LightSettings.from_properties({"galaxy.etch.band": "g", "galaxy.ohp.band": "g"})


class StarLightTests(unittest.TestCase):
    def test_uncolored_stars_take_the_color_of_their_bin(self):
        gaia = gaia_map(np.array([[2., 4., 3., 0.]]), flux_color=np.array([[2., 1., 0., 0.]]),
                        flux_scotopic=np.array([[1., .8, 0., 0.]]), flux_v=np.array([[1.5, .9, 0., 0.]]))
        # 1つ目は全部の星、2つ目は1/4の光だけ色が分かる。3つ目は色の分かる星がないので、全体の平均 1.8/3 とみなす。
        np.testing.assert_allclose([[1., 4 * .8, 3 * .6, 0.]], star_light(gaia, "scotopic"))
        np.testing.assert_allclose([[1.5, 4 * .9, 3 * .8, 0.]], star_light(gaia, "v"))
        np.testing.assert_array_equal(gaia["flux"], star_light(gaia, "g"))

    def test_sky_without_any_color_keeps_flux(self):
        none = np.zeros((1, 2))
        gaia = gaia_map(np.array([[2., 0.]]), flux_color=none, flux_scotopic=none, flux_v=none)
        np.testing.assert_array_equal([[2., 0.]], star_light(gaia, "scotopic"))


class DiffuseLightTests(unittest.TestCase):
    def test_blur_keeps_uniform_sky_total_and_width(self):
        np.testing.assert_allclose(_blur(np.full(SHAPE, 3.), DIFFUSE_SIGMA_DEG), 3.)
        point = np.zeros(SHAPE)
        point[20, 80] = 1.
        blurred = _blur(point, DIFFUSE_SIGMA_DEG)
        self.assertAlmostEqual(1., blurred.sum(), places=5)
        for axis, centre in ((0, 80), (1, 20)):
            profile = blurred.sum(axis=axis)
            self.assertAlmostEqual(DIFFUSE_SIGMA_DEG ** 2, np.average((np.arange(profile.size) - centre) ** 2,
                                                                      weights=profile), places=3)

    def test_diffuse_light_is_a_fraction_of_star_light(self):
        stars = np.zeros(SHAPE)
        stars[18:22, 60:100] = 10.
        light = finish_light(map_of(stars), LightSettings(diffuse_fraction=.3))
        self.assertAlmostEqual(1.3, light.sky.sum() / stars.sum(), places=5)
        self.assertGreater(light.sky[25, 80], 0.)
        self.assertEqual(0., light.black_level)
        np.testing.assert_array_equal(light.sky, light.plate)
        # 0なら星の光だけで、光のない所には何も足さない。
        np.testing.assert_allclose(stars, finish_light(map_of(stars), LightSettings()).plate)


class BackgroundTests(unittest.TestCase):
    def setUp(self):
        # 外側2（空の60%）、天の川の淡い所10、明るい所30（空の16%）。境目から離れた所では、ぼかしても明るさは変わらない。
        # 背景とみなす明るさ（暗い方から40%）は外側に、明るさを保つ基準（明るい方から8%）は明るい所に入る。
        self.sky = np.full(SHAPE, 2.)
        self.sky[12:28] = 10.
        self.sky[12:28, 48:112] = 30.

    def test_outside_is_black_and_bright_clouds_keep_their_brightness(self):
        plate, black = subtract_background(self.sky, 1.)
        self.assertAlmostEqual(2., black)
        np.testing.assert_allclose(0., plate[:6], atol=1e-6)
        self.assertAlmostEqual(30., plate[20, 80], places=4)
        # 間の明るさは、背景を引いてから空全体に同じ倍率（30 / 28）を掛けたもの。
        self.assertAlmostEqual(8. * 30 / 28, plate[20, 20], places=4)

    def test_amount_scales_the_black_level(self):
        plate, black = subtract_background(self.sky, 1.5)
        self.assertAlmostEqual(3., black)
        self.assertAlmostEqual(7. * 30 / 27, plate[20, 20], places=4)
        self.assertAlmostEqual(30., plate[20, 80], places=4)
        plate, black = subtract_background(self.sky, 0.)
        self.assertEqual(0., black)
        np.testing.assert_array_equal(self.sky, plate)

    def test_too_much_subtraction_is_an_error(self):
        # 背景（2）の15倍は、明るい所の明るさ以上。何も残らないので、黙って真っ黒な原板を作らない。
        with self.assertRaisesRegex(ValueError, "background-subtract"):
            subtract_background(self.sky, 15.)
        with self.assertRaisesRegex(ValueError, "background-subtract"):
            subtract_background(np.full(SHAPE, 2.), 1.)

    def test_fine_structure_is_kept_and_faint_stars_outside_are_removed(self):
        # 0.1度のビン。帯の中の細い暗黒帯は、周りと同じ倍率になるので、つぶれも消えもしない。
        sky = np.full((400, 1600), 2.)
        sky[120:280] = 10.
        sky[199:201, 700:900] = 5.
        sky[20, 800] = 4.  # 外側の、少し明るいビン1つ
        plate, black = subtract_background(sky, 1.02)
        self.assertAlmostEqual(2.04, black, places=6)
        lane, beside = plate[200, 800] / sky[200, 800], plate[202, 800] / sky[202, 800]
        self.assertAlmostEqual(1., lane / beside, delta=.01)
        self.assertEqual(0., plate[20, 800])

    def test_black_level_is_common_to_the_whole_sky(self):
        # 暗い側の原板があっても、倍率は空の明るさだけで決まる。原板ごとの自動露出はしない。
        sky = self.sky.copy()
        sky[12:28, 120:] = 5.
        plate, _ = subtract_background(sky, 1.)
        self.assertAlmostEqual(3. * 30 / 28, plate[20, 140], places=4)
        self.assertAlmostEqual(30., plate[20, 80], places=4)


class StructureTests(unittest.TestCase):
    """0.25度のビンの空。明るさの配分は全部の星の光、細かい明暗は暗い星だけの光から取る。"""
    LANE, GRAIN = (np.s_[78:82, 280:360], (100, 400))

    def setUp(self):
        shape = (160, 640)
        latitude = np.linspace(-19.875, 19.875, 160)[:, None]
        longitude = np.linspace(-1., 1., 640)
        # 帯。全部の星の光は銀経の大きい側ほど明るく、暗い星だけの光は逆に、小さい側ほど明るい。
        band = np.exp(-(latitude / 8.) ** 2)
        self.stars = 20. * band * (1.5 + longitude)
        self.faint = .5 + 4. * band * (1.5 - longitude)
        self.stars[self.GRAIN] += 200.  # 粒に見える、明るい星1つ
        self.faint[self.LANE] = .5  # 暗い星だけに写る、幅1度の暗黒帯
        self.assertEqual(shape, self.stars.shape)

    def test_fine_structure_comes_from_faint_stars(self):
        plate = replace_structure(self.stars, self.faint, 4.)
        # 粒は残らず、暗黒帯の芯は黒くなる。
        self.assertGreater(self.stars[self.GRAIN] / self.stars[100, 403], 5.)
        self.assertAlmostEqual(1., plate[self.GRAIN] / plate[100, 403], delta=.02)
        self.assertGreater(self.stars[self.LANE].min(), 15.)
        self.assertEqual(0., plate[self.LANE].max())
        self.assertGreater(plate[76, 320], 15.)

    def test_broad_brightness_comes_from_all_stars(self):
        plate = replace_structure(self.stars, self.faint, 4.)
        # 4度でならした明るさは、粒と暗黒帯から離れた所で、元の全部の星の光とほぼ同じ。暗い星の側の傾きは残らない。
        broad, expected = _blur(plate, 4.), _blur(self.stars, 4.)
        for column in (100, 200, 500, 560):
            with self.subTest(column=column):
                self.assertAlmostEqual(1., broad[80, column] / expected[80, column], delta=.05)
        self.assertGreater(plate[80, 560], 2 * plate[80, 100])
        # 幅を空全体より広くすると、明るさの配分も暗い星だけの光になる。
        only_faint = replace_structure(self.stars, self.faint, 1e4)
        np.testing.assert_allclose(only_faint / only_faint[80, 100], (self.faint - .5) / (self.faint[80, 100] - .5),
                                   atol=2e-3)

    def test_setting_is_applied_after_subtraction_and_before_the_fade(self):
        area = _solid_angle(self.stars.shape)
        gaia = gaia_map(self.stars * area, flux_faint=self.faint * area)
        plain = finish_light(gaia, LightSettings("g", background_subtract=1.))
        light = finish_light(gaia, LightSettings("g", background_subtract=1., structure_scale_deg=4.))
        np.testing.assert_allclose(replace_structure(plain.plate, self.faint, 4.), light.plate, atol=1e-9)
        self.assertEqual(plain.black_level, light.black_level)
        np.testing.assert_array_equal(plain.sky, light.sky)
        faded = finish_light(gaia, LightSettings("g", background_subtract=1., structure_scale_deg=4.,
                                                 fade_width_deg=15., fade_latitude_width_deg=5.))
        np.testing.assert_allclose(light.plate[20:-20, 60:-60], faded.plate[20:-20, 60:-60])
        self.assertLess(faded.plate[:, 0].max(), 1e-3)

    def test_sky_without_faint_stars_is_an_error(self):
        # structure-limit が faint-limit と同じなら、暗い星の光は0になる。
        for faint in (0., 3.):
            with self.subTest(faint=faint), self.assertRaisesRegex(ValueError, "structure-limit"):
                replace_structure(self.stars, np.full(self.stars.shape, faint), 4.)


class FadeTests(unittest.TestCase):
    def test_gain_reaches_zero_at_the_edge_and_rises_smoothly(self):
        np.testing.assert_array_equal([0., 0., 1., 1.], fade_gain([-1., 0., 15., 40.], 15.))
        np.testing.assert_array_equal([1., 1.], fade_gain([0., 40.], 0.))
        gains = fade_gain(np.linspace(0., 15., 151), 15.)
        self.assertTrue((np.diff(gains) > 0).all())
        # 見た目の明るさ（光量の3乗根）がフェードの中央で半分。両端には折れ目がない。
        self.assertAlmostEqual(.5, float(fade_gain(7.5, 15.)) ** (1 / 3))
        self.assertLess(gains[1] - gains[0], 1e-5)
        self.assertLess(gains[-1] - gains[-2], .01)

    def test_four_edges_are_closed_and_inside_is_untouched(self):
        light = finish_light(map_of(np.full(SHAPE, 4.)), LightSettings(fade_width_deg=15., fade_latitude_width_deg=5.))
        np.testing.assert_allclose(4., light.plate[5:-5, 15:-15])
        np.testing.assert_allclose(4., light.sky)
        for edge in (light.plate[0], light.plate[-1], light.plate[:, 0], light.plate[:, -1]):
            self.assertLess(edge.max(), .02)
        # 両端で同じ形。
        np.testing.assert_allclose(light.plate, light.plate[::-1, ::-1])

    def test_fade_does_not_change_the_black_level(self):
        sky = np.full(SHAPE, 2.)
        sky[10:30] = 10.
        plain, faded = (finish_light(map_of(sky), LightSettings(background_subtract=1., fade_width_deg=width))
                        for width in (0., 15.))
        self.assertEqual(plain.black_level, faded.black_level)
        np.testing.assert_allclose(plain.plate[:, 15:-15], faded.plate[:, 15:-15])


class SkyMapTests(unittest.TestCase):
    def test_bins_keep_the_light_and_share_edges(self):
        stars = np.zeros(SHAPE)
        stars[3, 7:9], stars[20, 45] = (1., 2.), 5.
        bins = list(finish_light(map_of(stars), LightSettings()).bins())
        self.assertEqual([(327., 328.), (328., 329.), (365., 366.)], [found[:2] for found in bins])
        self.assertEqual([(-17., -16.), (-17., -16.), (0., 1.)], [found[2:4] for found in bins])
        areas = _solid_angle(SHAPE)[:, 0]
        for found, expected in zip(bins, (areas[3], 2 * areas[3], 5 * areas[20])):
            self.assertAlmostEqual(expected, found[4])

    def test_solid_angle_of_the_whole_map(self):
        expected = 160 * 2 * math.sin(math.radians(20.)) * math.degrees(1.)
        self.assertAlmostEqual(expected, _solid_angle(SHAPE).sum() * SHAPE[1])
        self.assertAlmostEqual(expected, _solid_angle((400, 1600)).sum() * 1600)

    def test_mean_brightness_uses_solid_angle_and_wraps_longitude(self):
        latitude, longitude = np.meshgrid(LATITUDES, LONGITUDES % 360., indexing="ij")
        self.assertAlmostEqual(330., mean_brightness(longitude, (325., 335., -5., 5.)))
        self.assertAlmostEqual(1.5, mean_brightness(longitude, (0., 3., -5., -2.)))
        self.assertAlmostEqual(0., mean_brightness(latitude, (64., 76., -20., 20.)))
        # 銀緯の高い所ほど同じ1度のビンが狭いので、単純な平均の10度より少し低い側に寄る（∫b cos b db / ∫cos b db）。
        self.assertAlmostEqual(9.897, mean_brightness(latitude, (64., 76., 0., 20.)), places=2)

    def test_check_regions_are_inside_the_sky(self):
        transformer = GalaxyTransformer(.038, 6500., 0., 0., 400., 30.)
        for name, (lon_min, lon_max, lat_min, lat_max) in CHECK_REGIONS.items():
            with self.subTest(name=name):
                self.assertTrue(lon_min < lon_max and lat_min < lat_max)
                self.assertNotIn(None, {transformer.unit_of_galactic(lon, lat)
                                        for lon in (lon_min, lon_max - 1e-6) for lat in (lat_min, lat_max)})

    def test_open_fraction_of_a_region_across_two_plates(self):
        light = finish_light(map_of(np.full(SHAPE, 4.)), LightSettings())
        transformer = GalaxyTransformer(.038, 6500., 0., 0., 400., 30.)
        builder = EtchingBuilder(transformer, EtchingSettings(render="gray"), 25.)
        for sky_bin in light.bins():
            builder.add_bin(*sky_bin)
        # 銀経80度は N0 と N1 の境目。一様な空なら、またぐ範囲も両側の範囲とほぼ同じ開口率になる。
        across, *sides = (builder.mean_open_fraction((lon, lon + 4., 0., 3.)) for lon in (78., 74., 82.))
        self.assertGreater(across, .01)
        for side in sides:
            self.assertAlmostEqual(1., side / across, delta=.06)
        # 作らない原板にかかる範囲は求めない。
        single = EtchingBuilder(transformer, EtchingSettings(render="gray"), 25., {(0, 0)})
        self.assertIsNone(single.mean_open_fraction((78., 82., 0., 3.)))
        self.assertEqual(0., single.mean_open_fraction((60., 62., 0., 3.)))

    def test_surface_magnitude(self):
        # 7.5等の星が1平方度に1個 = 7.5 + 2.5 log10(3600²) 等/平方秒角。
        self.assertAlmostEqual(25.2815, surface_magnitude(1., 7.5, "g"), places=4)
        self.assertAlmostEqual(25.4955, surface_magnitude(1., 7.5, "scotopic"), places=4)
        self.assertAlmostEqual(25.4955 - 2.5, surface_magnitude(10., 7.5, "v"), places=4)
        self.assertEqual(math.inf, surface_magnitude(0., 7.5, "v"))

    def test_brightness_is_continuous_across_plates(self):
        """境目の銀経40度をまたぐ、なだらかな空。両側の原板で、空の広さあたりの開口面積が食い違わない。"""
        latitudes, longitudes = np.meshgrid(np.arange(-19.75, 20., .5), np.arange(320.25, 480., .5), indexing="ij")
        # 銀経で明るさが変わる帯。S0 の側と N0 の側で、原板内の明るさの分布は大きく違う。
        sky = 2. + (6. + 5. * np.cos(np.radians(3 * (longitudes - 360.)))) * np.exp(-(latitudes / 6.) ** 2)
        light = finish_light(map_of(sky), LightSettings(diffuse_fraction=.3, background_subtract=1.))
        self.assertGreater((light.plate == 0).mean(), .05)
        transformer = GalaxyTransformer(.038, 6500., 0., 0., 400., 30.)
        builder = EtchingBuilder(transformer, EtchingSettings(cell_mm=.056, flux_gain=.7, render="gray"), 25.)
        for sky_bin in light.bins():
            builder.add_bin(*sky_bin)

        def brightness(lon, lat, unit):
            """境目から0.5度内側の、1度四方の平均の明るさ。"""
            values = []
            for l in np.arange(lon - .4, lon + .41, .2):
                for b in np.arange(lat - .4, lat + .41, .2):
                    pp = transformer.transform_unit(SpherePosition.from_galactic(l, b), *unit)
                    ix, iy = math.floor(pp.xmm / builder.cell), math.floor(pp.ymm / builder.cell)
                    corner, right, below = (transformer.inverse_transform_unit(
                        (ix + dx) * builder.cell, (iy + dy) * builder.cell, *unit).to_vector(1.)
                        for dx, dy in ((0, 0), (1, 0), (0, 1)))
                    normal = right.minus(corner).cross(below.minus(corner))
                    values.append(builder.cells.get((*unit, ix, iy), 0.) / math.sqrt(normal.dot(normal)))
            return np.mean(values)

        for lat in range(-6, 7, 2):
            with self.subTest(lat=lat):
                south, north = brightness(39.5, lat, (1, 0)), brightness(40.5, lat, (0, 0))
                self.assertGreater(south, 0.)
                expected = (mean_brightness(light.plate, (39., 40., lat - .5, lat + .5))
                            / mean_brightness(light.plate, (40., 41., lat - .5, lat + .5)))
                self.assertAlmostEqual(expected, south / north, delta=.03)
        self.assertEqual((320., 480.), SKY_LONGITUDES)
        self.assertEqual(20., LATITUDE_LIMIT)


if __name__ == "__main__":
    unittest.main()
