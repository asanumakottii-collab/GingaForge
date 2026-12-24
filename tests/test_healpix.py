import unittest

import numpy as np

from gingaforge.healpix import block_number, source_id_range


class HealpixTests(unittest.TestCase):
    def test_numbers_match_real_gaia_sources(self):
        # Gaia DR4の天体の (source_id, 銀経, 銀緯)。天の南極側、赤道側、北極側から選んだ。
        for source, longitude, latitude in ((5809575182107776128, 321.727620852043, -12.94118173750499),
                                            (5812785446805242240, 326.7980533830095, -18.721337839793406),
                                            (6049745664472587264, 350.00401030411433, 19.066500693943457),
                                            (4050524390814023808, 2.5032256350765723, -4.757548797084663),
                                            (2067746794177505536, 79.63583714841701, .7383544605781317),
                                            (2283813507776441856, 113.6085989495046, 18.30864821387759)):
            for level in range(13):
                with self.subTest(source=source, level=level):
                    first, last = source_id_range(level, block_number(longitude, latitude, level))
                    self.assertTrue(first <= source < last)

    def test_blocks_have_equal_area_and_nest(self):
        random = np.random.default_rng(0)
        longitudes = random.uniform(0., 360., 400000)
        latitudes = np.degrees(np.arcsin(random.uniform(-1., 1., 400000)))
        numbers = block_number(longitudes, latitudes, 2)
        counts = np.bincount(numbers)
        # 12の面をそれぞれ16に分けた、同じ広さの区画。1つに入る点は約2,083個で、数のゆらぎは標準偏差で約2%。
        self.assertEqual(192, len(counts))
        self.assertLess(np.abs(counts / counts.mean() - 1).max(), .1)
        # 区画 n を分けた区画の番号は 4n〜4n+3。
        np.testing.assert_array_equal(numbers, block_number(longitudes, latitudes, 5) >> 6)

    def test_points_in_a_block_are_close_together(self):
        longitudes, latitudes = np.meshgrid(np.arange(0., 360., .5), np.arange(-89.75, 90., .5))
        numbers = block_number(longitudes, latitudes, 4)
        lon, lat = np.radians(longitudes), np.radians(latitudes)
        points = np.stack([np.cos(lat) * np.cos(lon), np.cos(lat) * np.sin(lon), np.sin(lat)], axis=-1)
        order = np.argsort(numbers, axis=None)
        groups = np.split(points.reshape(-1, 3)[order], np.flatnonzero(np.diff(numbers.ravel()[order])) + 1)
        self.assertEqual(12 * 4 ** 4, len(groups))
        for group in groups:
            # 1辺約3.7度の区画なので、どの2点も8度以内にある。
            self.assertGreater((group @ group.T).min(), np.cos(np.radians(8.)))

    def test_id_ranges(self):
        # 実際に取得して、天体の位置が区画の中にあることを確かめた範囲。
        self.assertEqual((4050424914866339840, 4050987864819761152), source_id_range(5, block_number(2.5, -4.5, 5)))
        self.assertEqual((2067715178916478976, 2068278128869900288), source_id_range(5, block_number(81., 1., 5)))
        # 分けた4つの範囲をつなげると、元の範囲になる。
        first, last = source_id_range(4, 1798)
        parts = [source_id_range(5, 4 * 1798 + part) for part in range(4)]
        self.assertEqual([first, *(end for _, end in parts[:3])], [start for start, _ in parts])
        self.assertEqual(last, parts[3][1])


if __name__ == "__main__":
    unittest.main()
