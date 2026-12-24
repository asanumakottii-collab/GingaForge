# Copyright (C) 2026 東京大学地文研究会天文部; GPL-2.0-or-later
"""GingaForge: OHPフィルム印刷用の天の川原板。"""

import argparse
import sys


def main(argv=None):
    argv = sys.argv[1:] if argv is None else argv
    parser = argparse.ArgumentParser(
        description=__doc__,
        epilog="方式別の設定・オプション: gingaforge gaia-ohp --help",
    )
    parser.add_argument("mode", choices=("gaia-ohp",),
                        help="gaia-ohp: Gaia DR4光量のOHPフィルム印刷用SVG・PDF（背景の差し引き・端のフェードあり）")
    parser.add_argument("options", nargs=argparse.REMAINDER)
    args = parser.parse_args(argv)
    from .gaia_ohp import main as generate
    return generate(args.options)
