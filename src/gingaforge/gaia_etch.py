# Copyright (C) 2026 東京大学地文研究会天文部; GPL-2.0-or-later
"""Gaia DR4の光量からエッチング・OHP印刷用の天の川原板を生成する。既定でSVGとPDFの両方を出力する。

``render`` で、円形の穴（holes）か、開口率の階調（gray）・点描（dither）の画像かを選ぶ。
``plate.select`` の原板を、各列に上から順に並べる。``column.count`` を2以上にすると、
列ごとに設定を変えた原板一式を用紙に左から並べる。
"""

import argparse
import math
from pathlib import Path
import sys

from .config import PROJECT_ROOT, load_properties, output_directory, positive_number
from .gaia_catalog import GaiaSettings, download_gaia, load_sky
from .galaxy_etching import EtchingBuilder, EtchingSettings
from .galaxy_geometry import REGIONS, SKY_ORDER, GalaxyTransformer
from .plate_writer import PlateWriterPDF, PlateWriterSVG
from .sky_light import CHECK_REGIONS, LightSettings, finish_light, mean_brightness, surface_magnitude


def _init_galaxy_transformer(props):
    scale = positive_number(props, "scale", 1.)
    radius = positive_number(props, "star-radius-7.5", .125)
    sphere = positive_number(props, "dome-radius", 5000.)
    plate = positive_number(props, "plate-distance", 50.)
    focus = positive_number(props, "focal-length", 50.)
    horizontal = float(props.get("projector-horizontal", 300.))
    vertical = float(props.get("projector-vertical", 200.))
    if (not math.isfinite(horizontal) or not math.isfinite(vertical)
            or math.hypot(horizontal, vertical) >= sphere):
        raise ValueError("投影機位置は有限値で、ドームの内側にしてください。")
    # OTLと同じく、長さはすべて scale 倍してから計算する（全体の相似縮小）。
    return GalaxyTransformer(radius, sphere * scale, horizontal * scale, vertical * scale, plate * scale, focus * scale)


# 廃止した設定と、代わりの設定。
_REMOVED_KEYS = {
    "plate.column": "原板は各列に1枚ずつ縦に並べます。plate.select の順と plate.per-column で配置してください。",
    "plate.row": "1列に縦に並べる枚数は plate.per-column で指定してください。",
    "row.count": "同じ原板の並びを繰り返すには plate.repeat を使ってください。",
    **{f"{prefix}.milky-way{name}": f"背景を引く量を {prefix}.background-subtract で指定してください"
                                    "（1で天の川の外側が黒、0で引かない）。"
       for prefix in ("galaxy.etch", "galaxy.ohp")
       for name in ("", ".black-percentile", ".anchor-percentile", ".gamma", ".smoothing-mm")},
}


def _check_removed_keys(props):
    for key, hint in _REMOVED_KEYS.items():
        if key in props:
            raise ValueError(f"{key} は廃止しました。{hint}")


def _plate_order(props):
    """``plate.select`` の原板を、1列に上から並べる順の ``(出力位置, 番号)`` のリストで返す。

    省略時は全原板を空でつながる順（銀経120度の側から）に並べる。
    """
    names = list(REGIONS)
    selected = [name.strip() for name in props.get("plate.select", ", ".join(SKY_ORDER)).split(",")]
    if not set(selected) <= set(names):
        raise ValueError(f"plate.select: 原板は {', '.join(names)} からカンマ区切りで指定してください。")
    if len(set(selected)) != len(selected):
        raise ValueError("plate.select: 同じ原板を2回指定しています。繰り返すには plate.repeat を使ってください。")
    return [divmod(names.index(name), 2) for name in selected]


def _count(props, key, default, minimum):
    """``key`` の整数を返す。"""
    try:
        count = int(props.get(key, default))
    except ValueError as exc:
        raise ValueError(f"{key}: {minimum}以上の整数を指定してください。") from exc
    if count < minimum:
        raise ValueError(f"{key}: {minimum}以上の整数を指定してください。")
    return count


def _init_plate_writer(props, config_path, pdf=False, column_headings=((),), mirrored=False):
    _check_removed_keys(props)
    # plate.frame-diameter は円形枠の直径。0 または省略時は自動計算。
    frame_diameter = positive_number(props, "plate.frame-diameter", 0., allow_zero=True)
    invert_color = props.get("color.invert", "no").strip().lower() in {"y", "yes", "true"}
    # output/<設定ファイル名>/ の下で、白地に黒穴（normal）と黒地に白穴（inverted）を分ける。
    output_dir = output_directory(config_path, "inverted" if invert_color else "normal")
    args = (frame_diameter / 2, f"{Path(config_path).stem}-", invert_color, output_dir, _plate_order(props),
            column_headings, _count(props, "plate.per-column", 0, 0), _count(props, "plate.repeat", 1, 1))
    if mirrored:
        return PlateWriterPDF(*args, mirrored=True)
    return PlateWriterPDF(*args) if pdf else PlateWriterSVG(*args)


def _column_properties(props):
    """列ごとの ``(列で変えた設定, 列の設定)`` を左の列から返す。

    ``column.<列番号>.<キー> = 値`` は、その列だけ ``<キー>`` の値を変える。用紙の配置（plate.*）と白黒は全列共通。
    """
    try:
        count = int(props.get("column.count", 1))
    except ValueError as exc:
        raise ValueError("column.count: 1以上の整数を指定してください。") from exc
    if count < 1:
        raise ValueError("column.count: 1以上の整数を指定してください。")
    changes = [{} for _ in range(count)]
    for key, value in props.items():
        if not key.startswith("column.") or key == "column.count":
            continue
        number, _, name = key.removeprefix("column.").partition(".")
        if not number.isdecimal() or not name:
            raise ValueError(f"{key}: column.<列番号>.<キー> の形で書いてください。")
        if not 1 <= int(number) <= count:
            raise ValueError(f"{key}: 列番号は1〜{count}（column.count）にしてください。")
        if name.startswith(("plate.", "column.")) or name == "color.invert":
            raise ValueError(f"{key}: 用紙の配置・白黒（plate.*、color.invert）は全列共通です。")
        # 打ち間違えたキーが、列の見出しに書かれるだけで無視されないように。
        if name not in props:
            raise ValueError(f"{key}: 列で変える {name} は、列の指定なしでもこのファイルに書いてください。")
        if name in changes[int(number) - 1]:
            raise ValueError(f"{key}: 列{int(number)}の {name} が重複しています。")
        changes[int(number) - 1][name] = value
    return [(change, {**props, **change}) for change in changes]


def _column_headings(changes):
    """列の見出し。1列で設定を変えていなければ見出しを付けない（従来の原板と同じ）。"""
    if len(changes) == 1 and not changes[0]:
        return [()]
    return [(f"#{number}", *([f"{key} = {value}" for key, value in change.items()] or ["(no changes)"]))
            for number, change in enumerate(changes, 1)]


def _print_visibility(light, builder, gaia, band):
    """見え方を確かめる場所の明るさを、空と原板で比べて表示する。原板の開口率は、作った原板だけ表示する。"""
    reference, *_ = CHECK_REGIONS
    sky, plate = ({name: mean_brightness(brightness, region) for name, region in CHECK_REGIONS.items()}
                  for brightness in (light.sky, light.plate))
    if not plate[reference]:
        return
    print(f"見え方の確認（明るさの比は {reference} = 1、空の等級は1平方秒角あたり）\n"
          "  空の等級  空の比  原板の比  開口率")
    for name, region in CHECK_REGIONS.items():
        open_fraction = builder.mean_open_fraction(region)
        print(f"  {surface_magnitude(sky[name], gaia.reference, band):8.2f}  {sky[name] / sky[reference]:6.2f}"
              f"  {plate[name] / plate[reference]:8.2f}  "
              + ("     -" if open_fraction is None else f"{open_fraction:6.0%}") + f"  {name}")


def _build_column(gaia, light_settings, light, etching, transformer, frame_radius, plates):
    """1列分の原板一式の穴・画像を作り、``(穴, 穴の半径, 画像)`` を返します。使わない方は空です。"""
    print(f"平らな原板への投影: ドーム半径 {transformer.sphere / etching.scale:g} mm / "
          f"原板距離 {transformer.plate / etching.scale:g} mm / "
          f"焦点距離 {transformer.focus / etching.scale:g} mm / 倍率 {etching.scale:g}")
    lens = [transformer.lens_distance(*unit) for unit in plates]
    print(f"原板とレンズの距離（出力上）: {min(lens):.4f}〜{max(lens):.4f} mm")
    if light.black_level:
        print(f"背景の差し引き: {light.black_level:.3g}（{gaia.reference:g}等星換算/平方度、約"
              f"{surface_magnitude(light.black_level, gaia.reference, light_settings.band):.1f}等/平方秒角）を引きます。")
    if light_settings.structure_scale_deg:
        print(f"細かい構造: {light_settings.structure_scale_deg:g}度より細かい明暗を、G={gaia.structure:g}より暗い星の光から取ります。",
              flush=True)
    builder = EtchingBuilder(transformer, etching, frame_radius, plates)
    for sky_bin in light.bins():
        builder.add_bin(*sky_bin)
    if not builder.cells:
        raise ValueError("選んだ原板に写す光がありません。Gaiaの入力と plate.select を確認してください。")
    if etching.render == "holes":
        print(f"最終穴径 {etching.min_diameter_mm:g} mm、金属幅 {etching.min_web_mm:g} mm の穴を配置しています。",
              flush=True)
        holes, plates = builder.build()
        images = []
    else:
        kind = "階調" if etching.render == "gray" else "点描（誤差拡散）"
        print(f"開口率を {etching.raster_dpi:g} dpi の{kind}の画像にしています。", flush=True)
        images, plates = builder.build_raster()
        holes = ()
    if etching.render == "holes" and not len(holes):
        raise ValueError("出力できる穴がありません。光量倍率・最小穴径・用紙配置を確認してください。")
    if etching.render != "holes" and not any(pixels.any() for _, _, pixels, *_ in images):
        raise ValueError("出力できる光がありません。光量倍率・用紙配置を確認してください。")
    for item in plates:
        requested = item["requested_area_mm2"]
        loss = item["capacity_loss_area_mm2"] / requested if requested else 0.
        # 画像では、開口率50%を超えると少しずつ頭打ちにするので、つぶれるほど明るくなったときだけ注意を出す。
        if etching.render == "holes":
            print(f"{item['plate']}: {item['holes']:,}穴、容量不足の光量 {loss:.2%}")
            crushed = loss > .01
        else:
            print(f"{item['plate']}: 最大開口率 {item['max_open_fraction']:.0%}、"
                  f"開口面積 {item['open_area_mm2']:.2f} mm²、頭打ちで減った光量 {loss:.2%}")
            crushed = item["max_open_fraction"] > .99
        if crushed:
            print("  注意: 濃淡が飽和しています。flux-gain（galaxy.etch.* / galaxy.ohp.*）を下げるか、加工条件・集計セルを見直してください。")
    _print_visibility(light, builder, gaia, light_settings.band)
    return holes, builder.radius, images


def generate(config_path, formats=("svg", "pdf"), download=False):
    """設定ファイルに従ってGaia原板を formats（"svg" / "pdf" / "pdf-mirrored"）で生成し、出力フォルダを返します。

    PDFは全用紙を1ファイル（<設定ファイル名>.pdf）にまとめる。"pdf-mirrored" は各用紙の次のページに、
    裏面印刷用に左右反転した同じ内容を置く（表1・裏1・表2・裏2…）。
    """
    config_path = Path(config_path).resolve()
    props = load_properties(config_path)
    directory = config_path.parent
    # 時間のかかる集計の前に、全列の設定を確かめる。
    _check_removed_keys(props)
    plates = set(_plate_order(props))
    columns = []
    for number, (change, column_props) in enumerate(_column_properties(props), 1):
        try:
            columns.append((change, GaiaSettings.from_properties(column_props, directory),
                            LightSettings.from_properties(column_props), EtchingSettings.from_properties(column_props),
                            _init_galaxy_transformer(column_props)))
        except ValueError as exc:
            raise ValueError(f"列{number}: {exc}" if change else str(exc)) from exc
    caches = {}
    for number, (_, gaia, *_) in enumerate(columns, 1):
        first, cached = caches.setdefault(gaia.path, (number, gaia))
        if cached != gaia:
            raise ValueError(f"列{first}と列{number}は galaxy.gaia.input が同じで、Gaiaの等級・集計幅が違います。"
                             "列ごとに galaxy.gaia.input も変えてください。")
    if download:
        for _, gaia in caches.values():
            download_gaia(gaia)
    # 読み込み・配置に失敗したとき、既存原板を途中結果で上書きしない。
    headings = _column_headings([change for change, *_ in columns])
    writers = [_init_plate_writer(props, config_path, fmt == "pdf", headings, fmt == "pdf-mirrored")
               for fmt in formats]
    skies, lights, results = {}, {}, {}
    for number, (change, gaia, light_settings, etching, transformer) in enumerate(columns, 1):
        if len(columns) > 1:
            print(f"列{number}: {', '.join(f'{k} = {v}' for k, v in change.items()) or '変更なし'}", flush=True)
        # 設定が同じ列は、1回だけ計算して使い回す。
        key = tuple(sorted(change.items()))
        if key in results:
            print("  設定が同じ列の原板を使います。", flush=True)
            continue
        if gaia not in skies:
            print(f"Gaia G={gaia.bright:g}より暗く{gaia.faint:g}以下の光量を読み込んでいます。", flush=True)
            skies[gaia] = load_sky(gaia)
        if (gaia, light_settings) not in lights:
            lights[gaia, light_settings] = finish_light(skies[gaia], light_settings)
        results[key] = _build_column(gaia, light_settings, lights[gaia, light_settings], etching, transformer,
                                     writers[0].r, plates)
    for writer in writers:
        with writer:
            writer.write_frames()
            for column, (change, *_) in enumerate(columns):
                holes, radius, images = results[tuple(sorted(change.items()))]
                for dir_, index, x, y in holes:
                    writer.write_hole(dir_, index, x, y, radius, column)
                for dir_, index, *image in images:
                    writer.write_image(dir_, index, *image, column)
    print("生成完了 d(￣ ￣) ｳｪ~ｲ")
    return writers[0].output_dir


def main(argv=None, config="gaia-etch.properties", prog=None):
    parser = argparse.ArgumentParser(prog=prog, description=__doc__)
    parser.add_argument("-f", "--config", type=Path, default=PROJECT_ROOT / config)
    output_format = parser.add_mutually_exclusive_group()
    output_format.add_argument("-SVG", "-svg", "--svg", dest="formats", action="store_const", const=("svg",),
                               help="SVGのみ出力")
    output_format.add_argument("-PDF", "-pdf", "--pdf", dest="formats", action="store_const", const=("pdf",),
                               help="印刷用PDFのみ出力")
    output_format.add_argument("-mirrored", "--mirrored", dest="formats", action="store_const",
                               const=("svg", "pdf-mirrored"),
                               help="SVG・PDFを出力し、PDFの各ページの次に裏面印刷用の左右反転を追加")
    parser.set_defaults(formats=("svg", "pdf"))
    parser.add_argument("--download-gaia", action="store_true", help="光量マップを取得して生成")
    args = parser.parse_args(argv)
    try:
        generate(args.config, args.formats, args.download_gaia)
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"Gaia原板の生成に失敗しました: {exc}", file=sys.stderr)
        return 2
    return 0
