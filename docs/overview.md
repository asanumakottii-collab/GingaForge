# 全体の構成

GingaForgeの全体像をまとめます。インストールと基本の使い方は [README](../README.md)、
光量の計算や描き方の詳細と設定の一覧は [gaia.md](gaia.md) を参照してください。

## 処理の流れ

どちらのコマンドも同じ処理を通ります。違うのは設定ファイルの値です。

```mermaid
flowchart TD
    A["Gaia Archive<br/>（--download-gaia のときだけ通信）"] --> B["source/gaia/<br/>0.1度ごとの光量のキャッシュ"]
    B --> C["空の光の仕上げ<br/>（明るさの測り方・拡散光・背景の差し引き・細かい構造・端のフェード）"]
    C --> D["原板セルへの集計<br/>（平らな原板へ投影して分配）"]
    D --> E{"render"}
    E -->|holes| F["円形の穴を配置"]
    E -->|"gray / dither"| G["開口率の画像を作成"]
    F --> H["SVG・PDF"]
    G --> H
```

| 段階 | 内容 | 主な処理 |
|---|---|---|
| 取得 | Gaia DR4の全天体を0.1度ごとのビンに集計して保存する | `gaia_catalog.download_gaia` |
| 読み込み | キャッシュの条件とチェックサムを確かめ、空全体の光量の地図にする | `gaia_catalog.load_sky` |
| 光の仕上げ | V帯などの明るさに直し、拡散光を足し、背景を引き、細かい明暗を暗い星の光から取り、端を暗くする | `sky_light.finish_light` |
| 集計 | 空のビンの光量を、原板上のセルごとの必要な開口面積にする | `EtchingBuilder.add_bin` |
| 描画 | 開口面積を穴または画像にする | `EtchingBuilder.build` / `build_raster` |
| 書き出し | 用紙に配置してSVG・PDFにする | `plate_writer` |

光の仕上げは、原板へ分ける前に空の地図の上で行います。原板の境目の両側で明るさが食い違わないようにするためです。
既存の原板は、読み込みから描画までが成功した後で上書きします。途中で失敗しても前回の原板は残ります。

### 用語

| 用語 | 意味 |
|---|---|
| 原板 | 投影機に入れる1枚分の円形の版。N0・N1・S0・S1の4枚で担当領域を覆う |
| 集計ビン | Gaiaの光量を合計する空の範囲（同梱設定は銀経・銀緯0.1度） |
| 区画 | `--download-gaia` が1回の照会で取得する空の範囲（約54平方度か、それを4つずつに分けたもの。Gaiaの天体の番号の順に並んだHEALPixの区画） |
| 拡散光 | 星の光が塵で散乱された淡い光。Gaiaのカタログに写らないため、足すときは推定値を使う |
| 細かい構造 | 暗黒帯の筋や渦など、数度より細かい明暗。`gaia-ohp` では17等より暗い星だけの光から取る |
| セル | 原板上で光量をまとめる正方形の区画（`cell-size-mm`） |
| 開口面積 | 光を通す面積。投影の明るさはこの面積に比例するものとして扱う |
| 開口率 | セルの必要な開口面積 ÷ セルの面積 |
| 列 | 用紙を横に等分した区画。`plate.select` の原板を上から並べる。列ごとに設定を変えて比べられる（`column.count`） |

## 方式とコマンド

| コマンド | 用途 | 設定ファイル | 出力（同梱設定） |
|---|---|---|---|
| `gaia-etch` | 金属エッチング | `gaia-etch.properties` | `output/gaia-etch/inverted/gaia-etch.pdf`・`gaia-etch-*.svg` |
| `gaia-ohp` | OHPフィルム印刷 | `gaia-ohp.properties` | `output/gaia-ohp/inverted/gaia-ohp.pdf`・`gaia-ohp-*.svg` |

`gingaforge gaia-ohp` は `gingaforge gaia-etch -f gaia-ohp.properties` と同じです。
明るさの配分の違いを1枚の試し刷りで比べるときは、`gingaforge gaia-ohp -f gaia-ohp-test.properties` を使います（[ドームでの合わせ方](gaia.md#ドームでの合わせ方)）。
`gingaforge` コマンドは `python -m gingaforge` でも実行できます。

同梱の設定の主な違いは次のとおりです。

| 設定 | `gaia-etch` | `gaia-ohp` |
|---|---:|---:|
| 描き方 `render` | holes（円形の穴） | gray（階調） |
| 集計セル `cell-size-mm` | 0.4 mm | 0.056 mm |
| 光量倍率 `flux-gain` | 0.05 | 0.7 |
| 明るさの測り方 `band` | scotopic（暗所視） | v（V帯） |
| 拡散光 `diffuse-fraction` | 0.3 | 0（足さない） |
| 背景を引く量 `background-subtract` | 0（引かない） | 1（天の川の外側が黒） |
| 細かい構造 `structure-scale-deg` | 0（全部の星の光のまま） | 8度 |
| 端のフェード `fade.*` | なし | 銀経15度・銀緯5度 |
| 原板の距離 `plate-distance` | 50 mm | 400 mm |
| レンズの焦点距離 `focal-length` | 19 mm | 30 mm |
| 原板枠の直径 `plate.frame-diameter` | 138.5 mm（自動計算） | 50 mm |
| 用紙 | 1枚（2原板） | 1枚（3原板 × 3列の計9枚） |

### オプション

| オプション | 内容 |
|---|---|
| `-f <設定ファイル>` | 別の設定ファイルを使う（相対パスは実行時のフォルダが基準） |
| `-svg` / `-pdf` | SVGのみ / PDFのみ出力。省略時は両方 |
| `-mirrored` | SVG・PDFを出力し、PDFの各ページの次に裏面印刷用の左右反転を追加（表1・裏1・表2・裏2…） |
| `--download-gaia` | Gaiaの光量を取得してから生成 |

`-svg`・`-pdf`・`-mirrored` は同時に指定できません。一覧は `gingaforge <コマンド> --help` で表示します。

`--download-gaia` が必要なのは、初回と `galaxy.gaia.*` の等級・集計幅を変えたときです。
寸法・明るさ・描き方だけを変えたときは再取得しません。通常の実行は通信しません。

## 担当領域

銀緯 −20度以上 +20度以下を次の4枚の原板に分けます。
領域の定義は `src/gingaforge/galaxy_geometry.py` の `REGIONS` にまとめています。

| 原板 | 銀経の範囲 | 中心銀経 |
|---|---|---|
| S1 | 320度以上360度未満 | 340度 |
| S0 | 0度以上40度未満 | 20度 |
| N0 | 40度以上80度未満 | 60度 |
| N1 | 80度以上120度未満 | 100度 |

空では上の表の順につながり、銀経320度から0度を通って120度までの160度分を担当します。

- 銀経は0度以上360度未満に正規化し、各区間は下端を含み上端を含みません（境界上の星が重複しないため）。
- 銀経120度以上320度未満、および銀緯±20度の外は対象外です。
- N/Sは原板の名前の一部で、赤緯・銀緯の正負を意味しません。
- 中心配置の投影機に加えて、偏心投影機（`projector-horizontal`・`projector-vertical`）にも対応します。投影の計算は [gaia.md](gaia.md#投影) を参照してください。
- 恒星原板は別プロジェクトの [OTL](https://github.com/asanumakottii-collab/Orb-Transform-Library) が担当します。

## 用紙の配置

用紙はA4縦です。用紙を `column.count` 列に等分し、各列に `plate.select` の原板を、書いた順に上から1枚ずつ並べます。

| 設定 | 意味 | 省略時 |
|---|---|---|
| `plate.select` | 作る原板と、上からの並び順 | 全原板を空でつながる順（N1, N0, S0, S1） |
| `plate.repeat` | その並びを1列の中で何回繰り返すか（2回目以降はコピー） | 1 |
| `plate.per-column` | 1列に並べる枚数。超えた分は次の用紙へ | 全部を1用紙に |
| `column.count` | 列の数。列ごとに設定を変えられる | 1 |
| `plate.frame-diameter` | 原板の直径（mm） | 上限 − 10 mm |

1枚の大きさの上限は、横が 210 mm ÷ `column.count`、縦が 297 mm ÷ 1列の枚数（`plate.per-column`、省略時は選んだ数 × `plate.repeat`）です。

同梱の `gaia-etch` は1列に N1・N0 の2枚、`gaia-ohp` は3列に N1・N0・S0 の3枚ずつを、それぞれ1用紙に並べます。

```
 gaia-etch-0       gaia-ohp-0
+-----------+     +-----------------+
|    N1     |     | N1   | N1  | N1  |
|           |     |      |     |     |
|-----------|     | N0   | N0  | N0  |
|    N0     |     |      |     |     |
|           |     | S0   | S0  | S0  |
+-----------+     +-----------------+
                    #1     #2    #3
```

PDFは倍率100%・「用紙に合わせる」なしで印刷してください。詳しい決まりは
[原板枠と用紙の配置](gaia.md#原板枠と用紙の配置)、[列ごとに設定を変えて並べる](gaia.md#列ごとに設定を変えて並べる)、
[同じ原板を繰り返して並べる](gaia.md#同じ原板を繰り返して並べる)を参照してください。

## 出力先

出力先は設定では指定せず、**設定ファイルと同じフォルダの `output/<設定ファイル名>/`** に保存します。
さらに `color.invert` で `inverted/`（黒地に白）と `normal/`（白地に黒）に分けます。

```
output/
  gaia-etch/inverted/       gaia-etch.properties の出力（color.invert = yes）
  gaia-etch/normal/         gaia-etch.properties を color.invert = no で生成したもの
  gaia-ohp/inverted/        gaia-ohp.properties の出力（color.invert = yes）
  gaia-ohp-test/inverted/   gaia-ohp-test.properties の出力（color.invert = yes）
```

PDFは全用紙を1つのファイル `<設定ファイル名>.pdf` に、用紙の順にページとして入れます。SVGは1ファイル1用紙で、`<設定ファイル名>-<用紙番号>.svg` です。
`-mirrored` では、各用紙の次のページにその左右反転を置きます（表1・裏1・表2・裏2…）。両面印刷すると、各用紙の裏にその反転が来ます。

設定ごとにフォルダが分かれるため、ある設定の生成が別の設定の原板を上書きすることはありません。
既存の原板を残したまま試す場合は、設定ファイルを同じフォルダに別名でコピーして指定します。

```sh
cp gaia-ohp.properties my-plate.properties
.venv/bin/gingaforge gaia-ohp -f my-plate.properties    # output/my-plate/ に出力
```

## 設定ファイル

設定は `.properties` ファイルに `キー = 値` の形で書きます。キーの一覧は [gaia.md の設定](gaia.md#設定)にあります。

- 文法はJavaのプロパティファイルに準じますが、扱うのは1行に1つの `キー = 値`（`キー : 値` も可）だけです。行の継続やエスケープは使えません。
- `#` または `!` で始まる行はコメントです。行の途中からのコメントは書けません（値の一部になります）。
- `galaxy.gaia.input` などの相対パスは、設定ファイルの所在フォルダが基準です。

## ライブラリとして使う

原板は `gingaforge.gaia_etch.generate` でも生成できます。戻り値は出力フォルダです。

```python
from gingaforge.gaia_etch import generate

generate("gaia-ohp.properties", formats=("svg", "pdf-mirrored"))
```

`formats` には `"svg"`・`"pdf"`・`"pdf-mirrored"` を指定します。`"pdf-mirrored"` は `"pdf"` と同じファイルに裏面のページを加えるものなので、`"pdf"` と一緒には指定しません。
`download=True` で `--download-gaia` と同じ動作になります。

## コードの構成

```
pyproject.toml             パッケージ定義（gingaforge コマンド）
gaia-etch.properties       金属エッチング用の設定
gaia-ohp.properties        OHPフィルム印刷用の設定
gaia-ohp-test.properties   見え方の違いを比べる、OHPの試し刷り用の設定
src/gingaforge/            ライブラリ本体
source/gaia/               Gaiaのキャッシュ（gitの対象外）
output/                    生成物
tests/                     テスト
docs/                      ドキュメント
```

| モジュール（`src/gingaforge/`） | 役割 | 主なもの |
|---|---|---|
| `cli.py` | 共通コマンド `gingaforge` | `main` |
| `gaia_etch.py` | 設定の検査、原板の選択、列の展開、生成全体の進行、見え方の確認の表 | `generate`、`main` |
| `gaia_catalog.py` | Gaia DR4の光量の取得、キャッシュの検証・読み込み | `GaiaSettings`、`download_gaia`、`load_sky` |
| `healpix.py` | 銀経・銀緯から、Gaiaの天体の番号の順に並んだ区画（HEALPix）を求める | `block_number`、`source_id_range` |
| `sky_light.py` | 空の光の仕上げ（明るさの測り方、拡散光、背景の差し引き、細かい構造、端のフェード） | `LightSettings`、`finish_light`、`CHECK_REGIONS` |
| `galaxy_geometry.py` | 担当領域、原板の重なり、レンズの公式、投影・逆投影 | `REGIONS`、`GalaxyTransformer` |
| `galaxy_etching.py` | セルへの集計、穴の配置、画像の作成 | `EtchingSettings`、`EtchingBuilder`、`soft_limit`、`gray_pixels`、`dither_pixels` |
| `plate_writer.py` | 用紙の配置とSVG・PDFの書き出し（穴はベクトル、画像は画素） | `PlateWriterSVG`、`PlateWriterPDF` |
| `models.py` / `mathvector.py` | 天球・原板上の座標、ICRSと銀河座標の変換、ベクトル演算 | `SpherePosition`、`PlatePosition`、`MathVector` |
| `config.py` | プロパティファイルの読み込み、設定の接頭辞、出力先の決定 | `load_properties`、`etching_prefix`、`output_directory` |

## テスト

```sh
.venv/bin/python -m unittest discover -v
```

| テスト（`tests/`） | 対象 |
|---|---|
| `test_galaxy_transformer.py` | 座標変換、投影と逆投影、原板の書き出し |
| `test_sky_light.py` | 明るさの測り方、拡散光、背景の差し引き、細かい構造、端のフェード、境目での明るさのつながり |
| `test_gaia_etching.py` | 集計、原板の重なり、穴と画像の作成、列の配置、原板の選択、Gaiaの取得とキャッシュ、コマンド、同梱の設定 |
| `test_healpix.py` | 実際のGaiaの天体の番号との一致、区画の広さと分け方 |
| `test_integration.py` | 別プロセスで実行したコマンド（設定ファイル基準の入出力、`--help`、不正なオプション） |
