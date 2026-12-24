<p align="center">
  <img src="docs/images/banner.webp" alt="Ginga Forge — 星空のフィルムに写した天の川" width="100%">
</p>

<p align="center">
  <strong>Gaiaの観測データから、プラネタリウムの天の川原板をつくる。</strong><br>
  Generate Milky Way projection plates for planetarium projectors from Gaia DR4.
</p>

<p align="center">
  <a href="pyproject.toml"><img src="https://img.shields.io/badge/Python-3.11%2B-f4ead7?style=flat-square&labelColor=0a0e1a" alt="Python 3.11+"></a>
  <a href="LICENSE"><img src="https://img.shields.io/badge/Code-GPL--2.0--or--later-f4ead7?style=flat-square&labelColor=0a0e1a" alt="Code: GPL-2.0-or-later"></a>
  <a href="NOTICE"><img src="https://img.shields.io/badge/Plates-CC%20BY--NC%203.0%20IGO-f4ead7?style=flat-square&labelColor=0a0e1a" alt="Plates: CC BY-NC 3.0 IGO"></a>
  <a href="https://www.cosmos.esa.int/web/gaia/dr4"><img src="https://img.shields.io/badge/Data-Gaia%20DR4-f4ead7?style=flat-square&labelColor=0a0e1a" alt="Data: Gaia DR4"></a>
</p>

<p align="center">
  <a href="#クイックスタート">クイックスタート</a> ·
  <a href="#2つの方式">2つの方式</a> ·
  <a href="#仕組み">仕組み</a> ·
  <a href="#ドキュメント">ドキュメント</a> ·
  <a href="#ライセンス">ライセンス</a>
</p>

---

> [!WARNING]
> **このブランチ（`claude/naked-eye-milky-way`）は、投影機に未実装の開発版です。**
> 2026年に投影機へ実装した版は [`main`](https://github.com/asanumakottii-collab/GingaForge/tree/main) にあります。
> 開発版の `gaia-ohp` は、全体の明るさを `main` とほぼ同じに保ったまま、暗黒帯の細かい構造が見えるように計算を変えています（[違いの一覧](docs/gaia.md#2026年の実装版との違い)）。
> フィルムへの印刷とドームでの投影は、まだ試していません。

**GingaForge** は、銀河投影機（ぎんとう）用の天の川原板を生成するPythonライブラリです。
Gaia DR4の星の光を0.1度ごとに合計し、暗黒帯の筋や渦まで見える天の川に仕上げて、金属エッチングやOHPフィルム印刷でそのまま使えるSVG・PDFにします。

![天の川原板のプレビュー。左からS1、S0、N0、N1](docs/images/plates.png)

<p align="center"><sub><code>gaia-ohp</code> の設定に全原板を選んで生成した原板（階調）。左から S1・S0・N0・N1 の順に、銀経320度から120度までの160度分を担当します。S1の下端・N1の上端と、4枚の左右の端が、端のフェードです。プレビューは見やすいように暗い部分を明るくしています。</sub></p>

## 特徴

- **Gaiaの全天体**: 星を間引かず、`7.5 < G <= 21` の全天体の光量を合計します。
- **暗黒帯の細かい構造**: 数度より細かい明暗を、17等より暗い星だけの光から取ります。明るい星の粒に隠れず、暗黒帯の筋や渦が見えます（OHP用）。
- **明るさの測り方**: 星の色を使って、V帯や、暗い所で働く目の明るさに直します。カタログに写らない拡散光（塵で散乱された星の光）を、推定して足すこともできます。
- **実際の光学系に合わせた形**: ドーム半径・投影機の位置・レンズの焦点距離から、平らな原板上の位置を計算します。
- **2種類の製版**: 金属エッチング用の穴と、OHPフィルム印刷用の階調・点描に対応します。
- **背景の差し引き**: 天の川の外側の淡い光を引いて黒くします（OHP用）。天の川の明るい所は、引く前と同じ明るさに保ちます。
- **端のフェード**: 担当領域の端（銀経320度・120度と銀緯±20度）へ向けてなめらかに暗くし、端で光量を0にします（OHP用）。
- **1枚で比較**: 列ごとに設定を変えて並べ、1回のテスト印刷で描き方や明るさを比べられます。同じ原板を1枚の用紙に繰り返して並べることもできます。

## クイックスタート

Python 3.11以上を使います。このフォルダだけで実行できます。

```sh
# 1. インストール
python3 -m venv .venv
.venv/bin/python -m pip install -e '.[test]'

# 2. 原板の生成（初回は Gaia の光量も取得する）
.venv/bin/gingaforge gaia-etch --download-gaia
.venv/bin/gingaforge gaia-ohp
```

生成物は `output/<設定ファイル名>/` に保存されます。光量の取得には30分ほど、Archiveが混んでいると2時間以上かかります（取得は1回だけで、途中で止めても続きから再開できます）。

> [!IMPORTANT]
> PDFは **倍率100%・「用紙に合わせる」なし** で印刷してください。原板の寸法が変わると、ドームに正しく投影できません。

## 2つの方式

| | `gaia-etch` | `gaia-ohp` |
|---|---|---|
| **用途** | 金属エッチング | OHPフィルム印刷 |
| **描き方** | 円形の穴 | 階調・点描の画像（穴も選択可） |
| **背景の差し引き**（同梱設定） | なし | あり |
| **細かい構造**（同梱設定） | 全部の星の光のまま | 17等より暗い星の光から取る |
| **端のフェード**（同梱設定） | なし | あり（銀経15度・銀緯5度） |
| **設定ファイル** | [`gaia-etch.properties`](gaia-etch.properties) | [`gaia-ohp.properties`](gaia-ohp.properties) |
| **出力形式** | SVG・PDF | SVG・PDF |

明るさの配分の違いを1枚の試し刷りで比べるときは、`gingaforge gaia-ohp -f gaia-ohp-test.properties` を使います。
`gaia-ohp` の描き方は `galaxy.ohp.render` で切り替えます。

![同じ領域を gray、dither、holes で描いた比較](docs/images/render-modes.png)

<p align="center"><sub>左から <code>gray</code>（階調）・<code>dither</code>（点描）・<code>holes</code>（穴）。<code>holes</code> は光量倍率を下げて描いた比較用です。</sub></p>

| `render` | 描き方 | 向いている用途 |
|---|---|---|
| `gray` | 開口率の8ビット階調画像 | OHP印刷（インクジェット向き） |
| `dither` | 誤差拡散した点の画像 | OHP印刷（レーザー向き） |
| `holes` | 円形の穴 | 金属エッチング |

## 仕組み

```mermaid
flowchart LR
    A["Gaia DR4<br/>星の光量と色"] --> B["0.1度ごとに<br/>集計"]
    B --> C["明るさの調整<br/>背景の差し引き"]
    C --> E["細かい構造<br/>端のフェード"]
    E --> H["平らな原板へ<br/>投影"]
    H -->|gaia-etch| D["円形の穴"]
    H -->|gaia-ohp| F["階調・点描"]
    D --> G["SVG・PDF"]
    F --> G
```

銀緯±20度の範囲を、4枚の円形原板に分けて担当します。銀経120度以上320度未満は対象外です。

| 原板 | 銀経の範囲 | 原板 | 銀経の範囲 |
|---|---|---|---|
| S1 | 320度以上360度未満 | N0 | 40度以上80度未満 |
| S0 | 0度以上40度未満 | N1 | 80度以上120度未満 |

作る原板と、用紙に上から並べる順は設定ファイルの `plate.select` で決めます（同梱の `gaia-ohp` は `N1, N0, S0`）。

恒星原板は別プロジェクトの[OTL](https://github.com/asanumakottii-collab/Orb-Transform-Library)が担当します。

## 使い方

寸法・明るさ・描き方などの設定は、同名の `.properties` ファイルで変えます。

| オプション | 内容 |
|---|---|
| `-f <設定ファイル>` | 別の設定ファイルを使う |
| `-svg` / `-pdf` | SVGのみ / PDFのみ出力 |
| `-mirrored` | SVG・PDFを出力し、PDFの各ページの次に裏面印刷用の左右反転を追加（表1・裏1・表2・裏2…） |
| `--download-gaia` | Gaiaの光量を取得し直してから生成 |

テストは次のコマンドで実行します。

```sh
.venv/bin/python -m unittest discover -v
```

## ドキュメント

- [全体の構成](docs/overview.md) — 担当領域、出力先、コードの構成
- [Gaia方式](docs/gaia.md) — 明るさの計算・投影・描き方・用紙の配置の仕組み、ドームでの合わせ方と、すべての設定

## ライセンス

| 対象 | ライセンス |
|---|---|
| コード | [GPL-2.0-or-later](LICENSE) |
| Gaiaデータと、そこから生成した原板（`output/`）・プレビュー画像 | [CC BY-NC 3.0 IGO](https://www.cosmos.esa.int/web/gaia-users/license)（クレジット: `ESA/Gaia/DPAC`） |

コードの一部は[OTL](https://github.com/asanumakottii-collab/Orb-Transform-Library)から移行して変更したものです。条件の詳細は[NOTICE](NOTICE)を参照してください。

Copyright (C) 2007, 2012–2014, 2026 東京大学地文研究会天文部
