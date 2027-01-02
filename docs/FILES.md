# FILES — どこに何があるか

README から移した一覧（2026-12-27）。ファイルを足す・消す・役目を変えるときは、ここを直す。

## フォルダ

| 場所 | 中身 |
|---|---|
| `include/geonel/` | ヘッダ。直下が速いエンジン、`exact/` が厳密なエンジン（下の 2 つの表） |
| `bindings/cad/` | CAD の演算の窓口（`geonel_app*`、ブラウザの CAD と共通）と、コマンドを名前で呼ぶ表（`commands*.hpp`、`cad.hpp`）。npm の `g.cad` と `geonel cad` が使う。面の由来の名前は `geonel_app_names.hpp`。`compare.mjs` は CAD との照合 |
| `bindings/js/` | JavaScript の窓口（`geonel_wasm.cpp`・`geonel_api.mjs`）、npm のパッケージ `geonel`、その試験。コードで書くモデルは `code.*`（言葉と型）・`geonel_code*.mjs`（読む・作る・書き戻す）・`run.mjs`（`geonel run`）・`studio.mjs`（`geonel studio` のサーバー）・`geonel_merge.mjs`（2 つを合わせる、版と案の履歴）・`versions.mjs`（`geonel diff`・`geonel merge`）、試験は `test_*.mjs`、例は `samples/code/`。`browser/` はブラウザで確かめるページ |
| `bindings/python/` | Python のパッケージ `geonel`（`geonel/` が中身、`gen.py` が `cad.py` を生成、`release.py` が組み立てて試す）。`bindings/export.hpp` は C の窓口の関数の印 |
| `cli/` | コマンド `geonel`（`geonel.cpp`）と、配る物を固める `release.py` |
| `app/` | ブラウザの CAD |
| `tests/` | 試験 |
| `tools/` | 道具。ファイル名の頭で分ける（下の表） |
| `docs/` `dashboard/` `gallery/` `samples/` | 文書、進み具合のページ、3D の表示、入力と記録 |
| `docs/code-cad/` | コードが本体の CAD の設計案（`DESIGN.md`）と、その数字を測った試作（`probe_*`） |
| `studio/` | コードが本体の CAD の画面（`geonel studio`）。見た目・描画・絵は `app/` の物を使う。手元のサーバーは `bindings/js/studio.mjs` |

| `tools/` の下 | 入るもの |
|---|---|
| `fb/` | 速いエンジンの測定と比べ（`fb_*`）、審判（`fillet_*` `flux_*`） |
| `tb/` | 厳密なエンジンの TB の道具（`tb_*`） |
| `rhino/` | Rhino の中で動かす台本と、Rhino との比べ（`rhino_*` ほか） |
| `corpus/` | 実部品と Rhino 比較のコーパス（`realcorpus_*` `parity_*` `read_tol_*` `selfx_*`）、`stepcheck.cpp`、`geonel_refusal_census.py` |
| `gallery/` | 3D の表示の例（`gallery*`）、README の図・写真・アニメーション（`readme_*`） |
| `app/` | ブラウザの CAD の試験と不具合の記録（`app_*` `report*` `safari/`） |
| `fuzz/` | 失敗探索（`fuzz_*`） |
| `compare/` | ほかのカーネルとの比べ（[COMPARE](COMPARE.md)） |
| 直下 | よく打つもの: `verify.py` `cad.mjs` `setup_emsdk.py` `tree.py` `score.py` `landing.py` `slot.py` `headers.py` `make_status.py` `dashboard_rows.py` `bench.cpp` `scale.cpp` `m5_degrees.py` |

## 古い場所と名前 → 新しい場所と名前（2026-12-30）

過去の記録（DECISIONS、STATUS の履歴、HANDOFF、`docs/hardening/` などの経過の文書、`samples/`）には、古い場所と名前がそのまま残っている。

| 古い場所 | 新しい場所 |
|---|---|
| `npm/` `tools/wasm/` | `bindings/js/` |
| `tools/geonel.cpp` `tools/cli/` | `cli/` |
| `demo/` | 消した（ブラウザの CAD は `app/`） |
| `tools/fb_*` `tools/fillet_*` `tools/flux_*` | `tools/fb/` |
| `tools/tb_*` | `tools/tb/` |
| `tools/fuzz_*` | `tools/fuzz/` |
| `tools/rhino_*` | `tools/rhino/` |
| `tools/realcorpus_*` `tools/parity_*` `tools/read_tol_*` `tools/selfx_*` `tools/stepcheck.cpp` `tools/ek_refusal_census.py` | `tools/corpus/` |
| `tools/gallery*` `tools/readme_*` | `tools/gallery/` |
| `tools/app_*` `tools/report*` `tools/safari/` | `tools/app/` |
| `include/ek/fast/fb_X.hpp`（`fb.hpp`） | `include/geonel/X.hpp`（`core.hpp`） |
| `include/ek/X.hpp`（`ek_entry.hpp`） | `include/geonel/exact/X.hpp`（`exact/entry.hpp`） |
| `include/ek/ek_label.hpp` | `include/geonel/label.hpp` |
| `tests/tests_fast_X.cpp`、厳密の `tests/tests_X.cpp` | `tests/tests_X.cpp`、`tests/exact/tests_X.cpp` |
| 名前空間 `fb` ／ `ek` | `geonel` ／ `geonel::exact` |
| `fastBoolean` `FastError` `readStepFast` などの `fast` | 取った名前（`boolean` `Error` `readStep`）。`FastPart` だけは `PartInfo` |
| `ek_*`、マクロ `EK_*` | `geonel_*`、`GEONEL_*`（環境変数 `EK_FB_THREADS` は今も読む） |

## 速いエンジン（`include/geonel/`、119 個）

名前空間は `geonel`。表の名前は拡張子を省いた（`boolean` は `boolean.hpp`）。試験は `tests/tests_*.cpp`、取り込みは `#include "geonel/boolean.hpp"`、コンパイラには `-Iinclude`。それぞれの先頭に、何をするかと、対応する Rhino のコマンドが書いてある。

| 種類 | ファイル | 内容 |
|---|---|---|
| 土台 | `core.hpp` `face` `volume` `box` `par` `make` `prim` `mesh` `polymesh` `nurbs` `fit` | 立体・曲面・曲線の型、面の内外、体積・面積・外箱、複数のスレッド、基本形、三角形とメッシュ、NURBS の節と次数、曲線の当てはめ |
| 入口・STEP・検査 | `entry` `step_in` `step_out` `step_open` `check` `cross` `through` `tidy` `mend` | STEP の文字を渡すと検査済みの STEP の文字が返る入口、STEP の読み書き（開いた面と線も）、結果の検査、面のまとめ、傷んだ縁と面 |
| 演算 | `ssi` `boolean` `contact` `many` `split` `trim` `wirecut` `region` `sew` | 交線、2 立体と 3 つ以上の演算、結果が自分と接する場所、切断、面を切る、線で切る、囲む部屋を立体に、縫い合わせ |
| 丸め・面取り | `fillet` `fillet_fit` `fillet_beyond` `fillet_vary` `fillet_net` `fillet_ridge` `fillet_crease` `swallow` `chamfer` `chamfer_beyond` `ballsheet` `blendedge` `blendcorner` `ridge` | 一定と変わる半径の丸め、入る半径を探す、角、隣の面を飲み込む丸め、面取り、面と面の丸め、なめらかな丸め |
| 面・立体を作る | `path` `sections` `sweep` `multi` `revolve` `extrude` `taper` `upto` `cap` `outline` `skin` `holed` `coons` `cloth` `patches` `border` `match` `between` `bulge` `boss` `slab` `text` `text_font` | スイープ、パイプ、回転、押し出し、ふた、ロフト、縁・点・線の網からの面、パッチ、隣となめらかに続ける面、Boss・Rib・Fin、板と帯、文字 |
| 立体と面を変える | `push` `corners` `reface` `feature` `hole` `offset` `offset_parts` `offset_mend` `offset_mouth` `spent` `vary` `connect` `extend` `untrim` `local` `divide` `rework` `refit_trim` `reedge` `points` `deform` | 押し引き、角や面を動かす、穴、ずらす・殻にする、つなぐ・延ばす、トリムを外す、面を分ける・作り直す、制御点、曲げる・ねじるなどの変形 |
| 置く・並べる・平らにする | `affine` `array` `place` `devloft` `unroll` `flat` `uvmap` `shadow` | 拡大・鏡写し、並べる、線や面に沿って置く、伸ばさずに広げる、平らに押し広げる、UV の図 |
| 線 | `wire` `wire_cross` `wire_cells` `wire_measure` `wire_extend` `wire_offset` `wire_fillet` `wire_blend` `wire_conic` `wire_laid` `wire_draw` `wire_edit` `refit` | 線を作る・つなぐ、交わりと切り分け、囲まれた領域、測る、延ばす、ずらす、丸め、なめらかなつなぎ、式で決まる線、点で編集する、少ない点に作り直す |
| 面の上の線・調べる | `meet` `pull` `onface` `iso` `geodesic` `polygon` `silhouette` `hidden` `curvature` `gap` `moments` | 断面と交わる線、面に落とす・引き寄せる、u・v の線、最短の道、輪郭線、見える線と隠れた線に分けた平らな図（Make2D）、曲がり方、物どうしの近さ、重心と慣性モーメント |

## 厳密なエンジンと共通の入口（`include/geonel/exact/` と `include/geonel/label.hpp`、51 個。名前空間は `geonel::exact`、試験は `tests/exact/`。どのスイートがどれを取り込むかは `python tools/verify.py table`）

| ファイル | 内容 |
|---|---|
| `exact/entry.hpp` `label.hpp` | `geonel` の入口のうち、厳密なエンジンの側。断りの種類と、それぞれの短い説明（速いエンジンだけの `geonel` も使う） |
| `num.hpp` | 多倍長整数、有理数、区間演算、フィルタ付き述語 |
| `brep.hpp` | 平面フェイスの B-rep と厳密ブーリアン |
| `curved.hpp` `mixed.hpp` | 実代数的数。平面・円柱・球・円錐の立体と、場合分けで書いた専用の経路のブーリアン |
| `bipoly.hpp` `cad.hpp` `generic.hpp` | 汎用エンジン（曲面の種類によらない厳密な配置。トーラスはこれだけ）。`GENERIC_ENGINE.md` |
| `ops.hpp` | 点の内外、殻への分解、切断、面取り・丸め、オフセットなど周りの操作 |
| `nurbs*.hpp`（21 個）`patch_boolean.hpp` `patch_solid.hpp` `prism_boolean.hpp` | 自由曲面（NURBS）: パッチ、切断、交線の証明（`nurbs_ssi.hpp`）、丸ごとの自由曲面の立体のブーリアン。`M5_NURBS.md` |
| `tb.hpp` `tb_boolean.hpp` `tb_flush.hpp` `tb_tangent.hpp` `tb_any.hpp` | TB =「厳密な曲面 + それを切り取る輪」を面とする B-rep と、そのブーリアン（面一、接する辺を含む）。実部品の演算はこの経路 |
| `step.hpp` `heal.hpp` `step_trimmed.hpp` `step_cells.hpp` `step_welded.hpp` | STEP の読み書き（前からの経路） |
| `step_tb*.hpp`（4 個）`tb_step_out.hpp` | STEP を TB として読む・TB を STEP に書く |
| `display.hpp` `nurbs_mesh.hpp` `tb_mesh.hpp` | 表示用の三角形分割（倍精度。ブラウザの 3D ギャラリー、OBJ） |

## 文書と画面

- いまの順番は [STATUS](STATUS.md)、いま断る・遅い・確かめていないものは [LIMITS](LIMITS.md)、Rhino・OCCT との比べ方は [COMPARE](COMPARE.md)、実部品での測り方は [REALCORPUS](REALCORPUS.md)
- 設計は [DESIGN](DESIGN.md)、判断の記録は [DECISIONS](DECISIONS.md)、道のりは [ROADMAP](ROADMAP.md)（初期の計画。いまの順番は STATUS）、進め方は [WORKFLOW](WORKFLOW.md)
- Rhino の線・サーフェス・ソリッドの操作にどこまで届いたかと、次に作れる部品: `dashboard/tree/graph.html`（部品の依存グラフ）と `dashboard/tree/commands.html`（コマンドの一覧）。ブラウザで開く
- ブラウザの CAD: [app/](../app/README.md)
- 立体の体積の審判（カーネルのヘッダを使わない）: `tools/fb/flux_judge.hpp` `flux_judge.cpp`（面ごとの積分）、`flux_dump.hpp`（立体を審判に渡す字にする）、`fb_volume_ref.cpp`（2 次元の積分との突き合わせ）。使い方と結果は [hardening/flux](hardening/flux.md)
- 肉抜き・面の移動・オフセットを、面ごとの深さの式と点で比べる広い探索: `tools/fb/fb_shell_wide.cpp`（使い方は先頭、結果は `docs/hardening/shell3.md`）
- README の絵: 図は `tools/gallery/readme_figs.py`、CAD で作った形の写真は `tools/gallery/readme_gallery.mjs`、アニメーションは [tools/gallery/readme_film/](../tools/gallery/readme_film/README.md)
