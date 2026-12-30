# 進捗ダッシュボード

公開先（非公開アーティファクト、2026-12-06 に作り直した）: （非公開のページ）
スラッグ: `20561c38-f252-40bd-abe6-955fd51a390d`（Claude の「Data」タイプ）。ページ本体の写しは `dashboard/page/index.html`（アーティファクトの `files/index.html` と同じ内容）。
データセットは `now`・`milestones`・`tests`・`coverage`・`realmodels`（= `realmodels_summary.json`）・`parity`（= `parity_summary.json`）の 6 つ。
古い公開先（（非公開のページ）、スラッグ `818359db-…`）は、いまのアカウントの道具からは見つからず、更新できない。

データの正はこのフォルダの JSON。

| ファイル | 中身 | 更新のしかた |
|---|---|---|
| `tests.json` | テストスイートの実測（項目数・失敗数・秒） | `make status`（手で書かない） |
| `bench.json` | 代表的な演算の時間（ms）と体積の照合 | `make bench`（手で書かない）。**ダッシュボードのページにはまだ出していない** |
| `parity.json` / `parity_summary.json` | Rhino 8 との比較（1002 演算）。後者はダッシュボードに出す区分ごとの表 | `make parity`（Rhino が要る、約 40 分）のあと `python3 tools/corpus/parity_summary.py`。アセットを上げ直して `datasets/parity` を更新 |
| `realmodels.json` / `realmodels_summary.json` | 実モデルコーパス v1（公開の STEP 538 個）と、食い込む演算の物差し。後者の `rows` がページの「実部品」の表になる（下の「ページが何を表示するか」） | `python tools/corpus/realcorpus_run.py merge`（記録から作り直す）のあと、**必ず `python tools/dashboard_rows.py`**（食い込む演算の行を足し、読める率を TB 込みに直し、古い数字に印を付け、meta を直す。merge だけだと消える）。食い込む演算の集計は `python tools/tb/tb_tool_corpus.py summary … --json samples/realcorpus_v1_records/tb_tools_summary.json`。`docs/REALCORPUS.md` |
| `now.json` | 「いまやっていること」（実行中・完了・次）。**発注者の指示（2026-12-03）: 作業の節目ごとに必ず書き直してダッシュボードに反映する** | 手で書き直し、アセットを上げ直して `datasets/now` の `source.url` と `updated` を更新 |
| `milestones.json` | 100 までの配点と獲得点（利用者の目の 8 項目。どの項目も実測の数字から機械的に決まる。いま 67） | `python tools/score.py`（手で書かない）。「使う入口」と「未修正の誤りの数」だけは `tools/score.py` の中の表を直す |
| `milestones_until_2026-12-22.json` | 組み替える前の採点表（81 点）。記録として残す。ページには出さない | 直さない |
| `coverage.json` | 面の組み合わせ別の状況（verified / partial / todo） | 対応が進んだら `status` と `note` を直す |

ダッシュボードへの反映: 変えた JSON を作業フォルダ（`geometry-kernel/` の中。外のワークツリーのファイルは上げられない）から
アーティファクトのアセットとして上げ直し（`upload_asset`）、対応する `datasets/<名前>` の `source.url` と `updated.at` を書き換える
（`db_get` で版を読み、`db_write` の `update` に `ifVersion` を付ける）。ページ本体はデータから描画するので、数字のために書き換える必要はない。

`verified` は「結果を次の演算に再入力できる」ものだけに付ける。制限つきは `partial`。

### ページが何を表示するか（`dashboard/page/index.html`、2026-12-21 に読んで確かめた）

| ページの場所 | データ | 使う項目 |
|---|---|---|
| 先頭の文「到達度は … 点」 | `milestones` | `earned` の合計 |
| 先頭の文「全部の立体を読めるのは …%、平面で切れるのは …%、箱と …%」 | `realmodels`（`rows`） | `cat` が `all_read`・`all_cut`・`all_bool` の行の `pass_percent` |
| 先頭の「誤った結果の数」 | `realmodels`・`parity` | `cat` が `all_` で始まる行と、parity の `all` の行の `wrong_answers` の合計 |
| 「いまやっていること」 | `now` | `state`・`title`・`since`・`detail`、meta の「更新」 |
| 「100 点までの配点」 | `milestones` | `name`・`earned`・`weight`・`detail`（`order` の順） |
| 「実部品」の表 | `realmodels`（`rows`） | `source`・`name`・`passed`・`operations`・`pass_percent`・`wrong_answers`・`refused`・`timeouts`（`order` の順。ほかの項目は出ない） |
| 「Rhino 8 との比較」の表 | `parity`（`rows`） | `name`・`passed`・`operations`・`pass_percent`・`wrong_answers`・`timeouts`・`time_ratio_median` |
| 「テスト」 | `tests` | スイートの数、`checks`・`failed` の合計、スイートごとの表 |
| 「面の組み合わせ」 | `coverage` | `row`・`col`・`status`・`note` |

`realmodels_summary.json` の `rows_tb`・`pairs_tb`・`tools`・`meta` は、ページのどこにも出ない（データとして持っているだけ）。

**食い込む演算の数字**（2026-12-21）は、「実部品」の表の先頭に 17 行で出る（`cat` が `tool_` で始まる行: 全体、面の数の 5 層、道具 7 種、Rhino 8 が閉じた立体を返した数、体積の一致、核が書いた STEP を Rhino が読めた数、面一の道具）。
ページを変えないと出せないもの（まだ変えていない。`tools` と `meta` にデータはある）:
- 先頭の文は「読める・平面で切れる・箱との演算」の 3 つの率のままで、食い込む演算の率（84.2%、Rhino 99.8%）を主な数字として言わない。
- 「実部品（公開の STEP 538 個）」という見出しと、表の下の「時間切れは 1 ステップ 60 秒」という文（食い込む演算と 2 立体は 90 秒）。
- 時間（中央値・p95、Rhino との比）と、断りの理由の上位: 表に列が無い。Rhino の率も列でなく別の行で出している。
- 「誤った結果の数」は `all_` の行だけを足すので 0 のまま。書き出しの誤り 1 つは `tool_stepout` の行の「誤り」の列にだけ出る。
- 「Rhino 8 との比較」の文は「2026-12-02 の測定」と書いているが、データは 2026-12-03 02:55 の測定（`parity_summary.json` の meta）。どちらにしても古い。

## 部品ツリー（Rhino の機能にどこまで届いたか）

2026-12-24 から、Rhino の線・サーフェス・ソリッドの操作をそろえる作業の進捗はここで管理する（発注者の指示）。上のダッシュボードの点数（ブーリアンの採点）とは別のもの。

| ファイル（`dashboard/tree/`） | 中身 | 公開先（非公開アーティファクト） |
|---|---|---|
| `graph.html` | カーネルの部品と、それを待つ Rhino のツールの依存グラフ。青い太枠が、今すぐ着手できる部品 | （非公開のページ） |
| `commands.html` | Rhino のコマンド 1 つずつの、できる・一部・ない | （非公開のページ） |
| `tree.json` | **手で直すのはこれだけ。** 上の 2 ページの元 | |
| `*.template.html` | ページの見た目と説明の文 | |

上の公開先は 2026-12-26 に作り直した。前の 2 ページは、いまのアカウントからは見つからない。

ツリーを埋める作業（部品を選ぶ所から、実装・アプリ・公開ページまで）の段取りは、スキル `grow-tree`（`.claude/skills/grow-tree/`）。

更新のしかた:

1. `tree.json` を直す。
   - `parts`（部品）の `status`: `done` = 速いエンジンで、ほかの機能から呼べる。`partial` = 別の機能の内部か、厳密なエンジンにだけある。`none` = 無い。`note` に、ある場所か、足りないことを書く。作ってみて依存が違ったら `needs` も直す。
   - `commands`（Rhino のコマンド）の `status`: `done` = 主な使い方が、速いエンジンの 1 つの関数かコマンドで通る。`partial` = 条件が限られる、組み合わせが要る、厳密なエンジンだけ。`none` = 無い。`have`（できる範囲）・`lack`（足りないもの。`done` でも、Rhino にあって無い設定が残るなら書く。2 つのページに「できる・足りない設定あり」として出る。無くなったら空にする）・`entry`（`command` / `cpp` / `exact`）も合わせる。
   - 部品ができても、コマンドは自動では変わらない。試験を通して確かめたものだけを `done` にする。
   - `done` にしたコマンドは、`app/commands.js` にも足す（`app/README.md`。無いと ctest の `wasm_app` が落ちる）。
   - `base` の `commit` と `date` を、確かめた版に変える。
2. `python tools/tree.py`（`make tree`）。依存の輪・書き間違い・書き忘れがあれば、何も書かずに止まる。`--check` は、ページが古くないかだけを見る。
3. `commands.template.html` の先頭の文（どこがそろい、どこが空いているか）は手で書いた文なので、合わなくなったら直す。
4. 2 つのアーティファクトを、同じスラッグで上げ直す（ファイル名は `index.html`）。

最初の判定（2026-12-24）は、`ceca8ce` のコードを読んだもの。小さな形で動かして確かめたのは一部だけで、内訳は `commands.html` の「数え方」にある。部品の分け方と依存の線は設計上の見立て。

## 3D ギャラリー

公開先: （非公開のページ）

- `gallery/index.html`: WebGL のビューア（外部ライブラリなし。指で回転、ピンチで拡大）。`models.json` を読み込む。
- `gallery/models.json`: `make gallery` が `tools/gallery/gallery.cpp` から作る（1行に1モデル。三角形・法線・辺・位相の数字）。
  2026-11-30 の実測: 20.96 MB は公開できた。21.2 MB は「32 MiB を超える」として断られた（送るときに膨らむらしい）。例を足すときは `emit` の最後の引数で分割を粗くする。

例を足す時は `tools/gallery/gallery.cpp` に `emit(...)` を1行足して `make gallery`、2つのファイルを上げ直す
（Claude のアーティファクト用ツールの `publish_files`、`slug` と `base_version` を指定）。
ダッシュボードの「形で確かめる」からリンクしている。

## NURBS ギャラリー（別ページ）

公開先: （非公開のページ） （非公開のアーティファクト。ファイル2つ: `index.html` と `models.json`）

- `gallery/nurbs/index.html`: 上のギャラリーと同じビューア（見出しと項目名だけ NURBS 用。公開用の形式なので `<html>` などの外枠は書いていない）。
- `gallery/nurbs/models.json`: `make gallery-nurbs` が `tools/gallery/gallery_nurbs.cpp` から作る（約 35 秒、38 例、14.2 MB。公開ページのファイルの上限は 16 MB なので、例を足すときは格子を粗くする）。
- 例を足す時は `tools/gallery/gallery_nurbs.cpp` に `whole(...)` / `cut(...)` / `wedge(...)` / `inBox(...)` を1行足して `make gallery-nurbs`、2つのファイルを上げ直す
  （Claude の Artifact ツールで `gallery/nurbs/index.html` を公開し、`files` に `models.json` を指定。別の会話からは `url` に上の公開先を渡す）。
- 画面の形は表示用のメッシュ（`nurbs_mesh.hpp`、数値的に切ったもの）。体積と断面の輪の数は厳密な配置（`nurbs_cut.hpp`）から。
  もとのギャラリー（`gallery/models.json`、`tools/gallery/gallery.cpp`）には手を入れていない。


## NURBS ブーリアン ギャラリー（別ページ。M5 の接続の結果）

公開先: （非公開のページ） （非公開のアーティファクト。ファイル 2 つ: `index.html` と `models.json`）

- `gallery/patch/index.html`: もとのギャラリーと同じビューア（公開用の形式なので `<html>` などの外枠は書いていない）。
- `gallery/patch/models.json`: `make gallery-patch` が `tools/gallery/gallery_patch.cpp` から作る（約 1 分、27 例、15.3 MB（1 周 24 分割、大きい例は 20。上限まで 0.7 MB）。上限は 16 MB なので、例を足すときは分割を粗くする）。
  中身は `boolean()` の結果そのもの（`MixedSolid` の表示メッシュ）: NURBS のトーラス・自由な輪郭の押し出し・球と、箱の和・積・差。
- 例を足す時は `tools/gallery/gallery_patch.cpp` に `emit(...)` を 1 行足して `make gallery-patch`、Artifact ツールで `gallery/patch/index.html` を公開し、
  `files` に `models.json` を指定（別の会話からは `url` に上の公開先を渡す）。

## 自由曲面ブーリアン ギャラリー（NURBS 側のセッション、2026-12-01）

公開先: （非公開のページ）

- `gallery/freeform/index.html`（`gallery/nurbs/index.html` と同じビューア、見出しだけ違う）と `gallery/freeform/models.json`（`make gallery-freeform`、2026-12-02 の実測で 1 分半、11 MB、36 例）。
- 例を足すときは `tools/gallery/gallery_freeform.cpp` の `main` に `three(...)` を 1 行足す（和・積・差の 3 例が出る）。公開は `Artifact` に `index.html` と `files: {"models.json": ...}`（別の会話からは `url` を渡す）。

