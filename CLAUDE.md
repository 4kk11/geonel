# geonel — 作業を再開するエージェントへ

このリポジトリは、**結果が保証された新しいジオメトリカーネル（B-rep ブーリアン）**を C++17 で作るプロジェクトです。
目標水準は「Rhino のブール演算 = 100」。発注者は Rhino ユーザー（日本語でやり取り）。

## 最初にやること（この順で、5分）

1. `docs/STATUS.md` の先頭（100 行まで）を読む — いま何ができて、次に何をやるか。**ここが唯一の現在地**。その下は各回の履歴。
   いま断る・遅い・確かめていないものは `docs/LIMITS.md` の 1 枚にまとめてある。
   引き継いだ直後なら、続けて `docs/HANDOFF.md` の先頭「いま有効な注意」も読む。
2. 手元で動くことを確かめる: 触るヘッダを取り込むスイートだけ作って回す（どれかは `python tools/verify.py table`。
   例: `python tools/verify.py plan --id 試し --mode quick --changed include/geonel/exact/tb_boolean.hpp` が本数と記録の秒を出す）。
   全 40 スイートは秒の合計で 20,284 秒（39 回目の実測、Windows。6 並列で 64 分）なので、最初の確認には回さない。
   `make test-exact-fast`（回数を減らした厳密の全スイート）の今の時間は未測定（2026-11-29 に 28 スイートで約 15 分だった）。
3. 触るモジュールの節だけ `docs/DESIGN.md` を読む。
4. 作業方針と完了条件、検証の 2 段（毎回・公開の前）は `docs/WORKFLOW.md`。
5. カーネルを直す・速くする・比べる・機能を足すときは、先にスキル `grow-kernel`（`.claude/skills/grow-kernel/`）を読む。
   部品ツリーの部品や、まだ使えない Rhino のコマンドを作るときは、先にスキル `grow-tree`（`.claude/skills/grow-tree/`）を読む。
6. npm などのパッケージを作る・版を上げる・公開する・配り先を足すときは、先にスキル `release-package`（`.claude/skills/release-package/`）を読む。

## 絶対に守る原則

- **2026-12-22 からの優先（発注者の指示）: 「確実に厳密じゃなくていい。速度を上げたい。許容差で解くことを認める」。**
  下の「位相の判定に許容誤差を使わない」「1つの代数的数」は、厳密な道の中だけの決まりになった。許容差で解く速い道には当てはめない。詳しくは `docs/DECISIONS.md` の 2026-12-22。
- **誤った結果を返さない。** 解けないなら `BoolError`（stage 付き）を投げる。壊れたソリッドは返さない。
- **位相の判定に許容誤差を使わない。** すべての組合せ判定は厳密（区間フィルタ → 有理数 / 代数的数）。
  倍精度を使ってよいのは、(a) 厳密判定の前段のフィルタ、(b) 検証用の体積、(c) 表示用の座標だけ。
- **「1つの代数的数」の原則（曲面側）。** 述語は必ず「有理係数の式に、ただ1つの `AlgReal` を代入した符号」に帰着させる。
  2つの異なる代数的数を掛け合わせる述語が必要になったら、設計を見直す（表現を変えれば大抵消える）。
- **テストなしの機能追加をしない。** 新しい機能には、(1) 既知解のテスト、(2) 退化配置のテスト、
  (3) 独立した審判（体積恒等式・多角形近似による挟み込みなど）によるランダムテストの3点を付ける。
- **できないことを残したまま次へ進まない。**（発注者の指示、2026-11-28）新しい曲面や機能に進む前に、
  `docs/STATUS.md` の「制約」にある、いま扱っている範囲の「断る配置」を解決する。順番は STATUS の「次の一手」。
- **正直に書く。** できないこと・検証していないことは `docs/STATUS.md` の「制約」に必ず書く。数字は実測だけ。

## 作業の終わりに必ずやること

1. 検証を回す（`tools/verify.py`。段と見方は `docs/WORKFLOW.md`）。**最後の `check` が「欠け」「失敗」を出したら、その検証は終わっていない。**
   - 毎回: `make verify-quick ID=<版> SINCE=<基準の版の git の名前>`（触ったヘッダのスイート + 2 立体と食い込む演算の抜き取り。見込み 1〜2 時間）。
   - 公開の前に 1 回: `make verify-full ID=<版> BASE_FILES=<前の版の tb_out_files>`（全件。サニタイザを含む。39 回目の実測で 7 時間 21 分、食い込む演算の全件の再生は別に足す）。
2. `docs/STATUS.md` の先頭を更新する（できるようになったこと、次の一手、実測値）。制約が変わったら `docs/LIMITS.md` を直し、その回の記録は STATUS の履歴に足す。
   `README.md`（英語）と `README.ja.md`（日本語）も同じコミットで最新にする。2 つは同じ内容に保つ。見る所: 数字と版の番号、使い方のコマンド、確認済みの環境。数字は STATUS と同じ実測を写し、実測の図は `tools/gallery/readme_figs.py` の数字を直して作り直す。ビルドの手順は `docs/WORKFLOW.md`、ファイルの表と個数は `docs/FILES.md`。変わる所が無ければそのままでよい。
3. 進捗が動いたら `dashboard/milestones.json` / `dashboard/coverage.json` を更新し、`make status` で `dashboard/tests.json` を作り直す。
   Rhino のツールに近づく変更（部品やコマンドが新しくできた・範囲が広がった）なら、`dashboard/tree/tree.json` の状態も同じコミットで直し、`python tools/tree.py` でページを作り直す（手順は `dashboard/README.md` の「部品ツリー」）。
   コマンドを `done` にしたら、ブラウザの CAD と、npm・CLI が使う表（`bindings/cad/commands*.hpp`）にも足す（`app/README.md` の「コマンドを足すとき」。足さないと ctest の `wasm_app`・`wasm_cad` が落ちる）。
   目で確かめられる新しい形ができたら、`tools/gallery/gallery.cpp` に例を足して `make gallery`。
4. 設計判断をしたら `docs/DECISIONS.md` に1件追記する（日付・判断・理由・捨てた案）。
5. コミットする。メッセージは「何が新しくできるようになったか」を1行目に。
   `Co-Authored-By: Claude …`・生成元の表示・セッションの URL は書かない。作者は人の名前にする（`git config user.name` が Claude なら、コミットの前に発注者へ聞く）。

## 速いエンジンと厳密なエンジン

- **速いエンジン**（`include/geonel/`、名前空間 `geonel`。2026-12-23 から入口が先に使う）: 倍精度 + 許容差。`core.hpp`（型）→ `step_in` / `boolean` / `check` / `step_out` → `entry.hpp`（入口）。厳密側のヘッダは取り込まない。
  試験は、書きながら確かめるなら `make -j3 test-fb`（**代表の 11 本だけ**）、全部なら `make test`（= `cmake --workflow --preset mac|linux|win`。104 本。4 コアで作るのに約 20 分、走るのに 13 分）。「全試験が通った」と書いてよいのは後の方だけ。物差しは `tools/fb/fb_tool_corpus.py`・`fb_pair_corpus.py`・`fb_all_corpus.py`（各 1〜3 分）→ `tools/fb/fb_summary.py` → `tools/score.py`。
- **厳密なエンジン**（`include/geonel/exact/*.hpp`、名前空間 `geonel::exact`、試験は `tests/exact/`）: 控えと照合用。下の 2 つはその中の話。

## 2つのエンジン（厳密なエンジンの中）

- **専用の経路**（`mixed.hpp` の `plane()` / `sigma()` / `cone()` / `sphere()` / `quartics()`）: 平面・円柱・球・円錐。速い。場合分けで書いてある。
- **汎用エンジン**（`bipoly.hpp` `cad.hpp` `generic.hpp`、設計と記録は `docs/GENERIC_ENGINE.md`）: 曲面の種類によらない。トーラスはこれだけ。遅い。
- `boolean()` は専用の経路を先に試し、断られたら汎用エンジンでやり直す。**2つは独立な実装なので、突き合わせると誤りが見つかる**（実際に1件見つけた）。
  新しい配置を足すときは、両方で解いて体積を比べるテストを書く。

## 進捗ダッシュボード

発注者はスマホからダッシュボードで進捗を見ます。データの正は `dashboard/*.json` です。
**作業の節目（取り込み・push・測定の完了・担当の交代）ごとに、`dashboard/now.json`（いまやっていること）を書き直してダッシュボードに反映する**（発注者の指示、2026-12-03）。
公開先と更新手順は `dashboard/README.md`。

## ビルドとテスト

```
make verify-quick ID=40 SINCE=<ref>   # 毎回の検証（tools/verify.py。触ったヘッダのスイート + 抜き取りの再生。見込み 1〜2 時間）
make verify-full ID=40 BASE_FILES=…   # 公開の前の検証（全件。39 回目の実測で 7 時間 21 分 + 食い込む演算の全件）
make verify-check ID=40               # 最後の確かめだけ（各段が走って結果の行があるか）
make test        # 速いエンジンの全試験（cmake --workflow --preset mac|linux|win）
make test-exact-fast   # 厳密: 回数を減らした全スイート（今の時間は未測定。2026-11-29 に 28 スイートで約 15 分）
make test-exact        # 厳密: 全 40 スイートを 1 本ずつ（秒の合計 20,284 秒 = 5 時間 38 分。39 回目の実測。長いのは tests_boxes 3,276・tests_tb_boolean 2,927・tests_tb_step 2,760・tests_patch 2,714 秒）
make test-exact-par P=6  # 同じものを 6 本並べて（39 回目の実測で 64 分）
make sanitize-exact    # 厳密: ASan + UBSan で全スイート（今の時間は未測定。検証で回すのは TB の 7 スイートだけで、39 回目の実測は 6 並列で 4 時間 5 分。tests_tb_step 1 本が 3 時間 58 分。裏で走らせること）
make status      # ダッシュボード用の tests.json を実測から生成
make bench       # 代表的な演算の時間を測って dashboard/bench.json に書く（約1分）
make gallery     # 3D ギャラリー用の models.json を再計算
make compare     # ek・Rhino 8・OCCT を同じ入力で比べて HTML にする（使い方とカーネルの足し方は docs/COMPARE.md）
```

速いエンジンだけなら、どの環境でも `cmake --workflow --preset win|mac|linux|wasm`（ビルドと試験。`docs/USAGE.md` の 1.1、確かめた範囲は `docs/LIMITS.md`）。
外部依存はありません（ヘッダのみ、g++ / clang++ の C++17）。
Windows でも動きます（llvm-mingw の clang++。PATH・改行・スタックの注意は `docs/HANDOFF.md` の先頭の項）。**`long` は使わない**（Windows では 32 ビット。`long long` を使う）。
