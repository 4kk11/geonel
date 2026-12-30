# コマンド

リポジトリの一番上で打つ。mac の例。Windows・Linux は `mac` を `win`・`linux` に替える（最初の準備は `docs/USAGE.md` の 1.1、Windows の注意は `docs/HANDOFF.md`）。

## ビルドと試験

```
export SDKROOT=$(xcrun --sdk macosx --show-sdk-path)      # Mac だけ。無いと tapi error で止まることがある
cmake --preset mac && cmake --build --preset mac          # 速いエンジンの試験とコマンド
ctest --preset mac                                        # 全部。1 本だけなら -R '^tests_fast_wire$'

python3 tools/setup_emsdk.py                              # wasm の最初の 1 回だけ（~/.gk-tools/ に入る）
cmake --preset wasm && cmake --build --preset wasm        # 試験と、アプリの計算の部分
ctest --preset wasm                                       # アプリだけなら -R '^wasm_app$'
cmake --build --preset wasm --target app                  # build/wasm/geonel-app.html
```

`suites` に試験を足したら、`cmake --preset …` からやり直す。

`app/` の JavaScript か `tree.json` を直したら、`--target app` で HTML を作り直してから画面を試す。ふつうのビルドでは HTML は作られない。

種と回数を変える（環境変数の名前は、試験の先頭のコメントに書く。`tests_fast_wire` の例）:

```
for s in 2 3 4 5 6; do FBW_SEED=$s build/mac/tests_fast_wire; done
FBW_N=3000 build/mac/tests_fast_wire
```

## 画面の試験

本物の Chrome と playwright-core が要る。新しいパッケージは入れず、手元にあるものを探して渡す。フォルダの名前は変わる。

```
ls -d ~/.npm/_npx/*/node_modules/playwright-core
mkdir -p build/shots
PLAYWRIGHT=<上で見つけた 1 つの絶対パス> node app/try.mjs build/wasm/geonel-app.html build/shots
```

- 2 つ目の引数のフォルダに、コマンドごとの PNG ができる。`SHOW=1` を付けると、窓を出して動かす。
- 全部で 2 分ほど（2026-12-24、この Mac で 378 項目が 1 分 47 秒）。
- `python3 tools/app/app_try.py` は、同じ試験を 3 つに分けて同時に回す（時間は 3 分の 1 ほど。答えは全部を合わせたもの）。合流の前はこれでよい。
- 見つからなければ、利用者に伝える。画面を見ていないなら、報告にそう書く。

## 前からあるヘッダを変えたとき

`include/ek/fast/` の、前からあるヘッダを変えたときに回すもの。`tools/verify.py` はここを見ない。

```
ctest --preset mac && ctest --preset wasm
make -j3 test-fb                                          # 丸め・変わる半径と、厳密なエンジンとの突き合わせも入る
make test-geonel                                          # 入口（geonel）まで
```

CMake の `suites` と Makefile の `FB` は中身が違う（丸めは Makefile、三角形・スイープ・線は CMake にだけある。2026-12-24）。片方だけでは全部にならない。

実部品での前の版との比べは、`tools/fb/fb_tool_corpus.py`・`fb_pair_corpus.py`・`fb_all_corpus.py`（`CLAUDE.md` の「速いエンジンと厳密なエンジン」）。リポジトリの隣の `corpus-data/`（1.6 GB、取り方は `docs/REALCORPUS.md`）が要る。無い PC では、ダウンロードの前に利用者に聞く。回せなかったら、`docs/STATUS.md` と報告に「実部品では確かめていない」と書く。

実部品のデータが無い PC でも、`samples/` の STEP での前の版との比べは回せる（1,413 演算、数秒。体積 10 桁・面の数・断りが同じか）。前からあるヘッダを変えたら、少なくともこれを回す。

```
git worktree add --detach /tmp/geonel-base <前の版>          # 終わったら git worktree remove /tmp/geonel-base
clang++ -std=c++17 -O2 -ffp-contract=off -I/tmp/geonel-base/include/ek -o build/s0 tools/fb/fb_samples.cpp && build/s0 samples > build/s0.txt
clang++ -std=c++17 -O2 -ffp-contract=off -Iinclude/ek -o build/s1 tools/fb/fb_samples.cpp && build/s1 samples > build/s1.txt
diff build/s0.txt build/s1.txt && echo 同じ
```

## ツリーと公開ページ

```
python3 tools/tree.py                                     # 検査して 2 ページを作る。--check は書かずに見るだけ
```

公開中の sha256 は、アーティファクトの `list_files` の答えに出る。リポジトリの過去の版は次で出る。

```
for f in graph commands; do for c in $(git log --format=%h -- dashboard/tree/$f.html); do
  echo "$f $c $(git show $c:dashboard/tree/$f.html | shasum -a 256 | cut -c1-64)"; done; done
```

公開のときのファイル名は、どちらも `index.html`。

## この環境での注意

`git checkout --ours <複数のファイル>` や `xargs … sh -c` は、安全チェックに止められることがある。止められると、同じコマンドに書いたファイルの作成も実行されない。**ファイルの作成と実行は、別のコマンドに分ける。**
