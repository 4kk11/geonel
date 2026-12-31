# USAGE — 自分のモデルで核を試す

立体のブール演算（和・積・差。2 つでも、3 つ以上まとめてでも）と、閉じていない面での切断を、コマンド `geonel` か、Rhino 8 のスクリプトから試せます。
**エンジンは 2 つあります**（2026-12-23 から）。

- **速いエンジン**（既定で先に試す）: 倍精度と許容差で解く。1 演算はミリ秒。結果の厳密な保証は無い。
  代わりに、閉じた立体か・体積の辻褄（対になる演算も解いて足し算が合うか）・書いた STEP を読み直して同じか、を毎回確かめ、通ったものだけを返す。
- **厳密なエンジン**: 全部の判定を証明する。遅い。速いエンジンが答えなかったときだけ使う（`--engine exact` で最初から使える）。

**断るときは理由を言い、何も書きません。**

## 1. ビルド

### 1.1 速いエンジンだけ（Windows・macOS・Linux・WebAssembly）

道具を 1 回入れたら、あとは 1 コマンドで「ビルド → 試験」が終わります。リポジトリの一番上で:

| 環境 | 最初に 1 回 | ビルドと試験 |
|---|---|---|
| Windows | `scoop install cmake ninja mingw-mstorsjo-llvm-ucrt` | `cmake --workflow --preset win` |
| macOS | `xcode-select --install` と `brew install cmake ninja` | `cmake --workflow --preset mac` |
| Linux（Ubuntu 24.04 など） | `sudo apt install g++ cmake ninja-build` | `cmake --workflow --preset linux`（clang++ なら、`sudo apt install clang` のあと最初の 1 回だけ頭に `CXX=clang++` を付ける。重い演算が g++ より速い） |
| WebAssembly（上のどれかの上で） | 上に加えて git・Python・Node と、`python tools/setup_emsdk.py`（Emscripten 7.0.5 を `~/.gk-tools/` に入れる。管理者権限は要らない） | `cmake --workflow --preset wasm` |

- CMake は 3.25 以上。できるものは `build/<環境>/` に入る。Windows・macOS・Linux は `geonel`（速いエンジンだけの版。使い方は 2 節と同じで、`--engine exact` と `classify` は使えない）。wasm は `geonel.mjs` と `geonel.wasm`（10.0 MB、brotli で 2.7 MB）、それに複数のスレッドで動く版の `geonel_mt.mjs` と `geonel_mt.wasm`（10.1 MB、brotli で 2.8 MB）。大きさは 2026-12-31 の実測で、CAD のコマンドを含む。
- macOS で最初の設定が `tapi error: malformed file` で止まるときは、Xcode と Command Line Tools の版が食い違っている。`export SDKROOT=$(xcrun --sdk macosx --show-sdk-path)` を先に打ち、`build/mac` を消してやり直す。
- 確かめた環境と、まだの環境は `docs/LIMITS.md` の「速いエンジンの環境」。
- 厳密なエンジンとの突き合わせ（`tests_exact`）は既定では外してある。足すには `cmake --preset <環境> -DGEONEL_EXACT_TEST=ON` を先に打つ。
- 実部品で 2 つの環境の答えを比べるには、両方で `cmake --build --preset <環境> --target corpus` のあと `python tools/fb/fb_port_compare.py both build/win build/wasm`。別の機械どうしなら `run` で記録を作り、`diff` で比べる。

**JavaScript から使う**: `bindings/js/geonel_api.mjs`。STEP の文字列を渡すと、STEP の文字列が返る。

```js
import { loadGeonel } from "./bindings/js/geonel_api.mjs";
const ek = await loadGeonel(new URL("./build/wasm/geonel.mjs", import.meta.url));
const r = await ek.boolean(textA, textB, "difference");        // "union" / "intersection" も
const m = await ek.many("union", [textA, textB, textC]);       // まとめて
const s = await ek.split([textA], [cutter], { keep: "all" });  // 切断
if (r.ok && !r.empty) save(r.step); else console.log(r.kind, r.why);   // 断りは例外ではなく答えとして返る
const f = await ek.fillet(textA, { radius: 1, all: true });    // 辺の丸め。ek.chamfer(a, { distance: 1, edges: [0] }) は面取り
const e = await ek.edges(textA);                               // 辺の一覧と番号
```

**CAD のコマンドを呼ぶ（`g.cad`、版 0.2.0 から）**: ブラウザの CAD のコマンド 318 個を、Rhino の名前で呼べる（画面に模様を出すだけの Zebra と EMap は無い）。形は module の中に残り、`close()` か `shape.delete()`（`using` も可）で放す。長さは mm、角度は度。解けないときは `ok: false` と理由を返し、壊れた形は返さない。引数の誤りは `TypeError`。

```js
const g = await load();
const c = await g.cad.circle({ radius: 5 });
const r = await g.cad.extrudeCrv({ curves: c.shapes, height: 10 });
if (r.ok) writeFileSync("out.step", r.shapes[0].toStep());
```

コマンドラインは `geonel cad ExtrudeCrv c.step --height 10 -o out.step`（`geonel cad list` で一覧、`geonel cad <名前> --help` で引数）。引数の表は、パッケージの `COMMANDS.md`。

**npm のパッケージ `geonel`**（`npm install geonel`。npmjs.com に公開済み）: 上の窓口に型定義を付けたもの。`bindings/js/` が中身で、次で `build/npm` にできる。使い方は `bindings/js/README.md`。

```sh
make npm-pack               # build/npm/geonel-<版>.tgz
make npm-test               # 上に加えて、WASM の試験と、入れて動くかの確かめ
make npm-version V=0.2.0    # 版の番号を変える（bindings/js/package.json。コミットする）
make npm-publish            # ビルド・試験・公開。ワンタイムコードを聞かれるので、ターミナルで実行する
```

**Python のパッケージ `geonel`**（`bindings/python/`。`uv add geonel`。PyPI に公開済み）: CAD のコマンド 318 個を `gn.cad.extrude_crv(...)` の形（snake_case）で、今の 6 つを `gn.boolean` などで呼ぶ。`geonel` コマンドも一緒に入る。使い方は `bindings/python/README.md`。

```sh
make pypi-pack              # build/pypi/dist/ に、今の環境の wheel
make pypi-test              # 上に加えて、まっさらな環境（Python 3.9）に入れて試験し、uvx で geonel を動かす
make pypi-version V=0.2.0   # 版の番号を変える（bindings/python/pyproject.toml。コミットする）
make pypi-publish           # GitHub で 5 環境の wheel を作り、承認のあと PyPI に公開する
```

ファイルを渡す例は `node bindings/js/example.mjs a.step b.step difference out.step`。時間の上限は無いので、要るなら worker で動かして止める。

**複数のスレッドで動かす（wasm）**: 呼び方は同じ。使える環境では並列版を自動で選び、使えなければ 1 スレッド版で動く。答えはどちらも同じ（STEP の文字まで）。

- 置き方: `geonel_mt.mjs` と `geonel_mt.wasm` を `geonel.mjs` の隣に置く。別の場所や別の名前なら `loadGeonel(url, { threadsUrl })` で教える（まとめて 1 つにする道具で名前が変わるときも）。無ければ 1 スレッド版になる。
- **ブラウザでは 2 つの条件が要る。**
  1. サーバーが、ページと、ページの読むファイル（worker と `geonel_mt.mjs` も）に、次の 2 つのヘッダーを付ける。ほかのサイトから読む画像やスクリプトは、相手が許していないと表示されなくなるので、付ける前に確かめる。

     ```
     Cross-Origin-Opener-Policy: same-origin
     Cross-Origin-Embedder-Policy: require-corp
     ```
  2. **worker の中で呼ぶ。** ページ本体のスレッドは待つことを許されないので、そこで呼ぶと 1 スレッド版になる（計算の間は画面も止まる）。
- Node では何も要らない。
- 選ぶ: `loadGeonel(url, { threads: 1 })` で 1 スレッド版、`{ threads: 4 }` で 4 本（64 まで）。書かなければコアの数で、8 まで。
- 確かめる: `ek.threads` が本数、`ek.why` が 1 本になった理由、`ek.memory` が使っているメモリ（バイト）。並列版が始まらないとき（ファイルが無い、worker を作れない、`loadSeconds`（既定 30 秒）を過ぎた）は、1 スレッド版に替わる。
- 使い終わったら `ek.close()`。スレッドを終わらせ、メモリを放す。ブラウザでは、呼ばないと worker がページを閉じるまで残る。閉じたあとに呼ぶと、新しく始まる。
- ブラウザで確かめる: `node bindings/js/browser/serve.mjs build/wasm` のあと `http://localhost:8781`（ヘッダーあり）・`8782`（なし）・`8783`（`geonel_mt.mjs` にだけ無い）を開く。「threads: 8」「threads: 1」「threads: 1」と出る。

**ブラウザの小さな CAD**: `cmake --preset wasm` のあと `cmake --build --preset wasm --target app` で `build/wasm/geonel-app.html` ができる。ダブルクリックで開く。できること・操作・制約は `app/README.md`。

**失敗を記録しながら CAD を使う**: 次の 1 つの命令で、CAD がブラウザで開く（まだ作っていなければ先に作る。ソースを新しくした後は `--build` を付ける）。終わるには Ctrl+C。

```
node tools/cad.mjs
```

- 解けなかった・落ちた・2 秒より長くかかった・途中で止めた操作は、自動で記録する。打っている途中の一瞬の「できない」は記録しない。
- できたのに形がおかしいときは、左の「おかしい」を押す。直前の操作か、履歴の段を選び、ひと言を書ける（書かなくてもよい）。いまの画面も一緒に残る。
- 記録は、この PC の中だけに置く。場所は起動したときに出る（Windows は `%LOCALAPPDATA%\geonel\reports`、macOS は `~/Library/Application Support/geonel/reports`）。作った形・画面の画像・ひと言が入るので、社外の人に渡すときは中を確かめる。要らなくなったら、ファイルを消してよい。
- 置き場か、その上のどこかのフォルダに `.git` があると（例: ホームに `~/.git` がある PC）、起動せずに止まる。`--to <git の外のフォルダ>` か、環境変数 `GEONEL_REPORTS` で別の場所を指す。
- ダブルクリックで開いたときは、記録はページの中にあり、閉じると消える。「おかしい」の欄の「ファイルに保存」で残し、`node tools/app/reports.mjs add <ファイル>` で上の場所に入れる。
- 記録をもう一度試す・試験にする方法は `tests/reports/README.md`。

**スイープ（C++ から）**: `include/geonel/sweep.hpp`。断面をレール 1 本、または 2 本に沿って動かす。閉じた断面は立体、開いた断面は面（`split` にそのまま渡せる）になる。

```cpp
#include "geonel/sweep.hpp"
using namespace geonel;
Path rail = splinePath({{0,0,0}, {0,0,20}, {15,0,30}, {30,10,30}});             // 制御点。線・円弧・Curve もつなげられる
Solid pipe = sweep1(rail, circlePath(frameZ({0,0,0}, {0,0,1}), 3));          // 解けなければ Error（kind と理由）
Solid sheet = sweep2(railA, railB, section);                                 // 断面は片方のレールからもう片方へ届くこと
```

`SweepOptions` で許容差・ねじり・上向きの固定（`up`）・高さの固定（`keepHeight`）を選べる。`geonel` のコマンドにはまだ無い。

**配るための `geonel`**: `make cli-test` で、今の環境の分を `build/cli/` に固めて確かめる。5 環境の分は `make cli-publish`（GitHub Actions。下書きの Release になる）。手順はスキル `release-package`。

### 1.2 両方のエンジン（Windows。Rhino のスクリプトが使うのはこちら）

llvm-mingw の clang++（scoop の `mingw-mstorsjo-llvm-ucrt`）と make。Git Bash で:

```
export PATH="$HOME/scoop/apps/mingw-mstorsjo-llvm-ucrt/current/bin:$PATH"
make geonel            # → build/geonel.exe（静的リンク。この 1 個だけで動く。コンパイルに約 2 分）
make test-geonel       # geonel のテスト（2026-12-22 の実測で 37〜40 秒。初回は 2 つのコンパイルに 4 分ほど）
```

make が無ければ: `clang++ -std=c++17 -O2 -Iinclude cli/geonel.cpp -o build/geonel.exe -static -Wl,--stack,8388608`

## 2. `geonel` の使い方

```
geonel <a.step> <b.step> <union|intersection|difference> <out.step> [旗]
geonel many <union|intersection|difference> <out.step> <a.step>... [--with <b.step>...] [旗]
geonel split <out.step> <a.step>... --with <cutter.step>... [--keep all|front|back] [旗]
geonel fillet <out.step> <a.step> --radius R [--edge N[:r],...] [--near x,y,z]... [--all] [--convex] [--concave] [--solid-a N] [--no-fit] [旗]
geonel fillet <out.step> <a.step> --radius R --radius-to R2 --edge N [旗]
geonel chamfer <out.step> <a.step> --distance D [--edge N[:d],...] [--near x,y,z]... [--all] [--convex] [--concave] [--solid-a N] [旗]
geonel edges <file.step> [--solid-a N] [--near x,y,z] [--json]
geonel info <file.step> [--json] [--no-read]
```

- `many` … ファイルの中の**全部の立体**をまとめて扱う（46 回目から。速いエンジンだけ）。`union` は全部の和。`difference` は `--with` の前の立体のそれぞれから、後の立体を全部引く。`intersection` は全部に共通の部分で、`--with` があれば「前のそれぞれの、後のどれかの中にある部分」。結果の立体は 1 つとは限らない。
- `split` … `--with` の後の面（閉じていないサーフェス・ポリサーフェス。立体でもよい）で切り分ける。既定は全部の部分を 1 つのファイルに書く。`--keep front` は面の法線の側だけ、`back` は反対側だけ。面の端が立体の内側で終わっていると断る（`open`）。

- `fillet` … 1 つの立体の辺を、球で丸める（速いエンジンだけ）。半径と点はファイルの単位。結果には選んだ立体だけを書く。
  - 辺の選び方: `--edge 3,5:0.2`（番号。`:` の後はその辺だけの半径）、`--near x,y,z`（その点に最も近い角のある辺。繰り返せる）、`--all`（角のある辺を全部）、`--convex` / `--concave`（凸だけ・凹だけ）。重ねて使える。
  - 滑らかにつながる先の辺も一緒に丸める。断るときの `sub` は `radius`（球が入らない・大きすぎる）、`end`（辺の端の処理ができない）、`corner`（角の組み合わせ）、`domain`（面の外へ出る）、`smooth`（角の無い辺）。
  - **狭い面の両側を丸めて、その面が無くなるとき**は、2 つの丸めが尖った線（頼んでいない線）で交わる形を返し、`warnings` に知らせる。JSON の `ridges` に、その場所（ファイルの単位の点）が 1 か所ずつ入る。無ければ `ridges` は出ない。面の幅が片方の丸めの幅より狭いときは断る。
  - **球が、辺のとなりの面より広いとき**（面取りの帯や、板の縁の細い面）は、その面を越えて向こうの面に接する丸めを返し、`warnings` に知らせる。JSON の `beyond` に、`wider`（true）、`swallowed`（無くなった面の数）、`cut_edges`・`cut_faces`（頼んでいないのに削った辺と面の数）が入る。面が無くならなくても、頼んでいない辺を削ったときや、球が面の端を越えて片側の面にしか載らない所があるときは、`beyond` が出て `wider` は false になる（2026-12-29 から）。2026-12-29 から（前は断っていた。ブラウザのアプリは前から）。
  - **凸の辺と凹の辺が、合わせて 4 本以上集まる角**で、凸と凹の両方を丸めるときは、丸める順番で形が変わる。そのうちの 1 つを返し、`warnings` に知らせる。JSON の `choices` に、その角の場所が入る。`choice_orders` には、角ごとに、先の種類（凸か凹）をまとめて丸め、次に残りの種類をまとめて丸めるとその形になる、辺の番号の順が入る（確かめられなかった角は空）。無ければどちらも出ない。凸も凹も 2 本以上ある角では、順は「へこんだ辺が先、出た辺が後」と決まっている。片方が 1 本だけの角では決めておらず、どちらが先かは `choice_orders` で分かる。
  - **半径が大きすぎるなどで断ったときは、入る半径を教える**（最長 2 秒。`--no-fit` で止める）。JSON の `fits` に、辺ごとの `asked`（頼んだ半径）と `radius`（実際に解けた半径）が入る。`together` が true なら、その値を全部同時に使って解けている。false なら、1 本ずつでは解けたが、全部同時には確かめられていない。言える値が無い辺は載らない。教えるだけで、小さい半径の結果は書かない。値は確かめた中の最大で、限界そのものではない。
  - **`--radius-to R2` … 1 本の辺で、半径を R から R2 へ変える**。変わり方は辺の長さに沿った直線。どちらの端が R かは、`geonel edges` の `begin`（始まり）で分かる。扱うのは、閉じていなくて、両端で角のある辺が 3 本ずつ集まる辺。先へ滑らかに続く辺（丸めた角の縁など）があれば、続きもまとめて 1 本と見て、合わせた長さで R から R2 へ変える。断るのは、閉じた辺（円柱の縁や、続いて 1 周する縁）と、端に 4 本以上集まる辺（四角錐の頂点に集まる辺など）。Rhino とは、半径が急に変わるときの形が少し違う（`docs/DECISIONS.md` の 2026-12-24）。
- `edges` … 辺の番号・種類（convex 凸 / concave 凹 / smooth 滑らか / seam 継ぎ目 / mixed 途中で変わる）・2 面の法線の間の角・長さ・中点・両端の点を並べる。`--near` を付けると近い順。**番号は、同じファイルを同じ版で読む間だけ有効。**
- `difference` は a − b。
- 辺や点だけで触れる 2 立体の `union` は、両方をそのまま 1 つのファイルに書き、`warnings` にそのことを書く（48 回目から。終了コード 0）。`--engine exact` は `not_a_solid` で断る。
- 1 つのファイルに立体が複数あるときは `--solid-a N` / `--solid-b N` で選ぶ（0 から。既定は 0）。一覧は `geonel info`。
- **単位**: 2 つのファイルの単位は違っていてよい。b は a の単位に直して解き、画面と JSON の数値は a の単位で出る。片方が単位を書いていなければ読まずに終わる。**結果の STEP は、入力の単位によらず mm で書く**（Rhino 8 が最もよく閉じるため）。厳密なエンジン（`--engine exact`、または速いエンジンが断って回ったとき）は、同じ単位の入力だけを扱い、入力の単位で書く。
- 旗:
  - `--force` … `<out.step>` が既にあるとき、結果で置き換える（無ければ、既にあるファイルは誤りにして何もしない）。
  - `--check` … 書く前に、結果の STEP を核の読み手で読み直して突き合わせる（面の数・体積・点）。別の立体として読めたら書かない。速いエンジンでは、付けなくても毎回確かめる。
  - `--timeout 秒` … 読み込み・演算・書き出しの文の作成・`--check` の合計の上限（既定 300）。超えたら何も書かずに終わる。
  - `--engine auto|fast|exact` … 使うエンジン。`auto`（既定）は速い方、だめなら厳密な方。`fast` は速い方だけ。
  - `--merge none|planes|all` … 結果の、同じ平面の上で隣り合う面を 1 枚にまとめる（`planes`、既定）。`all` は円柱などの曲面も、`none` はまとめない。速いエンジンだけ。
  - `--json` … 人向けの行の代わりに、機械用の JSON を 1 行。
  - `--contacts` … 結果が線や点だけで自分と接する形（壁に内側から接する穴など）も返し、接する場所を言う（2026-12-27 から。2 立体の演算だけ、速いエンジンだけ）。付けなければ、今までどおり断る。付けなくても返る答えは、付けても必ず返す（辺や点だけで触れる 2 立体の `union` には、触れている辺と点が付く）。場所を全部は言えないときは、そのことを `contacts_complete` と注意で言う。**接する場所は STEP には入らない。** 厚みが 0 の所がある立体なので、受け取る側のソフトが嫌うことがある。
  - `--placed` … アセンブリの配置を当てはめて読む（既定は部品ごとの座標のまま。配置のあるファイルは注意を出す）。
  - `--max-mb N` … 入力ファイルの大きさの上限（既定 256 MB）。

例（実際の出力、2026-12-22。`samples/geonel/` は Rhino 8 が書いた 10 mm の箱と、面を突き抜ける半径 3 mm の球）:

```
$ cd samples/geonel
$ geonel rhino8_box_mm.step rhino8_ball_mm.step difference out.step       # 2026-12-23
geonel: solved (difference): 8 faces, volume 916.224196  ->  out.step
  a: 6 faces, volume 1000   b: 2 faces, volume 113.097336   (unit: millimetre)
  check: the file read back is the same solid
  time: read 1.2 ms, operation 0.4 ms, write 2.8 ms, checks 0.7 ms (fast engine)

$ geonel rhino8_box_mm.step rhino8_ball_mm.step union out.step            # 既にあるファイル → 終了コード 4
geonel: the output file is there already (--force replaces it): out.step

$ geonel rhino8_box_mm.step rhino8_ball_m.step union out2.step            # 単位が違う → 1 つ目の単位（mm）で解く
geonel: solved (union): 8 faces, volume 1029.32153  ->  out2.step
  Nothing was written.

$ geonel part.step part.step union out.step --solid-a 0 --solid-b 9       # 実部品の 2 立体。核が断る → 終了コード 1
geonel: REFUSED [not_a_solid] the result would not be a solid (parts that touch along an edge only)
  reason: unsupported: trimmed B-rep: two parts of the result touch along an edge (the result is not a solid there)
  a: 6 faces, volume 9.2177235e-06   b: 6 faces, volume 9.2177235e-06   (unit: metre)
  Nothing was written.

$ geonel fillet out3.step rhino8_box_mm.step --radius 1 --all             # 2026-12-23
geonel: solved (fillet): 1 solid(s), 26 faces, volume 975.587014  ->  out3.step
  1 solid(s) and 0, 1 step(s) (unit: millimetre)
  check: the file read back is the same
  time: read 0.3 ms, operation 4.4 ms, write 0.8 ms, checks 1.8 ms (fast engine)

$ geonel chamfer out4.step rhino8_box_mm.step --distance 12 --near 10,10,5   # 1 辺 10 の箱で、幅が面より広い。形は返し、注意を付ける
geonel: solved (chamfer): 1 solid(s), 5 faces, volume 320  ->  out4.step
  1 solid(s) and 0, 1 step(s) (unit: millimetre)
  check: the file read back is the same
  time: read 0.5 ms, operation 6.7 ms, write 0.2 ms, checks 0.2 ms (fast engine)
  note: the chamfer is wider than the face beside the edge, 2 face(s) are gone, 10 edge(s) nobody asked for are cut, 1.414 deep

$ geonel info rhino8_ball_mm.step
rhino8_ball_mm.step: 1 solid(s), unit of length: millimetre
  [0] 2 faces in the file  read: yes  1 faces, volume 113.097336  (0.01 s)
```

### スレッドの数

速いエンジンは、演算（交線・交点・面の切り分け）・体積の計算・読み込み・書き出し・検査に、最大 8 スレッドを使う。環境変数 `GEONEL_THREADS=1` で 1 本に、`GEONEL_THREADS=4` で 4 本までにできる。何本でも答えは同じ。多数の `geonel` を同時に走らせるときは、1 本にすると無駄が少ない。
ヘッダとして使うなら `geonel::par::most(n)`。スレッドを使わずにビルドするには `-DGEONEL_NO_THREADS`。

### 終了コード

| コード | 意味 | ファイル |
|---|---|---|
| 0 | 解けた。結果が空のとき（共通部分が無い など）も 0 で、`status` は `empty` | 空のときは書かない |
| 1 | 核が断った（分類と理由を言う） | 書かない |
| 2 | 入力が読めない（STEP でない・立体が無い・核の読み手が断った・2 つを同じ表現で読めない・大きすぎる・片方だけ単位が書かれていない） | 書かない |
| 3 | 時間切れ | 書かない |
| 4 | 使い方の誤り（引数・ファイルが無い・立体の番号が無い・出力先が既にある／書けない） | 書かない |
| 5 | 核の内部の検査が通らない、`--check` で別の立体として読めた、想定外の誤り | 書かない |

`--force` を付けても、置き換えるのは「解けて空でない結果」があるときだけです。断り・空・時間切れでは、前からあるファイルはそのまま残ります（古い結果と取り違えないよう、`status` か終了コードを見てください）。

### JSON（`--json`）の主な項目

`engine`（`fast` / `exact`。どちらが答えたか）、`fast`（速い方が答えなかったときの `kind` と `why`）、`status`（`solved` / `empty` / `refused` / `unreadable` / `timeout` / `usage` / `error`）、`exit`、`kind`・`sub`（断りの分類）、`label`（分類の英語の 1 行）、`why`（理由の原文）、
`a`・`b`（`faces`・`volume`・`file_faces`・`seconds`。`via` は診断用で、どの読み手で読めたか）、`result`（`faces`・`volume`）、`seconds`（`read`・`boolean`・`write`・`check`・`total`）、`unit`・`unit_metres`（JSON の数値の単位 = 1 つ目の入力の単位）、`file_unit`（書いた STEP の単位。速いエンジンは常に `millimetre`）、`written`、`out`、`check`、`warnings`。

`--contacts` を付けると `contacts`（配列。接する所が無ければ空）が入る。1 件ごとに、`type`（`line` / `point`）、点なら `at`、線なら `curve`（`line` / `circle` / `free`）・`from`・`middle`・`to`・`length`（円なら `centre`・`axis`・`radius` も）、`faces`（接する 2 面。`solid` は書いた STEP の何番目の立体か、`face` はその中の何枚目の面か。どちらも 0 から）、`tolerance`。座標と長さの単位は 1 つ目の入力の単位（`unit`）。辺で触れる所の `faces` は、その辺を持つ面のうち、いちばん向き合う 2 枚。`contacts_complete` が false なら、一覧に無い接し方が残っている（面どうしが重なっている、など）。

```
$ geonel box.step hole.step difference out.step --contacts      # 20 mm の箱から、壁に内側から接する半径 5 mm の穴を引く（2026-12-27）
geonel: solved (difference): 7 faces, volume 6429.20367  ->  out.step
  a: 6 faces, volume 8000   b: 3 faces, volume 2356.19449   (unit: millimetre)
  touches itself in a line from 0,10,3.46410163e-07 to 0,10,19.9999997
  check: the file read back is the same solid

$ geonel box.step hole.step difference out.step --engine fast   # 頼まないと断る → 終了コード 1
geonel: REFUSED [unsupported_config] two faces of the result touch without crossing
  Nothing was written.
```

## 3. 断りの分類の読み方

次の分類は、速いエンジンが答えず、厳密なエンジンも断ったときのものです。核の断りの文（英語）は細かいので、利用者向けに数種類に分けています。表は 1 か所（`include/geonel/exact/entry.hpp` の `classify`）。

| `kind` | 意味 | どうするか |
|---|---|---|
| `input_unreadable` | 入力の立体を核が読めない。`sub`: `freeform`（自由曲面の面）、`tangent`・`tangent_freeform`（面どうしが接する辺 = フィレットなど）、`accuracy`（ファイルの数値が曲面に合わない）、`unsupported`（未対応の形）、`near`、`budget`、`mixed`（片方が、相手と同じ表現の立体として読めない。接する辺を持つ立体に多い）、`no_solid`（立体が無い）、`file`（STEP でない・壊れている・大きすぎる）、`units`（2 つのファイルの単位が違う） | 読める率は `docs/LIMITS.md` の 3。フィレットの多い部品・面の多い部品は読めないことが多い |
| `near_contact` | 2 つの立体がほぼ接する、4 枚以上の面がほぼ 1 点を通る など。厳密には別の点なので決められない | 道具を少しずらす・食い込ませると解けることが多い |
| `unsupported_config` | まだ解けない配置。`sub`: `flush`（面一の曲面・面一と接する辺）、`tangent`（接する配置）、`patch_border`（相手が曲面の継ぎ目・極の上を通る）、`other` | `docs/LIMITS.md` の 2 |
| `not_a_solid` | 結果が立体にならない（2 つの部分が辺だけで接する）。正しい断り | 形を変える |
| `budget` | 交点の探索が予算切れ（斜めの道具・面の多い部品に多い） | — |
| `timeout` | 時間の上限 | `--timeout` を延ばす |
| `output_refused` | 結果は出たが STEP に書けない | — |
| `internal` | 核の内部の検査が通らない（結果は出さない） | 報告してください |
| `other` | 表に無い理由（隠さずに数える） | 報告してください |

記録（`samples/realcorpus_v1_records/` の `tb_pairs.jsonl`・`tb_tools.jsonl`・`kernel.jsonl`）の解けなかった 2,124 件を全部この表に通した件数は、`python tools/corpus/geonel_refusal_census.py`（`docs/DECISIONS.md` の 2026-12-22 に表）。

## 4. Rhino 8 から使う

スクリプト `tools/rhino/geonel_rhino.py`（Rhino 8 の Python 3）。

1. `build/geonel.exe` を作る（1 節）。スクリプトは、環境変数 `GEONEL_EXE` → スクリプトの隣の `geonel.exe` → `<リポジトリ>/build/geonel.exe` の順に探す。リポジトリの中に置いたまま使うなら何も設定しなくてよい。
2. Rhino 8 でコマンド `RunPythonScript` を実行し、`tools/rhino/geonel_rhino.py` を選ぶ（または `ScriptEditor` で開いて実行）。
3. A（元の立体。いくつでも）を選んで Enter、B（相手。いくつでも）を選んで Enter、`Union` / `Intersection` / `Difference`（A − B）/ `Split`（B で切り分け）を選ぶ。A が 2 つ以上なら、B を選ばずに Enter で A どうしの和。
   B には閉じていないサーフェスも選べる。そのときは切断だけで、`Split`（全部の部分）/ `Front`（面の法線の側だけ）/ `Back`（反対側だけ）を選ぶ。
4. 解けたら、結果がレイヤ `geonel::exact::result` に新しいオブジェクトとして入り、Rhino 自身の同じ演算と体積を比べた行が出る。
   「一致」= 相対差 1e-5 以下。「ほぼ一致」= それより大きいが、モデルの絶対許容差 × Rhino の結果の表面積の範囲内（Rhino の演算は許容差つきなので、曲面どうしの結果はここに入ることがある）。それ以外は「食い違い」。「一致」でなければ Rhino の結果も `geonel::exact::rhino` に入る。
   断ったら、分類（上の表の日本語）と理由の原文が出て、Rhino 自身の結果を `geonel::exact::rhino` に置くかを聞かれる。
5. 元のオブジェクトは変えない・消さない。足したものは 1 回の元に戻す（Undo）で消える。

- **単位**: モデルの単位のまま STEP に書き、結果は mm の STEP で受け取って、スクリプトがモデルの単位に直す（mm・m・cm・inch のモデルで確かめた）。単位なし・カスタム単位のモデルは扱わない。
  ただし **m のモデルに数 mm の立体**のように、単位に対して立体がとても小さいと、Rhino 自身の演算の体積が大きくずれて「食い違い」と出ることがある
  （実測: m のモデルの 10 mm の箱と半径 3 mm の球で、核の体積は式と一致、Rhino 自身の結果は式から 3.3e-4〜3.4e-3 ずれた。同じ形の mm のモデルでは 6.8e-6 以内）。
- **空洞**: 結果に空洞があるとき（箱 − 中の球 など）、Rhino は空洞つきの立体を 1 つのオブジェクトにできないので、外側と空洞の殻が別のオブジェクトで入る（空洞の方は名前に `(void)`）。体積は空洞を引いて比べる。
- **Rhino が何も返さないとき**: 面が交わらない 2 立体（離れている・一方が他方の中）では Rhino の演算は何も返さない。そのときは、点の内外から決めた期待値（和 = 両方、差 = A のまま など）と比べ、その旨を表示する。
- **一時ファイル**: 利用者の一時フォルダの下の `geonel_…` フォルダ（このスクリプトが作る）だけに置き、終わったら消す。残すには環境変数 `GEONEL_KEEP=1`。
- **時間の上限**: 既定 120 秒。環境変数 `GEONEL_TIMEOUT`（秒）で変える。環境変数は Rhino を起動する前に設定する。
- 対話なしで呼ぶには `geonel_boolean(brep_a, brep_b, op, unit, tol)`と、いくつもの立体・切断の `geonel_many([A...], [B...], op, unit, tol)`（同じファイル。`tools/rhino/geonel_rhino_test.py` が例）。

## 5. いまの限界

`docs/LIMITS.md` が正。試す前に知っておくとよいこと（公開の STEP 538 個での実測、2026-12-22〜23）:

- **読み込み**: 速いエンジンは、立体を含む 535 ファイルの 1,700 立体を全部読んだ。辺が曲面から大きく離れて書かれたファイル（大きさの 1e-3 程度）では、体積が Rhino と 1e-3〜1e-2 違うことがある（5 立体）。
- **演算**: 実部品に穴・切り欠き・球・写しを当てる 2,754 演算と、面一・同軸の 345 演算を全部、速いエンジンが解いた。自由曲面の面を持つ立体では 2,832 演算のうち 2,808。演算の中央値はそれぞれ 1.2・0.5・6.5 ミリ秒。コマンド全体では、簡単な形で約 5 ミリ秒、自由曲面の立体で中央値 58 ミリ秒。
- **厳密ではない**: 速いエンジンの体積は、厳密な答えと相対 1.4e-5 以内（比べられた演算）。許容差より細かい形は無いものとして扱われる。
- 厳密なエンジンに回ると遅い（数秒から数十秒）。
- **m のファイルの小さい立体**: 数値はファイルのまま使う。立体の大きさに合わせた許容差で読むが、Rhino 側の精度が落ちる（4 節）ので、できれば mm のモデルで試す。
- `geonel` の入口そのものの限界: 片方のファイルだけ単位が書かれていないと扱わない。STEP だけ（3dm・IGES は読めない。Rhino からはスクリプトが STEP に書き出す）。結果の色・名前・レイヤなどの属性は運ばない。
  両方のエンジンを入れた `geonel` は、Windows 以外では作っていない。速いエンジンだけの版は 1.1 節。
