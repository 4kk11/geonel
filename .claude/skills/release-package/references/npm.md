# npm の `geonel`

## ファイル

| 場所 | 中身 |
|---|---|
| `bindings/js/package.json` | 版の番号はここだけ |
| `bindings/js/index.mjs`・`index.d.ts`・`README.md` | パッケージの入口・型・説明（README は npmjs.com に出る） |
| `bindings/js/build.mjs` | `build/wasm` と `bindings/js/` から `build/npm` を組み、`THIRD_PARTY_NOTICES` を emsdk のフォルダから集める（並列版に mimalloc が入るので、その表示も） |
| `bindings/js/smoke.mjs` | 入れた状態で差・丸め・面取りを 1 スレッドと並列で動かす |
| `bindings/js/geonel_api.mjs`・`geonel_wasm.cpp`・`test.mjs` | JavaScript の窓口と C++ 側、その試験。機能を足すのはここ。`index.d.ts` と `bindings/js/README.md` も合わせる |

## 準備

`python3 tools/setup_emsdk.py`（1 回だけ。Emscripten の固定の版を `~/.gk-tools/` に入れる。約 0.5 GB の取得なので、入っていなければ利用者に断ってから）。CMake・Ninja・Node も要る。パッケージは Node 22 以上。

## コマンド

```sh
make npm-pack               # build/npm/geonel-<版>.tgz
make npm-test               # 上に加えて、WASM の試験（ctest -R 'wasm_module|wasm_threads'）と、入れて動くかの確かめ
make npm-version V=x.y.z    # bindings/js/package.json の番号を変える。コミットは別
make npm-publish            # npm-test のあと npm publish。実公開。下の注意を読む
```

`make` の目標が確かめてあるのは macOS だけ（`rm -rf`・`cp` などを使う）。`npm version` は `package.json` の 1 行書きの配列などを複数行に整え直すので、番号以外の差分が出ても驚かない。

`bindings/js/package.json` の番号は、まだ出していない版に先に上がっていることがある。上げる前にレジストリの版と比べる。

## 公開の前の点検

```sh
tar -tzf build/npm/geonel-*.tgz                          # 0.1.0 は 11 個: LICENSE, THIRD_PARTY_NOTICES, package.json, README.md, dist/ の 7 個
grep -rlF "$HOME" build/npm; grep -rl '/Users/' build/npm   # どちらも何も出ないこと（dist の .mjs の /home/web_user は Emscripten の仮のパスで、手元のものではない）
```

`npm pack --dry-run` は `.tgz` を作らない。一覧を見るだけのつもりで使うと、その後の「入れて試す」で古いファイルや無いファイルを相手にすることになる。

`package.json` の `homepage` と `repository` はリポジトリを指す。非公開のあいだは、ほかの人には開けない。

## 窓口を変えたときの追加の確かめ

`make npm-test` のあとで行う。

`g.cad` のコマンドを足した・変えたときは、次の 2 つも回す（定義は `bindings/cad/commands*.hpp`、型定義と `COMMANDS.md` は `bindings/js/build.mjs` が module から作る）:

```sh
cmake --build --preset wasm --target geonel_cad_test && (cd build/wasm && ctest -R wasm_cad)   # ブラウザの CAD と同じ演算になるか
cmake --build --preset mac --target geonel && node bindings/js/compare_cad.mjs build/npm build/mac/geonel   # npm と CLI の答え
```

**照合**（`SKILL.md` の「照合」）:

```sh
cmake --preset mac && cmake --build --preset mac --target geonel
node .claude/skills/release-package/scripts/npm_compare.mjs build/npm samples build/mac/geonel
```

`compared` が 0 でないことと、`differ: 0` を見る。比べるのは名前順で先頭の 60 ファイル（2 MB まで）。

**型とブラウザ**は、作業フォルダに入れた状態で見る。`typescript` と `vite` の取得は外からの導入なので、手元に無ければ利用者に断る。

```sh
repo=$PWD; try=$(mktemp -d ~/Desktop/playground/geonel-try-XXXXXX); cd $try
echo '{"type":"module","private":true}' > package.json
npm install $repo/build/npm/geonel-*.tgz typescript vite
cp $repo/.claude/skills/release-package/scripts/npm_types.ts types.ts
npx tsc --noEmit --strict --target es2022 --module nodenext --moduleResolution nodenext types.ts   # 何も出なければ通過
node $repo/.claude/skills/release-package/scripts/npm_browser.mjs $repo                              # Vite でまとめ、ヘッドレス Chrome で 8 と 1 スレッド
```

終わったら `$try` を消す。安全装置が作業場所の外の `rm -rf` を止めたら、回避せずに残った場所を利用者に伝える。

## 公開

1. `npm whoami` でログインを確かめる。`npm login` は pi の中だと途中で取り消しになったので、利用者に普通のターミナルで実行してもらう。
2. `ask_user` で了承を取る。
3. 公開は 2 段階認証のワンタイムコードを求める（`EOTP`）。こちらから実行すると止まるので、利用者に普通のターミナルで実行してもらう:

```sh
cd <このリポジトリ> && make npm-publish
```

`make npm-publish` を通して実公開した実績はまだ無い（0.1.0 は `build/npm` で `npm publish ./geonel-0.1.0.tgz --access public` を直接実行した）。

## 公開後の確かめ

```sh
npm view geonel versions dist-tags
```

**版が出るまでは未公開。** 0.1.0 のときは、公開の操作が応答 202 で受け付けられたのに、しばらく `0.0.0-stage` という仮の版しか出なかった。約 4 分後に `0.1.0` が `latest` になった。

- 分かっていること: 承認待ち（[staged publishing](https://docs.npmjs.com/staged-publishing)）の公式の説明では、新しいパッケージを段階公開すると仮の版 `0.0.0-stage` が出て、npmjs.com の **Staged Packages** タブで Approve（2 段階認証）するまで本体は見えない。
- 未確認: ふつうの `npm publish` がなぜ段階公開になったのか（公式は `npm stage publish` で始めると書いている）。利用者が Approve を押して出たのか。2 版目以降も同じになるのか。
- 出ないときは、Staged Packages タブを見てもらう。CLI の `npm stage` は npm 11.15.0 以上が要る（手元は 10.9.9 で使えなかった）。出し直しを急がず、少し待ってから聞き直す。

版が出たら、**リポジトリの外で、親に `node_modules` の無いフォルダ**で入れて動かす。親の `node_modules` が使われて、手元の `.tgz` で通ったものがレジストリの確認に見えたことがあった。

```sh
repo=$PWD; try=$(mktemp -d ~/Desktop/playground/geonel-try-XXXXXX); cd $try
echo '{"type":"module","private":true}' > package.json
npm install --prefer-online --ignore-scripts geonel@x.y.z
node $repo/.claude/skills/release-package/scripts/npm_compare.mjs node_modules/geonel $repo/samples $repo/build/mac/geonel
npm view geonel@x.y.z dist.shasum; shasum $repo/build/npm/geonel-x.y.z.tgz   # 同じ物が出ていること（公開後に作り直していなければ一致する）
```

`geonel` コマンドを作っていなければ、`bindings/js/smoke.mjs` の `samples` のパスを絶対パスに直して `$try` に置いて回す。

## コードでつまずいた点

- **バンドラーは実行時に作った URL を追えない。** `import(url)` の形だと Vite が `.wasm` をまとめに入れない。`index.mjs` は `() => import("./geonel.mjs")` と書き下した形で窓口に渡している。この形を崩さない。
- ブラウザの並列版は、`Cross-Origin-Opener-Policy: same-origin` と `Cross-Origin-Embedder-Policy: require-corp` のヘッダーと、worker の中からの呼び出しが要る。欠けると黙って 1 スレッドになるので、`threads` の値まで見る。
- **`node --input-type=module -e '…'` で試すと 1 スレッドになる。** worker が起動時の旗を引き継いで止まるため（`g.why` に `--input-type can only be used with string input` と出る）。パッケージの不具合ではないので、スレッドの確かめはファイルに書いて実行する（`--input-type` の無い `node -e` でも 8 になる）。
- Vite のビルドが `node:module`・`node:worker_threads` を externalized にしたと警告するが、0.1.0 では動いた。

## 0.1.0 で確かめた範囲

Node 22（macOS）、`tsc --strict`、Vite + ヘッドレス Chrome（8 / 1 スレッド）、`samples` の丸め・面取りの照合。ほかの OS、Node 24 以降、ほかのブラウザ、ほかのバンドラーでは試していない。
