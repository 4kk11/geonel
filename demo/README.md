# demo — ブラウザで触るデモ

速いエンジン（`include/ek/fast/`）を WebAssembly にして、1 枚の HTML にまとめたものです。計算は全部ブラウザの中で行い、通信はしません。

```
python tools/setup_emsdk.py                       # 最初の 1 回（Emscripten を ~/.gk-tools/ に）
cmake --preset wasm
cmake --build --preset wasm --target demo         # → build/wasm/geonel-demo.html（約 2 MB。ダブルクリックで開く）
```

## できること

- A と B を選び（基本形 8 種、スイープ、自由曲面のサンプル 3 種、手元の STEP）、差・和・積。B はドラッグかスライダーで動かし、そのつど解き直す
- スイープ（レール 1 本・2 本）。画面の丸い点をドラッグするとレールが変わり、そのつど作り直して演算まで解く。断面・太さ・ねじり・角・輪も選べる
- 結果の辺を選んで角丸め。半径もスライダーで変えられる
- 「結果を A にする」で演算を重ねる。「STEP で保存」（書いた文を読み直して、同じ立体のときだけ保存する）
- 面の色は、灰が A、緑が B、橙が丸めから来たもの

解けないときは、エンジンの断りの理由をそのまま画面に出します。20 秒で答えが出なければ計算を止めます。

## 中身

| ファイル | 役目 |
|---|---|
| `ek_demo.cpp` | wasm の窓口。立体を中に持ったまま、演算・丸め・三角形を返す（プログラムから使う窓口は `tools/wasm/`） |
| `worker.js` | 計算を別スレッドで動かす。前と同じところは計算し直さない |
| `main.js` `page.html` | 画面と描画（WebGL 2。ライブラリは使わない） |
| `build.mjs` | 全部を 1 枚の HTML にする |
| `test.mjs` | 窓口の試験（ctest の `wasm_demo`） |

三角形を作るのは `include/ek/fast/fb_mesh.hpp`、その試験は `tests/tests_fast_mesh.cpp`（隙間が無いこと、囲む体積が `fastVolume` と合うこと）。

## 制約

- STEP は、ファイルの中の最初に読めた立体だけを使う。位置は原点に寄せる
- 結果の検算は、演算の体積の範囲と対の演算との足し算まで。STEP の読み直しは保存のときだけ
- 確かめたのは macOS の Chrome（2026-12-24）。Safari・Firefox・スマホの実機は未確認
