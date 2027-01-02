# studio — コードが本体の CAD の画面

`npx geonel studio model.ts`（フォルダでもよい）で開く。設計は [docs/code-cad/DESIGN.md](../docs/code-cad/DESIGN.md)、できないことは [docs/LIMITS.md](../docs/LIMITS.md)。

モデルの本体はテキストで、画面はそれ以外の状態を持たない（版と別の案は、モデルの横の `<モデル>.versions.json`。無くてもモデルは開ける）。画面の操作は、テキストの小さな書き換え（`bindings/js/geonel_code.mjs` の `Edit`）になり、形は毎回テキストから作る。

| ファイル | 中身 |
|---|---|
| `page.html` `main.js` | 画面。描画・絵・見た目は `app/` の `view.js` `icons.js` `page.html` を使う |
| `worker.js` | geonel を別スレッドで動かす |
| `first.ts` | 見本 |
| `build.mjs` | 1 枚のページにまとめる。npm のパッケージには `bindings/js/build.mjs` が入れる |
| `test.mjs` `try.mjs` | 画面なしの試験、画面を押して動かす試験 |
| `../bindings/js/studio.mjs` | 手元のファイルを読み書きするサーバー |

ページだけでも動く（`build.mjs` の `index.html` と `studio.html`）。そのときは、モデルをブラウザの中に残す。

```
make npm-test      # パッケージを作って入れ、サーバーまで試す
make studio-test   # 画面を押して動かす（Playwright が要る）
```
