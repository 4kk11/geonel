<div align="center">

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/media/geonel-icon-dark.svg"><img src="docs/media/geonel-icon-light.svg" alt="" width="72"></picture>

# geonel

[![npm](https://img.shields.io/npm/v/geonel)](https://www.npmjs.com/package/geonel) [![PyPI](https://img.shields.io/pypi/v/geonel)](https://pypi.org/project/geonel/) [![License](https://img.shields.io/badge/license-Apache--2.0-blue)](LICENSE)

**B-rep の立体を、足し引きし、切り、辺を丸める。**<br>
ヘッダだけで使える、外部依存なしの C++17 ジオメトリカーネル。<br>
平面や円柱などの解析曲面と NURBS を扱い、STEP を読み書きします。

### [ブラウザで CAD を触ってみる](https://4kk11.github.io/geonel/)

入れる物はありません。開いたファイルは、外へ送られません。

[触ってみる](#始める) ・ [できること](#できること) ・ [限界](#いまの限界) ・ [文書](#もっと詳しく) ・ [English](README.md)

</div>

<a href="https://4kk11.github.io/geonel/"><picture><source type="image/avif" srcset="docs/media/carve-loop.avif"><img src="docs/media/carve-loop.jpg" alt="箱と球から塊を作り、何も無くなるまで削る" width="100%"></picture></a>

<sub>箱と球から塊を作り、何も無くなるまで削ります。CAD アプリで作った映像です。操作の欄を隠し、計算の待ち時間を省いているので、実際の速さではありません。</sub>

目標は、Rhino のブール演算と同等であること。解けない入力には、壊れた形ではなく、解けない理由を返します。

## 実測

![19 個の立体から部品が組み上がり、穴が開き、186 本の辺が同時に丸まり、通り抜ける歯車がくり抜く](docs/media/fillet-boolean.gif)

<sub>足し引きは 1 コマ（40 ミリ秒）ごと、丸めは 0.28 秒ごとに解き直しています。1 回の中央値は、歯車のくり抜きが 19 ミリ秒、丸めが 128 ミリ秒です（三角形作りと描画は除く）。終わりの巻き戻しは、解いた形を逆にたどっています。時間は Apple M1 Max（10 コア、32 GB、macOS 27.3）、8 スレッドで測定。</sub>

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/media/numbers-ja-dark.svg"><img src="docs/media/numbers-ja-light.svg" alt="正しく解けた丸めは geonel 7,606、OCCT 6,881、Rhino 8 6,717。ブール演算の速さは Rhino 8 に対して、開発で使っていない部品で 2.6 倍、使った部品で 7.5 倍。使っていない部品の 390 演算で正しい 325、未判定 45、答えなし 20、誤り 0" width="100%"></picture>

<sub>速さは、ブール演算と切断だけの比べで、両方が正しく解けた演算の値です。開発で使っていない部品では、276 演算のうち 55 で Rhino より遅くなりました。部品のほとんどは公開の機械部品で、建築のモデルでは測っていません。誤り 0 は、誤りが無いことの証明ではありません。測り方は <a href="docs/COMPARE.md">COMPARE</a> と <a href="docs/REALCORPUS.md">REALCORPUS</a>。</sub>

線・面・立体を作る、変えるほかの操作には、Rhino との速さの比べがありません。公開の部品で 7,452 回試し、正しい 6,429、断り 1,008、間違いの疑い 9、時間切れ 6 でした（2026-12-25）。

![違う部品が、元の形、丸め、くり抜き、完成の順に進む](docs/media/many-parts.gif)

<sub>形か寸法の違う 8 個の部品を丸めて、くり抜きます。ms は、1 回を解く時間だけです（同じ機械で測定）。部品は解けるものを選んでいます。候補 18 個のうち 10 個は、丸めを断りました。</sub>

## できること

<table>
<tr>
<td width="33%"><img src="docs/media/made-start.png" alt=""><br><b>足す・引く・切る</b><br><sub>和・差・積、開いた面での切断</sub></td>
<td width="33%"><img src="docs/media/made-case.png" alt=""><br><b>部品に仕上げる</b><br><sub>丸め、肉抜き、ボスとリブ、穴</sub></td>
<td width="33%"><img src="docs/media/made-vase.png" alt=""><br><b>曲面を張る</b><br><sub>ロフト、回転、パッチ、線の網</sub></td>
</tr>
<tr>
<td><img src="docs/media/made-rail.png" alt=""><br><b>線に沿わせる</b><br><sub>スイープ、パイプ、線の上に並べる</sub></td>
<td><img src="docs/media/made-part.png" alt=""><br><b>線から起こす</b><br><sub>囲む所を選ぶ、ずらす、押し出す</sub></td>
<td><img src="docs/media/made-shade.png" alt=""><br><b>平らに広げる</b><br><sub>展開図、合わせる番号</sub></td>
</tr>
</table>

6 枚とも、付属の CAD で作った形です。CAD では、Rhino の 322 コマンドのうち 320 が動きます（3 つは一部の機能だけ）。STEP を開いて保存でき、STL と OBJ にも書き出せます。

| コマンドで | 使い方 | 実部品で解けた数 |
|---|---|---|
| 2 つの立体 | `geonel a.step b.step union out.step` | 部品と道具: 2,754 / 2,754（Rhino 8 は 2,746）<br>部品どうし: 4,262 / 4,431 |
| 3 つ以上 | `geonel many union out.step a.step b.step c.step` | 1,245 / 1,257 |
| 開いた面で切る | `geonel split out.step a.step --with cutter.step` | 8,478 / 8,500 |
| 辺を丸める | `geonel fillet out.step a.step --radius 1 --all` | 7,606 / 11,099 |
| 途中で変わる半径 | `geonel fillet out.step a.step --radius 1 --radius-to 3 --edge 0` | 2,800 / 9,107 |
| 面取り | `geonel chamfer out.step a.step --distance 1 --all` | 963 / 1,217 |

<sub>「部品と道具」は、実部品に箱・円柱・球か、ずらした自分の写しを食い込ませた演算です。一定の半径の丸めは、開発で使っていない部品での数です。途中で変わる半径と面取りは、開発で使った部品での数です。面取りの幅が隣の面より広いときは、注意を付けて形を返します。</sub>

## 始める

**まず触るなら** → [ブラウザの CAD](https://4kk11.github.io/geonel/)。入れる物はなく、開いたファイルは外へ送りません。

| 使い方 | 入れ方 | 説明 |
|---|---|---|
| Python（3.9 以上） | `uv add geonel` か `pip install geonel` | [README](bindings/python/README.md) |
| JavaScript / TypeScript | `npm install geonel` | [README](bindings/js/README.md) |
| コマンドライン | `uvx geonel`（入れずに実行）、または[Releases](https://github.com/4kk11/geonel/releases) | [README](cli/README.md) |
| C++ | `include/` のヘッダを取り込むだけ | [USAGE](docs/USAGE.md) |

CAD のコマンド 318 個（名前は Rhino と同じ）を、Python・JavaScript・コマンドラインから呼べます。箱を作って STEP に書く例です。

```python
# Python
import geonel as gn

gn.cad.box(width=20, depth=20, height=10).shape.save("box.step")
```

```js
// JavaScript
import { writeFile } from "node:fs/promises";
import { load } from "geonel";

const g = await load();
const box = (await g.cad.box({ width: 20, depth: 20, height: 10 })).shapes[0];
await writeFile("box.step", box.toStep());
g.close();
```

```sh
# コマンドライン
uvx geonel cad Box --width 20 --depth 20 --height 10 -o box.step
```

Rhino 8 のスクリプトから使う方法は [USAGE](docs/USAGE.md) にあります。

## ソースから使う

**手元で CAD を動かす。** このリポジトリの版を組み立てて開きます。画面は英語か日本語です。初めはブラウザの言語に合わせ、右下の丸の「表示」→「言語」で切り替えられます。

```sh
python3 tools/setup_emsdk.py    # 最初の 1 回だけ（約 0.5 GB）
node tools/cad.mjs              # http://127.0.0.1:8790/ で開く
```

記録の置き場が git の中だと言われて止まったら、`--to <git の外のフォルダ>` を付けます。

**速いエンジンをビルドして試す。** `mac` のほかに `win`・`linux`・`wasm`。

```sh
cmake --workflow --preset mac
```

## 仕組み

<picture><source media="(prefers-color-scheme: dark)" srcset="docs/media/flow-ja-dark.svg"><img src="docs/media/flow-ja-light.svg" alt="STEP を速いエンジンが解き、検査に通った結果だけを STEP で返す。2 立体の演算で答えが出なければ厳密なエンジンが解く。検査に通らなければ理由を返す" width="100%"></picture>

扱える面は、平面・円柱・球・円錐・トーラス・自由曲面（NURBS）。設計は [DESIGN](docs/DESIGN.md)。

## いまの限界

> [!IMPORTANT]
> 速いエンジンに、厳密な保証はありません。`geonel` コマンドは結果を毎回検査してから返しますが、誤りが 1 つも無いとは言えません。
> 丸めは、測った課題の約 3 割をまだ正しく解けません。途中で半径が変わる丸めは、約 7 割です。

| | 確かめた | まだ |
|---|---|---|
| 速いエンジン | Windows、macOS（Apple シリコン）、Linux、WebAssembly | Intel の Mac での全試験（Python のパッケージとコマンドの試験は通る）。MSVC ではビルドできない |
| ブラウザの CAD（Chrome 95・Firefox 100・Safari 16.4 以降が必要） | macOS の Chrome | Safari は途中まで。Firefox、iPad、スマホ |
| 厳密なエンジン | Windows | 2026-12-05 より後は、ほかの環境で回していない |

断る形と遅い形の一覧は [LIMITS](docs/LIMITS.md)。

## もっと詳しく

| 知りたいこと | 文書 |
|---|---|
| いま何ができて、次に何をするか | [STATUS](docs/STATUS.md) |
| コマンドの旗、終了コード、JSON | [USAGE](docs/USAGE.md) |
| CAD の操作と、2 つの言語の仕組み | [app](app/README.md) |
| どのファイルに何があるか | [FILES](docs/FILES.md) |
| ビルドの全部と、検証の回し方 | [WORKFLOW](docs/WORKFLOW.md) |
| なぜそう決めたか | [DECISIONS](docs/DECISIONS.md) |

## ライセンス

[Apache-2.0](LICENSE)
