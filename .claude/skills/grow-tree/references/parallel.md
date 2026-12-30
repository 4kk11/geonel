# 何人かで同時に進めるとき

担当ごとに、自分の作業フォルダ（git worktree）と枝で作る。`main` に入れるのは**試験官**の 1 人だけで、担当は枝を受付に出して次へ進む（2026-12-24 から。全試験を担当ごとに回して機械が埋まり、先を越されてやり直していたため）。

## 担当の分け方

互いの出来上がりを待たずに進められるよう、前提の筋で分ける。

| 担当（差し込み場所の見出し） | 枝 | 部品（この順） | 窓口の番号 | 道の種類 |
|---|---|---|---|---|
| 線 | `lane/curves` | `wcross` `warc` `wext` `woff` `wblend` `pts` `formula`、線を描く残り、勾配のある押し出し（`ExtrudeCrvTapered`・`Boss` など） | 100 - 119、260 - 279 | 10 - 14、35 - 39 |
| 開いた面 | `lane/sheets` | `sheetio` `cap` `holes` `open` `sew` `local`、`proj` が入ったら `lineprint`、次に `region`、`wfit` `wedit`（線の担当から受け取った） | 120 - 139、220 - 239 | 15 - 19 |
| 曲線を通る面と NURBS | `lane/nurbs` | `knot` `degree` `compat` `skin` `coons` `multi` `remove` `lsq`、`curv` が入ったら `match` | 140 - 159 | 20 - 24 |
| 面の上の線と測る | `lane/onsurf` | `proj` `curveout` `curv` `mom` `gap` `sil`、`knot` が入ったら `iso`、次に `dev` | 160 - 179、200 - 219 | 25 - 29 |
| 変形と編集 | `lane/edit` | `axis` `tonurbs` `mirror` `frame` `chamf` `fits` `offset` `trimoff` `feat`、`knot` が入ったら `extend` `resolve` | 180 - 199 | 30 - 34 |

**2026-12-25 から、頑丈さと速さの検証・改善をクラウドで並列に進める**（枝は `lane/cloud-<名前>`。手元の「クラウド連絡係」が確かめてから受付に出す）。`include/geonel` のヘッダの持ち主:

**2026-12-25 20:40 からの割り振り（「一部」と、「できる」の中の足りない設定を仕上げる。発注者の依頼）**

| 担当 | 中身 | ヘッダ（`fb_` を略） |
|---|---|---|
| NURBS（d3f9c6） | 丸めとつなぎ: FilletEdge・BlendEdge・BlendSrf・VariableBlendSrf・FilletSrfToRail | fillet* blendedge blendcorner ridge connect chamfer between |
| 開いた面（510faa） | 面を張る: 隣の面となめらかに（土台）・Loft・EdgeSrf・NetworkSrf・Sweep・Patch・DevLoft・MatchSrf・MergeSrf | skin sweep sections coons match patches cloth devloft extrude revolve |
| 面の上の線（6ca657） | 変形と点: Rib・Fin・変形・制御点・Smash・Squish | boss deform points rework place flat unroll uvmap meet pull silhouette geodesic onface |
| 変形と編集（961213） | 立体: SolidPtOn・ToBoundary・Untrim 系・ToNURBS | extend affine local trim nurbs |
| cloud-offset・cloud-shell2（窓口 05110c） | ずらす・肉抜きの断りを減らす（2 つのやり方で、答えを突き合わせる） | offset、新しい offset_parts |
| cloud-heal（枝は `lane/cloud-edges`、窓口 bf8baf） | 面を抜く断りを減らす。実部品に似た形を作る道具 `tools/fb/fb_parts.hpp` | feature reface |
| cloud-push（窓口 8b6896） | 面を動かす断りを減らす | push |
| cloud-ballsheet（窓口 8b6896） | 面と面の丸めの断りを減らす（VariableFilletSrf の直しが入ってから。それまでは d3f9c6） | ballsheet |
| 線（ad5221） | 線と画面: Hyperbola・RibbonOffset・線の設定、`app/` の共通部分 | wire* slab refit iso curvature |

NIST のファイルはクラウドへ送らない。前後の成績は、連絡係がこの Mac で測る。

ほかの人は `app/commands.js` の自分のコマンドの所だけを変える。下の表は、それまで（クラウドの持ち場）。残りのヘッダ（boolean ssi face mesh check など）は、クラウドの持ち場のまま。

| 持ち場 | ヘッダ（`fb_` を略） |
|---|---|
| cloud-bool | boolean split trim region wirecut |
| cloud-ssi | `core.hpp` ssi face fit |
| cloud-check | volume check step_out tidy par entry moments |
| cloud-read | step_in step_open mend sew |
| cloud-edges | chamfer blendedge blendcorner connect ridge |
| cloud-mesh | mesh polymesh gap box polygon curvature |
| cloud-wires | wire* slab refit |
| cloud-surfs | 面を作るもの（skin sweep revolve extrude sections coons match multi deform flat unroll devloft nurbs rework taper boss cloth patches points） |
| cloud-chain | ヘッダは変えず、操作をつなげて誤りを探す |
| 手元: 変形と編集 | offset push reface feature extend affine local |
| 手元: 面の上の線と測る | meet pull silhouette iso geodesic onface |
| 手元: 線 | `app/` 全部 |
| 手元: NURBS | fillet fillet_vary fillet_fit |

持ち主でない人は、誤りの直しのほかは変えない。直すときは先に持ち主（クラウドは連絡係）へ知らせる。速くする変更は、許す幅・検査・断る条件をゆるめず、`fb_samples` と NIST の部品で答えが 1 行も変わらないことを示し、この Mac で前後を交互に測る。

- 辺の丸め（`vball`、`include/geonel/fb_fillet*.hpp`）は、2026-12-25 に別の PC から手元に引き取った。持ち主は NURBS の担当。`flat` は Claude Code のクラウド（枝 `lane/cloud-flat`、窓口の番号 240 - 259）で試しているので、ほかの担当は取らない。`reedge`・`deform` と「制御点で形を変える」は NURBS の担当。
- 窓口の番号は `bindings/cad/geonel_app.cpp` の `run()` の `case`、道の種類は同じファイルの `path()`。範囲の外は使わない。

## 共有のファイル

- `app/main.js` の断りの文（`WHY`）は、1 行 1 項目で ABC 順。足すときは自分の行だけを入れる（別々の行が並んでぶつかったら、試験官が両方残す）。

- `bindings/cad/geonel_app.cpp`・`app/commands.js`・`app/test.mjs`・`app/try.mjs` は、**自分の見出しの下にだけ足す**。前からある行はとても長いので、整形したり並べ替えたりしない。直すのは要る所だけにして、その 1 か所を小さなコミットにする。
- 補助の関数は、自分の場所に置く。長くなるなら自分のファイル（例 `bindings/cad/geonel_app_curves.hpp`）に分け、1 行で取り込む。
- `app/main.js` に聞き方（`flow` の種類）や物の種類を足すときは、作る前に `send_to_session` で全担当に名前と意味を知らせ、できたら先に単独で合流する。ほかの担当も使うため。
- `tree.json` は自分の部品とコマンドの行だけ。先頭の `base` は統合役が直す。
- `docs/STATUS.md`・`docs/LIMITS.md`・`docs/DECISIONS.md`・`app/README.md` は、自分の項目を足す。コマンドの総数・試験の総数・`README.md` の数・`dashboard/now.json`・公開ページは、統合役がまとめて直す。
- 前からある `include/geonel/` のヘッダを変えるときは、変える所と理由を全担当に知らせる。

## 合流（1 部品か、つながりの強い数部品ごと。ため込まない）

担当のすること:

1. 自分の部品の試験（種と回数を変えた分も）と、アプリの自分の節だけを通し、枝に全部コミットする。前からあるヘッダを変えたら `tools/fb/fb_samples.cpp` の比べも通す。全部の ctest と `try.mjs` は回さない。
2. ときどき `git fetch && git merge origin/main` で追いつき、衝突を小さくしておく。`graph.html`・`commands.html` は手で直さず `python3 tools/tree.py`。
3. 受付に出す: `python3 tools/landing.py submit "<何が使えるようになったか 1 行>"`（自分の作業フォルダで。今の HEAD を出す）。全部コミットしていないと断られる。**出したら待たずに次の部品へ進む。**
4. 試験官から「入った」か「返す」が届く。返されたら、直して出し直すのを先にする。
5. 入ったら、待っている担当に使い方（関数の名前と意味）を 3 行ほどで知らせ、統合役に報告する（何が使えるか、試す手順、できないこと、Rhino と比べた結果）。**「main に入った」と書くのは、試験官の知らせが来てから。**

試験官のすること:

1. 受付（`build/landing/queue`、main の作業フォルダの中。git の外）を順に見て、たまっている枝をまとめて取り込む。
2. 合わせた状態で、ctest の mac と wasm、アプリの作り直しと全画面の試験、`fb_samples` の前の版との比べを通す。前からあるヘッダが変わっていたら `make test-fb` も。
3. 通ったら `git push origin HEAD:main`（力ずくにしない）、`git merge-base --is-ancestor` で入ったことを確かめ、担当と統合役に知らせる。
4. 落ちたら枝を分けて原因の枝を突き止め、ログを付けてその担当に返す。残りは先に入れる。`fb_samples` の答えの違いは、担当が前もって理由を書いていなければ返す。
5. コードは直さない。試験を減らさない、緩めない、時間の上限を延ばして通さない。衝突は、両側が足しただけの所、片側が変えた行の隣にもう片側が足しただけの所、作り直せるページだけ自分で解く（どちらの行も落とさず、書き換えない。解いた所を取り込みのコミットの文に書き、見出しや名前の重なりを見て、全試験を通す）。同じ行を両側が変えていたら担当に返す。何度も返っている枝は、次の回で先に入れる。

## 連絡

担当は 1 つの長い仕事を続けるので、`send_to_session` は `urgent: true` で送る。付けないと、その仕事が終わるまで読まれない（2026-12-24 に、4 人への連絡が 1 時間以上読まれずにたまった）。急がない知らせは、受付の 1 行か報告に書く。

## 機械を分け合う

- **長い試験は `python3 tools/slot.py -- <コマンド>` を通す**（全員で同時に 2 本まで。空くまで待ち、`nice` で試験官を先にする。`--limit` 秒で必ず止まる）。対象: 2 分を超えるか、2 コア以上使うもの（実部品の通し、乱数の大きな回、`app_chain`、sanitizer、長い速いエンジンの試験（`tests/tests_*`）の種を変えた回）。1 本のビルドと、部品 1 つの試験は通さなくてよい。2026-12-25 に負荷が 122（10 コア）になり、時間切れの誤報と、試験官の遅れの原因になった。
- 急がない乱数の回は、クラウドに頼む（連絡係を通す）。
- 受付に書く速さは目安。正は、試験官が負荷の低いときに前後を交互に測った数字。

- ビルドは `cmake --build … -j 3` まで。**どの実行にも時間の上限を付ける**（終わらない試験 1 本で 3 時間 50 分を失った）。重い測定を続けて回さない。
- 時間切れで落ちた試験は、混んでいるせいのことがある。1 本だけ回し直して確かめる。時間の上限を緩めて通さない。
- 止めてよいのは、自分が始めたプロセスだけ（PID で）。

## 続きから始められるように

長い作業は途中で文脈が縮む。`build/lane-notes.md`（git の外）に、今の部品・決めたこと・次にすること・残っている問題を、節目ごとに書き直す。文脈が縮んだら最初にこれを読む。
