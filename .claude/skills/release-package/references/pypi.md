# PyPI の `geonel`

## ファイル

| 場所 | 中身 |
|---|---|
| `bindings/python/pyproject.toml` | 版の番号はここだけ。cibuildwheel の設定も |
| `bindings/python/geonel/` | `_native.py`（ライブラリと専用スレッド）・`_shape.py`（`Shape`・`Result`）・`_steps.py`（今の 6 つ）・`_types.py` |
| `bindings/python/gen.py` | `cad.py`（318 関数）を `geonel_cad_schema()` から生成。読みにくくなる名前は `NAMES` に足す |
| `bindings/python/CMakeLists.txt` | 共有ライブラリと CLI のビルド（`build/pypi/src` の直下に写して使う） |
| `bindings/python/release.py` | 組み立てて固める・入れて動かす・番号を書き換える |
| `bindings/python/tests/` | `smoke.py`・`test.py`（引数に `samples`）・`compare.py`（引数に `geonel` コマンドと `samples`） |
| `.github/workflows/pypi.yml` | 5 環境の wheel と公開。手で起動 |

## コマンド

```sh
make pypi-pack               # build/pypi/dist/ に sdist と今の環境の wheel（約 3 分、macOS arm64）
make pypi-test               # 上に加えて、Python 3.9 の空の環境に入れて smoke と test、uvx
make pypi-version V=x.y.z
make pypi-publish            # pypi.yml を to=pypi で起動。公開は GitHub の承認のあと
```

照合は `make pypi-pack` のあと、入れた環境で `python bindings/python/tests/compare.py <geonel> samples`（`differ: 0` を見る）。

型は `uvx pyright --pythonpath <環境の python> <環境>/…/site-packages/geonel`。

## 公開の準備（最初だけ。PyPI は 2026-12-31 に済み。TestPyPI は未登録）

- PyPI と TestPyPI のアカウント（2 段階認証）。
- 両方で pending publisher を登録: project `geonel`、owner `4kk11`、repository `geonel`、workflow `pypi.yml`、environment は PyPI が `pypi`、TestPyPI が `testpypi`。登録しても名前は予約されない。
- GitHub の environment `pypi` は、承認者が `4kk11`、デプロイできる枝は `main` だけ（`testpypi` は未作成）。

## 公開

1. 版を上げて main に取り込む。
2. 了承を取って `make pypi-publish`。約 25 分でビルドが終わり、`publish` が承認待ちになる（macOS x64 がいちばん遅い）。
3. 利用者が実行の画面の **Review deployments** → `pypi` → **Approve and deploy**。エージェントは承認しない。
4. 公開後: `https://pypi.org/pypi/geonel/json` に版が出るのを見てから、リポジトリの外で `uv add --refresh geonel==x.y.z`、`tests/` の 3 本、`uvx --refresh geonel@x.y.z --version`。

## 0.2.0 で確かめた範囲

2026-12-31、Actions の実行 52908536945: 5 環境（manylinux_2_28 x64・arm64、macOS 11 の arm64・x64、Windows x64 llvm-mingw）で、Python 3.9・3.13・3.14 の smoke・test（370 項目、Windows は fork が無く 369）・CLI との照合 51 件が失敗 0。wheel は 10.1〜13.0 MB。Windows の DLL に残るパスは llvm-mingw 自身のビルドのもの。
公開後（macOS arm64）: PyPI から入れて test 370・照合 145 件が失敗 0、`uvx geonel@0.2.0`、Rhino の python 3.9.10 単体での import。
未確認: Rhino 8 の中（ScriptEditor）での読み込み（Rhino の python 3.9.10 を単体で動かすのは macOS arm64 で通った）、musllinux、Windows arm64、free-threaded。

`workflow_dispatch` は main に workflow があるときだけ起動できる。枝で試すには `push: branches` を一時的に足す。

## コードでつまずいた点

- **GCC はメモリを食う。** manylinux_2_28（GCC 14、aarch64）で、`geonel_cad.cpp` 1 本が 268 秒・最大 4.2 GB。8 GB の Docker では 2 並列で `cc1plus: Killed`。手元では `CIBW_ENVIRONMENT_LINUX="PIP_ONLY_BINARY=cmake,ninja CMAKE_BUILD_PARALLEL_LEVEL=1"`。
- scikit-build-core は 1.x が Python 3.10 以上。3.9 では 1.1 系が選ばれる。
- `sdist.inclusion-mode` は `minimum-version` 0.12 以上が要る。
