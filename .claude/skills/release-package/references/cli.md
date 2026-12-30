# CLI の `geonel`（GitHub Releases）

## ファイル

| 場所 | 中身 |
|---|---|
| `tools/geonel.cpp` | コマンド本体。版の番号は `GEONEL_VERSION` だけ |
| `tools/cli/release.py` | ビルドして固める・展開して動かす・番号を書き換える |
| `tools/cli/README.md` | 配る物に入る説明 |
| `.github/workflows/cli.yml` | 5 環境（Linux x64/arm64、macOS arm64/x64、Windows x64）で作り、下書きの Release にする。手で起動したときだけ走る |

## コマンド

```sh
make cli-pack               # build/cli/geonel-<版>-<OS>-<CPU>.tar.gz（Windows は .zip）。今の環境の分だけ
make cli-test               # 固めた物を別の場所に展開して、--version と箱と球の差を確かめる
make cli-version V=x.y.z    # 番号を変える。コミットと push は別
make cli-publish            # GitHub で 5 環境を作り、下書きの Release にする（gh の認証が要る）
```

## 公開

1. `make cli-test`、番号の変更をコミットして push。
2. 了承を取ってから `make cli-publish`。非公開の間は Actions の枠を使う。
3. `gh run watch` で全部通ることを見る。下書きの Release の中身と `SHA256SUMS` を確かめる。
4. **公開は利用者が GitHub の画面で行う**（下書きを Publish）。リポジトリが非公開の間は、他の人は取得できない。

## 注意

- 速いエンジンだけ（`--engine exact` と `classify` は無い）。
- Linux は Ubuntu 22.04 で作る（それより古い glibc では動かない）。`ubuntu-22.04` のランナーは廃止が予定されているので、止まったら 22.04 のコンテナに替える。
- Windows の版には、コンパイラ（llvm-mingw、版は固定）の実行時ライブラリが入るので、そのライセンスを同梱する。版を変えるときはハッシュも変える。
- macOS の版は署名していない。ブラウザで取得すると、`xattr -d com.apple.quarantine geonel` が要る。

## 確かめた範囲

0.1.0: ワークフローの 5 環境すべてで `release.py test` が通った。公開後に、ログインなしで macOS arm64 版を取得して `--version` が出ることも確かめた。ほかの 4 環境の実行は、ランナーの上だけ。
