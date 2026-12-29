# libis のソース構成

[English](README.md)

本体の変更担当者は、ここでソース配置、公開ヘッダー、ビルド対象を確認します。変更案のレビュー時は影響する API と依存ターゲットを特定し、回帰試験の結果を記録します。例題の作成と生成コードの確認は下記の AI ガイドで扱います。

|フォルダ|実装|
|---|---|
|core|スカラー演算、多倍長数、配列、文字列、入出力|
|matrix|ベクトル、行列、三次元配列、試験行列|
|solve|連立一次方程式とニュートン法|
|eigen|固有値、特異値、行列変換、逆固有値問題|
|interval|実区間・複素区間の演算と検証計算|
|symbolic|数式処理、式の評価、多項式、スクリプト|

乱数とハッシュの実装は出典を追跡できるよう直下に置く。変更時は [NOTICE.ja.md](../NOTICE.ja.md) を確認する。

## ファイルを追加する場合

- CMake と Make は [sources.txt](sources.txt) を共有する。C ファイルを追加・移動・削除したら、この一覧を更新する。各行には `src/` からの相対パスを1件ずつ記載する。アーカイブと API 索引の衝突を避けるため、大文字・小文字を区別せずに比較しても、C ファイル名がディレクトリ間で重複しないようにする。
- macOS で Xcode を使う場合は、リポジトリ直下で `cmake --preset xcode` を実行する。プロジェクトは `build/xcode/` に生成される。ソース一覧を変更したら、同じコマンドで再生成してビルド対象を確認する。
- 生成物には直接ファイルを追加しない。プロジェクトを閉じ、ソース一覧を編集して `cmake --preset xcode` を再実行する。開き直して libis ターゲットの Build Phases → Compile Sources で追加分が各1件、削除分が0件であることを確認する。build/xcode/ はコミットしない。

- ヘッダーの原本はこのディレクトリ直下に置く。内部用は[内部一覧](../cmake/private-headers.txt)に、公開するものだけを [公開一覧](../cmake/public-headers.txt) に登録し、リポジトリ直下で `make headers` と `make check-headers` を実行する。
- 外部公開する関数は [公開シンボル一覧](../cmake/public-symbols.txt) に登録する。実装と同時に [テスト](../test/README.ja.md) を更新する。

## ビルドと検証

リポジトリ直下で次を実行する。[AI 用マニュアル](../docs/guides/ai.ja.md)と同じく、本体試験は `build/tests`、用例用のインストール先は `build/local` に分ける。配布用の静的ライブラリは上書きしない。

```sh
cmake -S . -B build/tests -DBUILD_TESTING=ON -DLIBIS_BUILD_PROGRAMS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/tests --config Release --parallel 4
ctest --test-dir build/tests -C Release --no-tests=error --output-on-failure
```

## ヘッダーを使うとき

利用者はまず `#include <isys.h>` を読み込む。次の9件は前提となる型や宣言が必要なので、単独で読み込まず isys.h を先に読み込む。

- is_csolve_newton.h、is_iceig.h、is_print.h、is_rsolve_newton.h
- is_zeig.h、is_zhpeig.h、is_zhshldr.h、is_zsolve.h、is_ztestmat.h

`libis_storage.h` は内部の記憶領域管理用で、公開ヘッダーには含めない。include/ には公開一覧のコピーだけを置く。差分は make check-headers で確認し、原本を確認してから make headers で更新する。

<a id="development"></a>

## 開発時の注意

- コマンドラインアプリを作るには[手順5.1](../README.ja.md#step-5-1)の末尾に `-DLIBIS_BUILD_PROGRAMS=ON` を付けます。共有ライブラリは `-DBUILD_SHARED_LIBS=ON` を指定します。
- 公開ヘッダーは `src/` で編集し、`make headers` で `include/` にコピーして `make check-headers` で照合します。
- 異なる環境間でネイティブのバイナリデータをそのまま交換しないでください。試験合格だけでは数値解の厳密な証明にはなりません。`test_cnewton --require-proof` は検証不成立時に終了値 3 を返します。
