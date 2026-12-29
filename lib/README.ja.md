# C 静的版

[English](README.md)

<!-- dependencies begin -->
## 静的版のリンクと再配布

libis.a または libis.lib は GMP・MPFR の実装を含みません。両方を別途導入し、最終プログラムでは交換可能な共有版を使うのが原則です。CMake では `-DLIBIS_DEPENDENCY_LINKAGE=SHARED` で両依存先を指定できます。Windows ではリンク時にインポートライブラリ、実行時に対応 DLL が必要です。

再配布時には MIT 許諾文、第三者の告知、GPL・LGPL の両原文を保持します。最終バイナリで実ロード先と交換を確認してください。GMP・MPFR を静的に取り込んだ場合は、再リンク用コードなどを含む [LGPL 対応手順](../cmake/licenses/README.ja.md)を確認してください。

<!-- dependencies end -->

[一覧](PACKAGES.ja.md) · [導入](../cmake/distribution/MASTER.ja.md)

<!-- instructions begin -->

提供一覧にない構成は方式 III を使います。macOS 限定の配布では Windows・Linux が該当します。
### macOS Universal 版の依存ライブラリ

Apple Silicon では、Apple が予約する x18 を演算ループに使う GMP を避ける。旧環境の GMP 6.2.1 で実固有値の計算中に異常終了を確認した。libis.a は GMP と MPFR を含まないため、既存の実行ファイルは依存先を変更して再リンクする。MPFR 経由で旧 GMP が読み込まれる場合もある。

検証時は macOS 13.0 を対象に、[GMP 6.3.0 のソース](https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz) とインストール済みの Universal 版 MPFR 4.2.0（静的ライブラリとヘッダー）を使用した。次はリポジトリ直下での例。第2引数は MPFR のインストール先を指定する。[準備スクリプト](../cmake/macos-universal.sh) は GMP の SHA-256 を確認し、システムのライブラリを変更せずに専用のディレクトリを作る。

```sh
sh cmake/macos-universal.sh /path/to/gmp-6.3.0.tar.xz /usr/local
export GMP_ROOT="$PWD/build/universal-gmp"
export MPFR_ROOT="$GMP_ROOT"
cmake -S . -B build/universal -DCMAKE_BUILD_TYPE=Release -DLIBIS_BUILD_PROGRAMS=ON \
  -DCMAKE_OSX_DEPLOYMENT_TARGET=13.0 '-DCMAKE_OSX_ARCHITECTURES=arm64;x86_64'
cmake --build build/universal --config Release
ctest --test-dir build/universal -C Release --output-on-failure
ctest --test-dir build/universal -C Release -R '^test_reig_t4$' --repeat until-fail:1000
```

Universal 版の用例を試すときも、上記の環境変数を設定したシェルを使用する。

<a id="legacy-make"></a>
## 旧 Makefile での選択

リポジトリ直下で次を実行する。各コマンドには同じ CC を指定する。

```sh
make -C src install CC=cc
make -C test CC=cc
make -C prog CC=cc
```

[共通設定](legacy.mk) がコンパイラの対象 OS、CPU、コンパイラの種類を判定する。MSYS2 では UCRT64 または CLANG64 のシェルを使う。MSVC と clang-cl は CMake でビルドする。

- `make -C src install` は `build/legacy/<環境>/libis.a` にインストールする。例えば Apple Silicon の Apple Clang では `build/legacy/macos/arm64/appleclang/libis.a` になる。一覧の配布候補は更新しない。
- `test` と `prog` は同じ環境のローカルインストールを優先し、なければ一覧の対応するライブラリを使う。Intel Mac では Universal 版も選択対象になる。対応するファイルがなければ先に上記の install を実行する。ソースの変更を反映するには install を再実行する。
- 別のアーカイブを指定するときは `make -C test LIBIS_ARCHIVE=/path/to/libis.a` のように絶対パスを渡す。指定したファイルが最優先になる。`INST_DIR_LIB` でインストール先を変更した場合にもこの方法で指定できる。
- `make -C src clean` は対象環境の中間ファイルを削除する。インストール済みのライブラリは残る。
<!-- instructions end -->


