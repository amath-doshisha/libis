# libis 静的版を使う

[English](INSTALL.md) · `BUILD.json` · [告知](../../NOTICE.ja.md)

BUILD.json の redistribution を確認します。`hold` の検証用 ZIP の外部配布は保留中です。`reviewed` の C 静的版は同梱の許諾条件に従ってください。 ZIP は一つの環境専用。対象は同梱 README を参照。GMP・MPFR、MATLAB、MEX は含まない。

libis の独自部分には MIT License を適用します。リンクしたプログラムの提供前に [LICENSE](../../LICENSE)、[第三者一覧](../../THIRD-PARTY.ja.md)、[GMP・MPFR の再リンク条件](../licenses/README.ja.md)を確認してください。

## 1. 選択と検査

OS・CPU・コンパイラ・ABI に一致する ZIP を選ぶ。C11、CMake 3.21 以上、対応する GMP と MPFR の開発用ファイルが必要。macOS は Xcode Command Line Tools と Homebrew の cmake、gmp、mpfr、Debian 系は build-essential、cmake、libgmp-dev、libmpfr-dev が基本。Apple Silicon では予約レジスタ x18 を使う旧 GMP を避ける。Universal は両 CPU 用の GMP 6.3.0 と対応する MPFR を専用の場所に用意する。

展開前に信頼できる経路で入手した一覧の SHA-256 と照合する。macOS は `shasum -a 256 FILE.zip`、Linux は `sha256sum FILE.zip`、PowerShell は `Get-FileHash FILE.zip -Algorithm SHA256`。不一致なら停止する。空の版別フォルダに展開するだけでインストールできる。直下に include、lib、share があることを確認する。展開先で macOS は `shasum -a 256 -c SHA256SUMS`、Linux は `sha256sum -c SHA256SUMS` を実行する。PowerShell では次を使う。

```powershell
Get-Content SHA256SUMS | ForEach-Object {
  $hash, $file = $_ -split '  ', 2
  if ((Get-FileHash -LiteralPath $file -Algorithm SHA256 -ErrorAction Stop).Hash -ne $hash) { throw $file }
}
```

## 2. 動作確認と自作プログラム

展開先を絶対パスで指定し、別の空の作業フォルダから実行する。自動検出が適切でなければ各構成時に `-DGMP_ROOT=/path/gmp -DMPFR_ROOT=/path/mpfr` を加える。各 CMakeCache.txt の libis_DIR と詳細リンク行が展開先を指すことを確認する。途中で失敗したら先に原因を解消する。

```sh
prefix="/absolute/path/to/libis"
cmake -S "$prefix/share/libis/samples" -B examples -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build examples --config Release --verbose
ctest --test-dir examples -C Release --no-tests=error --output-on-failure
cp -R "$prefix/client" my_project
cmake -S my_project -B app -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build app --config Release --verbose
ctest --test-dir app -C Release --no-tests=error -V
```

Windows は MSVC x64 開発環境または対応する MSYS2 シェルを使用する。DLL の場所を PATH に加える。MSVC は Visual Studio 2022 と vcpkg の x64-windows 用 gmp、mpfr を用意し、VCPKG_ROOT を設定する。PowerShell の例は次のとおり。clang-cl は対応する開発環境で -T ClangCL を構成時に追加する。MSYS2 は UCRT64 か CLANG64 に統一し、上記のシェル手順で各構成に -G Ninja と対応する -DCMAKE_C_COMPILER=gcc または clang を追加する。

```powershell
$prefix = 'C:/libis/version'
$opts = @('-G','Visual Studio 17 2022','-A','x64',"-DCMAKE_PREFIX_PATH=$prefix","-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake",'-DVCPKG_TARGET_TRIPLET=x64-windows')
cmake -S "$prefix/share/libis/samples" -B examples @opts
cmake --build examples --config Release --verbose
ctest --test-dir examples -C Release --no-tests=error --output-on-failure
Copy-Item "$prefix/client" my_project -Recurse
cmake -S my_project -B app @opts
cmake --build app --config Release --verbose
ctest --test-dir app -C Release --no-tests=error -V
```

用例7件、診断と自作例の2件が合格し、後者に `difference = 1` が表示される。コピーした [main.c](client/main.c) を編集し、再ビルドする。既存のプロジェクトでは [CMakeLists.txt](client/CMakeLists.txt) の find_package と libis::libis を使用する。

### 診断とエラー対処

- ZIP 名の src はバイナリのソース版、pkg は梱包版。完全な ID は BUILD.json にある。`ctest --test-dir app -C Release -V` で対象、コンパイラ、アーカイブ、リンク先、ヘッダーと実行時の版を表示する。client は BUILD.json を含む ZIP の構成を前提とする。数値回帰試験は samples の代わりに展開先の regression を指定して別のビルド先で実行できる。
- libis が見つからない場合は lib、include、share が直下にあるフォルダを指定する。版を変えたら古い libis_DIR を引き継がず、新規ビルド先で構成する。Apple Clang で CMake 3.23 未満なら `-DCMAKE_NO_SYSTEM_FROM_IMPORTED=ON` を指定して選択したヘッダーを優先する。macOS は `otool -L`、Linux は `ldd` で実際の依存先も確認する。版の文字列だけで ABI 一致は保証できない。
- Windows の MSVC 用 PowerShell ではそのセッションで `$env:Path = "$env:VCPKG_ROOT/installed/x64-windows/bin;$env:Path"` を設定する。`where.exe gmp-10.dll`、`where.exe mpfr-6.dll`、`dumpbin /dependents app/Release/diagnose.exe` で確認する。DLL 名が異なる場合は dumpbin の表示名を使う。Ninja なら app/diagnose.exe を指定する。MSYS2 では `export PATH=/ucrt64/bin:$PATH` または対応する /clang64/bin を使う。Debug・Release と異なる ABI を混ぜず、実行ファイルと同じフォルダの旧 DLL も確認する。
- アーキテクチャ違いや未解決シンボルが出たら対象とヘッダーの組を確認し再リンクする。診断が失敗したら最初の失敗項目とパスを確認する。自作例の出力を変更したときは、コピーした client/check.cmake の期待値も更新する。

## 3. 更新・移行・削除

旧版のパスと設定、利用中のプロジェクトを記録する。旧版は残し、新版を別の専用フォルダに展開する。旧単体ライブラリを直接指定していた場合は include とリンクの両方を新版の CMake ターゲットへ切り替える。新しいビルド先で上記確認と利用側の回帰試験を実施し、静的リンクした実行ファイルを再作成する。失敗時は旧版の設定と実行ファイルに戻す。

削除前に他のプロジェクトの参照がなく、利用者のソースやデータが混在しないことを確認する。該当版専用の設定だけを PATH、CMAKE_PREFIX_PATH、PKG_CONFIG_PATH、libis_DIR から外す。削除対象はその版専用の展開先と不要なビルド先のみ。共有のインストール先、GMP、MPFR、自作ソースは保持する。共有先に混在している場合は一括削除せず、導入時の一覧と所有者を照合する。
