# iSystem Library (libis)

[English](README.md) · [マニュアル](docs/README.ja.md) · [AI 用ガイド](docs/guides/ai.ja.md) · [オンライン C API](https://amath-doshisha.github.io/libis/)

libis は多倍長計算、区間演算、連立一次方程式、固有値計算のための C・MATLAB ライブラリです。

<!-- LIBIS:SELECTION -->
**Release**

提供対象 · `b718f42e76b90f16683cd33d1edabf830802a1ce`

[C ZIP 一覧](lib/PACKAGES.ja.md) · macos/arm64/appleclang, macos/arm64/gcc, macos/arm64/llvm, macos/universal2/appleclang
MEX は手元の MATLAB で生成します。

|未提供|状態・理由|検査実施|代替手順|
|---|---|---|---|
|linux/aarch64/clang|未生成 · 公開後に対象 OS の実機で作成・検証します。方式 III を使用してください。|なし|III|
|linux/x86_64/clang|未生成 · 公開後に対象 OS の実機で作成・検証します。方式 III を使用してください。|なし|III|
|mexa64|配布対象外 · MATLAB はソースのみ提供。利用者の環境で MEX を生成|なし|MATLAB で生成|
|mexmaca64|配布対象外 · MATLAB はソースのみ提供。利用者の環境で MEX を生成|なし|MATLAB で生成|
|mexmaci64|配布対象外 · MATLAB はソースのみ提供。利用者の環境で MEX を生成|なし|MATLAB で生成|
|mexw64|配布対象外 · MATLAB はソースのみ提供。利用者の環境で MEX を生成|なし|MATLAB で生成|
|windows/x64/clang-cl|未生成 · 公開後に対象 OS の実機で作成・検証します。方式 III を使用してください。|なし|III|
|windows/x64/clang64|未生成 · 公開後に対象 OS の実機で作成・検証します。方式 III を使用してください。|なし|III|
|windows/x64/msvc|未生成 · 公開後に対象 OS の実機で作成・検証します。方式 III を使用してください。|なし|III|
|windows/x64/ucrt64|未生成 · 公開後に対象 OS の実機で作成・検証します。方式 III を使用してください。|なし|III|
<!-- LIBIS:USAGE -->

上の提供一覧または開発版の登録状況を確認してください。静的版が macOS のみの場合、Windows・Linux では方式 III でソースからビルドします。

<a id="step-1"></a>

## 1. 目的を選ぶ

|目的|進む順番|
|---|---|
|C をソースからビルドする|[2](#step-2) → [3](#step-3) → [4](#step-4) → [5](#step-5) → [6](#step-6)|
|C 静的版を使う|[2](#step-2) → [3](#step-3) → [4](#step-4) → [6](#step-6)|
|MATLAB で使う|[2](#step-2) → [3](#step-3) → [7](#step-7) → [8](#step-8)|

**手順別の目次**

- [3.1 macOS](#step-3-1) · [3.2 Ubuntu / Debian](#step-3-2) · [3.3 UCRT64](#step-3-3) · [3.4 CLANG64](#step-3-4) · [3.5 MSVC](#step-3-5)
- [5.1 構成](#step-5-1) · [5.2 ビルドと試験](#step-5-2)
- [6.1 自作コード](#step-6-1) · [6.2 直接リンク](#step-6-2) · [6.3 CMake](#step-6-3) · [6.4 用例](#step-6-4) · [6.5 エラー対処](#step-6-5)
- [7.1 開発環境の確認](#step-7-1) · [7.2 初回の自動生成・導入](#step-7-2) · [7.3 作成済み MEX の使用](#step-7-3) · [7.4 パスの自動設定](#step-7-4) · [7.5 実行用ファイルのコピー](#step-7-5)
- [7.6 更新・再生成](#step-7-6) · [7.7 設定解除・アンインストール](#step-7-7) · [7.8 状態確認・トラブルシューティング](#step-7-8) · [7.9 手動で実行する場合](#step-7-9)

<a id="step-2"></a>

## 2. 作業フォルダを用意する

指定がなければリポジトリ直下で実行します。macOS・Linux は端末、UCRT64・CLANG64 は対応する MSYS2 シェル、MSVC は Developer PowerShell を使います。手順7〜8の MATLAB コマンドはコマンドウィンドウで実行し、起動設定は startup.m に保存します。

<a id="step-2-1"></a>

**2.1** 手元の作業コピーを使うか、空のフォルダに ZIP を展開します。この README があるフォルダで端末を開き、使用するコミット ID を記録します。

以降、指定がなければこの README がある libis ルートで実行します。`pwd` と `ls` で確認してください。MATLAB で継続利用する場合は先に保存場所を決めます。

生成元 ID はビルドに使ったソースを示し、公開コミットとは異なる場合があります。clone では `git rev-parse HEAD` の結果を記録してください。ZIP では取得ページのコミット ID と、`cmake/distribution/selection.json` の source が固定されていればその値も記録してください。

<a id="step-2-2"></a>

**2.2** すでに作業コピーがある場合は3へ進みます。公開後に Git で取得する場合だけ次を実行します。

```sh
git -c core.autocrlf=false clone --branch master --single-branch https://github.com/amath-doshisha/libis.git
cd libis
git rev-parse HEAD
```

<a id="step-3"></a>

## 3. ファイルと開発環境を確認する

Python 未導入の場合は手順3の配布物照合より先に使用環境の Python を導入します。MSYS2 では選択したシェルで python --version を確認します。

Python 3.9 以上を使います。ツールの実行前に `python3 --version` で確認します。Windows では `python3` を `python` に読み替えます。`DELIVERY.json` がある場合は、ファイルを追加する前に次を実行します。別途照合票がある場合は `--receipt /path/to/receipt.json` を付けます。不一致があれば作業を止めてください。

```sh
python3 -B cmake/distribution/master.py check --files
```

C11 コンパイラ、CMake 3.21 以降、同じ CPU・コンパイラ向けの GMP・MPFR 開発パッケージを用意します。以下から **1つだけ** 選びます。コンパイラや CPU を変更するときは新しいビルド先を使います。

配布物では `FILES OK` が照合成功の目印です。DELIVERY.json がない開発用コピーでは C は手順4、MATLAB は手順7のソース検査へ進みます。

<a id="step-3-1"></a>

### 3.1 macOS

配布する C 静的ライブラリの試験環境は Apple シリコン搭載の macOS 27.3.1 です。x86_64 版は Rosetta で試験しています。これより古い macOS と Intel Mac 実機は未確認です。お使いの環境に合わせてビルドする場合は方式 III を選んでください。

<a id="step-3-1-1"></a>

**3.1.1 Xcode Command Line Tools**

```sh
xcode-select -p
cc --version
make --version
```

未導入なら `xcode-select --install` を実行し、再度確認します。3.1.2 と 3.1.3 のどちらかを選びます。

<a id="step-3-1-2"></a>

**3.1.2 Homebrew**

```sh
brew install cmake ninja pkgconf gmp mpfr
export GMP_ROOT="$(brew --prefix gmp)"
export MPFR_ROOT="$(brew --prefix mpfr)"
```

最新版が導入済みという表示は問題ありません。3.1.4 へ進みます。

<a id="step-3-1-3"></a>

**3.1.3 Homebrew を使わない場合**

[GMP・MPFR のビルド手順](cmake/distribution/MASTER.ja.md#macos-source)を済ませ、元の端末で実際の導入先に合わせて次を設定します。

```sh
export PATH="/Applications/CMake.app/Contents/bin:$PATH"
export GMP_ROOT="$HOME/local"
export MPFR_ROOT="$HOME/local"
```

<a id="macos-check"></a>

<a id="step-3-1-4"></a>

**3.1.4 導入結果の確認**

libis ルートに戻ります。別の端末や再起動後の端末では選んだ手順の export 行を再実行します。次の4ファイルがすべて存在することを確認します。

```sh
cmake --version
ls "$GMP_ROOT/include/gmp.h" "$MPFR_ROOT/include/mpfr.h"
ls "$GMP_ROOT/lib/libgmp.dylib" "$MPFR_ROOT/lib/libmpfr.dylib"
```

<a id="step-3-2"></a>

**3.2 Ubuntu / Debian**

```sh
sudo apt install python3 build-essential cmake ninja-build pkg-config libgmp-dev libmpfr-dev
```

<a id="windows"></a>

<a id="step-3-3"></a>

**3.3 Windows (MSYS2 UCRT64)**

```sh
pacman -S --needed mingw-w64-ucrt-x86_64-{gcc,cmake,ninja,gmp,mpfr,python}
```

<a id="step-3-4"></a>

**3.4 Windows (MSYS2 CLANG64)**

```sh
pacman -S --needed mingw-w64-clang-x86_64-{clang,cmake,ninja,gmp,mpfr,python}
```

<a id="step-3-5"></a>

**3.5 Windows (Developer PowerShell, MSVC + vcpkg)**

```powershell
vcpkg install gmp:x64-windows mpfr:x64-windows
```

Windows では対応する DLL に PATH を通します。MSVC では VCPKG_ROOT を設定し、MinGW の依存先と混在させません。

Windows 11 ARM64 で MSVC または clang-cl を使い、MPFR の検出後に CMake が終了コード 3 で停止した場合は、`Get-Command cmake -All` と `cmake --version` で実行先を確認してください。検証環境では ARM64 版 CMake 4.5.1 を PATH の先頭に置き、新しいビルド先で x64 向けの導入試験に合格しました。

使用環境の準備が済んだら、[C は手順4](#step-4)、[MATLAB は手順7](#step-7)へ進みます。MATLAB だけを使う場合は手順4〜6は不要です。

<a id="step-4"></a>

## 4. C ライブラリの利用方法を決める

配布物では手順3の照合後に次の環境診断を実行します。開発用コピーで III を使う場合は全体診断を省き、下のソース用の2行へ進みます。

```sh
python3 -B cmake/distribution/master.py check
```

終了値は 0 が成功、1 が検査失敗、2 がツール不足・引数不備、3 が対応 MEX なしです。C だけを診断するには `check --c` を使います。

開発用コピーで登録済み静的版の STALE だけが原因なら、信頼できるソース一式で III を使います。照合票・ハッシュ・ソースが一致しない場合は作業を中止し、一式を取得し直してください。ツール不足なら手順3に戻ります。エラーを消すために台帳を書き換えないでください。

<!-- kits begin -->
**方式 I・II のみ**　次の2行を実行し、OS・CPU・コンパイラ・ABI が一致する検査済み静的版と同じ版のヘッダーを使います。対象がなければ方式 III に進みます。

```sh
python3 -B cmake/distribution/master.py verify
python3 -B cmake/distribution/master.py detect
```
<!-- kits end -->

|方式|次の操作|
|---|---|
|I 直接|[直接リンク](cmake/distribution/MASTER.ja.md#method-1)後に6へ|
|II コピー|[専用フォルダにコピー](cmake/distribution/MASTER.ja.md#method-2)後に6へ|
|III ビルド|次の2行を実行して5へ|

**方式 III 専用**　1行目はコンパイルせずに入力を検査します。`III: source inputs OK` を確認し、失敗時は中止します。2行目は CMake でコンパイラを調べます。どちらも静的版の合否を判定しません。静的版を含まないと明記された配布物に限り1行目を `verify --source-only` に替えられます。

実行前に、下の2行目には手順5.1に合わせて次の引数を追加します。同じシェルとコンパイラを使い、CC を明示する場合は検出前に設定して6.4まで維持します。

|環境|detect --source の追加引数|
|---|---|
|macOS Ninja、Linux、MSYS2|`--cmake-arg=-GNinja`|
|macOS Make|`"--cmake-arg=-GUnix Makefiles"`|
|macOS Xcode|`--cmake-arg=-GXcode`|
|MSVC PowerShell|`--cmake-arg=-Ax64 "--cmake-arg=-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake"`|

```sh
python3 -B cmake/distribution/master.py verify --source
python3 -B cmake/distribution/master.py detect --source
```

<a id="step-5"></a>

## 5. ソースからビルドし、試験してインストールする

macOS で Xcode プロジェクトを使う場合は[利用ガイド](docs/guides/manual.ja.md)の Xcode 節へ進みます。手順5.2とはビルド先が異なります。

<a id="step-5-1"></a>

**5.1** 自分の環境に合うコマンドだけを実行します。

macOS (Ninja)

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT"
```

Linux / MSYS2

```sh
cmake -S . -B build -G Ninja -DCMAKE_BUILD_TYPE=Release
```

MSVC

```powershell
cmake -S . -B build -A x64 "-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake"
```

macOS（Unix Makefiles、Ninja 不要）

```sh
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT"
```

<a id="step-5-2"></a>

**5.2** 1行ずつ実行します。CTest が1件以上の試験を実行し、失敗が0件なら、新しい `out` にインストールします。

```sh
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure --no-tests=error
cmake --install build --config Release --prefix "$PWD/out"
```

標準構成では `out/include/isys.h` と `out/lib/libis.a`（MSVC は libis.lib）を確認します。

<a id="step-6"></a>

## 6. C の計算結果を確認する

[導入ガイド](cmake/distribution/MASTER.ja.md)で選んだ方式のプロジェクトを用意し、[main.c](cmake/distribution/client/main.c)をビルドして実行します。次の最小例でも `difference = 1` と表示されれば成功です。

方式 III は以下へ進みます。検証済みキットの場合は手順4で選んだ場所を使って上のプロジェクトを実行します。手順6.1〜6.3は手順5の導入先を使います。

<a id="step-6-1"></a>

**6.1 自作プログラム**　方式 III ではルートで `mkdir -p work`（PowerShell は `mkdir work`）を実行し、次を `work/main.c` に保存します。6.2 と 6.3 のどちらかを選びます。

```c
#include <isys.h>
int main(void) {
    rmulti *x = libis_rallocate_prec(128);
    mpfr_set_ui(x, 3, MPFR_RNDN);
    mpfr_sub_ui(x, x, 2, MPFR_RNDN);
    mpfr_printf("difference = %.0Rf\n", x);
    libis_rmfree(x);
    return 0;
}
```

<a id="step-6-2"></a>

**6.2 直接コンパイル**　手順5の後、ルートで環境に合う例を1つ実行します。エラー時は中止し、成功時は `difference = 1` を確認します。

<a id="step-6-2-1"></a>

**6.2.1 macOS** (3.1.4)

```sh
cc -std=c11 work/main.c -o work/main -Iout/include -I"$GMP_ROOT/include" -I"$MPFR_ROOT/include" -Lout/lib -L"$GMP_ROOT/lib" -L"$MPFR_ROOT/lib" -lis -lmpfr -lgmp -lm
./work/main
```

<a id="step-6-2-2"></a>

**6.2.2 Linux**

```sh
cc -std=c11 work/main.c -o work/main -Iout/include -Lout/lib -lis -lmpfr -lgmp -lm
./work/main
```

<a id="step-6-2-3"></a>

**6.2.3 MSYS2** (UCRT64 / CLANG64)

```sh
if [ "$MSYSTEM" = CLANG64 ]; then CC=clang; else CC=gcc; fi
"$CC" -std=c11 work/main.c -o work/main.exe -Iout/include -Lout/lib -lis -lmpfr -lgmp -lm
python -B cmake/distribution/master.py dlls work/main.exe
./work/main.exe
```

<a id="step-6-2-4"></a>

**6.2.4 MSVC** (Developer PowerShell, vcpkg x64-windows)

```powershell
$d = "$env:VCPKG_ROOT/installed/x64-windows"
$env:PATH = "$d/bin;$env:PATH"
cl /std:c11 /MD /utf-8 /Iout/include "/I$d/include" work/main.c out/lib/libis.lib /Fo:work/main.obj /Fe:work/main.exe /link "/LIBPATH:$d/lib" mpfr.lib gmp.lib
python -B cmake/distribution/master.py dlls work/main.exe
./work/main.exe
```

<a id="step-6-3"></a>

**6.3 CMake** — 次を `work/CMakeLists.txt` に保存します。

```cmake
cmake_minimum_required(VERSION 3.21)
project(my_calculation C)
find_package(libis CONFIG REQUIRED)
add_executable(my_calculation main.c)
target_compile_features(my_calculation PRIVATE c_std_11)
target_link_libraries(my_calculation PRIVATE libis::libis)
enable_testing()
add_test(NAME calculation COMMAND my_calculation)
set_tests_properties(calculation PROPERTIES PASS_REGULAR_EXPRESSION "difference = 1")
```

ルートで実行します。6.3 と 6.4 の構成時は5.1と同じ生成器とツールチェーンを指定し、MSVC では CMAKE_TOOLCHAIN_FILE も追加します。macOS は3.1の環境変数を維持します。

環境に対応する構成コマンドを1行だけ選び、その後にビルドと試験を実行します。

[Linux / MSYS2](#config-6-3-1) · [macOS Ninja](#config-6-3-2) · [macOS Make](#config-6-3-3) · [macOS Xcode](#config-6-3-4) · [MSVC](#config-6-3-5)

<a id="config-6-3-1"></a>

**Linux / MSYS2**

```sh
cmake -S work -B work/build -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/out"
```

<a id="config-6-3-2"></a>

**macOS Ninja**

```sh
cmake -S work -B work/build -G Ninja -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/out"
```

<a id="config-6-3-3"></a>

**macOS Make**

```sh
cmake -S work -B work/build -G "Unix Makefiles" -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/out"
```

<a id="config-6-3-4"></a>

**macOS Xcode**

```sh
cmake -S work -B work/build -G Xcode -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT" -DCMAKE_PREFIX_PATH="$PWD/out"
```

<a id="config-6-3-5"></a>

**MSVC**

```powershell
cmake -S work -B work/build -A x64 "-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" -DCMAKE_PREFIX_PATH="$PWD/out"
```

全環境共通

```sh
cmake --build work/build --config Release
ctest --test-dir work/build -C Release -V --no-tests=error
```

<a id="step-6-4"></a>

**6.4 付属の7例**　`pwd` が libis ルートであることを確認し、絶対パスを指定します。構成に失敗したら後続のコマンドは実行しません。

手順5の標準構成では、ルートから次のコマンドで [C サンプル](samples/README.ja.md)を試せます。

環境に対応する構成コマンドを1行だけ選び、その後にビルドと試験を実行します。

[Linux / MSYS2](#config-6-4-1) · [macOS Ninja](#config-6-4-2) · [macOS Make](#config-6-4-3) · [macOS Xcode](#config-6-4-4) · [MSVC](#config-6-4-5)

<a id="config-6-4-1"></a>

**Linux / MSYS2**

```sh
cmake -S "$PWD/out/share/libis/samples" -B examples -G Ninja -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/out"
```

<a id="config-6-4-2"></a>

**macOS Ninja**

```sh
cmake -S "$PWD/out/share/libis/samples" -B examples -G Ninja -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/out"
```

<a id="config-6-4-3"></a>

**macOS Make**

```sh
cmake -S "$PWD/out/share/libis/samples" -B examples -G "Unix Makefiles" -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT" -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/out"
```

<a id="config-6-4-4"></a>

**macOS Xcode**

```sh
cmake -S "$PWD/out/share/libis/samples" -B examples -G Xcode -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT" -DCMAKE_PREFIX_PATH="$PWD/out"
```

<a id="config-6-4-5"></a>

**MSVC**

```powershell
cmake -S "$PWD/out/share/libis/samples" -B examples -A x64 "-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake" -DCMAKE_PREFIX_PATH="$PWD/out"
```

全環境共通

```sh
cmake --build examples --config Release
ctest --test-dir examples -C Release --output-on-failure --no-tests=error
```

<a id="step-6-5"></a>

**6.5 エラーが発生した場合**

|症状|確認事項|
|---|---|
|ファイルやヘッダーが見つからない|現在地、out/include、GMP_ROOT、MPFR_ROOT を確認します。|
|ライブラリが見つからない・未定義シンボル|ライブラリの場所、CPU、ABI、リンク順（libis、MPFR、GMP）を確認します。|
|CMake が用例を見つけられない|リポジトリ直下に戻り、手順5で out/share/libis/samples/CMakeLists.txt が導入されたことと、指定した導入先が絶対パスであることを確認します。|
|CMake のジェネレーターが一致しない|未使用のビルド先を指定し、構成からやり直します。|
|起動時の読み込みエラー|共有ライブラリの実際の場所と DLL の検索順を確認します。|

<a id="step-7"></a>

## 7. MATLAB で MEX を作成する

<a id="automatic-matlab"></a>

<a id="step-7-1"></a>

**7.1 開発環境の確認**

自動化を使う場合は目的に合う操作だけを選びます。手動の場合は直接[7.9](#step-7-9)へ進みます。

手順3と[環境別の準備](matlab/README.ja.md#build-from-source)を済ませ、Python 3.9 以上と JVM 有効の MATLAB を用意します。作業を保存して他の MATLAB を閉じ、ソース直下で**1行だけ**実行します。R2026b は例です。生成直前に MathWorks で確認した最新安定版に置き換えます。setup は生成、実行用コピー、個人用 startup.m の登録、別プロセスでの確認を続けて実行します。

|目的|操作|生成|コピー|起動設定|
|---|---|---|---|---|
|ソースから生成だけ行う|build|有|無|維持|
|今回のセッションだけ使用する|start|無|無|維持|
|毎回ソースまたは指定先を使う|enable|無|無|登録|
|実行用ファイルだけを取り出す|copy|無|有|維持|
|生成済みのコピーを新規作成して使う|install|無|有|登録|
|初回に一括導入する|setup|有|有|登録|
|既存コピーを更新する|update|有|有|維持|

画面を開く場合は `--gui`、端末で対話する場合は `--console`、確認後に終了する場合は `--batch` を選びます。MATLAB が既に開いている場合はソース直下で `libis('start')` を実行できます。コピーを使う場合は `libis('start',destination)` とし、destination にコピー先の絶対パスを指定します。

MATLAB でソース直下を開き、`libis` または `help libis` で使い方を確認できます。以下は端末コマンドの代わりに使う例です。目的に合う1行だけを実行します。環境名と版は使用環境に合わせます。

```matlab
libis('setup','macos-brew','R2026b')
libis('start')
libis('enable')
libis('copy')
libis('install')
```

[名前の競合](matlab/README.ja.md#compatibility)

`libis('start')` と `libis('build',...)` の有効化処理では、今回一時的に追加した `setup/` を終了時に検索パスから外します。計算用のパスは残ります。

MATLAB 起動前に入力検査で停止した場合は[照合一覧の確認と再実行](matlab/README.ja.md#input-checks)を参照してください。

<a id="step-7-2"></a>

**7.2 初回の自動生成・導入**

|環境|一括導入の例|
|---|---|
|macos-brew|`./setup/macos-brew.sh setup --release R2026b --gui`|
|macos|`./setup/macos.sh setup --release R2026b --gui`|
|linux|`./setup/linux.sh setup --release R2026b --gui`|
|windows-ucrt64|`./setup/windows-ucrt64.sh setup --release R2026b --gui`|
|windows-clang64|`./setup/windows-clang64.sh setup --release R2026b --gui`|
|windows-msvc|`.\setup\windows-msvc.ps1 setup --release R2026b --gui`|

macos は Homebrew 不使用、windows-msvc は Developer PowerShell 用です。MSYS2 の2種は実験用です。MATLAB が見つからないときは `--matlab` に実行ファイルの絶対パスを渡します。次の例は上表の起動スクリプトに読み替え、目的に合う1行だけを実行します。

[環境別の全コマンド](matlab/README.ja.md#platform-commands)

<a id="step-7-3"></a>

**7.3 作成済み MEX の使用**

|目的|コマンド|
|---|---|
|今回だけ使用|`./setup/macos-brew.sh start --gui`|

<a id="step-7-4"></a>

**7.4 パスの自動設定**

|目的|コマンド|
|---|---|
|ソースから自動起動|`./setup/macos-brew.sh enable`|

<a id="step-7-5"></a>

**7.5 実行用ファイルのコピー**

|目的|コマンド|
|---|---|
|コピーのみ|`./setup/macos-brew.sh copy`|
|コピーと自動起動|`./setup/macos-brew.sh install`|

<a id="step-7-6"></a>

**7.6 更新・再生成**

|目的|コマンド|
|---|---|
|生成と再読込のみ|`./setup/macos-brew.sh build --release R2026b --batch`|

既存の未変更コピーを更新する場合は `./setup/macos-brew.sh update --release R2026b --gui`。生成だけなら上の build を使います。

初回の一括導入は `setup`、ソースの再生成は `build`、既存コピーの更新は `update` を使います。別の場所へ導入するには、生成済みの状態で `install --dest` に新しい絶対パスを渡します。起動先だけを切り替える場合は `enable --dest` に既存の導入先を指定します。

端末から更新する前に MATLAB を閉じます。自動登録済みの対象は、切替後に起動設定から読み込めることも検査します。MATLAB 内から更新する場合は[解除と再登録の手順](matlab/README.ja.md#update-session)を確認します。

**通常の更新は端末からの1コマンドを推奨します。** 上の例では利用者が入力するのは1回です。生成、コピー、検査などのために内部で複数の MATLAB プロセスが順に起動します。

**MATLAB 内で登録済みコピーを更新する場合**　以下は macos-brew の例です。環境名と版を置き換え、コピー先に合う方を選びます。ソース直下で1行目だけを実行し、作業を保存して MATLAB を終了します。自動起動なしで再起動し、ソース直下で2行目を実行します。成功した場合だけ3行目で再登録し、再起動後に `libis_check` で確認します。

**既定のコピー先**

```matlab
libis('disable','macos-brew')
libis('update','macos-brew','R2026b')
libis('enable','macos-brew',fullfile(userpath,'libis'))
```

**独自のコピー先**　再起動後に `destination` に更新対象の絶対パスを設定します。2行目の `update` の第4引数と3行目の `enable` の第3引数には、同じ `destination` を指定します。

```matlab
libis('disable','macos-brew')
libis('update','macos-brew','R2026b',destination)
libis('enable','macos-brew',destination)
```

今回だけコピーを使う場合はソース直下で `libis('start',destination)` を実行します。start の後はコピー先の絶対パスだけで、環境名は不要です。

<a id="step-7-7"></a>

**7.7 設定解除・アンインストール**

|目的|コマンド|
|---|---|
|自動設定を解除|`./setup/macos-brew.sh disable`|
|解除後にコピーを削除|`./setup/macos-brew.sh uninstall`|

<a id="step-7-8"></a>

**7.8 状態確認・トラブルシューティング**

|目的|コマンド|
|---|---|
|状態確認|`./setup/macos-brew.sh status`|

`--gui` は画面あり、`--console` は端末で対話、既定の `--batch` は画面なしで検査後に終了します。`--dry-run` は引数表示だけです。コピー先は既定で userpath 内の新規 libis フォルダです。既存先には上書きしません。任意のコピー先は `--dest` に絶対パスを指定します。[MATLAB からの操作と復元方法](matlab/README.ja.md#build-from-source)も参照してください。導入後は使用するルートで[手順8](#step-8)へ進みます。

`--check` は実際に MATLAB を起動して事前検査を行います。生成前の検査では CMake を一時フォルダで構成します。`--verbose` で処理の進行を表示します。

次の各行は独立した例です。上から実行予定の表示、生成前の検査、詳細表示付きの実際の生成、対話端末での再利用、環境を自動判定した状態確認です。Windows では最後の行の python3 を python に変更します。判定が曖昧な場合は環境別スクリプトを使います。

```sh
./setup/macos-brew.sh setup --release R2026b --dry-run
./setup/macos-brew.sh build --release R2026b --check
./setup/macos-brew.sh build --release R2026b --batch --verbose
./setup/macos-brew.sh start --console
python3 -B setup/setup.py status
```

**処理が中断した場合**　作業を保存し、前の処理が終了していることを確認します。コピー先や `.pending` は削除しません。

|操作|再開前の確認|
|---|---|
|build|生成済みの MEX を start で確認し、必要なら再生成|
|copy|コピー内容と照合記録|
|install|コピー内容と startup.m|
|setup|生成した版、コピー内容と startup.m|
|update|旧版と新版の照合記録|
|uninstall|退避先と残存ファイル|

登録完了後に startup.m を元に戻した場合、再実行しても自動で再登録しません。

中断した `install` または `setup` の再開時に起動検査が失敗し、プログラムが startup.m を自動復元した場合は、ログで原因を確認して解消後、同じコマンドを再実行できます。

初回導入の中断記録が破損している場合は、コピー、startup.m、`.pending` を保存し、再実行前に元の指定とバックアップを確認してください。

同じコマンドの再実行条件は[初回導入と更新・削除の復旧](matlab/README.ja.md#initial-recovery)を参照してください。

<a id="step-7-9"></a>

**7.9 手動で実行する場合**

<a id="step-7-9-1"></a>

**7.9.1** 手順3を済ませ、[環境別の準備](matlab/README.ja.md#build-from-source)の冒頭で必要なツールを確認します。リンク先のコマンドは実行せず、ここに戻ります。MathWorks の公式情報で最新安定版を確認し、その版のライセンスのある MATLAB を JVM 有効で新しく起動します。現在のフォルダをリポジトリ直下にし、生成は7.9.2で一度だけ行います。

macOS では起動に使う端末で MATLAB_APP にインストール済みの .app の絶対パスを設定します。例えば `MATLAB_APP=` と入力し、Finder からアプリを端末へドラッグして Return を押します。

macOS の起動例はルートで `"$MATLAB_APP/bin/matlab" -nodesktop` です。以下は MATLAB のプロンプトで実行し、現在地、JVM（1）、CMake（終了値0）を確認します。

```matlab
pwd
version
usejava('jvm')
system('cmake --version')
```

macOS では MATLAB が端末と異なる CMake を選ぶことがあります。事前検査の前に MATLAB で次を実行し、手順3.1.4の設定と照合します。

```matlab
system('command -v cmake && cmake --version && command -v python3')
getenv('GMP_ROOT')
getenv('MPFR_ROOT')
```

シェルが PATH を変更する場合は設定済みの端末から `SHELL=/bin/sh "$MATLAB_APP/bin/matlab" -nodesktop` で起動し直し、パスを再確認します。

依存先を指定する場合は、先に [opt の例](matlab/README.ja.md#build-options)から変数の設定部分だけを実行します。以下の検査を `libis_build_check(opt)` に、7.9.2の生成を `make('R2018a',stable,opt)` に置き換えます。

```matlab
root = pwd;
addpath(fullfile(root,'matlab','bin'))
libis_build_check
```

次の表示を待ちます `Build prerequisites OK`

```matlab
addpath(fullfile(root,'matlab'))
which make -all
```

<a id="step-7-9-2"></a>

**7.9.2** この版の `matlab/make.m` が先頭であることを確認します。下の R2026b を確認済みの安定版名に置き換えます。成功時は libis doctor OK と表示されます。

```matlab
stable = 'R2026b';
make('R2018a',stable)
```

生成後、実行用コピーを使う場合は直接[7.9.5](#step-7-9-5)へ進みます。ソースの場所を使う場合は自動設定なら[7.9.4](#step-7-9-4)、今回だけなら[8](#step-8)へ進みます。

<a id="step-7-9-3"></a>

**7.9.3** MATLAB を再起動した場合は、使用するルートに移動し、次の手順で作成済みの MEX を読み込みます。作成直後は8へ進みます。

```matlab
root = pwd;
addpath(fullfile(root,'matlab','bin'))
libis_setup('local','R2018a')
libis_check
libis_doctor
```

<a id="step-7-9-4"></a>

**7.9.4 起動時の自動設定（任意）**

<a id="step-7-4-1"></a>
<a id="step-7-9-4-1"></a>

**7.9.4.1 現在の設定を確認する**　コピーを使う場合は先に7.9.5を済ませます。MATLAB のコマンドウィンドウで実行します。

```matlab
userpath
which startup -all
which libis_setup -all
which multi -all
which multi_mex -all
```

<a id="step-7-4-2"></a>
<a id="step-7-9-4-2"></a>

**7.9.4.2 個人用の startup.m を開く**　既存の場合は場所を確認し、バックアップを取って `edit startup` で開きます。複数ある場合は先頭の実行対象を確認し、共有ファイルや MathWorks のファイルを編集したり、競合するファイルを作ったりしません。未作成で userpath が libis の外の既存の個人用フォルダ1つを示す場合だけ、次を実行します。userpath が空なら書き込み可能な個人用フォルダを設定するか、7.9.3で手動設定します。

```matlab
assert(~isempty(userpath) && isfolder(userpath))
edit(fullfile(userpath,'startup.m'))
```

<a id="step-7-4-3"></a>
<a id="step-7-9-4-3"></a>

**7.9.4.3 どちらか一方だけを追記して保存する**　既存設定は残します。A はソースのルートを絶対パスで指定します。B は7.9.5の userpath 配下のコピーを使います。別のコピー先なら A にその絶対パスを指定します。検索パスを保存するだけでは初期化されません。

A

```matlab
% libis begin
libisRoot = '/absolute/path/to/libis';
addpath(fullfile(libisRoot,'matlab','bin'))
libis_setup('local','R2018a');
clear libisRoot
% libis end
```

B

```matlab
% libis begin
libisRoot = fullfile(userpath,'libis');
addpath(fullfile(libisRoot,'matlab','bin'))
libis_setup('local','R2018a');
clear libisRoot
% libis end
```

<a id="step-7-4-4"></a>
<a id="step-7-9-4-4"></a>

**7.9.4.4 MATLAB を再起動する**　libis の外で次を実行し、3つのパスがすべて選んだ導入先を指し、`libis doctor OK` と 5 が表示されることを確認します。異なる場合は旧版のパスを外して再起動します。

```matlab
which libis_setup -all
which multi -all
which multi_mex -all
libis_check
libis_doctor
disp(trace(multi([1 2;3 4])))
```

<a id="step-7-4-5"></a>
<a id="step-7-9-4-5"></a>

**7.9.4.5 解除・再ビルド**　作業を保存し、`% libis begin` から `% libis end` までだけを削除して保存し、再起動します。7.9.4.1で旧版が有効になっていないことを確認します。再ビルド前もこの設定を無効にしてください。`libis_unsetup` は現在のセッションだけに作用します。

<a id="step-7-9-5"></a>

**7.9.5 実行用ファイルのコピー（任意）**

7.9.2 または7.9.3の後、このコンピューターの**新しい**専用フォルダに実行用ファイルだけをコピーできます。再ビルド用のソース一式は残します。ソースの外にある既存の userpath が1つの場合は次を実行します。それ以外は destination に既存の親フォルダの下の新しい絶対パスを指定します。matlab/ だけのコピーでは動作しません。

```matlab
assert(~isempty(userpath) && isfolder(userpath))
destination = fullfile(userpath,'libis');
libis_install(destination)
```

userpath が空または複数の場合は代わりに次を使います。ソース外で書き込み可能な既存の親の下に、新しいフォルダを絶対パスで指定します。Windows の例は C:/work/libis-local です。

```matlab
destination = '/absolute/path/to/libis-local';
libis_install(destination)
```

JVM とローカル MEX が必要です。使用中の MEX、クラス、関数、照合情報、サンプル、試験、告知をコピーします。GMP・MPFR は導入したままにします。既存の場所への上書きや起動設定の変更は行いません。コピーは個人のローカル利用専用です。

旧版の起動設定を外します。自動設定なら[7.9.4](#step-7-9-4)にコピー先だけを指定します。手動なら再起動し、コピー先で[7.9.3](#step-7-9-3)を実行します。最後に[8](#step-8)で確認します。[自作プロジェクト例](samples/matlab/project/README.ja.md)も参照してください。

<a id="step-8"></a>

## 8. MATLAB の計算結果を確認する

MATLAB で使用中の libis ルート（7.5の場合はコピー先）を開きます。cancellation の53・64ビットでの 0 は桁落ちの例です。

```matlab
root = pwd;
disp(trace(multi([1 2;3 4])))
addpath(fullfile(root,'samples','matlab'))
basic
cancellation
```

最初の計算で 5、[桁落ちの例](samples/matlab/cancellation.m)で 128 ビットと 256 ビットの結果がともに 1 なら成功です。[サンプル一覧](samples/README.ja.md)からほかの例も試せます。

<a id="step-9"></a>

## 9. 詳しい使い方

[API](docs/guides/api.ja.md) · [バイナリ形式](docs/guides/binary.ja.md) · [試験](test/README.ja.md) · [コマンドライン](prog/README.ja.md) · [MEX 開発](matlab/BUILD.ja.md)

[開発者用のビルド設定とヘッダー検査](src/README.ja.md#development)

### 利用条件と引用

Copyright (c) 2015-2026 Koichi Kondo

libis の独自部分には MIT License を適用します。教育・研究・商用利用、改変、再配布が可能です。複製物や実質的な部分には著作権表示と許諾表示を保持してください。第三者の条件は別途適用されます。旧版のバイナリと検証用 ZIP の外部配布は保留中です。

libis 独自の MATLAB コードと MEX インターフェースのソースには MIT License が適用されます。この許諾は MathWorks 提供物には適用されません。MATLAB 向けにはソースのみを提供し、MEX は利用者が生成します。

GMP・MPFR は利用者が別途導入します。静的版の libis を使う場合も、両依存先には交換可能な共有ライブラリを推奨します。新規 MEX は両方を直接動的リンクします。

研究で libis を使用した場合は、引用時に使用した版またはコミット ID を添えていただけると幸いです。

[利用・再配布条件](docs/guides/license.ja.md) · [MIT License](LICENSE) · [NOTICE](NOTICE.ja.md) · [THIRD-PARTY](THIRD-PARTY.ja.md) · [CITATION.cff](CITATION.cff)
