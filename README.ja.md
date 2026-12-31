# iSystem Library (libis)

**libis 1.1.0**

[MATLAB Drive で登録済みの版を起動する](matlab/README.ja.md#drive-start)

[English](README.md) · [マニュアル](docs/README.ja.md) · [AI 用ガイド](docs/guides/ai.ja.md) · [オンライン C API](https://amath-doshisha.github.io/libis/)

libis は多倍長計算、区間演算、連立一次方程式、固有値計算のための C・MATLAB ライブラリです。

<!-- LIBIS:SELECTION -->
**Release**

提供対象 · `2f1ab022fa09c1c9539a3df672ec763a2afee7af`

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

指定がなければリポジトリ直下で実行します。macOS・Linux は端末、UCRT64・CLANG64 は対応する MSYS2 シェル、MSVC は Developer PowerShell を使います。コードの先頭に `libis('start')` と書きます。毎回自動起動したい場合だけ、自分の startup.m にも同じ1行を書いてください。導入処理は startup.m を編集しません。旧登録は利用者自身で整理してください。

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

端末では目的に合う1コマンドを選びます。手動の場合は直接[7.9](#step-7-9)へ進みます。

手順3と[環境別の準備](matlab/README.ja.md#build-from-source)を済ませ、Python 3.9 以上と JVM 有効の MATLAB を用意します。作業を保存して他の MATLAB を閉じ、ソース直下で**1行だけ**実行します。端末の setup・build・update は、選択した MATLAB からリリース番号を自動取得します。明示する場合は --release、次に環境変数 LIBIS_MATLAB_STABLE が優先されます。複数の MATLAB がある場合は --matlab で実行ファイルを指定できます。ソース直下で `libis('setup')` を実行し、コピー先を選びます。**userpath 直下の libis.m と libis.json は確認なしで上書きされます。** 必要な旧ファイルは先に退避してください。

コードの先頭に `libis('start')` と書きます。毎回自動起動したい場合だけ、自分の startup.m にも同じ1行を書いてください。導入処理は startup.m を編集しません。旧登録は利用者自身で整理してください。

- `libis('start')` — 現在の MATLAB で使える最新版を起動
- `libis('start','1.1.0')` — 今回だけ指定版を起動
- `libis('status')` — 現在の状態を確認
- `libis('stop')` — multi 変数を保存・消去してから解除

ソース直下でも登録先が優先されます。登録がない場合はローカルビルドを使います。明示選択にはソース直下で `libis('start',destination)` に絶対パスを渡します。別プロセスでの診断はソース直下で `libis('status','auto')` を実行します。

画面を開く場合は `--gui`、端末で対話する場合は `--console`、確認後に終了する場合は `--batch` を選びます。

MATLAB でソース直下を開き、`libis` または `help libis` で使い方を確認できます。以下は端末コマンドの代わりに使う例です。目的に合う1行だけを実行します。環境名と版は使用環境に合わせます。

```matlab
libis('setup','macos-brew')
libis('setup','macos-brew','overwrite')
libis('start')
libis('copy')
libis('install')
```

[名前の競合](matlab/README.ja.md#compatibility)

`libis('start')` と `libis('build',...)` の有効化処理では、今回一時的に追加した `setup/` を終了時に検索パスから外します。計算用のパスは残ります。

MATLAB 起動前に入力検査で停止した場合は[照合一覧の確認と再実行](matlab/README.ja.md#input-checks)を参照してください。

<a id="step-7-2"></a>

**7.2 初回の自動生成・導入**

| 用途 | 入口 | 自動起動 |
|---|---|---|
|libis|setup|userpath/libis.json|
| 承認済み共有版の管理 | `setup/` の `install_libis`、`update_libis`、`promote_libis`、`rollback_libis`、`uninstall_libis` | 専用の LocalDir と StartupFile を使用。auto/direct は prop.json を参照しない。 |

|環境|一括導入の例|
|---|---|
|macos-brew|`./setup/macos-brew.sh setup --gui`|
|macos|`./setup/macos.sh setup --gui`|
|linux|`./setup/linux.sh setup --gui`|
|windows-ucrt64|`./setup/windows-ucrt64.sh setup --gui`|
|windows-clang64|`./setup/windows-clang64.sh setup --gui`|
|windows-msvc|`.\setup\windows-msvc.ps1 setup --gui`|

macos は Homebrew 不使用、windows-msvc は Developer PowerShell 用です。MSYS2 の2種は実験用です。MATLAB が見つからないときは `--matlab` に実行ファイルの絶対パスを渡します。次の例は上表の起動スクリプトに読み替え、目的に合う1行だけを実行します。


MATLAB ではオプション名に `--` を付けません。旧書式も使用できます。端末では `--` を付けます。

MATLAB ではソース直下で `libis('setup')` を実行します。使用中の MATLAB のリリースを自動取得します。対話時はデスクトップの選択画面か端末で親を指定します。6環境のスクリプトと同様に `libis('copy','parent',folder)` で親、`dest` で最終先を指定できます。オプションと値は別引数にします。`overwrite` は setup、copy、install 専用です。`check` は事前検査、`dry-run` は引数確認のみです。

**コピー先の選択**　この段落のオプションは端末表記です。6環境の `setup`・`copy`・`install` は、親フォルダを選ぶとその下の `libis/1.1.0` に導入します。既に `libis` またはその下の同じ版を選んだときは重ねて付けません。`--gui` はフォルダ選択画面を開きます。画面が使えない場合と通常の端末実行では絶対パスを入力します。Enter は MATLAB の userpath、q は中止です。パスを指定しない場合、`--batch` と MATLAB -batch では確認なしで `userpath/libis/1.1.0` を使います。

**端末で親フォルダを指定する場合は `--parent` を使います。** macOS ではソース直下で次のどちらかを実行します。1行目は `~/Documents/MATLAB/libis/1.1.0`、2行目は `~/MATLAB-Drive/libis/1.1.0` が導入先です。既存の親フォルダを指定してください。

```sh
./setup/macos-brew.sh setup --batch --parent "$HOME/Documents/MATLAB" --check
./setup/macos-brew.sh setup --batch --parent "$HOME/MATLAB-Drive/libis" --check
```

`--check` は事前検査だけを行います。表示された `Copy destination` を確認し、同じ行から `--check` を外して導入します。両方に導入した場合、最後に成功した `setup` の選択が有効になります。

**最終フォルダを直接指定する場合**は `--parent` の代わりに `--dest "$HOME/MATLAB-Drive/libis/1.1.0"` のように指定します。版番号は自動で付きません。既定以外の場所での更新・削除には同じ最終パスを指定します。`Not a recognizable libis runtime copy.` と表示されたら、親フォルダを `--dest` に渡していないか確認してください。親フォルダ内の既存ファイルを削除する必要はありません。

最後に成功した setup または select が libis.json の root を選択します。ローカルと MATLAB Drive に別々のコピーを保持できます。番号付きなら選択した親の下だけで開発版を含む最新の互換版を選び、番号なしなら指定先を使います。copy と install は選択を変更しません。同じコピーへの start は設定を読み直し、起動済みなら再ロードしません。

**既存コピーの切替と削除**　作業を保存し、multi 値を解放して libis('stop') を実行します。ソース直下の対話 MATLAB で次を実行します。folder と destination は絶対パスです。省略すると選択画面または入力待ちになります。

```matlab
libis('select',folder,'check')
libis('select',folder)
libis('purge',destination,'check')
libis('purge',destination)
```

select は番号付きの libis 親または固定コピーを指定します。MATLAB 内の通常の `select` は導入記録、MEX・実行ファイル・依存関係を静的に照合します。検証用 MATLAB は起動しません。同じ設定ならそのまま終了します。変更時は旧設定を控え、select と入力すると userpath/libis.json だけを置換します。再ビルド・再コピーはありません。入口がソースと異なる場合は setup が必要です。

静的検査の成功だけでは実行を保証できません。変更前に実ロードと演算を試す場合は select に MATLAB では `check`、端末では `--check` を指定します。別 MATLAB で検査し、設定を変更しません。切替後は libis('start') と libis('status') で実体を確認するまで旧コピーを残してください。失敗時は作業を保存し、必要なら startup.m の起動行を一時的に外して再起動し、ソース直下で旧フォルダと旧プロファイルを select し直してください。自動で設定は戻りません。

purge は未選択の管理コピー1件の最終フォルダを指定します。他の MATLAB を閉じ、表示された対象を確認してください。purge と入力すると元に戻せない削除を実行します。同期先の削除は他の端末にも反映され得ます。選択中のツリー、導入記録のないコピー、改変されたコピーは削除できません。Linux では使用中の MEX の検査に fuser が必要です。どちらの操作も Enter で取消です。MATLAB の `check`、端末の `--check` は検査のみです。

関数の先頭では `libis('start')`、解除時は `libis('stop')` を使います。どちらも正常時は無表示です。`libis('start','verbose')` と `libis('stop','verbose')` は操作後の状態とパスを `libis('status')` と同じ形式で表示します。解除後も選択先は保持されます。

ソースからローカルビルドを起動すると、フォルダー移動後も `libis` を使えます。`stop` は起動時に追加したソース直下のパスを外します。事前に自分で追加したパスは残ります。

**ヘルプの表示**　ソース直下で設定スクリプトに `help` を付けると、英語で操作と使用例を表示します。`help ja` で日本語、`help ja full` で日本語の全オプションを表示します。`--help` と `-h` も使えます。MATLAB では `libis('help','ja','full')` を使います。

**状態の確認**　`libis('status')` は現在のセッションを表示します。ソース直下の `libis('status','fresh')` と端末の `status --fresh` は別の MATLAB で検査します。

端末の `status` は新しい MATLAB を検査して JSON を出力します。`status --summary` は状態とパスを表示します。`start --selected --summary` は選択したコピーの起動後に同じ形式で表示します。`--summary` は端末専用で `--check` と併用できません。`--verbose` は診断ログ用です。対話型の status は起動した MATLAB 自身を検査します。解除はその MATLAB で `libis('stop')` を実行します。

**端末で導入済みのコピーを切り替える**　ソース直下の対話端末で、次のどちらかを実行します。空白を含む場合は `"$HOME/My Drive/libis"` のように書きます。

```sh
./setup/macos-brew.sh select ~/MATLAB-Drive/libis
./setup/macos-brew.sh select ~/Documents/MATLAB/libis
```

`select PATH` は `select --console --dest PATH` と同じです。操作名の直後に絶対パスを指定します。表示された対象を確認し、引用符なしで `select` と入力して確定します。Enter だけで取り消せます。末尾に `--check` を付けると、選択を変更せずに読み込みを検査します。

**端末での削除**　`purge --check --dest PATH` で対象を確認します。`PATH` は未選択のコピー1件の最終フォルダです。削除するには `purge --console --dest PATH` を実行し、確認画面で引用符なしで `purge` と入力します。Enter だけで取り消せます。

端末の `select` と `purge` は環境確認のために MATLAB を起動します。`--console` でパスを省略すると絶対パスを質問します。確認中に環境や対象が変わった場合は、再度検査してください。

**端末からの起動**　`start` は既定でソースを使います。`start --selected --console` は `userpath/libis.json` の選択先で対話セッションを開きます。`--selected` と `--dest` は併用できません。廃止した `enable` と `disable` は `--dry-run` でも移行方法を表示します。


**コピー先がある場合**　6環境の `setup`、`copy`、`install` は、同じ版なら現在の環境の MEX を上書きします。照合記録・依存リンクは整合性の維持に必要な場合だけ更新し、生成日時だけの差は無視します。版の一致は `matlab/runtime.sha256` の内容で判定します。MATLAB リリース、MEX 拡張子、API が異なる区画と、`libis.m` を除く共通の M ファイルは保持します。


配布ファイルすべてを上書きする場合は、例として `./setup/macos-brew.sh setup --overwrite --gui` を実行します。別の版への置換にもこの指定が必要です。配布元にないファイルは削除しません。対象はローカル実行用コピーです。ソースや承認済み共有版には直接上書きしません。先に `--check` で確認し、他のセッションを閉じてから実行してください。

[環境別の全コマンド](matlab/README.ja.md#platform-commands)

<a id="step-7-3"></a>

**7.3 作成済み MEX の使用**

コピー先の例です。`libis.m` は各版に同梱されます。`matlab/` と `build/` を含む版フォルダを一式で使います。

```text
libis/
└── 1.1.0/
    ├── libis.m
    ├── matlab/
    └── build/
        └── mex-R2026b-mexmaca64-R2018a/
```

MATLAB の現在のフォルダを `libis/1.1.0/` に移し、`which libis -all` で参照先を確認します。`libis('status')` が未起動を示したら `libis('start')` を実行し、`libis_check` で MEX を確認します。別の版に切り替える場合は multi 変数を保存・消去し、`libis('stop')` の後に `libis('start','1.1.0')` のように指定します。フォルダを移動するだけでは使用版は切り替わりません。

|目的|コマンド|
|---|---|
|今回だけ使用|`./setup/macos-brew.sh start --gui`|

<a id="step-7-4"></a>

**7.4 起動方法**

コードの先頭に `libis('start')` と書きます。毎回自動起動したい場合だけ、自分の startup.m にも同じ1行を書いてください。導入処理は startup.m を編集しません。旧登録は利用者自身で整理してください。

<a id="step-7-5"></a>

**7.5 実行用ファイルのコピー**

|目的|コマンド|
|---|---|
|コピーのみ|`./setup/macos-brew.sh copy`|
|コピーのみ（選択は維持）|`./setup/macos-brew.sh install`|

<a id="step-7-6"></a>

**7.6 更新・再生成**

|目的|コマンド|
|---|---|
|生成と再読込のみ|`./setup/macos-brew.sh build --release R2026b --batch`|

既存の未変更コピーを更新する場合は `./setup/macos-brew.sh update --release R2026b --gui`。生成だけなら上の build を使います。

更新前に自分の startup.m の起動行を一時的に外し、作業を保存して再起動します。ソース直下で既定先または指定先の一方を実行してください。

```matlab
libis('update','macos-brew','R2026b')
```

指定先では `update` の第4引数に版フォルダの絶対パスを指定します。

```matlab
libis('update','macos-brew','R2026b',destination)
```

成功後は必要に応じて起動行を戻します。今回だけ明示する場合はソース直下で `libis('start',destination)` を使います。

<a id="step-7-7"></a>

**7.7 設定解除・アンインストール**

自動起動をやめるには、自分の startup.m の起動行を削除します。

|Action|Command|
|---|---|
|解除後にコピーを削除|`./setup/macos-brew.sh uninstall`|

<a id="step-7-8"></a>

**7.8 状態確認・トラブルシューティング**

|目的|コマンド|
|---|---|
|状態確認|`./setup/macos-brew.sh status`|

`--gui` は画面あり、`--console` は端末で対話、`--batch` は画面を開かずに指定した操作を実行します。導入せずに検査するには `--check` を付けます。`--dry-run` は引数表示だけです。既存先の更新範囲は7.2節を参照してください。親フォルダは `--parent`、最終フォルダは `--dest` に絶対パスを指定します。[MATLAB からの操作と復元方法](matlab/README.ja.md#build-from-source)も参照してください。導入後は使用するルートで[手順8](#step-8)へ進みます。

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
|install|copy と同じ。選択先は維持。|
|setup|生成した版、コピー内容と libis.json|
|update|旧版と新版の照合記録|
|select|`libis.json` の選択先と `libis('status')` の使用中のパス|
|purge|退避先と残存ファイル。一部だけ削除された場合は手で削除を続けない。|
|uninstall|退避先、照合記録と残存ファイル|

**MATLAB Drive** ではコピー中に `.MATLABDriveTag` が追加されることがあります。タグ、照合記録、`.pending` を残し、再実行の前に[照合と復旧手順](matlab/README.ja.md#initial-recovery)を確認してください。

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

生成後はそのまま[8](#step-8)へ進みます。再起動後にソース側のビルドを使うには[7.9.3](#step-7-9-3)、実行用コピーを別に作るには[7.9.5](#step-7-9-5)を参照してください。

<a id="step-7-9-3"></a>

**7.9.3** MATLAB を再起動した場合は、使用するルートに移動し、次の手順で作成済みの MEX を読み込みます。作成直後は8へ進みます。

```matlab
root = pwd;
addpath(fullfile(root,'matlab','bin'))
libis_setup('local','R2018a')
libis_check
libis_doctor
```

<a id="step-7-4-1"></a>
<a id="step-7-9-4-1"></a>
<a id="step-7-4-2"></a>
<a id="step-7-9-4-2"></a>
<a id="step-7-4-3"></a>
<a id="step-7-9-4-3"></a>
<a id="step-7-4-4"></a>
<a id="step-7-9-4-4"></a>
<a id="step-7-4-5"></a>
<a id="step-7-9-4-5"></a>
<a id="step-7-9-4"></a>

**7.9.4 任意の自動起動**　setup 後に希望する場合だけ、利用者自身が startup.m に次の1行を追加します。解除時はその行だけを削除します。

```matlab
libis('start')
```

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

再起動後にコピー先の直下で[7.9.3](#step-7-9-3)、[8](#step-8)の順に実行します。`libis_install` は選択先を変更しません。自動起動する場合は先にソース直下の `setup` 操作で管理コピーを導入・選択し、[7.9.4](#step-7-9-4)に進みます。[自作プロジェクト例](samples/matlab/project/README.ja.md)も参照してください。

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
