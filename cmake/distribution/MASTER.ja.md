# master からの導入

[English](MASTER.md)

この版の一覧にある C 静的版を使用します。`hold` の検証用 ZIP はローカル専用です。 [取得・版確認](../../README.ja.md)。C11、Python 3.9+、CMake 3.21+ が基本。直接リンクでは CMake は不要。対応する GMP・MPFR の開発版を用意する。失敗時は後続コマンドに進まない。

## 準備

|環境|用意するもの|確認|
|---|---|---|
|macOS|Xcode Command Line Tools, Python 3.9+, CMake, GMP, MPFR (参照 [3.1](../../README.ja.md#step-3-1))| `clang --version`, `cmake --version`, `echo "$GMP_ROOT $MPFR_ROOT"` |
|Ubuntu / Debian| `sudo apt install python3 cmake ninja-build build-essential clang libgmp-dev libmpfr-dev` | `clang --version`, `dpkg-query -W libgmp-dev libmpfr-dev` |
|MSYS2 UCRT64 / CLANG64|Python を含む[各シェルの pacman 手順](../../README.ja.md#windows)を実行| `echo "$MSYSTEM"`, `pacman -Q \| grep -E 'gmp|mpfr'` |
|Windows x64|Visual Studio 2022 C++ tools, Python 3.9+, CMake, Ninja, vcpkg。Developer PowerShell で VCPKG_ROOT を設定し `vcpkg install gmp:x64-windows mpfr:x64-windows` | `where.exe cl`, `vcpkg list`, `python --version` |

各環境で `cmake --version`、Ninja の場合は `ninja --version`、シェルでは `python3 --version` を確認。Windows は DLL の場所を PATH に追加。作業先はリポジトリ外に新設し、コンパイラ・CPU・ABI を統一する。

<a id="macos-source"></a>

### macOS で Homebrew を使わずに導入する

[CMake](https://cmake.org/download/) の macOS アプリを「アプリケーション」に入れます。別の端末で作業します。空の作業フォルダに [GMP](https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz) と [MPFR](https://ftp.gnu.org/gnu/mpfr/mpfr-4.2.2.tar.xz) をダウンロードし、そこに移動します。使用する CPU 専用の新しい導入先を用意し、$HOME/local が使用中なら両方の設定を変更します。make check を含め、失敗時は次に進みません。

```sh
export PATH="/Applications/CMake.app/Contents/bin:$PATH"
export GMP_ROOT="$HOME/local"
export MPFR_ROOT="$HOME/local"
tar xf gmp-6.3.0.tar.xz
cd gmp-6.3.0
./configure --prefix="$GMP_ROOT" --enable-shared
make -j4
make check
make install
cd ..
tar xf mpfr-4.2.2.tar.xz
cd mpfr-4.2.2
./configure --prefix="$MPFR_ROOT" --with-gmp="$GMP_ROOT" --enable-shared
make -j4
make check
make install
```

元の端末で[手順3.1.4](../../README.ja.md#step-3-1-4)に戻ります。

## 共通設定

リポジトリ直下で、CMake を動かす前に次のいずれかを実行する。Windows では python3 を python に読み替える。

- **この開発版と方式 III** — `python3 -B cmake/distribution/master.py verify --source` で入力を確認する。ソースのみと明記された配布では `--source-only` に替える。これらはバイナリを検証しない。
- 方式 I・II では同じ版のヘッダーと静的ライブラリを使う。verify の合格一覧と detect の判定の両方で対象を確認する。ファイルが残っているだけでは利用できない。

- **方式 I・II** — `python3 -B cmake/distribution/master.py verify` を実行し、合格した一覧に自分の対象がある場合だけ利用する。未提供なら方式 III。想定外の不一致は再取得して確認する。

利用者は台帳を再生成しない。

- macOS arm64 は /usr/bin/clang、gcc-16、Homebrew の llvm/bin/clang を選択。Universal は [専用の依存先](../../lib/README.ja.md) と `-DCMAKE_OSX_ARCHITECTURES=arm64;x86_64` を全構成に指定。アーキテクチャの引数全体を引用符で囲む。
- Linux は CC=clang、GCC は III。MSYS2 は UCRT64 で CC=gcc、CLANG64 で CC=clang。detect の[対象名](targets.txt)をそのまま使い、一致しなければ III を選ぶ。
- 追加設定は detect と build に `--cmake-arg=-DGMP_ROOT=/path` 等を繰り返し、アプリの cmake にも同じ -D 設定を渡す。MPFR_ROOT なども同様に指定する。

次の設定例は方式 III 用。**I・II は上記の verify に合格してから、detect の --source を外す。** 台帳があるのに検査できない場合は破損または版の不一致として停止する。台帳で提供対象外と確認できる場合だけ自動的に III を案内する。

### macOS / Linux / MSYS2

```sh
root="$PWD"
work="$HOME/libis-work-01"
mkdir "$work" && cd "$work" || exit 1
tool="$root/cmake/distribution/master.py"
export CC=clang
python3 -B "$tool" detect --source --cmake-arg=-GNinja
python3 -B "$tool" example project
```

### Windows Developer PowerShell

Ninja と Visual Studio のいずれかを選ぶ。clang-cl は Ninja で実行ファイルを選ぶか、導入済みなら Visual Studio に -T ClangCL を追加する。

```powershell
$root = (Get-Location).Path
$work = "$HOME/libis-work-01"
New-Item -ItemType Directory -Path $work -ErrorAction Stop
Set-Location $work
$tool = "$root/cmake/distribution/master.py"
$env:Path = "$env:VCPKG_ROOT/installed/x64-windows/bin;$env:Path"
$deps = @("-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake","-DVCPKG_TARGET_TRIPLET=x64-windows")
python -B $tool example project
```

Ninja

```powershell
$opt = @("-GNinja","-DCMAKE_C_COMPILER=cl") + $deps
```

Visual Studio

```powershell
$opt = @("-GVisual Studio 17 2022","-Ax64") + $deps
```

共通

```powershell
$flags = @($opt | ForEach-Object { "--cmake-arg=$_" })
python -B $tool detect --source @flags
```

## I〜III の一つだけを実行

I・II は detect の結果に target を置き換える。使用するシェルの例だけを実行する。

<a id="method-1"></a>

### I 直接

```sh
target=macos/arm64/appleclang
cmake -S project -B app -G Ninja -DCMAKE_BUILD_TYPE=Release -DLIBIS_INCLUDE="$root/include" -DLIBIS_ARCHIVE="$root/lib/$target/libis.a"
```

```powershell
$target = "windows/x64/msvc"
cmake -S project -B app @opt "-DLIBIS_INCLUDE=$root/include" "-DLIBIS_ARCHIVE=$root/lib/$target/libis.lib"
```

<a id="method-2"></a>

### II コピー

```sh
target=macos/arm64/appleclang
python3 -B "$tool" copy "$target" "$work/copy" &&
cmake -S project -B app -G Ninja -DCMAKE_BUILD_TYPE=Release -DLIBIS_INCLUDE="$work/copy/include" -DLIBIS_ARCHIVE="$work/copy/lib/libis.a"
```

```powershell
$target = "windows/x64/msvc"
python -B $tool copy $target "$work/copy"
if ($LASTEXITCODE) { throw "Copy failed" }
cmake -S project -B app @opt "-DLIBIS_INCLUDE=$work/copy/include" "-DLIBIS_ARCHIVE=$work/copy/lib/libis.lib"
```

<a id="method-3"></a>

### III ソースから

ソース一式を保持する。CMakeLists.txt、cmake/（licenses/ を含む）、samples/、LICENSE、日英の NOTICE と THIRD-PARTY、src/、include/ が必要。方式 III は既製の静的ライブラリを使わない。ソースのみの構成を検査するときも lib/ ディレクトリは残す。新しい導入先を指定する。Release の静的版をビルドし、CMake で一時フォルダに導入して公開ヘッダーを確認後、指定先へ移す。従来の make -C src install では CMake パッケージは導入されない。

```sh
python3 -B "$tool" build "$work/installed" --cmake-arg=-GNinja &&
cmake -S project -B app -G Ninja -DCMAKE_BUILD_TYPE=Release -DLIBIS_PREFIX="$work/installed"
```

```powershell
python -B $tool build "$work/installed" @flags
if ($LASTEXITCODE) { throw "Install failed" }
cmake -S project -B app @opt "-DLIBIS_PREFIX=$work/installed"
```

## 自作コード

```sh
cmake --build app --config Release --verbose
ctest --test-dir app -C Release -V --no-tests=error
```

計算結果は `difference = 1`。診断では libis の作成元（III は src/ の内容識別子）、単体の SHA-256、依存先のヘッダー版・実行時版・リンク先を確認する。構成先と導入記録も照合する。project/main.c の期待値を変更したら project/check.cmake も更新する。

## 自分のプロジェクトに組み込む

`project/main.c` を編集する場合は `project/check.cmake` の期待値も更新する。別プロジェクトで方式 III を使う場合は次の CMakeLists.txt と main.c を同じフォルダに置く。

```cmake
cmake_minimum_required(VERSION 3.21)
project(my_calculation C)
find_package(libis CONFIG REQUIRED)
add_executable(my_calculation main.c)
target_link_libraries(my_calculation PRIVATE libis::libis)
```

`cmake -S . -B build -Dlibis_DIR="/absolute/path/to/installed/lib/cmake/libis"`、`cmake --build build --config Release` の順に実行する。方式 I・II には CMake パッケージがないため、生成した project の CMakeLists.txt と同梱の依存先設定を使う。インストール先を変えたら新しいビルド先を使う。

## CMake を使わない I・II

展開先からの例。事前に対象を選ぶ。II は copy 実行後に inc をコピー先/include、archive をコピー先/lib/libis.a に変更。MPFR と GMP に対応する導入先を設定する。macOS は `MPFR=$(brew --prefix mpfr)` と `GMP=$(brew --prefix gmp)`、Debian は /usr、MSYS2 は /ucrt64 または /clang64 が例。

```sh
inc="$PWD/include"
archive="$PWD/lib/$target/libis.a"
"$CC" -std=c11 -I"$inc" -I"$MPFR/include" -I"$GMP/include" cmake/distribution/client/main.c "$archive" -L"$MPFR/lib" -L"$GMP/lib" -lmpfr -lgmp -lm -o my_program
./my_program
```

Developer PowerShell。II は inc と archive をコピー先に変更。clang-cl の場合は cl を clang-cl に替える。

```powershell
$d = "$env:VCPKG_ROOT/installed/x64-windows"
$env:Path = "$d/bin;$env:Path"
$inc = "$PWD/include"
$archive = "$PWD/lib/windows/x64/msvc/libis.lib"
cl /std:c11 /MD /utf-8 "/I$inc" "/I$d/include" cmake/distribution/client/main.c $archive /Fe:my_program.exe /link "/LIBPATH:$d/lib" mpfr.lib gmp.lib
.\my_program.exe
```

### 直接リンク時の環境別設定

リポジトリ直下から実行する。まず対象環境と同じコンパイラ、依存先、確認済み単体を選ぶ。上のシェル例で使用する変数の設定例を示す。

|環境|設定|
|---|---|
|Apple Silicon| `CC=/usr/bin/clang; target=macos/arm64/appleclang; GMP="$GMP_ROOT"; MPFR="$MPFR_ROOT"` |
|Linux x86_64 または AArch64| `CC=clang; target=linux/$(uname -m)/clang; GMP=/usr; MPFR=/usr` |
|MSYS2 UCRT64| `CC=gcc; target=windows/x64/ucrt64; GMP=/ucrt64; MPFR=/ucrt64` |
|MSYS2 CLANG64| `CC=clang; target=windows/x64/clang64; GMP=/clang64; MPFR=/clang64` |
|MSVC / clang-cl|上の Developer PowerShell 例を使用。clang-cl はコンパイラと単体のフォルダ名を共に clang-cl に変更する。|

Windows はリンク直後に `python -B cmake/distribution/master.py dlls ./my_program.exe` を実行する。dumpbin、llvm-objdump、objdump のいずれかが必要。プログラムのフォルダ、System32、PATH から依存 DLL を再帰的に探す。重複候補を確認し、最後に実行して実際のロードを確認する。動的に追加される DLL は別途確認する。

## 更新・復帰・削除

I は新しい展開先、II は別のコピー先、III は新しいインストール先を使用。II・III は既存の保存先を上書きしない。失敗時は原因を解消し同じ未作成のパスで再試行できる。以前の実行ファイルとソースを残し、新しい場所でアプリをビルドする。戻すには旧パスで再ビルドする。参照がなくなった専用の展開先・コピー先・導入先だけを削除し、共有依存先と編集したソースは残す。

旧版の配置先と実行ファイルを残し、新規の app で再リンクする。復帰時は元の参照先に戻す。参照のなくなった専用フォルダだけを削除し、自作ソースや共有依存先を保持する。

|方式|現在の診断|更新と復帰|削除対象|
|---|---|---|---|
|I|取得先で verify と detect|新しい展開先に切り替え、復帰時は旧パスで再リンク|不要な専用展開先|
|II・III|`python3 -B cmake/distribution/master.py doctor "/path/to/prefix"`|別の導入先を作り、doctor で版とハッシュを照合。移動後も新しいビルド先で再構成して計算と診断を実行する。|不要な専用 prefix と専用ビルド先|

doctor は単体・ヘッダー・方式 III の CMake 設定の有無を確認する。Windows では python3 を python に置き換える。共有のライブラリや利用者のソースは削除しない。

## 自作プロジェクトと直接リンクの再現

リポジトリ直下で `python3 -B cmake/distribution/master.py starter ../my_project` を実行し、生成先 README.md に従う。実数、複素数、区間、行列の例を含む。旧ビルド先は再利用しない。

方式 I は次の TARGET を表の値に置き換える。方式 II は末尾に `--prefix /absolute/path/to/copy` を追加する。Windows は python を使用する。既存の CC を確認し、表と一致させる。直接リンクは CMake を呼び出さない。実行前に検証済みの対象を選ぶ。

```sh
python3 -B cmake/distribution/master.py direct TARGET ../my_program_build
```

|TARGET|CC と依存先|
|---|---|
|macos/arm64/appleclang|/usr/bin/clang、下記 Homebrew 設定|
|macos/arm64/gcc|gcc-16、同下|
|macos/arm64/llvm|Homebrew llvm/bin/clang の絶対パス、同下|
|macos/universal2/appleclang|/usr/bin/clang、[Universal の両依存先](../../lib/README.ja.md)を設定|
|linux/x86_64/clang|clang、標準開発パッケージ|
|linux/aarch64/clang|clang、標準開発パッケージ|
|windows/x64/msvc|cl、Developer PowerShell と vcpkg|
|windows/x64/clang-cl|clang-cl、Developer PowerShell と vcpkg|
|windows/x64/ucrt64|gcc、UCRT64 シェル|
|windows/x64/clang64|clang、CLANG64 シェル|

Homebrew は `export GMP_ROOT="$(brew --prefix gmp)" MPFR_ROOT="$(brew --prefix mpfr)"`。新規出力先を指定し、difference = 1 を確認する。依存先やコンパイラを更新した場合は別の prefix と新しいビルド先を使う。

## 導入先だけで診断する

方式 II・III では元の配布物を閉じ、導入先で次を実行する。Python、CMake、コンパイラ、外部依存先は必要。

```sh
python3 -B diagnostic/selftest.py -GNinja
```

必要なら -DGMP_ROOT と -DMPFR_ROOT を指定する。CMake の検出先、実行時の版、計算例と PASS を確認する。方式 II はキット作成時の版とも照合する。方式 III の doctor は元の依存先の変更も報告する。外部依存先の移動時は新しいパスで自己診断し、ABI や版の変更時は新しい導入先に再構築して再リンクする。旧版は新しい環境を確認するまで保持する。

direct でも --cmake-arg=-DGMP_ROOT=/path、--cmake-arg=-DMPFR_ROOT=/path、--cmake-arg=-DCMAKE_C_COMPILER=/path が使える。Windows の vcpkg では VCPKG_ROOT または --cmake-arg=-DVCPKG_INSTALLED_DIR=インストール先 を指定する。リンク方式を固定する場合は --cmake-arg=-DLIBIS_DEPENDENCY_LINKAGE=SHARED または STATIC と両方の ROOT または LIBRARY を指定する。Linux は各 ROOT の lib/対象CPU-linux-gnu も検索する。Windows の .lib 判別には llvm-nm、dumpbin、nm のいずれかが必要。CMake 自体や任意のツールチェーンファイルは direct から実行しない。

## 展開直後と導入後の照合

最初に `python3 -B cmake/distribution/master.py check --files` を実行する。比較は配布内部の DELIVERY.json を基準に行う。外部の照合票があれば --receipt で指定する。独自ファイルは展開先の外に置く。診断専用の --c と --matlab は全配布物の照合を省略する。

方式 III はビルド前に入力を確認し、ネイティブ導入時に自己診断を実行する。libis-info.json の providers にヘッダーと実行時の版、リンク先、実際の読み込み先を記録する。クロスビルドの実行確認はターゲット側で行う。direct では -DGMP_LIBRARY と -DMPFR_LIBRARY で Unix 系のライブラリ実体も指定できる。Windows の MSVC 系は GMP_ROOT と MPFR_ROOT の各 include と lib を優先し、未指定時は vcpkg から探す。

方式 III の自作プログラムの直接コンパイルと CMake の例は [6.1](../../README.ja.md#step-6-1)–[6.5](../../README.ja.md#step-6-5) を参照。Apple Silicon の表を使う前に GMP_ROOT と MPFR_ROOT を設定する。
