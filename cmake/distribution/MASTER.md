# Using master

[日本語版](MASTER.ja.md)

Use the C kits listed for this revision. Evaluation kits marked `hold` are for local use only. [Download and revision](../../README.md). Prepare C11, Python 3.9+, CMake 3.21+ (optional for direct linking) and matching GMP and MPFR development libraries. Stop on errors.

## Prerequisites

|Host|Install|Check|
|---|---|---|
|macOS|Xcode Command Line Tools, Python 3.9+, CMake, GMP, MPFR (see [3.1](../../README.md#step-3-1))| `clang --version`, `cmake --version`, `echo "$GMP_ROOT $MPFR_ROOT"` |
|Ubuntu / Debian| `sudo apt install python3 cmake ninja-build build-essential clang libgmp-dev libmpfr-dev` | `clang --version`, `dpkg-query -W libgmp-dev libmpfr-dev` |
|MSYS2 UCRT64 / CLANG64|Use the [pacman commands](../../README.md#windows) for the selected shell, including Python|`echo "$MSYSTEM"`, `pacman -Q \| grep -E 'gmp|mpfr'`|
|Windows x64|Visual Studio 2022 C++ tools, Python 3.9+, CMake, Ninja, vcpkg. Set VCPKG_ROOT in Developer PowerShell and run `vcpkg install gmp:x64-windows mpfr:x64-windows`|`where.exe cl`, `vcpkg list`, `python --version`|

Check `cmake --version`, `ninja --version` if applicable and `python3 --version`. Add DLLs to PATH on Windows. Work outside the checkout with matching compiler, CPU and ABI.

<a id="macos-source"></a>

### macOS without Homebrew

Install the macOS application from [CMake](https://cmake.org/download/) in Applications. In a separate terminal, download [GMP](https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz) and [MPFR](https://ftp.gnu.org/gnu/mpfr/mpfr-4.2.2.tar.xz) into an empty working directory and change to it. Use a fresh prefix for your CPU. Adjust both exports if $HOME/local contains another installation. Stop at any failure, especially make check.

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

Return to [step 3.1.4](../../README.md#step-3-1-4) in the original terminal.

## Choose one shell

Before configuring, run the appropriate check at the root. Use python on Windows.

- Development and method III: `python3 -B cmake/distribution/master.py verify --source`. For an explicitly source-only delivery use `--source-only`. Neither checks binaries.
- For I or II, use one revision for the headers and archive. Confirm that both verify and detect list your exact target. A file on disk alone does not establish availability.

- Methods I and II: `python3 -B cmake/distribution/master.py verify`. Use only passing targets. Use III if unavailable. Obtain a fresh copy on unexpected mismatches.

Use verify --source for III. Require a successful full verify and an exact listed target for I/II. Never regenerate the manifest as a consumer.

- macOS arm64 supports /usr/bin/clang, gcc-16 and Homebrew llvm/bin/clang. For Universal use [dedicated dependencies](../../lib/README.md) and quote the full `-DCMAKE_OSX_ARCHITECTURES=arm64;x86_64` option for every configuration.
- Use CC=clang on Linux or method III for GCC. Use CC=gcc for UCRT64 and CC=clang for CLANG64. Choose the exact [target](targets.txt) from detect or use III.
- Repeat `--cmake-arg=-DGMP_ROOT=/path` and similar settings for MPFR_ROOT and the toolchain in detect and build. Pass the same -D settings to your application.

Examples below use III. For I and II remove --source from detect after verification. Stop on corrupt or inconsistent records. Only confirmed unavailability permits fallback.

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

Select Ninja or Visual Studio. For clang-cl choose the corresponding toolset.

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

Both generators

```powershell
$flags = @($opt | ForEach-Object { "--cmake-arg=$_" })
python -B $tool detect --source @flags
```

## Run exactly one route

For I and II substitute the detected target name.

<a id="method-1"></a>

### I. In place

```sh
target=macos/arm64/appleclang
cmake -S project -B app -G Ninja -DCMAKE_BUILD_TYPE=Release -DLIBIS_INCLUDE="$root/include" -DLIBIS_ARCHIVE="$root/lib/$target/libis.a"
```

```powershell
$target = "windows/x64/msvc"
cmake -S project -B app @opt "-DLIBIS_INCLUDE=$root/include" "-DLIBIS_ARCHIVE=$root/lib/$target/libis.lib"
```

<a id="method-2"></a>

### II. Copy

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

### III. Build from source

Keep the source tree intact, including CMakeLists.txt, cmake/ with licenses/, samples/, LICENSE, both NOTICE and THIRD-PARTY editions, src/ and include/. Method III needs no prebuilt libraries. Keep the lib/ directory for source-only verification. Use a fresh destination. The Release static build stages a CMake installation and checks public headers before moving it into place. Legacy make -C src install does not install a CMake package.

```sh
python3 -B "$tool" build "$work/installed" --cmake-arg=-GNinja &&
cmake -S project -B app -G Ninja -DCMAKE_BUILD_TYPE=Release -DLIBIS_PREFIX="$work/installed"
```

```powershell
python -B $tool build "$work/installed" @flags
if ($LASTEXITCODE) { throw "Install failed" }
cmake -S project -B app @opt "-DLIBIS_PREFIX=$work/installed"
```

## First program

```sh
cmake --build app --config Release --verbose
ctest --test-dir app -C Release -V --no-tests=error
```

Expect `difference = 1`. Diagnostics report source identity (src/ content for III), archive SHA-256 and header and runtime dependency versions.

## Using libis in your own project

Update project/check.cmake when editing project/main.c. For a separate method III project save the following as CMakeLists.txt beside main.c.

```cmake
cmake_minimum_required(VERSION 3.21)
project(my_calculation C)
find_package(libis CONFIG REQUIRED)
add_executable(my_calculation main.c)
target_link_libraries(my_calculation PRIVATE libis::libis)
```

Run `cmake -S . -B build -Dlibis_DIR="/absolute/path/to/installed/lib/cmake/libis"` then `cmake --build build --config Release`. For I and II use the generated project and dependency settings. Use a new build tree when changing prefixes.

## Direct link without CMake (I and II)

Select a target first. For II point inc to the copied include and archive to the copied lib/libis.a.

```sh
inc="$PWD/include"
archive="$PWD/lib/$target/libis.a"
"$CC" -std=c11 -I"$inc" -I"$MPFR/include" -I"$GMP/include" cmake/distribution/client/main.c "$archive" -L"$MPFR/lib" -L"$GMP/lib" -lmpfr -lgmp -lm -o my_program
./my_program
```

Developer PowerShell. For II adjust inc and archive. Use clang-cl instead of cl for clang-cl targets.

```powershell
$d = "$env:VCPKG_ROOT/installed/x64-windows"
$env:Path = "$d/bin;$env:Path"
$inc = "$PWD/include"
$archive = "$PWD/lib/windows/x64/msvc/libis.lib"
cl /std:c11 /MD /utf-8 "/I$inc" "/I$d/include" cmake/distribution/client/main.c $archive /Fe:my_program.exe /link "/LIBPATH:$d/lib" mpfr.lib gmp.lib
.\my_program.exe
```

### Direct linking by platform

From the root choose matching compiler, dependencies and verified archive. Set the shell variables as follows.

|Host|Settings|
|---|---|
|Apple Silicon| `CC=/usr/bin/clang; target=macos/arm64/appleclang; GMP="$GMP_ROOT"; MPFR="$MPFR_ROOT"` |
|Linux x86_64 or AArch64|`CC=clang; target=linux/$(uname -m)/clang; GMP=/usr; MPFR=/usr`|
|MSYS2 UCRT64| `CC=gcc; target=windows/x64/ucrt64; GMP=/ucrt64; MPFR=/ucrt64` |
|MSYS2 CLANG64| `CC=clang; target=windows/x64/clang64; GMP=/clang64; MPFR=/clang64` |
|MSVC / clang-cl|Use Developer PowerShell above. For clang-cl change both the compiler and archive directory.|

On Windows run `python -B cmake/distribution/master.py dlls ./my_program.exe` immediately after linking. Verify DLL resolution before running.

## Upgrade, rollback and removal

Use a new extraction (I), copy (II) or install prefix (III). Never overwrite an existing destination. Resolve failures before retrying at an unused path.

Keep the previous prefix and executable. Relink in a new app directory. Restore previous paths to roll back. Remove only unused dedicated folders and retain custom sources and shared dependencies.

|Method|Diagnose|Update and roll back|Remove|
|---|---|---|---|
|I|verify and detect in the checkout|Switch trees and relink against the former path to revert|Unused checkout|
|II and III|`python3 -B cmake/distribution/master.py doctor "/path/to/prefix"`|Install separately and switch the prefix back to revert|Unused dedicated prefix|

doctor checks the archive, headers and III CMake configuration. On Windows use python. Preserve shared dependencies.

## Reproducing a standalone project and direct link

Run `python3 -B cmake/distribution/master.py starter ../my_project` from the root. Follow its generated README.

For I replace TARGET below. For II append `--prefix /absolute/path/to/copy`. Use python on Windows.

```sh
python3 -B cmake/distribution/master.py direct TARGET ../my_program_build
```

|TARGET|CC and dependencies|
|---|---|
|macos/arm64/appleclang|/usr/bin/clang, Homebrew settings below|
|macos/arm64/gcc|gcc-16, Homebrew|
|macos/arm64/llvm|Absolute Homebrew llvm/bin/clang path, Homebrew|
|macos/universal2/appleclang|/usr/bin/clang, [Universal dependencies](../../lib/README.md)|
|linux/x86_64/clang|clang, system development packages|
|linux/aarch64/clang|clang, system development packages|
|windows/x64/msvc|cl, Developer PowerShell and vcpkg|
|windows/x64/clang-cl|clang-cl, Developer PowerShell and vcpkg|
|windows/x64/ucrt64|gcc, UCRT64 shell|
|windows/x64/clang64|clang, CLANG64 shell|

For Homebrew use `export GMP_ROOT="$(brew --prefix gmp)" MPFR_ROOT="$(brew --prefix mpfr)"`. Use a fresh destination and check difference = 1. Change both prefix and build directory after compiler or dependency updates.

## Standalone installation diagnostics

For II and III run the following at the prefix without the original checkout. You still need Python, CMake, compiler and dependencies.

```sh
python3 -B diagnostic/selftest.py -GNinja
```

Supply -DGMP_ROOT and -DMPFR_ROOT if needed. Check resolved paths, runtime versions, example and PASS. Compare method II against the kit's original versions.

direct also accepts --cmake-arg=-DGMP_ROOT=/path, --cmake-arg=-DMPFR_ROOT=/path and toolchain settings.

## Checking extracted and installed files

First run `python3 -B cmake/distribution/master.py check --files`. It compares against DELIVERY.json. Supply an independent receipt via --receipt. Keep custom files outside. Diagnostic --c and --matlab skip whole-tree validation.

Method III checks inputs before building and runs diagnostics for native installs. Inspect providers in libis-info.json for headers, runtime versions and loaded libraries.

For your own method III program, see [6.1](../../README.md#step-6-1)–[6.5](../../README.md#step-6-5). Set GMP_ROOT and MPFR_ROOT before using the Apple Silicon row.
