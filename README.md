# iSystem Library (libis)

[日本語版](README.ja.md) · [Manual](docs/README.md) · [AI guide](docs/guides/ai.md) · [Online C API](https://amath-doshisha.github.io/libis/)

libis provides multiple-precision arithmetic, interval operations, linear solvers and eigenvalue routines for C and MATLAB.

<!-- LIBIS:SELECTION -->
**Release**

Selected binaries · `b718f42e76b90f16683cd33d1edabf830802a1ce`

[C kits](lib/PACKAGES.md) · macos/arm64/appleclang, macos/arm64/gcc, macos/arm64/llvm, macos/universal2/appleclang
Build MEX locally from source.

|Omitted|Status and reason|Tested|Alternative|
|---|---|---|---|
|linux/aarch64/clang|unbuilt · Build and test on native hardware after publication. Use route III.|No|III|
|linux/x86_64/clang|unbuilt · Build and test on native hardware after publication. Use route III.|No|III|
|mexa64|excluded · MATLAB source only. Build MEX locally.|No|Build MEX|
|mexmaca64|excluded · MATLAB source only. Build MEX locally.|No|Build MEX|
|mexmaci64|excluded · MATLAB source only. Build MEX locally.|No|Build MEX|
|mexw64|excluded · MATLAB source only. Build MEX locally.|No|Build MEX|
|windows/x64/clang-cl|unbuilt · Build and test on native hardware after publication. Use route III.|No|III|
|windows/x64/clang64|unbuilt · Build and test on native hardware after publication. Use route III.|No|III|
|windows/x64/msvc|unbuilt · Build and test on native hardware after publication. Use route III.|No|III|
|windows/x64/ucrt64|unbuilt · Build and test on native hardware after publication. Use route III.|No|III|
<!-- LIBIS:USAGE -->

Check the target list above or the development registry before choosing a route. If only macOS kits are supplied, build from source on Windows and Linux using route III.

<a id="step-1"></a>

## 1. Choose your path

|Goal|Steps|
|---|---|
|C from source|[2](#step-2) → [3](#step-3) → [4](#step-4) → [5](#step-5) → [6](#step-6)|
|Prebuilt C kit|[2](#step-2) → [3](#step-3) → [4](#step-4) → [6](#step-6)|
|MATLAB|[2](#step-2) → [3](#step-3) → [7](#step-7) → [8](#step-8)|

**Quick links**

- [3.1 macOS](#step-3-1) · [3.2 Ubuntu / Debian](#step-3-2) · [3.3 UCRT64](#step-3-3) · [3.4 CLANG64](#step-3-4) · [3.5 MSVC](#step-3-5)
- [5.1 Configure](#step-5-1) · [5.2 Build and test](#step-5-2)
- [6.1 Program](#step-6-1) · [6.2 Direct link](#step-6-2) · [6.3 CMake](#step-6-3) · [6.4 Samples](#step-6-4) · [6.5 Troubleshooting](#step-6-5)
- [7.1 Check the environment](#step-7-1) · [7.2 First build and installation](#step-7-2) · [7.3 Reuse a local MEX](#step-7-3) · [7.4 Enable startup](#step-7-4) · [7.5 Copy the runtime](#step-7-5)
- [7.6 Update or rebuild](#step-7-6) · [7.7 Disable or uninstall](#step-7-7) · [7.8 Status and troubleshooting](#step-7-8) · [7.9 Manual procedure](#step-7-9)

<a id="step-2"></a>

## 2. Open a clean copy

Run shell commands from the repository root unless a step changes directory. Use Terminal on macOS or Linux, the selected MSYS2 shell for UCRT64 or CLANG64, and Developer PowerShell for MSVC. In steps 7–8 enter MATLAB commands in the Command Window. Save startup blocks in startup.m.

<a id="step-2-1"></a>

**2.1** Use the local checkout or extract the ZIP into an empty folder. Open a terminal in the folder containing this README. Record the commit ID.

Run shell commands from this folder unless stated otherwise. Check with `pwd` and `ls`. Keep libis in a permanent location if using MATLAB.

The source ID shown for a build records its origin. The published commit can differ. For a clone, record `git rev-parse HEAD`. For a ZIP, record the commit from the download page and the source ID in `cmake/distribution/selection.json` when pinned.

<a id="step-2-2"></a>

**2.2** Skip to step 3 if you already have a copy. After publication, run the following commands to obtain a fresh clone.

```sh
git -c core.autocrlf=false clone --branch master --single-branch https://github.com/amath-doshisha/libis.git
cd libis
git rev-parse HEAD
```

<a id="step-3"></a>

## 3. Check the files and tools

If Python is missing, install it for your platform before the delivery check in step 3. On MSYS2 run python --version in the selected shell.

Use Python 3.9 or later. Check with `python3 --version` before running the tools. On Windows, substitute `python` for `python3`. For a package containing `DELIVERY.json`, run this before adding files. Append `--receipt /path/to/receipt.json` if you have a separate receipt. Stop on a mismatch.

```sh
python3 -B cmake/distribution/master.py check --files
```

Install a C11 compiler, CMake 3.21 or later, and matching GMP and MPFR development packages. Choose **one** environment below. Use a fresh build folder when changing compilers or CPUs.

A successful delivery check prints `FILES OK`. For a development checkout without DELIVERY.json, use the source checks in step 4 (C) or step 7 (MATLAB).

<a id="step-3-1"></a>

### 3.1 macOS

The prebuilt C libraries are tested on macOS 27.3.1 with Apple silicon. The x86_64 slice is tested under Rosetta. Earlier macOS versions and Intel hardware remain unverified. Use route III to build for your own system.

<a id="step-3-1-1"></a>

**3.1.1 Xcode Command Line Tools**

```sh
xcode-select -p
cc --version
make --version
```

If missing, run `xcode-select --install` and repeat these checks. Choose either 3.1.2 or 3.1.3.

<a id="step-3-1-2"></a>

**3.1.2 Homebrew**

```sh
brew install cmake ninja pkgconf gmp mpfr
export GMP_ROOT="$(brew --prefix gmp)"
export MPFR_ROOT="$(brew --prefix mpfr)"
```

Already installed and up to date is fine. Continue at 3.1.4.

<a id="step-3-1-3"></a>

**3.1.3 Without Homebrew**

Follow the [GMP and MPFR build instructions](cmake/distribution/MASTER.md#macos-source), then set these paths in your original terminal. Adjust the prefix if needed.

```sh
export PATH="/Applications/CMake.app/Contents/bin:$PATH"
export GMP_ROOT="$HOME/local"
export MPFR_ROOT="$HOME/local"
```

<a id="macos-check"></a>

<a id="step-3-1-4"></a>

**3.1.4 Check the installation**

Return to the libis root. In each new terminal repeat the export lines for your choice before continuing. Check all four files.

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

On Windows, keep matching DLLs on PATH. Set VCPKG_ROOT for MSVC. Keep MSVC and MinGW dependencies separate.

On Windows 11 ARM64 with MSVC or clang-cl, if CMake exits with code 3 after detecting MPFR, check `Get-Command cmake -All` and `cmake --version`. The x64 installation tests passed with ARM64 CMake 4.5.1 first on PATH and a fresh build directory.

After preparing your platform, continue to [4 for C](#step-4) or [7 for MATLAB](#step-7). MATLAB builds its own gateway. Skip steps 4–6 for MATLAB alone.

<a id="step-4"></a>

## 4. Select the C library

For a delivery, complete step 3 before running this environment check. In a development checkout using III, skip the full check and use the two source commands below.

```sh
python3 -B cmake/distribution/master.py check
```

Exit codes are 0 for success, 1 for a failed check, 2 for missing tools or invalid arguments and 3 for no matching MEX. Use `check --c` for C only.

If **only** the development registry reports STALE, use III from a trusted source tree. For a receipt, checksum or source mismatch, stop and obtain a clean copy. For missing tools return to step 3. Never rewrite the inventory to silence a failure.

<!-- kits begin -->
**Methods I and II only.** Run both checks. Use a verified archive with headers from the same revision and matching OS, CPU, compiler and ABI. If no target matches, choose III.

```sh
python3 -B cmake/distribution/master.py verify
python3 -B cmake/distribution/master.py detect
```
<!-- kits end -->

|Route|Next step|
|---|---|
|I In place|[Link directly](cmake/distribution/MASTER.md#method-1), then 6|
|II Copy|[Copy to a new prefix](cmake/distribution/MASTER.md#method-2), then 6|
|III Build|Run the source checks below, then 5|

**III only.** The first command checks source inputs without compiling. Expect `III: source inputs OK`. Stop on any failure. The second probes the compiler with CMake. Neither command certifies prebuilt libraries. Use `verify --source-only` instead of the first command only for a delivery explicitly excluding all C kits.

Before running the second line below, append the options matching 5.1. Use the same shell and compiler throughout. If setting CC explicitly, set it before detection and keep it through 6.4.

|Environment|Options for detect --source|
|---|---|
|macOS Ninja, Linux, MSYS2|`--cmake-arg=-GNinja`|
|macOS Make|`"--cmake-arg=-GUnix Makefiles"`|
|macOS Xcode|`--cmake-arg=-GXcode`|
|MSVC PowerShell|`--cmake-arg=-Ax64 "--cmake-arg=-DCMAKE_TOOLCHAIN_FILE=$env:VCPKG_ROOT/scripts/buildsystems/vcpkg.cmake"`|

```sh
python3 -B cmake/distribution/master.py verify --source
python3 -B cmake/distribution/master.py detect --source
```

<a id="step-5"></a>

## 5. Build, test and install from source

For the macOS Xcode project follow the Xcode section of the [user guide](docs/guides/manual.md). Its build directory differs from step 5.2.

<a id="step-5-1"></a>

**5.1** Run only the command for your environment.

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

macOS (Unix Makefiles, no Ninja required)

```sh
cmake -S . -B build -G "Unix Makefiles" -DCMAKE_BUILD_TYPE=Release -DGMP_ROOT="$GMP_ROOT" -DMPFR_ROOT="$MPFR_ROOT"
```

<a id="step-5-2"></a>

**5.2** Run each command in order. Install only if CTest ran at least one test and reported zero failures. Use a fresh `out` directory.

```sh
cmake --build build --config Release --parallel
ctest --test-dir build -C Release --output-on-failure --no-tests=error
cmake --install build --config Release --prefix "$PWD/out"
```

Check `out/include/isys.h` and `out/lib/libis.a` (MSVC uses libis.lib).

<a id="step-6"></a>

## 6. Run your first C program

Use the [example project](cmake/distribution/MASTER.md) with your selected route. Build and run [main.c](cmake/distribution/client/main.c). The following minimal program should print `difference = 1`.

For method III, continue below. For a verified kit, use the project above with the paths selected in step 4. Steps 6.1–6.3 assume the installation from step 5.

<a id="step-6-1"></a>

**6.1 Your program.** For method III, create `work` in the repository root (`mkdir -p work` in a POSIX shell or `mkdir work` in PowerShell). Save this as `work/main.c`. Use either 6.2 or 6.3.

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

**6.2 Direct compilation.** Run one block at the repository root after step 5. Stop on errors. Expect `difference = 1`.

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

**6.3 CMake** — Save as `work/CMakeLists.txt`.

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

Run from the root. For both 6.3 and 6.4 pass the same generator and toolchain as in 5.1, including CMAKE_TOOLCHAIN_FILE for MSVC. Keep the variables from 3.1 on macOS.

Run exactly one configure line for your environment, then the build and test commands below.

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

All environments

```sh
cmake --build work/build --config Release
ctest --test-dir work/build -C Release -V --no-tests=error
```

<a id="step-6-4"></a>

**6.4 Bundled examples.** Check that `pwd` is the libis root. Use an absolute prefix. Stop if configuration fails.

For the default source install, run the [C examples](samples/README.md) from the repository root.

Run exactly one configure line for your environment, then the build and test commands below.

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

All environments

```sh
cmake --build examples --config Release
ctest --test-dir examples -C Release --output-on-failure --no-tests=error
```

<a id="step-6-5"></a>

**6.5 Troubleshooting**

|Symptom|Check|
|---|---|
|Missing file or header|Check the working directory, out/include, GMP_ROOT and MPFR_ROOT.|
|Library not found or undefined symbols|Check library directories, CPU, ABI and link order (libis, MPFR, GMP).|
|CMake cannot find the samples|Return to the repository root. Check that step 5 installed out/share/libis/samples/CMakeLists.txt and that the prefix is absolute.|
|CMake reports a different generator|Choose an unused build directory and repeat configuration before building.|
|Loader error|Check the actual shared library paths and DLL search order.|

<a id="step-7"></a>

## 7. Build MEX in MATLAB

<a id="automatic-matlab"></a>

<a id="step-7-1"></a>

**7.1 Check the environment**

Choose only the operation you need. For manual setup skip directly to [7.9](#step-7-9).

Complete step 3 and [environment preparation](matlab/README.md#build-from-source). Use Python 3.9 or later and MATLAB with the JVM enabled. Save work, close other MATLAB sessions and run **one row** from the source root. Replace the example R2026b with the latest stable release confirmed with MathWorks just before building. The setup command builds, copies the runtime, registers it in your personal startup.m and checks it in a new process.

|Goal|Action|Build|Copy|Startup|
|---|---|---|---|---|
|Build from source only|build|Yes|No|Keep|
|Use this session only|start|No|No|Keep|
|Always use the source or selected root|enable|No|No|Register|
|Extract a runtime only|copy|No|Yes|Keep|
|Copy an existing build and activate it at startup|install|No|Yes|Register|
|Complete a first installation|setup|Yes|Yes|Register|
|Update an existing copy|update|Yes|Yes|Keep|

Choose `--gui` for the desktop, `--console` for an interactive terminal or `--batch` to exit after checks. In an open MATLAB session run `libis('start')` from the source root or `libis('start',destination)` with the absolute path to a runtime copy.

In MATLAB, open the source root and use `libis` or `help libis` for usage. Choose one line below as an alternative to the terminal commands. Substitute your profile and release.

```matlab
libis('setup','macos-brew','R2026b')
libis('start')
libis('enable')
libis('copy')
libis('install')
```

[Name conflicts](matlab/README.md#compatibility)

Activation with `libis('start')` or `libis('build',...)` removes the temporary `setup/` path when it finishes. The paths needed for calculations remain available.

If input verification stops before MATLAB starts, see [manifest checks and retry instructions](matlab/README.md#input-checks).

<a id="step-7-2"></a>

**7.2 First build and installation**

|Environment|Build and install example|
|---|---|
|macos-brew|`./setup/macos-brew.sh setup --release R2026b --gui`|
|macos|`./setup/macos.sh setup --release R2026b --gui`|
|linux|`./setup/linux.sh setup --release R2026b --gui`|
|windows-ucrt64|`./setup/windows-ucrt64.sh setup --release R2026b --gui`|
|windows-clang64|`./setup/windows-clang64.sh setup --release R2026b --gui`|
|windows-msvc|`.\setup\windows-msvc.ps1 setup --release R2026b --gui`|

Use macos without Homebrew and windows-msvc in Developer PowerShell. Both MSYS2 profiles are experimental. If MATLAB is missing from PATH, pass its absolute executable path with `--matlab`. Substitute the launcher from your row below. Run only the command for your goal.

[Commands for each environment](matlab/README.md#platform-commands)

<a id="step-7-3"></a>

**7.3 Reuse a local MEX**

|Goal|Command|
|---|---|
|Start once|`./setup/macos-brew.sh start --gui`|

<a id="step-7-4"></a>

**7.4 Enable startup**

|Goal|Command|
|---|---|
|Enable the source tree|`./setup/macos-brew.sh enable`|

<a id="step-7-5"></a>

**7.5 Copy the runtime**

|Goal|Command|
|---|---|
|Copy only|`./setup/macos-brew.sh copy`|
|Copy and enable|`./setup/macos-brew.sh install`|

<a id="step-7-6"></a>

**7.6 Update or rebuild**

|Goal|Command|
|---|---|
|Build and reload|`./setup/macos-brew.sh build --release R2026b --batch`|

To update an unchanged existing copy use `./setup/macos-brew.sh update --release R2026b --gui`. Use build above for a source build only.

Use `setup` for first installation, `build` to rebuild from source and `update` for an existing copy. To install an existing build elsewhere pass a new absolute path to `install --dest`. To switch startup alone pass an existing root to `enable --dest`.

Close MATLAB before updating from the terminal. A registered copy is also checked through its startup settings after switching. From MATLAB follow the [disable and re-register procedure](matlab/README.md#update-session).

**For routine updates use one terminal command.** Enter the example above once. The launcher starts multiple MATLAB processes in sequence to build, copy and verify the result.

**Updating a registered copy from MATLAB** Replace macos-brew and the release with your own values. Choose the block for your copy. Run only line 1 from the source root, save your work and exit MATLAB. Restart without automatic loading, then run line 2 from the source root. Only if it succeeds, run line 3 to register the copy again. Restart and run `libis_check`.

**Default copy**

```matlab
libis('disable','macos-brew')
libis('update','macos-brew','R2026b')
libis('enable','macos-brew',fullfile(userpath,'libis'))
```

**Custom copy** After restarting, set `destination` to the absolute path of the copy to update. Use the same `destination` as the fourth argument of `update` on line 2 and the third argument of `enable` on line 3.

```matlab
libis('disable','macos-brew')
libis('update','macos-brew','R2026b',destination)
libis('enable','macos-brew',destination)
```

For one session run `libis('start',destination)` from the source root. After the action, pass only the absolute destination, without a profile.

<a id="step-7-7"></a>

**7.7 Disable or uninstall**

|Goal|Command|
|---|---|
|Disable startup|`./setup/macos-brew.sh disable`|
|Remove a copy after disabling|`./setup/macos-brew.sh uninstall`|

<a id="step-7-8"></a>

**7.8 Status and troubleshooting**

|Goal|Command|
|---|---|
|Inspect startup|`./setup/macos-brew.sh status`|

Use `--gui` for the desktop, `--console` for an interactive terminal or the default `--batch` to check without a window and exit. `--dry-run` only prints arguments. Copies default to a new libis directory under userpath. Existing destinations are refused. Pass an absolute path with `--dest` to select another destination. See [MATLAB commands and recovery](matlab/README.md#build-from-source). After installation continue with [step 8](#step-8) in the active root.

`--check` launches MATLAB for preflight. Build checks configure CMake in a temporary directory. Use `--verbose` for progress.

Choose one example. The lines show a plan, a build preflight, an actual verbose build, console reuse and a status check with automatic profile detection. On Windows replace python3 with python on the last line. Use the platform launcher when detection is ambiguous.

```sh
./setup/macos-brew.sh setup --release R2026b --dry-run
./setup/macos-brew.sh build --release R2026b --check
./setup/macos-brew.sh build --release R2026b --batch --verbose
./setup/macos-brew.sh start --console
python3 -B setup/setup.py status
```

**After an interruption** save work and confirm the previous operation has stopped. Keep the destination and `.pending` file.

|Action|What to check before retrying|
|---|---|
|build|Check the built MEX with start and rebuild if needed|
|copy|Copy contents and receipt|
|install|Copy contents and startup.m|
|setup|Built release, copy contents and startup.m|
|update|Old and new inventories|
|uninstall|Recovery directory and remaining files|

If you restore startup.m after registration, retrying will not register it again automatically.

If the startup check fails while resuming `install` or `setup` and the program automatically restores startup.m, check the log, resolve the cause and rerun the same command.

If the initial installation record is damaged, preserve the copy, startup.m and `.pending`. Check the original arguments and backup before retrying.

See [recovery for first installation, updates and removal](matlab/README.md#initial-recovery) before repeating a command.

<a id="step-7-9"></a>

**7.9 Manual procedure**

<a id="step-7-9-1"></a>

**7.9.1** Complete step 3. Check the tool list in the first paragraph of [platform requirements](matlab/README.md#build-from-source). Return here before running any MATLAB commands. Confirm the latest stable release with MathWorks, start that licensed MATLAB with the JVM enabled and open the repository root. Build once in 7.9.2.

On macOS set `MATLAB_APP` in the launch terminal to the absolute path of the installed .app bundle. For example, enter `MATLAB_APP=` and drag the app from Finder onto the command line before pressing Return.

For example, launch `"$MATLAB_APP/bin/matlab" -nodesktop` from the root on macOS. At the MATLAB prompt check the folder, JVM (1) and CMake (exit 0).

```matlab
pwd
version
usejava('jvm')
system('cmake --version')
```

On macOS, check which tools MATLAB actually runs. Its shell may select a different CMake from the terminal. Before the build check, compare the following output with step 3.1.4.

```matlab
system('command -v cmake && cmake --version && command -v python3')
getenv('GMP_ROOT')
getenv('MPFR_ROOT')
```

If the shell overrides PATH, launch a fresh session from the configured terminal with `SHELL=/bin/sh "$MATLAB_APP/bin/matlab" -nodesktop`. Recheck the paths.

For custom dependencies, choose an [opt example](matlab/README.md#build-options) now. Copy only the variable assignments. Replace the check below with `libis_build_check(opt)` and the build in 7.9.2 with `make('R2018a',stable,opt)`.

```matlab
root = pwd;
addpath(fullfile(root,'matlab','bin'))
libis_build_check
```

Wait for `Build prerequisites OK`

```matlab
addpath(fullfile(root,'matlab'))
which make -all
```

<a id="step-7-9-2"></a>

**7.9.2** Check that `matlab/make.m` from this checkout appears first. Replace R2026b below with the confirmed stable release. Expect libis doctor OK.

```matlab
stable = 'R2026b';
make('R2018a',stable)
```

After building, choose one path. For a runtime copy go directly to [7.9.5](#step-7-9-5). To keep the source location use [7.9.4](#step-7-9-4) for automatic startup or [8](#step-8) for this session.

<a id="step-7-9-3"></a>

**7.9.3** After restarting MATLAB, open the active libis root and run these lines to reuse the local build. Skip this step immediately after building.

```matlab
root = pwd;
addpath(fullfile(root,'matlab','bin'))
libis_setup('local','R2018a')
libis_check
libis_doctor
```

<a id="step-7-9-4"></a>

**7.9.4 Optional automatic setup**

<a id="step-7-4-1"></a>
<a id="step-7-9-4-1"></a>

**7.9.4.1 Check the current settings.** For a local copy finish 7.9.5 first. Use the MATLAB Command Window.

```matlab
userpath
which startup -all
which libis_setup -all
which multi -all
which multi_mex -all
```

<a id="step-7-4-2"></a>
<a id="step-7-9-4-2"></a>

**7.9.4.2 Open your personal startup.m.** If one exists, back it up and use `edit startup` after checking its location. If multiple files appear, identify the first one MATLAB runs. Do not edit a shared or MathWorks file or create a competing one. If none exists, use the following only with one existing personal folder outside libis. If userpath is empty, choose a writable folder via MATLAB settings or use manual setup in 7.9.3.

```matlab
assert(~isempty(userpath) && isfolder(userpath))
edit(fullfile(userpath,'startup.m'))
```

<a id="step-7-4-3"></a>
<a id="step-7-9-4-3"></a>

**7.9.4.3 Add one block and save.** Keep existing settings. For A replace the absolute path with the source root. For B use the copy under userpath from 7.9.5. For a custom destination use A with its absolute path. Saving a search path alone does not initialize the gateway.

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

**7.9.4.4 Restart MATLAB.** From outside libis check that all three paths refer to the selected installation. Expect `libis doctor OK` and 5. If paths differ, remove old entries and restart.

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

**7.9.4.5 Disable or rebuild.** Save your work. Remove only the lines from `% libis begin` through `% libis end`, save and restart. Repeat 7.9.4.1 and check that the old installation is no longer active. Disable this block before rebuilding. `libis_unsetup` affects the current session only.

<a id="step-7-9-5"></a>

**7.9.5 Optional local copy**

After 7.9.2 or 7.9.3, copy just the local runtime into a **new** subfolder on this computer. Keep the source tree for rebuilding. Use a single existing userpath outside the source tree or set destination to a new absolute path under an existing parent. Do not copy matlab/ alone.

```matlab
assert(~isempty(userpath) && isfolder(userpath))
destination = fullfile(userpath,'libis');
libis_install(destination)
```

If userpath is empty or has multiple entries, use this block instead. Replace the path with a new folder outside the source tree under an existing writable parent. On Windows use a drive path such as C:/work/libis-local.

```matlab
destination = '/absolute/path/to/libis-local';
libis_install(destination)
```

Requires the JVM and a local build. The installer copies the active MEX, class, functions, verification data, samples, tests and notices. GMP and MPFR must remain installed. Existing destinations are rejected. No startup settings change. Keep this copy private.

Disable the previous startup block. For automatic startup configure [7.9.4](#step-7-9-4) with the destination only. For manual use restart MATLAB in the destination and follow [7.9.3](#step-7-9-3). Finish with [8](#step-8). See the [project example](samples/matlab/project/README.md).

<a id="step-8"></a>

## 8. Check MATLAB results

In MATLAB, open the active libis root (the destination for 7.5). The 53- and 64-bit zeros in cancellation illustrate loss of precision.

```matlab
root = pwd;
disp(trace(multi([1 2;3 4])))
addpath(fullfile(root,'samples','matlab'))
basic
cancellation
```

The trace should be 5. In the [cancellation example](samples/matlab/cancellation.m), the 128-bit and 256-bit results should both be 1. See [all examples](samples/README.md).

<a id="step-9"></a>

## 9. Further reading

[API](docs/guides/api.md) · [Binary formats](docs/guides/binary.md) · [Tests](test/README.md) · [CLI](prog/README.md) · [MEX builds](matlab/BUILD.md)

[Developer build options and header checks](src/README.md#development)

### License and citation

Copyright (c) 2015-2026 Koichi Kondo

Original libis code and documentation are licensed under the MIT License. Commercial use, modification and redistribution are permitted. Keep the copyright and permission notices in all copies or substantial portions. Third-party terms apply separately. External distribution is on hold for legacy binaries and evaluation kits.

The MIT License covers the original MATLAB code and MEX interface source in libis. It does not cover MathWorks materials. The MATLAB distribution is source-only. Users build MEX files locally.

Install GMP and MPFR separately. Even with static libis, prefer replaceable shared libraries for both dependencies. New MEX builds require direct dynamic links to both. See the redistribution guides below for GNU LGPL v3 requirements.

If you use libis in your research, please cite this software and include the version or commit ID you used.

[Redistribution](docs/guides/license.md) · [MIT License](LICENSE) · [NOTICE](NOTICE.md) · [THIRD-PARTY](THIRD-PARTY.md) · [CITATION.cff](CITATION.cff)
