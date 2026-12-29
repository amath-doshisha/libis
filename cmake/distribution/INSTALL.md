# Using the libis static package

[日本語](INSTALL.ja.md) · `BUILD.json` · [Notice](../../NOTICE.md)

Check redistribution in BUILD.json. External distribution is on hold for evaluation kits marked `hold`. For `reviewed` C kits, follow the included licenses. Match the README target to your OS, CPU, compiler and ABI. GMP, MPFR, MATLAB and MEX are separate.

Original libis code and documentation are licensed under the MIT License. Check [LICENSE](../../LICENSE), the [component inventory](../../THIRD-PARTY.md) and [GMP and MPFR relinking obligations](../licenses/README.md) before sharing a linked program.

## 1. Check and install

Use C11, CMake 3.21 or newer and compatible GMP and MPFR development files. On macOS use Xcode Command Line Tools and Homebrew cmake, gmp and mpfr. On Debian use build-essential, cmake, libgmp-dev and libmpfr-dev. Avoid arm64 GMP builds using Apple's reserved x18. Universal builds require dedicated dual-architecture GMP 6.3.0 and compatible MPFR.

Before extracting, compare the ZIP against a trusted SHA-256 list with `shasum -a 256 FILE.zip` on macOS, `sha256sum FILE.zip` on Linux or `Get-FileHash FILE.zip -Algorithm SHA256` in PowerShell. Stop on mismatch. Extract into a new version-specific folder. This is your installation prefix, containing include, lib and share. In that folder use `shasum -a 256 -c SHA256SUMS` on macOS or `sha256sum -c SHA256SUMS` on Linux. In PowerShell use the following.

```powershell
Get-Content SHA256SUMS | ForEach-Object {
  $hash, $file = $_ -split '  ', 2
  if ((Get-FileHash -LiteralPath $file -Algorithm SHA256 -ErrorAction Stop).Hash -ne $hash) { throw $file }
}
```

## 2. Run the examples and build your own program

Use a separate empty working directory and replace the prefix with an absolute path. Add `-DGMP_ROOT=/path/gmp -DMPFR_ROOT=/path/mpfr` to each configure command if needed. Check libis_DIR in each CMakeCache.txt and the verbose link lines for the intended prefix. Stop on any failure.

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

For Windows use the matching compiler environment and put required DLL directories on PATH. In an x64 Visual Studio 2022 developer PowerShell with vcpkg gmp and mpfr for x64-windows, set VCPKG_ROOT first. For clang-cl add -T ClangCL at configure time. For MSYS2 stay in UCRT64 or CLANG64 and use the shell instructions above with -G Ninja and -DCMAKE_C_COMPILER=gcc or -DCMAKE_C_COMPILER=clang respectively.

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

Expect seven sample passes and two client passes (diagnostics and output verification) with `difference = 1`. Edit your copy of [main.c](client/main.c) and rebuild. For an existing project use find_package and libis::libis as in [CMakeLists.txt](client/CMakeLists.txt).

### Diagnose failures

- In a ZIP name, src identifies the binary source revision and pkg identifies the packaging revision. Use the full IDs in BUILD.json. Run `ctest --test-dir app -C Release -V` to see the target, compiler, archive, link inputs and header/runtime versions. The client project expects the ZIP layout including BUILD.json. The separate regression directory builds like the samples and tests the installed library.
- If CMake cannot find libis, use the folder containing lib, include and share. If the prefix changes, create a fresh build directory instead of reusing libis_DIR. For Apple Clang with CMake older than 3.23 use `-DCMAKE_NO_SYSTEM_FROM_IMPORTED=ON` to prioritize the selected headers. On macOS inspect `otool -L` and on Linux `ldd` for linked libraries. Matching version strings alone cannot establish ABI compatibility.
- Windows MSVC example for this PowerShell session: `$env:Path = "$env:VCPKG_ROOT/installed/x64-windows/bin;$env:Path"`. Use `where.exe gmp-10.dll`, `where.exe mpfr-6.dll` and `dumpbin /dependents app/Release/diagnose.exe`. If names differ, use the names reported by dumpbin. For Ninja use app/diagnose.exe. In MSYS2 use `export PATH=/ucrt64/bin:$PATH` or the matching /clang64/bin directory. Avoid mixing Debug, Release or different ABIs. Check the executable directory for obsolete DLLs too.
- A wrong architecture or unresolved symbol means you should verify the target and matching headers, then relink. If the diagnostic fails, inspect the first failing test and paths before using the results. If you change the program's output, update the expected value in client/check.cmake in your own copy.

## 3. Upgrade, migrate or remove

Record the old paths, settings and dependent projects. Keep the old version while extracting the new one into a separate prefix. Migrate direct archive and header references together to the new CMake target. Configure clean build directories, repeat the checks and application regressions and relink static consumers. Restore old settings and executables on failure.

Check for other users and personal files first. Remove only entries specific to that version from PATH, CMAKE_PREFIX_PATH, PKG_CONFIG_PATH and libis_DIR. Remove only its dedicated prefix and disposable build directories. Keep shared dependencies, other installations and application sources. In mixed prefixes check ownership and the original file list individually.
