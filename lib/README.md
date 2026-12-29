# C kits

[日本語版](README.ja.md)

<!-- dependencies begin -->
## Linking and redistribution

libis.a and libis.lib contain neither GMP nor MPFR. Install both separately and normally use replaceable shared libraries in the final program. Select both with `-DLIBIS_DEPENDENCY_LINKAGE=SHARED`. Windows needs import libraries when linking and matching DLLs at runtime.

Retain the MIT grant, third-party notices and both GPL and LGPL texts. Check the actual dependencies and replacement in the final binary. For static GMP or MPFR review the [LGPL instructions](../cmake/licenses/README.md) including relinking materials.

<!-- dependencies end -->

[Packages](PACKAGES.md) · [Installation](../cmake/distribution/MASTER.md)

<!-- instructions begin -->

Use route III for any target missing from the supplied list, including Windows and Linux in a macOS-only package.
### macOS Universal dependencies

On Apple Silicon avoid GMP builds using Apple's reserved x18 in arithmetic loops. GMP 6.2.1 previously crashed during real eigenvalue computation. Relink executables with the replacement dependencies. MPFR can also pull in the old GMP.

Tests targeted macOS 13.0 with [GMP 6.3.0 sources](https://ftp.gnu.org/gnu/gmp/gmp-6.3.0.tar.xz) and Universal MPFR 4.2.0 headers and archive. Run from the root with the MPFR prefix as argument two. The [setup script](../cmake/macos-universal.sh) checks the GMP SHA-256 and uses a separate directory without altering system libraries.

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

Run Universal examples from the shell with these variables set.

<a id="legacy-make"></a>
## Selecting archives in legacy Makefiles

Run from the root with the same CC for every command.

```sh
make -C src install CC=cc
make -C test CC=cc
make -C prog CC=cc
```

The [shared settings](legacy.mk) detect the compiler target OS, CPU and compiler family. Use UCRT64 or CLANG64 in MSYS2 and CMake for MSVC or clang-cl.

- `make -C src install` writes to `build/legacy/<target>/libis.a`, e.g. `build/legacy/macos/arm64/appleclang/libis.a` under Apple Clang on Apple Silicon. Distribution candidates remain unchanged.
- test and prog prefer the local installation, then a matching registered archive. Intel Macs may use Universal. Run install when missing and after source changes.
- Override with an absolute path such as `make -C test LIBIS_ARCHIVE=/path/to/libis.a`. This also works for custom INST_DIR_LIB.
- `make -C src clean` removes intermediate files for the selected target and keeps installed libraries.
<!-- instructions end -->


