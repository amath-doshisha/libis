# libis source layout

[日本語版](README.ja.md)

Maintainers use this page for source placement, public headers and build targets. When reviewing a proposed change, identify the affected API, check dependent targets and record regression results. The AI guide below covers how to prepare and review example code.

|Directory|Implementation|
|---|---|
|core|Scalars, multiple precision, arrays, strings and I/O|
|matrix|Vectors, matrices, three-dimensional arrays and test matrices|
|solve|Linear systems and Newton's method|
|eigen|Eigenvalues, singular values, matrix transformations and inverse eigenvalue problems|
|interval|Real and complex intervals and verified computations|
|symbolic|Symbolic manipulation, expression evaluation, polynomials and scripts|

The random number generator and hash functions remain at the top level for attribution. Review [NOTICE.md](../NOTICE.md) before editing them.

## Adding files

- CMake and Make share [sources.txt](sources.txt). Update it when adding, moving or removing C files. List one path per line relative to `src/`. To avoid archive and API index collisions, keep C filenames unique across directories even when compared without regard to case.
- To use Xcode on macOS, run `cmake --preset xcode` from the repository root. CMake generates the project in `build/xcode/`. After changing the source list, rerun the command and check the build targets.
- Do not add files directly to the generated project. Close it, edit the source list, rerun `cmake --preset xcode`, reopen the project and inspect the libis target under Build Phases → Compile Sources. Check that added files appear once and removed paths are absent. Never commit build/xcode/.

- Keep canonical headers here. Register [internal headers](../cmake/private-headers.txt) separately from [public headers](../cmake/public-headers.txt). Run `make headers` and `make check-headers` from the repository root.
- Register exported functions in the [symbol list](../cmake/public-symbols.txt) and update [tests](../test/README.md) with the implementation.

## Build and test

From the root, use separate directories for tests (`build/tests`) and the sample installation (`build/local`) as in the [AI guide](../docs/guides/ai.md). Preserve the distribution archives.

```sh
cmake -S . -B build/tests -DBUILD_TESTING=ON -DLIBIS_BUILD_PROGRAMS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/tests --config Release --parallel 4
ctest --test-dir build/tests -C Release --no-tests=error --output-on-failure
```

## Including headers

Start with `#include <isys.h>`. The nine headers below rely on its types and declarations.

- is_csolve_newton.h, is_iceig.h, is_print.h, is_rsolve_newton.h
- is_zeig.h, is_zhpeig.h, is_zhshldr.h, is_zsolve.h, is_ztestmat.h

`libis_storage.h` is a private header for internal storage management. Only copies of listed public headers belong in include/. Check differences with `make check-headers`, review the originals and refresh with `make headers`.

<a id="development"></a>

## Development notes

- Append `-DLIBIS_BUILD_PROGRAMS=ON` in [step 5.1](../README.md#step-5-1) to build the CLI tools. Use `-DBUILD_SHARED_LIBS=ON` for a shared library.
- Edit public headers in `src/`. Run `make headers` to copy them to `include/` and `make check-headers` to compare them.
- Do not exchange native binary records between incompatible platforms. Passing tests alone cannot certify a numerical solution. Use `test_cnewton --require-proof` for exit status 3 if verification fails.
