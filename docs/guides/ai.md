# Using libis with AI

[日本語版](ai.ja.md)

Original libis code and documentation are licensed under the MIT License. External distribution is on hold for evaluation kits and legacy binaries. Check [use and redistribution](license.md) before using or sharing code or binaries.

Use this guide to prepare a reproducible example and review generated code. Report the revision, commands actually run, observed output and untested cases. For changes to libis itself, follow the source map below for file placement and build rules.

**Before writing code**

- Verify declarations and linkage. Never invent names, parameters or return types.
- Specify precision, rounding, dimensions and tolerances. Keep high-precision decimal input out of `double`.
- Use separate input and output buffers unless overlap is explicitly supported. Release allocations on error paths too.
- Keep reference results unchanged. Passing examples cannot establish a general error bound.

## 1. Choose the scope and environment

**Application authors** should run the closest [example](../../samples/README.md) unchanged before adapting it in their own project. Leave the library intact. Consult the [user guide](manual.md) and [presets](../../CMakePresets.json).

- On macOS and Linux use the POSIX commands below. Match GMP and MPFR to the compiler target architecture.
- On Windows use `msvc` with Visual Studio or `ucrt64` or `clang64` in the matching MSYS2 shell. Use the same preset name for configure, build and test. For shared builds add the installed `bin` directory to `PATH` before running.
- For [prebuilt archives](../../lib/README.md), match the OS, CPU, ABI, dependencies and header version. Follow the linking instructions there and review the [distribution terms](../../NOTICE.md).

**Library developers** should also run section 5 after checking section 2. Report library and consumer results separately.

### Select dependencies

If discovery selects the wrong libraries, replace the example prefixes and add `-DGMP_ROOT=/opt/gmp -DMPFR_ROOT=/opt/mpfr` to each configuration command for the library, samples and application. CMake variables take precedence over environment variables of the same names. Configure fresh build directories after changes. Check GMP_INCLUDE_DIR, GMP_LIBRARY, MPFR_INCLUDE_DIR and MPFR_LIBRARY in each CMakeCache.txt.

On macOS arm64, “Unsafe arm64 GMP uses reserved x18” means the selected GMP uses an Apple-reserved register. Switch to a Darwin-compatible GMP build (for example 6.3.0) and matching MPFR, then relink consumers. Check more than the version number. Run `otool -L build/ai/ai_example` and inspect the MPFR dynamic library with `otool -L` for indirect dependencies. Check static inputs in verbose build output.

## 2. Verify the API

1. Locate the relevant header in the [public list](../../cmake/public-headers.txt). Check [isys.h](../../src/isys.h) and that header for types, argument order and ownership. Check the [symbol list](../../cmake/public-symbols.txt) and link against the actual library.
2. Prefer the names in the [API guide](api.md). For example, release the result of `libis_dvec_clone` with `libis_dvec_free`. Avoid [unimplemented names](../../cmake/unavailable-symbols.txt) and the inspection-only `LIBIS_DECLARE_UNIMPLEMENTED`.
3. Edit public headers in `src/`. Reconfigure CMake or run `make headers` to regenerate `include/`. Never edit generated headers directly. Verify with `make check-headers`. Use lowercase snake_case starting with `libis_` for new external functions and `static` for file-local helpers. Preserve existing names and calling conventions.

### Locate an implementation

Open the [source map](../../src/README.md) and [source manifest](../../src/sources.txt). Original headers live directly under `src/`. Search the manifest or search recursively under `src/`. A scan limited to `src/*.c` misses all the areas below.

| Operation | Location |
|---|---|
| Scalars, multiple precision, I/O | `src/core/` |
| Vectors, matrices, three-dimensional arrays | `src/matrix/` |
| Linear systems and Newton methods | `src/solve/` |
| Eigenvalues, singular values, matrix transformations | `src/eigen/` |
| Real and complex intervals, verified computation | `src/interval/` |
| Symbolic expressions, polynomials, scripts | `src/symbolic/` |

Keep the random generator `src/mt19937ar.c` and hash implementation `src/GeneralHashFunctions.c` at the top level for attribution. Review origins and terms in [NOTICE.md](../../NOTICE.md) before changing them.

**Trace an example** — Find the declaration of `libis_dvec_clone` in `src/is_dvec.h` and its definition in `src/matrix/dvec.c`. Check `matrix/dvec.c` in the source manifest and the function name in the public symbol list. The test in `test/api/compat.c` checks that the copy has distinct storage and equal values, then frees it. After building in section 5, rerun it with `ctest --test-dir build/tests -C Release -R '^api_compat$' --no-tests=error --output-on-failure`.

### Library change checklist

- [ ] When adding, moving or removing C files, update `src/sources.txt`, which CMake and Make share. List one path per line relative to `src/`. To avoid archive and API index collisions, keep C filenames unique across directories even when compared without regard to case.
- [ ] For a new public function, check its declaration, definition, header and symbol lists, Japanese and English Doxygen descriptions, tests and examples together. Check `public_header_sync` and relevant API tests in section 5.

- [ ] For Xcode regenerate from the list. Review the source diff with `git diff -- src/sources.txt` and leave generated project files out of the patch.

## 3. Handle numbers and memory

### Types and ownership

Common prefixes are d for double real (double), z for double complex (dcomplex), r for multiple-precision real (rmulti) and c for multiple-precision complex (cmulti). The vec and mat families handle vectors and matrices. Check declarations for exceptions.

| Multiple-precision real | Allocate | Set values | Copy | Release |
|---|---|---|---|---|
| Scalar | `libis_rallocate_prec` | `libis_rset_d` | `libis_rallocate_clone` | `libis_rmfree` |
| Vector | `libis_rvec_allocate_prec` | `libis_rvec_set_dvec` | `libis_rvec_copy_rvec` | `libis_rvec_free` |
| Matrix | `libis_rmat_allocate_prec` | `libis_rmat_set_d` | `libis_rmat_copy_rmat` | `libis_rmat_free` |

The scalar clone allocates storage. Allocate destinations before the vector and matrix copies above. Release with the original length or, for matrices, the original column stride and column count. Use the double setters for inputs already in double precision.

**Allocation failure** — `libis_rallocate_prec` and `libis_callocate_prec` invoke `LIBIS_FAIL()` on failure. The default behavior terminates the process. A NULL check cannot recover. For ordinary conversion errors, clean up before returning as below.

**Precision and rounding** — Start with approximately p log₂(10) bits for p decimal digits. For 30 digits, round up to 100 bits, try 128 with guard bits and repeat at higher precision to compare results and residuals. Cancellation and intermediate rounding preclude a universal guard margin. Give intermediate variables enough precision too.

Passing `MPFR_RNDN` directly to MPFR selects nearest rounding for that call. Operations consulting `libis_get_round_mode` use the libis setting controlled by `libis_set_round_mode`. Save it with `libis_get_round_mode` before changing it and restore it on every return path, including errors. Threads share this setting. Keep it fixed during parallel work or synchronize changes and all dependent operations together.

- **Decimal input** — With binary64 round-to-nearest, 9007199254740993 becomes 9007199254740992, losing the unit difference. Direct conversion from strings at 128 bits preserves it. Discard the value on parse failure.
- **Matrices** — `double a[] = {1,4,2,5,3,6};` stores a 2×3 matrix by column. Use zero-based `a[i + lda*j]`. The column stride `lda` is at least the row count, here 2. For A(2×3) B(3×2), allocate separate output C(2×2) and pass each matrix’s own stride. The in-place interval example gives no guarantee for other operations.
- **[I/O](binary.md)** — `libis_binary_load` returns 0 on success. Invalid arguments, open failure, a short four-byte tag and unsupported formats or conversions return 1. Invalid dimensions, truncated payloads and allocation failures after tag acceptance return 2. A close failure overrides the status with 2. Discard failed results. Check saves and caller-owned stream closes. After reload check precision, signed zeros, infinities and NaNs separately. Fatal errors can terminate the process. Validate external data before use.

**Separate input, computation and display precision.** `libis_set_default_prec` affects subsequent default-precision allocations. Existing variables keep their precision. Increasing working precision cannot recover digits lost on input. Printing 1/3 computed at 128 bits with six fractional digits gives 0.333333 without changing the stored number. Evaluate errors in multiple precision before formatting or converting to double.

### Numerical verification

- Compare result x to reference r using |x−r| ≤ atol + rtol |r|. Choose the absolute tolerance in the problem’s units at its error scale and a dimensionless relative tolerance. At zero only the absolute term remains. Avoid dividing by tiny references. Handle nonfinite values separately first.
- `libis_rsolve` preserves A and overwrites the right-hand side. Pass a copy of b. Check its status, then compute the backward error ‖Ax−b‖/(‖A‖‖x‖+‖b‖) from the originals.
- For each eigenpair require v ≠ 0 and compute ‖Av−λv‖/((‖A‖+|λ|)‖v‖). Use compatible norms for both checks and report the absolute residual when the denominator vanishes. A small residual alone gives no forward error guarantee.
- For intervals check endpoint order, outward rounding, enclosure of independent reference values and interval width. Finite samples alone cannot prove enclosure over an entire domain.

## 4. Test the installed examples

Start at a clean source root with empty build and install destinations. Use a POSIX shell, CMake 3.21 or later, C11, GMP and MPFR. `BUILD_TESTING=OFF` applies to the library. Configure the installed examples as a separate project.

```sh
cmake -S . -B build/repro -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=OFF
cmake --build build/repro --config Release --parallel 4
cmake --install build/repro --config Release --prefix "$PWD/build/local"
cmake -S build/local/share/libis/samples -B build/check -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/build/local"
cmake --build build/check --config Release --parallel 4 --verbose
ctest --test-dir build/check -C Release -V --no-tests=error --output-on-failure
```

[precision](../../samples/c/precision.c) · [decimal](../../samples/c/decimal.c) · [complex_square](../../samples/c/complex_square.c) · [interval](../../samples/c/interval.c) · [matrix_product](../../samples/c/matrix_product.c) · [solve](../../samples/c/solve.c) · [eigen](../../samples/c/eigen.c)

After a source change, rebuild and reinstall from clean directories. Reserve `build/local` for installation and `build/tests` for library tests. Verify that `libis_DIR` in `build/check/CMakeCache.txt` and the verbose linker command both point under `build/local`. If either selects an older archive or system package, correct the search path and configure a fresh consumer build before accepting results.

**Require 7/7 passes.** Match the test names against the [manifest](../../samples/examples.cmake). The `precision` example rounds 1/3 to 128 bits with `MPFR_RNDN` and checks 3x − 1 = 2⁻¹²⁹ at 130 bits. Check the identity independently of the printed decimal.

### Minimal program

From the repository root, save the next two blocks as `build/ai-src/main.c` and `build/ai-src/CMakeLists.txt` respectively. The commands below use a POSIX shell.

```c
#include <isys.h>

int main(void)
{
    rmulti *x = libis_rallocate_prec(128);
    cmulti *z = libis_callocate_prec(128);
    int ok = mpfr_set_str(x, "9007199254740993", 10, MPFR_RNDN) == 0;
    if (ok) {
        libis_cset_dd(z, 2, 3);
        ok = mpfr_printf("%.0Rf, (%Rg, %Rg)\n", x, C_R(z), C_I(z)) > 0;
    }
    libis_cmfree(z);
    libis_rmfree(x);
    return !ok;
}
```

```cmake
cmake_minimum_required(VERSION 3.18)
project(ai_example LANGUAGES C)
find_package(libis CONFIG REQUIRED)
add_executable(ai_example main.c)
target_link_libraries(ai_example PRIVATE libis::libis)
if(MSVC)
  target_compile_options(ai_example PRIVATE /utf-8)
endif()
enable_testing()
add_test(NAME ai_example COMMAND ai_example)
```

```sh
cmake -S build/ai-src -B build/ai -DCMAKE_BUILD_TYPE=Release -DCMAKE_PREFIX_PATH="$PWD/build/local"
cmake --build build/ai --config Release --verbose
ctest --test-dir build/ai -C Release -V --no-tests=error
```

Require exit code 0 and output `9007199254740993, (2, 3)`.

On Japanese Windows, set /utf-8 on the MSVC consumer target as above to read public headers as UTF-8. Verify both `libis_DIR` in `build/ai/CMakeCache.txt` and the libis link input in verbose output point inside `build/local`.

### Verify an in-place solve

Save this `main.c` and the same CMakeLists.txt in `build/solve-src`. Repeat the three commands above replacing `build/ai-src` with `build/solve-src` and `build/ai` with `build/solve`. For 3x = 1, overwrite only the copy of the right-hand side. Evaluate the absolute residual of the 128-bit solution at 256 bits. Exit code 0 requires a residual at most 2⁻¹²⁰ for this input.

```c
#include <isys.h>

int main(void)
{
    libis_set_default_prec(128);
    rmulti **a = libis_rmat_allocate_prec(1, 1, 128);
    rmulti **b = libis_rvec_allocate_prec(1, 128);
    libis_rset_d(a[0], 3);
    libis_rset_d(b[0], 1);
    rmulti **x = libis_rvec_allocate_clone_rvec(1, b);
    int info = -1;
    libis_rsolve(1, 1, x, 1, a, 1, &info);
    int ok = 0;
    if (info == 0 && mpfr_number_p(x[0])) {
        mpfr_t err;
        mpfr_init2(err, 256);
        mpfr_mul(err, a[0], x[0], MPFR_RNDN);
        mpfr_sub(err, err, b[0], MPFR_RNDN);
        mpfr_abs(err, err, MPFR_RNDN);
        ok = mpfr_number_p(err) && mpfr_cmp_ui_2exp(err, 1, -120) <= 0;
        mpfr_clear(err);
    }
    libis_rvec_free(1, x);
    libis_rvec_free(1, b);
    libis_rmat_free(1, 1, a);
    return !ok;
}
```

## 5. Test library changes

Use a separate clean build directory. Check the [test inventory](../../test/README.md). With Python 3, `docs_index` checks links and example lists in both languages. MATLAB/MEX runtime tests require additional configuration.

```sh
cmake -S . -B build/tests -DBUILD_TESTING=ON -DLIBIS_BUILD_PROGRAMS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/tests --config Release --parallel 4
ctest --test-dir build/tests -C Release --no-tests=error --output-on-failure
```

The preceding commands use a macOS or Linux POSIX shell. On Windows configure dependency paths and select the library tests matching your environment. For Visual Studio 2022 x64 in PowerShell run the following commands. Stop at the first failure.

```powershell
cmake --preset msvc
cmake --build --preset msvc
ctest --preset msvc
```

In an MSYS2 UCRT64 or CLANG64 shell install Ninja and the matching compiler.

```sh
case "$MSYSTEM" in
  UCRT64) preset=ucrt64 ;;
  CLANG64) preset=clang64 ;;
  *) echo "Use UCRT64 or CLANG64" >&2; exit 1 ;;
esac
cmake --preset "$preset" &&
cmake --build --preset "$preset" &&
ctest --preset "$preset"
```

**Check registration** — Before running, list tests with `ctest --test-dir build/tests -C Release -N` or, for example, `ctest --preset msvc -N`. Even `--no-tests=error` misses partial omissions. Without Python 3, `public_header_sync` and `docs_index` are absent. The `docs_generate` test also requires Doxygen and Make. The `docs_ai_example` test requires Python 3, a native build and relative install destinations. Report unregistered, skipped, failed and passed tests separately.

## 6. Prompt template and completion checklist

> Allowed APIs [scope], editable files [list], compatibility to preserve [existing API and calling conventions], deliverables [code, tests, documentation]. Work on [application/library] for [OS, CPU, compiler and GMP/MPFR versions]. Perform [operation] on [type, values, shape and strides] at [bits] with [rounding mode]. Check [error metric and tolerance] against [reference]. Cite the declarations, provide reproduction steps and flag unverified assumptions.

- [ ] Record versions, declarations, linked library and changed files.
- [ ] Check dimensions, overlap, cleanup, error paths and special values.
- [ ] Report commands, exit status, counts, measurements and tolerances separately for examples and library tests.
- [ ] Identify skipped tests, failures and untested environments. Distinguish linking from execution.
