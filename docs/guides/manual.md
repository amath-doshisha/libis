# libis user guide

[日本語版](manual.ja.md)

Original libis code and documentation are licensed under the MIT License. External distribution is on hold for evaluation kits and legacy binaries. Check [use and redistribution](license.md) before using or sharing code or binaries.

Install a C11 compiler, GMP, MPFR, Ninja and CMake 3.21 or later. Run these commands in the repository root. Use an empty installation directory.

```sh
cmake --preset ninja
cmake --build --preset ninja
ctest --preset ninja
cmake --install build/ninja --prefix "$PWD/out"
cmake -S "$PWD/out/share/libis/samples" -B build/examples -DCMAKE_PREFIX_PATH="$PWD/out"
cmake --build build/examples
ctest --test-dir build/examples --output-on-failure
```

Use `cmake --list-presets` to find available generators. Use the same preset for configuration, building and testing. For multi-configuration installs add `--config Release`. Set GMP_ROOT and MPFR_ROOT to installations for your target architecture. Keep local paths in CMakeUserPresets.json. Run the MSYS2 presets in their matching shells.

|Preset|When to use it|Build directory|
|---|---|---|
|ninja|Terminal builds with Ninja installed|build/ninja|
|make|Unix Makefiles with make available|build/make|
|xcode|macOS IDE and multiple configurations|build/xcode|

Replace ninja throughout the example for make, including the install path. Keep each generator in its own directory. The make preset generates Makefiles for CMake and is separate from the legacy source Makefile.

## Xcode on macOS

Install full Xcode and select its developer directory. Verify that `xcodebuild -version` succeeds. From the repository root with GMP_ROOT and MPFR_ROOT set for this architecture, check for the xcode preset, then generate the project.

```sh
cmake --list-presets
cmake --preset xcode
```

After configuration succeeds, open the generated project from the same directory. If the file is missing, check the configuration output before proceeding.

```sh
open build/xcode/libis.xcodeproj
```

Choose `libis` for the library, `ALL_BUILD` for the default build or `test_manual` for a runnable example. Libraries cannot be run directly. In Product → Scheme → Edit Scheme, select Run → Info → Build Configuration. Use Debug for stepping and Release for optimized runs. The xcode build and test presets select Release. Select Debug explicitly on both commands when debugging.

Use Product → Build, then Product → Run for test_manual. For the full Release suite use the terminal commands below. Stop on failure. Install only after all tests pass and use a new out directory. Continue at step 6 of the root README.

```sh
cmake --build --preset xcode
ctest --preset xcode --output-on-failure
cmake --install build/xcode --config Release --prefix "$PWD/out"
```

For one Debug test only, run the following from the root. Expect manual_contracts to pass.

```sh
cmake --build build/xcode --config Debug --target test_manual
ctest --test-dir build/xcode -C Debug -R '^manual_contracts$' --no-tests=error -V
```

In the default static build look for `build/xcode/Release/libis.a` or `build/xcode/Debug/libis.a`. Installing Release as above places the archive in `out/lib/libis.a` and headers under `out/include/`. Use the installed pair for a separate application.

## Types and ownership

The prefixes d, z, r and c denote double, dcomplex, MPFR real and multiple-precision complex values. Each complex component has its own precision. Array entries for multiple-precision values are pointers. Allocate outputs first and release each owned object once. Use separate inputs and outputs unless a routine explicitly permits overlap. A matrix element at zero-based row i, column j has offset `i+j*LDA` in elements, with LDA at least the row count. Preserve a copy of any input used as workspace.

## Numerical checks

- samples/c/precision.c rounds 1/3 to nearest at 128 bits and checks `3*x - 1 = 2^-129` exactly at 130 bits. test/numerical/irpow.c checks enclosure against the exact rational.
- samples/c/interval.c checks the fourth power in place with different endpoint precisions.
- samples/c/solve.c checks the solution (1,2) using the normwise backward error after conversion to double. A small error does not guarantee accurate digits for an ill-conditioned system.
- samples/c/eigen.c accepts eigenvalues 1 and 3 in either order. For repeated eigenvalues compare the corresponding subspace instead of individual basis vectors.
- `test_cnewton --require-proof` returns 3 when verification fails. Convergence alone proves neither existence nor uniqueness. Unsupported test_array extensions belong to diagnostic tests.

## Worked examples

The examples below are compiled directly from samples/c. Each returns zero on success. The tolerances apply only to these examples.

### Precision

Allocate 128 bits, divide 1 by 3 with ties to even and release the result. The program checks the exact identity `3*x - 1 = 2^-129` at 130 bits. The printed decimal is rounded. See test/numerical/irpow.c for an interval check against an exact rational.

@verbinclude precision.c

### Decimal input

Read the adjacent integers 2^53 + 1 and 2^53 directly at 128 bits. Their difference is 1. Rounding both to binary64 first loses this difference.

@verbinclude decimal.c

### Complex multiplication

Square 2 + 3i and check the real part −5 and imaginary part 12 separately.

@verbinclude complex_square.c

### Intervals

Raise [-3,-2] to the fourth power in place. The result [16,81] uses separate 53-bit and 128-bit endpoints. A negative exponent with a zero-containing base produces two NaNs.

@verbinclude interval.c

### Column-major matrix product

Multiply a 2-by-3 matrix by a 3-by-2 matrix. Their column strides are 2 and 3. The first row of the product is 58, 64.

@verbinclude matrix_product.c

### Linear systems

The solution is (1,2). After conversion to double the infinity-norm backward error `||b-Ax||/(||A|| ||x||+||b||)` must be at most 1e-14. For ill-conditioned systems a small backward error can coexist with a large forward error.

@verbinclude solve.c

### Eigenpairs

Check eigenvalues 1 and 3 in either order. Reject zero and nonfinite vectors. The scaled residual `||Av-lambda*v||/((||A||+|lambda|)||v||)` uses infinity norms and a tolerance of 1e-12. For repeated eigenvalues compare invariant subspaces.

@verbinclude eigen.c

The default test_cnewton example converges numerically. With --require-proof it returns 3 when verification fails. The unsupported expansion in test_array is a diagnostic case.

## MATLAB

Build with `-DLIBIS_BUILD_MEX=ON` and install to the prefix above. Start MATLAB in the installation directory. Adjust lib and share if you configured other installation directories.

```matlab
addpath(fullfile(pwd,'lib','libis','matlab'))
addpath(fullfile(pwd,'share','libis','samples','matlab'))
basic
interval_basics
```

The basic example checks complex multiplication, eigenvalues and scaled residuals. The interval_basics example recovers [2, 8] from midpoint 5 and radius 3. For a shared Windows build add the installed bin directory to PATH before starting MATLAB.

 With one output eig returns a vector, with two outputs it returns eigenvectors and a diagonal matrix. An incomplete basis raises an error. The second output of eig_verify is a vector of eigenvalues. Outputs three and four give eigenvector and eigenvalue error information. Run test_multi_gateway from test/matlab/ with a licensed MATLAB installation.

## Further reading

- [GNU MPFR Manual](https://www.mpfr.org/mpfr-current/mpfr.html)
- Moore, Kearfott, Cloud, [Introduction to Interval Analysis](https://doi.org/10.1137/1.9780898717716)
- Higham, [Accuracy and Stability of Numerical Algorithms, 2nd ed.](https://doi.org/10.1137/1.9780898718027)
- [LAPACK Users' Guide, How to Measure Errors](https://www.netlib.org/lapack/lug/node75.html)
