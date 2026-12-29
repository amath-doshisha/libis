# libis examples

[日本語版](README.ja.md)

Start with `decimal`. It reads two integers directly from decimal strings and checks that their difference is 1. Each standalone C program prints its results and returns 0 on success.

## C examples

|Program|Operation|Expected result|
|---|---|---|
|[decimal](c/decimal.c)|Read decimal strings at 128 bits|9007199254740993 − 9007199254740992 = 1|
|[precision](c/precision.c)|Round 1/3 to nearest and measure the error at higher precision|3x − 1 = 2⁻¹²⁹|
|[complex_square](c/complex_square.c)|Multiply complex values and extract both parts|(2 + 3i)² = −5 + 12i|
|[interval](c/interval.c)|Raise an interval with mixed endpoint precisions to the fourth power|[−3, −2] gives [16, 81]|
|[matrix_product](c/matrix_product.c)|Multiply column-major 2×3 and 3×2 matrices|Rows (58, 64) and (139, 154)|
|[solve](c/solve.c)|Solve and check backward error in the original equations|x = 1, y = 2|
|[eigen](c/eigen.c)|Check the count and relative residual of each real eigenpair|1 and 3 in either order|

### Installed library

Use a writable directory, a C11 compiler, CMake 3.18 or later, and GMP and MPFR development files. Replace prefix with the installation path.

```sh
prefix=/path/to/install
cmake -S "$prefix/share/libis/samples" -B examples -DCMAKE_PREFIX_PATH="$prefix" -DCMAKE_BUILD_TYPE=Release
cmake --build examples --config Release
ctest --test-dir examples -C Release -V
```

Run `./examples/decimal` or `examples/Release/decimal.exe` for Visual Studio. On Windows add bin and dependency DLL directories to PATH for shared builds.

### From the repository

From the repository root the executable names have a `sample_` prefix.

```sh
cmake -S . -B build/tutorial -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/tutorial --config Release
ctest --test-dir build/tutorial -C Release -L samples -V
```

## MATLAB examples

For an installation with MEX enabled, set the current MATLAB folder to the installation directory.

```matlab
addpath(fullfile(pwd,'lib','libis','matlab'))
addpath(fullfile(pwd,'share','libis','samples','matlab'))
basic
interval_basics
```

- `basic.m` squares a complex number, prints eigenvalues 1 and 3 and checks eigenpair residuals.
- `interval_basics.m` recovers the endpoints of [2, 8] from midpoint 5 and radius 3. All values are exactly representable in double precision.

### MATLAB examples in the source tree

1. Build MEX in step 7 of the main README. After a restart use step 7.3.
2. Run `addpath(fullfile(pwd,'samples','matlab'))` from the repository root.
3. Enter a function name below in the MATLAB command window. Each example restores the previous precision.

|Function|Check|
|---|---|
|`matrix_conversion`|Matrix conversions, column assignment, decimal strings versus double values|
|`linear_system`|Complex residuals and agreement with right division|
|`cancellation`|Cancellation at 53, 64, 128 and 256 bits, exact result 1|
|`machine_epsilon`|Spacing above 1 at 128 bits equals 2⁻¹²⁷|
|`prescribed_spectrum`|Construct and verify a band matrix with eigenvalues 1 through 5|
|`plot_eigenvalues`|Plot ±i and 2 ± 2i in the complex plane|

Keep your own main.c in a separate work directory. The installed samples use a fixed list of source files.

Run CTest from the same directory as the corresponding configure command. Check the decimal example for a difference of 1 and verify that no selected test failed.
