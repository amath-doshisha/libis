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

Replace ninja throughout the example for make, including the install path. Keep each generator in its own directory. The make preset generates Makefiles for CMake.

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

## Reading C function names

`libis_rvec_eq_d2(n,x,y)` returns 1 if every entry of x equals the same double scalar y. The gt, ge, lt and le variants also test all entries. Each returns 1 for n = 0.

Start every public C function name with `libis_` followed by a lowercase letter. Use lowercase ASCII letters and digits, with a single underscore between words. For example, `libis_dvec_clone` copies a double-precision real vector. Call existing functions exactly as declared.

In numerical function names, `i` denotes integers, `d` and `z` denote double-precision real and complex values, and `r` and `c` denote multiple-precision real and complex values. The prefixes `ir` and `ic` denote real and complex intervals. A type may be followed by `scalar`, `vec` (vector), `mat` (matrix), or `mat3` (three-dimensional array).

|Example|Interpretation|
|---|---|
|`libis_radd_rd`|The r after libis_ gives the result type. The operation is addition. The final rd identifies a multiple-precision real input followed by a double.|
|`libis_cvec_add_rvec_cscalar`|Add a multiple-precision real vector and a multiple-precision complex scalar. Store the result in a multiple-precision complex vector.|
|`libis_eq_rr`|Comparisons put the operation first. This tests two multiple-precision real values for equality.|
|`libis_func_add`|The func family handles symbolic expressions.|

Type codes describe the main operands. Check the declaration for the full argument order, including lengths and column strides.

### Evaluating lists
`libis_rvec_func_list`, `libis_irvec_func_list`, `libis_cvec_func_list` and `libis_icvec_func_list` fill missing results with NaN. A non-list behaves like an empty list.

### Argument order and data flow
Array operations generally take dimensions, destination, then operands. For example, `libis_cvec_add_rvec_cscalar(n,z,x,y)` computes z[i] = x[i] + y. LDA is the distance in elements between successive column starts. Pass lower endpoints before upper endpoints. A0,A1,LDA share one stride, while A0,LDA0,A1,LDA1 specify separate strides. Multiprecision reductions such as `libis_rsum_rvec(value,n,x)` place the scalar destination first.

### Indices
`libis_rvec_clone_rvec_index(n,y,x,I)` clones x[I[i]] into y[i]. `libis_rvec_index_clone_rvec(n,y,I,x)` clones x[i] into y[I[i]]. Indices start at zero. The complex counterpart takes `libis_cvec_index_clone_cvec(n,y,I,x)`. `libis_rvec_sort_index(I,n,X)` preserves X. `libis_func_args_sort_with_index(f,I)` also sorts the argument list of f in place.

### Systems and eigenpairs
`libis_rsolve(n,NRHS,B,LDB,A,LDA,info)` copies A and overwrites B with X on success. `libis_dsolve` and `libis_zsolve` also modify A and return the status directly. `libis_array_rsolve(A,B)` solves XA=B, so the equivalent matrix right division takes `libis_array_mrdivide(B,A)`.

`libis_dhpeig` and `libis_zhpeig` take (n,X,LDX,Lambda,A,LDA,debug). `libis_rhpeig` and `libis_chpeig` take (n,X,LDX,Lambda,A,LDA,debug) and read starting vectors from X. Compare the returned pair count k with n to check for a complete result.

### Polynomials
`libis_func_poly_solve_quadratic` solves a quadratic in one variable. In `libis_func_poly_get_mono_degree_n(f,n)`, n denotes the degree. `libis_func_poly_div_q_and_r(f,g)` returns the quotient at index 0 and the remainder at index 1. Retain any expression you plan to reuse before passing it to this division routine.

### Work arrays and termination

- `libis_deig_dqds` and `libis_reig_dqds` overwrite b (m diagonal entries) and a (m−1 off-diagonal entries) during preprocessing. Pass copies to preserve the matrix.
- `libis_csolve_krawczyk` recomputes all radii if e contains any NaN. Initialize all entries to supply your own radii. `libis_rsolve_krawczyk` always computes them.
- `libis_rsolve_newton` and `libis_csolve_newton` return RSOLVE_NEWTON_FAILED_STEPMAX and 1 respectively when the iteration limit is reached with a nonzero residual. Check the residual before accepting a solution.
- `libis_array_imulti_lower` and `libis_array_imulti_upper` extract the lower and upper bounds of R,C intervals. For d,z the former returns NULL and the latter returns a copy.


### String hashes

In `GeneralHashFunctions.h`, all eleven functions share the type `hash_function`. For example, `hash_function h = libis_pjw_hash;` selects the function used by the symbol table. Pass a non-null string terminated by NUL, with at most UINT_MAX bytes before the terminator. Bytes above 127 can yield different values depending on the signedness of char. The GeneralHashFunctions variant `libis_fnv_hash` starts at zero and multiplies by 0x811C9DC5 before each XOR.

### Array shapes and indices

`libis_array_allocate(type, ndim, dim)` copies the extents. Rank zero creates an empty array. A scalar has one element and all extents equal one. `libis_array_get_ndim` drops trailing singleton axes, so its result alone cannot distinguish a scalar from an empty rank-zero array. Check `libis_array_is_empty` first.

For shape [2, 3, 4], subscripts [1, 2, 3] give column-major offset 23. `libis_array_get_position(index, x)` returns −1 for an invalid subscript. The reverse call `libis_array_get_index(index, x, t)` writes one integer per axis and invokes the error handler for an invalid offset. Release owned arrays with `libis_array_free`.

For numeric matrices, `libis_array_set_eye` sets the main diagonal to one and all other entries to zero, including rectangular matrices. Integer arrays use zero for NaN and INT_MAX for positive infinity. When filling integers from doubles, fractional parts are discarded and out-of-range values are clamped to INT_MIN or INT_MAX. This conversion also applies to the random bounds for integer and string arrays.

### MT19937

Use `libis_init_genrand(s)` for one seed or `libis_init_by_array(key, count)` for a nonempty array. The latter invokes the error handler on a null pointer or nonpositive count. All calls share state, so serialize access across threads. The functions `libis_genrand_real1`, `libis_genrand_real2` and `libis_genrand_real3` produce values in [0,1], [0,1) and (0,1), respectively. `libis_genrand_res53` uses two draws to return a 53-bit value in [0,1).

### String ownership

`libis_char_renew(old, source, skip)` copies the trimmed source before freeing old, so source may point inside old. Two NULL pointers compare equal. In a string list, `libis_strings_at(list, i)` returns a borrowed pointer or NULL for an unset or out-of-range slot. `libis_strings_index` skips unset slots.

`libis_strings_item_replace(list, k, other)` transfers the entries of a distinct list into list and frees other. An empty other deletes the selected slot. A negative k inserts before the first slot and k at or beyond the length appends. Passing the same list twice leaves it unchanged.

### Double complex arithmetic

`libis_zget_exp` takes the binary exponent of the larger absolute component. For example, 0.125 + 0i gives −2. Zero and nonfinite inputs give 0. Binary and decimal truncation act separately on each component and preserve signed zero. The decimal routine uses double arithmetic and may round near a decimal boundary.

The real-input complex logarithms interpret x as x + 0i. At +0 the real part is negative infinity and the imaginary part is 0. At −1 the natural logarithm is iπ. `libis_dis_integer` requires a finite value. Complex comparisons use real then imaginary parts in Cartesian mode, or magnitude then angle in polar mode.

### Terminal output

Include `is_print.h` and pass a writable stream followed by a COLOR_* value to `libis_fprint_color`. Use `libis_fprint_reset` to restore the terminal attributes. The caller retains the stream. The corresponding print functions use standard output.

## Numerical checks

With a single zero endpoint, `libis_irinv_r` uses the sign of the nonzero endpoint to determine the infinite bound. For example, [−2,0] gives [−∞,−0.5]. A strict crossing of zero or [0,0] gives two NaNs. `libis_irmr` rounds the radius upward to cover both endpoints from the stored midpoint.

The principal complex square root has nonnegative real part. On the negative real axis, the sign of the imaginary zero selects the branch. Inverse complex trigonometric and hyperbolic functions use principal values. For example, `libis_cacosh_c` at −2 + 0i gives acosh(2) + πi.

Integer vector and matrix addition, subtraction, scaling, the integer matrix random formula and `libis_ivec_sum` clamp the final result to the int range. `libis_daverage_ivec` uses the unclamped sum and returns NaN for empty input.

`libis_array_lsolve(A,B)` solves A X = B and `libis_array_rsolve(A,B)` solves X A = B. Both functions and `libis_array_inv` return NULL for empty, incompatible or unsupported inputs. If the solver reports failure the result is filled with NaNs.

`libis_rget_exp` and `libis_cget_exp` return 0 for zero or nonfinite inputs. Complex values use the component with larger absolute value. For example, 0.125 + 0i has binary exponent −2.

`libis_cvec_gt` tests every pair in the current comparison order (real then imaginary, or magnitude then angle). `libis_cvec_gtc` requires finite pairs with both components strictly greater at every index.

`libis_array_trunc2` and `libis_array_trunc10` truncate counts toward zero, clamp to int range and treat NaN counts as zero. Nonpositive counts give signed zero for finite inputs. Interval scaling uses the absolute midpoint or, for a zero midpoint, the maximum absolute endpoint.

`libis_array_get_int` truncates the real part of a numeric value (the midpoint for intervals) toward zero. `libis_rget_i` and `libis_cget_i` use the current rounding mode. All three clamp to the int range and map NaN to zero.

Initialize the destination of `libis_svec_copy` with `libis_svec_allocate`. Copying replaces and frees owned strings. When converting strings with `libis_array_get_double`, `libis_array_get_multi` or `libis_array_get_imulti`, an imaginary unit in any entry selects complex storage for the entire array. `libis_array_get_sign` uses the real component and the interval midpoint for numeric inputs.

For a single decimal such as `0.1`, `libis_rset_s` and `libis_cset_s` use the current rounding mode. With explicit bounds such as `[1,2]` they take the midpoint. `libis_irset_s` and `libis_icset_s` round each lower component down and each upper component up, even for a single input. The real routines use only the real part.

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
