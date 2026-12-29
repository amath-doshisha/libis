# Public headers and C API

[日本語版](api.ja.md)

Include isys.h. Edit public headers in src/ only. CMake configuration and `make headers` copy the files in cmake/public-headers.txt to include/. `src/libis_storage.h` is private.
All public C functions start with `libis_`. Call `libis_func_end()` without arguments. The following declarations cover eigenpair computation and indexed copying.

~~~c
int libis_dhpeig(int n, double *X, int LDX, double *Lambda, double *A, int LDA, int debug);
int libis_dhpeig_1pair(int n, double *x, double *lambda, double *E, int *Step, double *A, int LDA, double *z, int debug);
void libis_rvec_index_clone_rvec(int n, rmulti **y, int *I, rmulti **x);
int libis_zhpeig(int n, dcomplex *X, int LDX, dcomplex *Lambda, dcomplex *A, int LDA, int debug);
int libis_zhpeig_1pair(int n, dcomplex *x, dcomplex *lambda, double *E, int *Step, dcomplex *A, int LDA, dcomplex *z, int debug);
~~~

## Check declarations and definitions

cmake/public-symbols.txt lists linkable names, excluding macros and static inline definitions. The names in cmake/unavailable-symbols.txt are hidden by default. LIBIS_DECLARE_UNIMPLEMENTED exposes declarations for inspection only.

For a Unix static build use Clang, nm and pkg-config with a dedicated empty staging directory.

```sh
cmake -S . -B build/api -DBUILD_SHARED_LIBS=OFF
cmake --build build/api
ctest --test-dir build/api -L api --output-on-failure
cmake --install build/api --prefix "$PWD/build/api-install"
python3 test/api/check.py --prefix "$PWD/build/api-install" $(pkg-config --cflags gmp mpfr)
cmake -S samples -B build/api-user -DCMAKE_PREFIX_PATH="$PWD/build/api-install" -DLIBIS_API_PROBE="$PWD/build/api/check_api.c"
cmake --build build/api-user
ctest --test-dir build/api-user --output-on-failure
```

The check compares installed headers, declarations with and without LIBIS_DECLARE_UNIMPLEMENTED, missing or extra definitions and duplicate strong symbols. Specify --archive for a nonstandard libis.a path. The installed_compat test exercises vector cloning, complex averaging and matrix division. Check numerical accuracy separately.

## Auditing later changes

Run `make check-headers` to compare the list, originals and copies without writing files. Unexpected headers in include/ stop synchronization and are left intact. Commit the generated copies alongside their sources. Save the previous symbol list before adding an API. With --baseline the audit detects removed names and naming violations.

```sh
git show HEAD:cmake/public-symbols.txt > build/api-before.txt
python3 test/api/check.py --prefix "$PWD/build/api-install" --baseline build/api-before.txt $(pkg-config --cflags gmp mpfr)
```

## Reading the function index

The call examples assume declared arguments and initialized storage. See the C examples in the user guide for complete programs. Use separate storage for inputs and outputs unless the entry explicitly supports an in-place call.

Here x and y are read-only inputs. The call writes 5 and 7 into z. All three arrays belong to the caller and need no library deallocator.

~~~c
double x[] = {1, 2}, y[] = {4, 5}, z[2];
libis_dvec_add_dvec_dvec(2, z, x, y);
~~~

The multiprecision version libis_rvec_add_rvec_rvec calls libis_radd_rr for each element. Each destination precision and libis_get_round_mode() determine rounding. Compound expressions can also round intermediate results. MAT and MAT3 in the element formulas follow the indexing rules in src/is_macros.h.

### Expression lifetimes

libis_func_aget borrows a child from its parent. Retain the child before releasing the parent if the child must survive. This example assumes that the caller owns one reference to parent and that argument zero exists.

~~~c
func_t *child = libis_func_retain(libis_func_aget(parent, 0));
parent = libis_func_del(parent);
libis_func_print(child);
child = libis_func_del(child);
~~~

### Current implementation limits

- libis_cmp_irr compares the midpoints computed by libis_irmid_r using libis_cmp_rr. libis_cmp_icc compares componentwise midpoints in the current libis_cmp_cc mode. Equal midpoints do not establish equal endpoints or interval containment.
- libis_irget_mid_exp and libis_irvec_get_mid_exp return the binary exponent e of each finite nonzero midpoint m, with 2^(e−1) ≤ |m| < 2^e. They return 0 for a zero or nonfinite midpoint.
- libis_icintfloor_c, libis_icintceil_c, libis_icintround_c, libis_icinttrunc_c, libis_ictrunc10_c and libis_ictrunc2_c process real and imaginary components independently. Digit adjustment preserves a component whose endpoints are both zero.
- `libis_ceig_hqr` and `libis_ceig_hqr_mt` use both components of a square matrix in complex shifted QR. On convergence the eigenvalues are returned in descending `libis_cvec_sort` order. The latter routine returns the complex Schur form in B, whose diagonal may be in a different order. Use leading dimensions of at least n. If an eigenvalue fails to converge within 128 steps, unresolved eigenvalues are NaN and B contains the last iterate.
