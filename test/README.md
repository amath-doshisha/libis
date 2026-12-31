# Testing libis

[日本語版](README.ja.md)

Record source inspection separately from execution on the target OS. POST_PUBLICATION keeps deferred trials in the unexecuted count.

[Acceptance results](../cmake/distribution/SELECTION.md) separate supplied binaries, required prepublication trials and all platforms. Outstanding trials and failures are distinct. Publication needs separate approval.

Route III failures remain in the overall result. After partial runs, check for changes to required trials and missing deferral reasons before publication.

Use a dedicated build directory at the repository root with GMP, MPFR, CMake and a C11 compiler.

```sh
cmake -S . -B build/tests -DBUILD_TESTING=ON -DLIBIS_BUILD_PROGRAMS=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/tests --config Release --parallel
ctest --test-dir build/tests -C Release --output-on-failure
ctest --test-dir build/tests -C Release -L numerical --output-on-failure
```

The `matlab_setup_mock` test exercises recovery without starting MATLAB. On Windows it runs PowerShell repeatedly to check access permissions on temporary files. Allow up to 30 minutes for the test and 120 seconds for each crash simulation. Other systems retain limits of 30 and 10 seconds respectively.

## Selecting tests

|Location|CTest labels|Coverage|
|---|---|---|
|unit/|unit|mt19937_sequence with single and array seeds and core arithmetic|
|numerical/|numerical|MPFR references, intervals and numerical residuals|
|regression/|regression, diagnostic, numerical|18 C regression tests. test_strings also checks each split field and the position of the NULL terminator.|
|integration/|integration, api, cli|Application linkage and command-line behavior|
|api/|api, integration, package, standalone|[API compatibility](../docs/guides/api.md) and public headers|
|package/|package, integration|Notices, dependencies, installation and packaging|
|matlab/|matlab, static|Dispatch and MEX behavior|
|docs/|docs, static, integration|Guides and generated documentation|
|../samples/|samples, numerical, matlab|Worked examples|
|plot/|outside CTest|semilogy.par for Grace|

Tests can have multiple labels. For display-oriented examples inspect numerical output as well as exit status.

## Regression comparisons

Run `python3 cmake/collect.py build/tests` to collect output.

- test_array rejects its unsupported default shape with exit 1 and a diagnostic.
- test_cnewton checks an approximate solution. Its default case does not establish existence.
- Legacy `make -C test` uses a [host-specific archive](../lib/README.md#legacy-make) and include/. Use `make -C test check` for the CMake suite.

## MATLAB

After building a local R2018a API gateway, run the following with its MATLAB executable. Three sessions check a separate copy, path preservation, refusal to overwrite, relocation, calculations and rejection of a missing sample. A temporary startup.m tests automatic setup and removal. Expect LOCAL_INSTALL_OK and STARTUP_REMOVAL_OK.

```sh
python3 -B test/package/matlab_install.py /absolute/path/to/matlab
```

Run `python3 test/matlab/check_dispatch.py` for static dispatch checks.

```sh
cmake -S . -B build/mex-R2018a -DLIBIS_BUILD_MEX=ON -DLIBIS_MEX_API=R2018a -DBUILD_TESTING=ON
cmake --build build/mex-R2018a --target multi_mex --config Release
ctest --test-dir build/mex-R2018a -C Release -L matlab --output-on-failure
```

matlab_layout stages MEX and examples. Distinguish matlab_installed execution from `ctest --test-dir build/mex-R2018a -C Release -R "^matlab_layout$" -V`.

For R2017b replace R2018a throughout and use a separate build.

## Installed package

Use CMake 3.21 or later. For static builds disable shared libraries.

```sh
cmake --preset shared
cmake --build --preset shared
ctest --preset shared -L package -V
```

- package/install.cmake.in exercises the installed CMake package from a clean project.
- package/pkgconfig.cmake checks libis.pc.
- With Python 3 and llvm-readobj on Windows run `python3 -B test/api/check_dll.py path/to/libis.dll`.

## Documentation

Run `python3 -B test/docs/check.py` with Python 3 to check links, AI guide references, examples and both languages.

docs_ai_example builds the guide program after installed_package with Python 3.

With Doxygen and make available at configuration, run `ctest --test-dir build/tests -L docs --output-on-failure` to validate both editions, the language selector and both symbol lists. Run `make docs` to generate local HTML.

Generation logs the Doxygen version before processing input. Version 1.18.0 can crash in the comment scanner (SIGBUS) and is rejected even if a previous run succeeded. Use a fixed build such as [upstream revision 26e90877](https://github.com/doxygen/doxygen/commit/26e908779f448574c6b8918aff21a40565a89a57), a development snapshot reporting 1.19.0. The version string alone does not identify the snapshot.

From the repository root, substitute the absolute path below. Choose the command for direct generation, isolated verification or CMake configuration. The isolated check fails if either Doxygen warning log contains diagnostics.

```sh
doxygen_bin=/absolute/path/to/doxygen
make docs DOXYGEN="$doxygen_bin"
python3 -B test/docs/check.py --doxygen "$doxygen_bin"
cmake -S . -B build/tests -DLIBIS_DOXYGEN="$doxygen_bin"
```

manual_contracts checks documented behavior independently of Doxygen.

## Compare with saved results from the same environment

Match OS, architecture and compiler. In a fresh directory run `python /path/to/libis/cmake/collect.py /path/to/executables` (use Release on Visual Studio), then `python /path/to/libis/test/regression_compare.py /path/to/baseline results`. Compare status, stdout and stderr for 30 examples and 36 references. Normalize line endings and test_func addresses. Use collect.py residuals to interpret changes such as eigenvector signs.

## Additional numerical checks

- test_rmulti checks significant bits of 1 + 2⁻ⁱ at 128 bits and ties to even for i = 128. test_func, test_fvec and test_gb compare allocations and releases.
- bigint_arithmetic tests signs, reduction, arithmetic, zero, one and negative exponents, reciprocals and aliasing with exact numerators and denominators.
- jacobian checks values and analytic derivatives of F(x,y) = (x² + 3y, xy − y²) at (2,−1) with stride 3 and padding checks.
- deig_repeated runs test_deig -t4 -n 5 and checks residuals for returned pairs without demanding all repeated eigenvalues. For the 5-by-5 case, the test rejects zero vectors and checks the Gram determinant when two pairs are returned. The maximum residual must be below 1e-12. Require at least one pair for this fixed five-dimensional test.

- interval_operations.c checks real and complex midpoint comparisons, mixed endpoints, modes, binary exponents, integer conversion and scaling.
- complex_qr.c tests eigenvalues and multiplicities, Schur form, Frobenius norm, preserved input and column padding at 53, 128 and 256 bits.
- interval_bounds.c compares directed rounding with 1/3 and checks zero endpoints in division, singleton integer powers and unsupported non-singleton exponents. See Moore, Kearfott and Cloud, *Introduction to Interval Analysis*.
- lu.c and eigenpairs.c use infinity norms for backward errors and normalized residuals. For repeated eigenvalues compare projectors after libis_deig_sort. libis_dhpeig returns k converged real pairs. For diag(2,2,5) and diag(5,2,2) allow 0 ≤ k ≤ 3 and check nonzero vectors and residuals for only the first k pairs. See Higham, *Accuracy and Stability of Numerical Algorithms*, 2nd ed.
- newton.py recomputes trigonometric and polynomial residuals. Expect proof failure for the former and success for the latter even if both residuals are small.

## MATLAB gateway layout

Keep MEX and test ZIPs outside the main Git repository. With legacy fixtures run `addpath('test/matlab'); test_multi_binaries`.

Every C fragment in `matlab/c/` must be reachable from `multi_mex.c` through
quoted includes. Run `python3 test/matlab/check_dispatch.py` after changes.
The 18 unlinked fragments last present in d02db586 were removed. If you
included them directly, migrate to the corresponding `@multi` methods and
the current array conversion helpers used by the gateway.

## Legacy files

- Historical experiments matlab/untitled.m (256-bit matrix strings) and matlab/untitled2.m (double and 1024-bit eigenvalue plots) are absent from this checkout. They cleared the workspace and figures. Do not include old copies in automated tests or installations.

## Checking a candidate

Run `python3 test/package/verify_kit.py lib /path/to/trusted/SHA256SUMS` from the root. See [packaging](../cmake/distribution/README.md).

### MT19937 notice

Supply the generated notice and target ZIP, for example for C:

```sh
python3 -B test/package/mt_notice_check.py build/tests/THIRD-PARTY.txt lib/dist/*.zip
```

### GMP and MPFR notices and packages

lgpl_package checks original GNU texts, missing files and changes.

```sh
python3 -B test/package/lgpl_check.py build/tests/THIRD-PARTY.txt /path/to/new-kit.zip
```

### MATLAB archives

matlab_kit_contents runs without MATLAB. Use `python3 -B test/matlab/check_distribution.py target.zip` for a specific archive.

### License documents

license_documents checks project terms and third-party notices.

```sh
python3 -B test/package/legal_docs.py build/tests/THIRD-PARTY.txt /path/to/share/doc/libis /path/to/new-kit.zip
```

### Use and redistribution in both languages

docs_license_guides checks README and language-specific terms. docs_generate checks HTML generation.

license_delivery checks all 12 documents including generated notices. matlab_kit_contents checks MATLAB archives.

### License audit

license_audit checks sources and host dependencies. license_audit_regression tests rejection of inconsistent data.

```sh
python3 -B test/package/license_audit.py --complete \
  --probe build/license_versions --install /path/to/prefix \
  --c-zip /path/to/c.zip --matlab-zip /path/to/matlab.zip \
  --staging /path/to/empty-release-directory
```

|Item|Coverage|
|---|---|
|LIC-01–04|MIT grant, upstream texts, MT19937 and attribution|
|LIC-05|Host header and runtime versions, ZIP dependency records|
|LIC-06|C external dependencies, dynamic MEX references and definitions|
|LIC-07|GNU texts, inventory, replacement and corresponding source|
|LIC-08–10|Installation, C ZIP and MATLAB ZIP|
|LIC-11|Reconstruct C packages and check allowed MATLAB contents|
|LIC-12|Keep the dedicated release workspace empty during the hold|

FAIL returns 1. NOT_RUN denotes unchecked cases. Require --complete for complete coverage. PASS does not authorize publication.

### Citation metadata

citation_metadata checks [CITATION.cff](../CITATION.cff). Run `cffconvert --validate` and `cffconvert -f bibtex` where available.

### Final audit across targets

The following reproduces historical builds only. Use a separate complete snapshot. For current work see [selection](../cmake/distribution/SELECTION.md).

```sh
python3 -B test/package/final_audit.py --probe build/license_versions \
  --install /path/to/static-prefix --install /path/to/shared-prefix \
  --staging /path/to/empty-release-directory
```

Historical scope covers ten C targets and saved R2026b gateways.

Exit 1 means mismatch. Exit 2 preserves the external hold even after successful comparison. See final_audit_regression.

### Copyright notices

copyright_notices covers COPY-01 through COPY-10.

### MIT License

mit_license runs MIT-T01 through MIT-T15.

[Dependency replacement tests](package/DEPENDENCIES.md)

The API checks use compat.c and the package probes in test/package/probes.cmake. Kit verification also checks TESTS.json when present. The license checks use cmake/distribution/license_bundle.py.
