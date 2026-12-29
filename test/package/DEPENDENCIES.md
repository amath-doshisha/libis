# Selecting and replacing GMP and MPFR

[日本語版](DEPENDENCIES.ja.md)

CMake's LIBIS_DEPENDENCY_LINKAGE is independent of BUILD_SHARED_LIBS for libis. Match linkage when consuming the installed package.

|Mode|Purpose|
|---|---|
|AUTO|Development default. Prefer shared libraries, allow static ones and investigate UNKNOWN.|
|SHARED|Require shared libraries (import libraries on Windows). Reject mismatches and unknown types.|
|STATIC|Require static GMP and MPFR for development tests.|

For ambiguous Windows extensions provide llvm-nm, dumpbin or nm and explicit paths if needed. Resolve Linux linker scripts to actual libraries.

## Example

Install Python 3, CMake, a C compiler, llvm-nm and llvm-readobj. Use matching shared and static libraries on a single macOS architecture.

```sh
export GMP_ROOT="$(brew --prefix gmp)" MPFR_ROOT="$(brew --prefix mpfr)"
export PATH="$(brew --prefix llvm)/bin:$PATH"
work=$(mktemp -d)
bash test/package/modified_macos.sh "$work/modified"
cmake -S . -B "$work/build" -DCMAKE_BUILD_TYPE=Release -DBUILD_TESTING=ON \
  -DBUILD_SHARED_LIBS=OFF -DLIBIS_DEPENDENCY_LINKAGE=SHARED \
  -DLIBIS_TEST_REPLACEMENT=ON \
  -DLIBIS_MODIFIED_GMP="$work/modified/libgmp.dylib" \
  -DLIBIS_MODIFIED_MPFR="$work/modified/libmpfr.dylib"
cmake --build "$work/build" --config Release --parallel
ctest --test-dir "$work/build" -C Release -R '^dependency_' --output-on-failure
```

The test script adds identification functions to static builds and creates shared libraries, preserving public symbols and numerical code. Keep test libraries and reports containing absolute paths private.

- dependency_modes tests selection, rejection, cache changes, archive contents and dependency types. Test switching where both types are available on macOS and Linux.
- dependency_providers checks header and runtime versions, loaded locations and numerical results within the same native process with shared providers.
- dependency_report uses llvm-readobj to generate dependencies-Release.json for link inputs and runtime resolution.
- Opt in to dependency_replacement for replacement-Release.json. Compare the executable SHA-256, actual library paths and contents, and 36 results for baseline, GMP only, MPFR only and both replacements. Search paths change only in child processes. Wrong DLL precedence fails the test.

Results apply only to the tested executable and environment. Verify other applications, CPUs and MEX separately. Check archive member names and local and public definitions per slice. Retain [notices and texts](../../cmake/licenses/README.md) even for header material.

Run the shell example from the repository root. Check that CTest actually ran the selected dependency tests and reported zero failures.

For a static C kit, pass --modified GMP_FILE MPFR_FILE --reports REPORT_DIR to release.py build. Use compatible shared replacements. Test all four combinations before packaging. The report is bound to the exact archive and client. A modified build of the same version does not establish compatibility with other versions.

For a locally built MEX, run test/matlab/macos_replacement.py or test/matlab/native_replacement.py with --reports and the two original and two replacement libraries. Check the loaded providers in fresh MATLAB processes. Keep the gateway and its report private, separate from the C client evidence.

On Windows, the C probe retries temporary directory removal for up to 30 seconds if a DLL is still mapped. A persistent permission error fails the trial.
