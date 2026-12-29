# macOS MATLAB gateways

[日本語版](MACOS.ja.md)

Build in a fresh staging tree. Use the current stable MATLAB, Python 3.9+,
Xcode command line tools and matching GMP and MPFR headers and dynamic
libraries. For Apple Silicon with Homebrew, pass the absolute paths to
`/opt/homebrew/opt/mpfr/lib/libmpfr.dylib` and
`/opt/homebrew/opt/gmp/lib/libgmp.dylib` to `accept_gateway`, in that order.
Use a fresh MATLAB process per variant and API. CMake with
`LIBIS_BUILD_MEX=ON` also requires shared GMP and MPFR, even for static libis.

Each new gateway directly references `@rpath/libgmp.10.dylib` and
`@rpath/libmpfr.6.dylib`. For local replacements, put trusted ABI-compatible
files or symlinks with those versioned names in a directory named
`libis-deps` beside the MEX. This directory precedes the Homebrew fallback
directories. Restart MATLAB and run `d=multi_mex('libis_dependencies')`
to inspect the two direct providers and versions. Check any additional
dependencies of replacement libraries separately. Avoid changing MATLAB's
own libraries. No dependency files are added to the kit by this procedure.

Run the following from the source root with MATLAB pointing to the batch
executable and KIT pointing to a trusted extracted arm64 test kit.

```sh
export GMP_ROOT=/opt/homebrew/opt/gmp MPFR_ROOT=/opt/homebrew/opt/mpfr
trial=$(mktemp -d)
bash test/package/modified_macos.sh "$trial/libs"
python3 -B test/matlab/macos_replacement.py "$MATLAB" "$KIT" \
  "$GMP_ROOT/lib/libgmp.dylib" "$MPFR_ROOT/lib/libmpfr.dylib" \
  "$trial/libs/libgmp.dylib" "$trial/libs/libmpfr.dylib"
```

This checks normal loading and three replacement combinations in separate
processes, including numerical tests, provider paths and unchanged MEX hashes.
The build uses local ad hoc signing. Release signing and redistribution
approval are separate steps.

Run the shell commands from the staged repository root. Compare all four runs against the same MEX hash before accepting the report.
