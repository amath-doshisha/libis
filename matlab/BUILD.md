# Building and accepting MEX files

[日本語版](BUILD.ja.md)

Follow [candidate preparation](../cmake/distribution/SELECTION.md) and work from its root.

These instructions cover private evaluation only. Packaging requires llvm-readobj. An empty direct_dependencies list in BUILD.json cannot distinguish static linkage, indirect linkage and unused libraries. Stop normal packaging if either direct dependency is unconfirmed.

After reviewing provenance and scope, record the LF-normalized SHA-256 and relative path of each new or changed runtime .m file in matlab/runtime.sha256. Packaging also uses llvm-nm.

## Rebuilding from the repository

Never mix old archives with current headers. Normally run `addpath('matlab'); make('R2018a',stable)`. For a saved C archive select a compatible compiler with `mex -setup C`.

```matlab
addpath('matlab/tools')
g = '/opt/homebrew/opt/gmp';
m = '/opt/homebrew/opt/mpfr';
build_gateway('macos/arm64/appleclang','R2018a', ...
    {fullfile(m,'include'),fullfile(g,'include')}, ...
    fullfile(m,'lib','libmpfr.dylib'),fullfile(g,'lib','libgmp.dylib'),stable)
```

Use the confirmed stable release and a new output tree. Supply a path relative to lib/, compatible headers, MPFR and GMP in that order. Windows requires matching runtime DLLs. Results go to `matlab/bin/<release>/<mexext>/<target>/<API>/`. See lib/README.md for Universal dependencies.

Use GNU LGPL v3 for GMP and MPFR. The macOS arm64 example uses replaceable shared libraries. Check both direct references with the platform tools.

Keep only passing builds. Run test/matlab/macos_replacement.py or test/matlab/native_replacement.py with `--reports <work>/replacement-reports`, then package from the root and repeat against the extracted matlab/dist/ ZIP.

```sh
python3 -B matlab/tools/package.py <release> <mexext> --reports <work>/replacement-reports
```

Supply a replacement report for each MEX. Without reports use `--local-only` for private verification.

Gateways retaining CPL notices from f1191057 always require --local-only, even with verified dynamic linkage.

## Developer acceptance before a release decision

Keep runtime tests in `test/matlab/` and list them in `matlab/runtime.sha256`. Keep development-only tests in `test/setup/` and list them in `cmake/distribution/matlab-sources.sha256`. Register each file only once.

In a fresh MATLAB session with libis inactive, run this search path test from the source root. It uses temporary folders and simulated functions without building MEX files.

```matlab
addpath(fullfile(pwd,'test','setup'))
test_activation_paths
```

The test requires `libis:missingSetup` for a missing setup file, `libis:shadow` for an installation conflict and `libis:testDoctor` for a simulated diagnostic failure after activation. It checks that the path and activation information are restored. It rethrows unexpected exceptions and fails if an expected error is absent.

1. Confirm and record the latest stable MathWorks release immediately before building. Exclude prereleases. Neither R2026b history nor API names determine the release.
2. Use C from the same commit and run `python3 -B cmake/distribution/master.py verify`. Remove stale gateways from the staging tree. In a fresh session run `mex -setup C`, `addpath('matlab/tools')` and `accept_gateway(stable,target,api,includes,mpfr,gmp)`. Include the R prefix and keep logs per target and API.
3. Require diagnostics, four regressions and two examples before packaging. Compare trusted ZIPs to a separately stored SHA-256 before extraction.
4. From the root run `python3 -B test/package/matlab_user.py "$ZIP" --stable "$STABLE" --matlab "$MATLAB"` with archive path, verified release and absolute executable path. Test custom code, every gateway and restart in another directory. Record date, release, update, CPU, hashes and outcomes.
5. Mark unavailable platforms explicitly. Use `--development` only to exercise current setup helpers in temporary copies of legacy ZIPs. Exclude those results from acceptance.

## Platforms

Check the [official release](https://www.mathworks.com/products/new_products/latest_features.html) immediately before generating gateways.

|Extension|Archive and dependencies|
|---|---|
|mexmaca64|macos/arm64 or universal2 with supported Xcode and matching CPU libraries|
|mexmaci64|macos/universal2 with Intel runtime and x86_64 dylibs|
|mexw64|windows/x64 with .lib for MSVC or .dll.a for MinGW and matching DLLs|
|mexa64|linux/x86_64 with a supported compiler, shared .so files and runtime paths|

Linux ARM64 is a C target only in this project. The Linux MATLAB target above is x86_64. Do not use the ARM64 C archive for mexa64.

Test each supported R2018a and R2017b API combination via accept_gateway in separate directories.

[macOS gateways](tools/MACOS.md)

Keep acceptance.json beside the tested gateway before running package.py. Check BUILD.json for direct dependencies and legacy notices. Compare THIRD-PARTY.txt with the applicable notices and consult licenses/README.md before redistribution.
