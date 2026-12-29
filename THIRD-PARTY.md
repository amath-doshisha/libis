# Third-party components in libis

[日本語版](THIRD-PARTY.ja.md)

The MIT grant covers original work in this revision. Third-party components and prior binaries have separate terms. Hold evaluation packages. Compare each binary's commit, BUILD.json and THIRD-PARTY.txt and stop distribution on discrepancies.

The MIT License covers the original MATLAB code and MEX interface source in libis. It does not cover MathWorks materials. The MATLAB distribution is source-only. Users build MEX files locally.

MATLAB® and MathWorks® are registered trademarks of The MathWorks, Inc. libis is an independent project. [Trademarks](https://www.mathworks.com/company/aboutus/policies_statements/trademarks.html)

|Source|Version and use|Terms and action|
|---|---|---|
|[MT19937](https://www.math.sci.hiroshima-u.ac.jp/m-mat/MT/emt.html)|2002 initialization update with 2005 notice in mt19937ar.c and its header|BSD 3-Clause style. Keep the copyright, conditions and disclaimer in MT19937.txt.|
|[GeneralHashFunctions](https://www.partow.net/programming/hashfunctions/index.html)|Arash Partow, 2002. C sources obtained 2026-12-28 including the header and HashTest.c|MIT. Retain GeneralHashFunctions.txt.|
|[GNU GMP](https://gmplib.org/)|6.x multiple-precision integers, verify each build|GNU LGPL v3, installed separately|
|[GNU MPFR](https://www.mpfr.org/)|4.x multiple-precision floating point, verify each build|GNU LGPL v3, installed separately|
|[MATLAB](https://www.mathworks.com/products/matlab.html)|Optional MEX. Check release, update and agreement type|Follow MathWorks terms. Exclude headers, version code, SDK and runtime.|

## GMP and MPFR sources and linkage

Test examples follow. Verify headers, loaded paths, runtime versions and package sources for each artifact.

|Host|Source|GMP / MPFR|Runtime names|
|---|---|---|---|
|macOS arm64|Homebrew|6.3.0 / 4.2.2|libgmp.10.dylib, libmpfr.6.dylib|
|Windows x64 MSVC or clang-cl|vcpkg x64-windows|6.3.0 / 4.2.2|gmp-10.dll, mpfr-6.dll|
|Windows x64 UCRT64 or CLANG64|MSYS2|6.3.0 / 4.2.2|libgmp-10.dll, libmpfr-6.dll|
|Ubuntu 24.04 x86_64|Ubuntu packages|6.3.0 / 4.2.1|libgmp.so.10, libmpfr.so.6|

Keep both implementations out of libis archives. New MEX files link directly and dynamically to both. Older builds can link statically or through MPFR. These examples do not certify old binaries or MATLAB compatibility.

## Per-binary checks

- GeneralHashFunctions switched to MIT in 2688a5e8. C revision f1191057 and MEX builds based on it have Common Public License notices. Do not apply the new grant retroactively.
- Inspect actual linkage. Static MEX builds may require relinking materials in addition to notices. Read README.md beside the GNU texts.
- For compiler and OS runtimes and any bundled DLL, shared or embedded code, document versions, origin, modifications, terms and notices before redistribution.
- Find original texts in cmake/licenses/ in source and licenses/ beside this file in installations and ZIPs. THIRD-PARTY.txt contains notices extracted from source.

This inventory covers the current sources. Retain the original notices and check the actual build revision and linked libraries. The current MIT grant for GeneralHashFunctions does not cover older CPL-labelled binaries. Do not redistribute evaluation builds.

See NOTICE.md for the accompanying notices.
