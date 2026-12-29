# GMP and MPFR — GNU LGPL version 3

[日本語版](README.ja.md)

libis uses [GMP](https://gmplib.org/) and [GNU MPFR](https://www.mpfr.org/) under GNU LGPL version 3. This preserves GMP 6's GPL option and any upstream permission to use later versions.

libis uses GMP and GNU MPFR under GNU LGPL version 3. The MIT License covers original libis code and documentation. Upstream license options remain unchanged. Keep this notice and both full texts with binary deliveries, including code compiled from library headers.

- [GNU Lesser General Public License v3](LGPL-3.0.txt)
- [GNU General Public License v3](GPL-3.0.txt)

The texts are COPYING.LESSER and COPYING from GNU MPFR 4.2.2. Check upstream copyright, changes, corresponding sources and delivery arrangements for each modified or bundled library.

## Notices and license texts

LGPL §3 covers header material and §4 covers combined works. The §3 exception is limited to numerical parameters, layouts and accessors, and macros, inline functions and templates of ten lines or fewer. The original libis code uses the MIT License.

For each binary, identify GMP and MPFR and state that the LGPL covers the libraries and their use. Include both license texts. This project also supplies these notices for header material within the exception in LGPL §3.

## Before redistribution

1. Keep GMP and MPFR outside the C archive. Record versions, origin, modifications and direct and indirect dependencies per program, shared library or MEX. BUILD.json records build-time versions only.
2. Check operation with modified ABI-compatible providers. Library names alone cannot establish this.
3. Include changes, build scripts, objects, instructions and data required to relink. Review §4(e) for installation information.
4. Check MathWorks terms separately for MEX. Withhold unverified binaries.

Supply GMP and MPFR separately. Use shared libraries already present on the user’s system and verify operation with interface-compatible modified versions (LGPL §4(d)(1)). New MEX builds must link directly to both shared libraries. For §4(d)(0), provide Minimal Corresponding Source and Corresponding Application Code suitable for relinking under GPL §6, with build instructions and any required Installation Information. Test replacement or relinking. Permit library modifications and reverse engineering for debugging those modifications. Where runtime copyright notices appear, include the library notices and directions to both licenses.

## Relinking example

Set DEPS to an alternative prefix with ABI-compatible GMP and MPFR, APP_OBJ to a relinkable user object, and LIBIS to its matching libis.a. For a real distribution include tested commands and platform-specific flags.

```sh
cc "$APP_OBJ" "$LIBIS" "$DEPS/lib/libmpfr.a" "$DEPS/lib/libgmp.a" -lm -o relinked
./relinked
```
