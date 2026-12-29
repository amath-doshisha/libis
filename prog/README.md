# libis command-line applications

[日本語版](README.ja.md)

Sources are grouped by purpose. Executable names are unchanged. Use `-h`, `-help` or `--help` for options.

|Directory|Command|Purpose|
|---|---|---|
|generate|matgen|Generate Toeplitz, Frank and ipjfact matrices|
|generate|matgen_dhToda|Generate matrices with a discrete Toda system|
|display|matshow|Display and export vectors and matrices|
|display|matshow2|Compare entries of square matrices of equal order|
|display|imatshow2|Compare multiple-precision vectors using interval radii|
|transform|mattrans|Transpose matrices|
|eigen|mateig|Compute eigenvalues and eigenvectors|
|eigen|mateig_krawczyk|Verify approximate eigenpairs with the Krawczyk method|
|eigen|dqds_rmulti|Run multiple-precision dqds on a matrix or its diagonal and off-diagonal vectors|
|eigen|eig_dqds|Run dqds with fixed filenames|
|nonlinear|solve_newton|Solve nonlinear equations by Newton's method and estimate errors|

## Build and test

Run from the root with GMP, MPFR, CMake and a C11 compiler. Python 3 enables the cli_numeric numerical test.

```sh
cmake -S . -B build/programs -DLIBIS_BUILD_PROGRAMS=ON -DBUILD_TESTING=ON -DCMAKE_BUILD_TYPE=Release
cmake --build build/programs --config Release --target libis_programs --parallel
ctest --test-dir build/programs -C Release -L cli --output-on-failure
```

Alternatively use `make -C prog check`. Legacy `make -C prog` uses [platform archives](../lib/README.md#legacy-make) and `include/`, writing executables directly under prog.

## Examples

For multi-configuration builds such as Visual Studio, substitute `build/programs/Release` for the executable directory. Use a new working directory to prevent overwriting output files.

```sh
bin="$PWD/build/programs"
work=$(mktemp -d) && cd "$work" || exit 1
"$bin/matgen" -n 3 -entry 1,3,1 -o sym.dat
"$bin/matshow" sym.dat
"$bin/mattrans" sym.dat -o transpose.dat
"$bin/matshow2" -input1 sym.dat -input2 transpose.dat
"$bin/mateig" sym.dat -rhpeig -o-val r.dat -o-vec v.dat -o-val-e err.dat
"$bin/mateig_krawczyk" r.dat v.dat sym.dat
"$bin/imatshow2" -input1 r.dat -interval1 err.dat -input2 r.dat -rsub -vv
"$bin/dqds_rmulti" -in sym.dat -out eigen.bin
"$bin/solve_newton" -eqs '{x-1,y-2,z-3}' -n 10
```

- Specify `-prec` in bits. Where supported, use `-f` or `-e` for display precision. Supply plain integers without units.
- Match input types and lengths for `imatshow2`. Set the second radius with `-interval2` (default point). In first-input order, match each value to the closest unused second value. Use `-rrel` or `-crel` for binary midpoint/radius output.
- Supply a symmetric tridiagonal matrix of order at least 2 to `dqds_rmulti`. Only the diagonal and upper off-diagonal are read. Symmetry and other entries are unchecked. For double vectors of lengths n and n−1, use `-form 1 -indiag A0.bin A1.bin`.
- `eig_dqds` reads A0.bin and A1.bin in the current directory and writes lambda.bin and lambda_time.txt.
- Files use libis binary format. Inspect each command's results for eigenpair counts and verification status.

Back up inputs before running fixed-name commands. A successful exit alone does not prove existence or uniqueness of a solution.
