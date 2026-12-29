# Native binary files

[日本語版](binary.ja.md)

Records have no version field. Read old files on a compatible system and verify values, signs and precision before conversion. Compare byte order, type widths, GMP_NUMB_BITS and MPFR special exponent encodings when moving data. Matching these properties alone cannot establish compatibility.

## Layout

A four-byte ASCII tag such as dvec or zmat precedes the native int length or the row and column counts. Matrices use column order without padding. Elements are double (d), dcomplex (z), one MPFR record (r) or two MPFR records in real, imaginary order (c).

Each MPFR record stores mpfr_prec_t precision, mpfr_sign_t sign and mpfr_exp_t exponent followed by ceil(precision/GMP_NUMB_BITS) native mp_limb_t limbs. Normal values require a set leading bit and zero unused low bits. Signs must be ±1. Precision must fit MPFR and INT_MAX. Normal exponents must fit the configurable range. Writers zero unused special-value limbs. Readers ignore their contents but require the full record.

MATLAB uses int64 precision and exponent, int32 sign and uint64 limbs starting with the least significant limb. Effective bits depend on GMP. Use multi to construct values. MAT files use a separate format.

## Ownership and errors

Pass literal paths to libis_binary_load and libis_binary_save, including paths containing percent signs. For legacy variadic functions use a fixed format such as `dmat_bin_load(&m,&n,"%s",path)`.

Load takes the target type character, matrix flag and output addresses for dimensions and data. It returns 0 on success. Invalid arguments, open failure, a short tag or unsupported format or conversion return 1. Invalid dimensions, short data and allocation failures after tag acceptance return 2. Failure to close overrides the result with 2. On failure expect null data and zero dimensions. Vectors have one column. Use the target type's release routine. A d value can promote to z, r or c. Both z and r can promote to c. The legacy rvec path also reads real parts of zvec.

Save writes a temporary file in the same directory and checks counts, flush, stream errors, close and replacement. Failure returns nonzero. Replacement is per regular file. Earlier successful files remain changed. Hard links, owner, ACLs, extended attributes and power-loss durability are not guaranteed. New POSIX files are private to the owner.

The caller closes FILE streams and checks close errors. libis_real_write leaves flushing to the caller. libis_real_read returns 0 and transfers ownership to the caller on success. Release with rmfree. On failure it returns nonzero and clears a valid output pointer. The stream position may advance. Internal GMP or MPFR memory exhaustion can be fatal.

## Compatibility test

Run `ctest -R binary_native_compat -V`. For two releases build test/integration/native_compat.c against each release. In an empty directory run the old executable with write and the new one with read. Reverse the roles in a second empty directory. The writer replaces native-rvec.bin, native-cvec.bin, native-rmat.bin and native-cmat.bin. Compare values, precision, signed zeros, signed infinities and NaN classification.

|Pair|Check|
|---|---|
|Old and current readers with the same native representation|Test both directions. Compare precision, values, signs of zero and infinity, and NaN classification. Ignore unused special-value storage.|
|Different systems or library builds|Compare integer, precision, sign, exponent and limb widths, GMP_NUMB_BITS, byte order and special exponents. Agreement alone does not establish compatibility.|
|MATLAB and MEX|Store limbs least significant first in uint64 elements. GMP determines the usable bits per limb. MAT files use a different format from native C records.|

## Recovery and reuse

Use the status codes from libis_binary_load and libis_binary_save for recoverable I/O.
Release any previous result before loading again. After failure you can reuse the output variables.
Legacy formatting errors can call LIBIS_FAIL and libis_fatal. The default is EXIT_FAILURE.
libis_set_error_handler returns the previous thread-local handler. A handler must not return.
Returning terminates the process. Nonlocal exits do not release outstanding C resources.
The MEX gateway restores the handler, precision and rounding before reporting an error to MATLAB.
Recovery from memory exhaustion is outside this contract.
