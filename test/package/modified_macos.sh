#!/bin/bash
# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
# Create two local fixtures from matching, trusted Darwin development packages.
set -eu
: "${GMP_ROOT:?Set GMP_ROOT}" "${MPFR_ROOT:?Set MPFR_ROOT}"
out=${1:?Specify a new temporary directory}
mkdir "$out"
export LC_ALL=C
for lib in gmp mpfr; do
    root=$GMP_ROOT
    extra=()
    if [ "$lib" = mpfr ]; then
        root=$MPFR_ROOT
        extra=("$GMP_ROOT/lib/libgmp.dylib")
    fi
    orig="$root/lib/lib$lib.dylib"
    id=$(otool -D "$orig" | sed -n '2p')
    compat=$(otool -L "$orig" | awk 'NR==2 {gsub(",","",$4);print $4}')
    file="$out/lib$lib.dylib"
    printf 'const char *libis_test_%s_identity(void){return "modified";}\n' "$lib" > "$out/$lib.c"
    /usr/bin/clang -dynamiclib "$out/$lib.c" -Wl,-force_load,"$root/lib/lib$lib.a" \
        -install_name "$id" -compatibility_version "$compat" ${extra[@]+"${extra[@]}"} -o "$file"
    llvm-nm --extern-only --defined-only "$orig" > "$out/$lib.original"
    llvm-nm --extern-only --defined-only "$file" > "$out/$lib.modified"
    for source in original modified; do
        awk 'NF {print $NF}' "$out/$lib.$source" | sort -u > "$out/$lib.$source.names"
    done
    comm -23 "$out/$lib.original.names" "$out/$lib.modified.names" > "$out/$lib.missing"
    test ! -s "$out/$lib.missing"
    grep -Fx "_libis_test_${lib}_identity" "$out/$lib.modified.names"
done
