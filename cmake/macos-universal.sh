#!/bin/sh
# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
# Build local Universal dependencies without modifying /usr/local.
set -eu
root=$(CDPATH= cd "$(dirname "$0")/.." && pwd)
archive=${1:?Usage: sh cmake/macos-universal.sh gmp-6.3.0.tar.xz [MPFR-prefix]}
mpfr=${2:-/usr/local}
dest="$root/build/universal-gmp"
test "$(uname -s)" = Darwin
test -f "$mpfr/include/mpfr.h"
check_archs() {
  archs=$(lipo -archs "$1")
  for arch in arm64 x86_64; do
    case " $archs " in
      *" $arch "*) ;;
      *) echo "$1 lacks $arch" >&2; exit 1 ;;
    esac
  done
}
check_archs "$mpfr/lib/libmpfr.a"
digest=a3c2b80201b89e68616f4ad30bc66aee4927c3ce50e33929ca819d5c43538898
printf '%s  %s\n' "$digest" "$archive" | shasum -a 256 -c -
work=$(mktemp -d /tmp/libis-gmp.XXXXXX)
trap 'rm -rf "$work"' EXIT
tar xf "$archive" -C "$work"
case "$(uname -m)" in
  arm64) build=aarch64-apple-darwin ;;
  x86_64) build=x86_64-apple-darwin ;;
  *) exit 1 ;;
esac
for cpu in arm64 x86_64; do
  mkdir "$work/$cpu"
  (
    cd "$work/$cpu"
    CC="clang -arch $cpu -mmacosx-version-min=13.0" CFLAGS=-O2 \
      ../gmp-6.3.0/configure --build="$build" --host="$cpu-apple-darwin" \
      --disable-assembly --disable-shared --enable-static --prefix="$work/install-$cpu"
    make -j "${JOBS:-6}"
    make install
  )
done
lipo -create "$work"/install-*/lib/libgmp.a -output "$work/libgmp.a"
check_archs "$work/libgmp.a"
mkdir -p "$dest/include" "$dest/lib"
for cpu in arm64 x86_64; do
  cp "$work/install-$cpu/include/gmp.h" "$dest/include/gmp-$cpu.h"
done
cat > "$dest/include/gmp.h" <<'HEADER'
#if defined(__arm64__)
#include "gmp-arm64.h"
#elif defined(__x86_64__)
#include "gmp-x86_64.h"
#else
#error Unsupported Universal architecture
#endif
HEADER
# A dynamic MPFR can load the old GMP even if the executable links a new one.
cp "$mpfr/include/mpfr.h" "$dest/include/"
cp "$mpfr/lib/libmpfr.a" "$work/libgmp.a" "$dest/lib/"
