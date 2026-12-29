#!/bin/sh
# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
set -eu
root=$(CDPATH= cd "$(dirname "$0")/.." && pwd)
export BUILD_DIR="${BUILD_DIR:-$root/build}"
sh "$root/src/check_mpfr.sh" "$@"
cmake --build "$BUILD_DIR" --config Release --target libis
