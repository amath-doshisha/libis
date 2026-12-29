#!/bin/sh
# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
set -eu
root=$(CDPATH= cd "$(dirname "$0")/.." && pwd)
cmake -S "$root" -B "${BUILD_DIR:-$root/build}" -DCMAKE_BUILD_TYPE=Release "$@"
