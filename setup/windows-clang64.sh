#!/bin/sh
# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
base=$(cygpath -am "$base")
exec python -B "$base/setup.py" windows-clang64 "$@"
