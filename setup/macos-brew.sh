#!/bin/sh
# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
set -eu
base=$(CDPATH= cd -- "$(dirname -- "$0")" && pwd)
exec python3 -B "$base/setup.py" macos-brew "$@"
