# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
$ErrorActionPreference = 'Stop'
& python -B "$PSScriptRoot/setup.py" windows-msvc @args
exit $LASTEXITCODE
