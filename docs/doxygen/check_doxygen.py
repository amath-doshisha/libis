# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Reject the known comment scanner crash before writing documentation."""
import re
import subprocess
import sys


def validate(version):
    match = re.match(r"^(\d+\.\d+\.\d+)(?!\d)", version)
    if not match:
        raise ValueError(f"Unrecognized Doxygen version: {version!r}")
    if match.group(1) == "1.18.0":
        raise ValueError(
            "Doxygen 1.18.0 can crash in commentscanYYlex (SIGBUS). "
            "Select a fixed build with DOXYGEN or --doxygen. See test/README.md.\n"
            "Doxygen 1.18.0 はコメント解析中に異常終了するため使用できません。"
            "修正版の指定方法は test/README.ja.md を参照してください。"
        )


def check(executable):
    result = subprocess.run([executable, "--version"], check=True, timeout=15,
                            stdout=subprocess.PIPE, text=True, encoding="utf-8")
    version = result.stdout.strip()
    print(f"Doxygen {version} ({executable})", flush=True)
    validate(version)


if __name__ == "__main__":
    try:
        check(sys.argv[1])
    except (OSError, ValueError, subprocess.SubprocessError) as exc:
        sys.exit(f"Doxygen preflight failed: {exc}")
