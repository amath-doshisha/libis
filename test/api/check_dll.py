# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Compare a Windows DLL export table with the public C inventory."""
import argparse
from pathlib import Path
import re
import subprocess

from check import compare, inventory


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("dll", type=Path)
    parser.add_argument("--reader", default="llvm-readobj")
    args = parser.parse_args()
    symbols = Path(__file__).resolve().parents[2] / "cmake/public-symbols.txt"
    output = subprocess.check_output(
        [args.reader, "--coff-exports", args.dll], text=True
    )
    names = re.findall(r"^\s*Name: (\S+)", output, re.MULTILINE)
    if len(names) != output.count("Export {") or len(set(names)) != len(names):
        raise SystemExit("Unexpected unnamed or duplicate DLL export")
    compare("DLL exports", inventory(symbols), set(names))
    print("DLL exports", len(names))


if __name__ == "__main__":
    main()
