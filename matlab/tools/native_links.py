# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Inspect Windows and Linux gateways without loading MATLAB."""
import argparse
from pathlib import Path
import re
import subprocess


def dependencies(report, windows):
    if windows:
        if "Format: COFF-x86-64" not in report:
            raise ValueError("Expected PE x64")
        names = re.findall(r"^\s*Name: (\S+)", report, re.M)
        return [n.lower() for n in names], []
    if "Format: elf64-x86-64" not in report or "Type: SharedObject" not in report:
        raise ValueError("Expected Linux x86_64 shared object")
    names = re.findall(r"\bNEEDED\s+[^\n]*?\[([^]]+)\]", report)
    paths = re.findall(r"\b(?:RUNPATH|RPATH)\s+[^\n]*?\[([^]]*)\]", report)
    return names, [entry for path in paths for entry in path.split(":")]


def verify(report, windows, variant=None):
    names, paths = dependencies(report, windows)
    if windows:
        prefix = "lib" if "libmpfr-6.dll" in names else ""
        if variant and (variant in ("ucrt64", "clang64")) != bool(prefix):
            raise ValueError(f"Unexpected DLL family for {variant}")
        expected = [prefix+"gmp-10.dll", prefix+"mpfr-6.dll"]
    else:
        expected = ["libgmp.so.10", "libmpfr.so.6"]
        if any(p not in ("$ORIGIN", "$ORIGIN/../..", "$ORIGIN/libis-deps") for p in paths):
            raise ValueError(f"Unexpected runtime search path {paths}")
    linked = sorted(n for n in names if re.search(r"(?:^|[/\\])(?:lib)?(?:gmp|mpfr)[.-]", n))
    if linked != expected:
        raise ValueError(f"Expected direct references to {expected}, found {linked}")
    return linked, paths


def check_import_library(path, symbol):
    if not path.name.lower().endswith((".lib", ".dll.a")):
        raise ValueError(f"Expected an import library: {path}")
    symbols = subprocess.check_output(["llvm-nm", "--defined-only", "--extern-only", path],
                                      text=True)
    if not any(line.split()[-2:] in (["I", symbol], ["T", symbol]) for line in symbols.splitlines()):
        raise ValueError(f"{path} does not define import slot {symbol}")


def read(path):
    windows = path.suffix == ".mexw64"
    if not windows and path.suffix != ".mexa64":
        raise ValueError(path)
    report = subprocess.check_output(["llvm-readobj", "--file-headers",
        "--coff-imports" if windows else "--dynamic-table", path], text=True)
    return report, windows


def inspect(path, variant=None):
    return verify(*read(path), variant)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gateway", type=Path)
    parser.add_argument("--variant")
    parser.add_argument("--imports", nargs=2, type=Path, metavar=("GMP", "MPFR"))
    args = parser.parse_args()
    if args.imports:
        check_import_library(args.imports[0], "__imp___gmpz_init")
        check_import_library(args.imports[1], "__imp_mpfr_get_version")
    print(inspect(args.gateway, args.variant))
