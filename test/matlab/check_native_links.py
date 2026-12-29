# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Test native policy and audit unverified historical gateways separately."""
from pathlib import Path
import sys
import subprocess
import unittest
from unittest.mock import patch
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/"matlab/tools"))
import native_links as links

PE = "Format: COFF-x86-64\n  Name: mpfr-6.dll\n  Name: gmp-10.dll\n"
ELF = """Format: elf64-x86-64
Type: SharedObject
0x1 NEEDED Shared library: [libgmp.so.10]
0x1 NEEDED Shared library: [libmpfr.so.6]
0x1d RUNPATH Library runpath: [$ORIGIN/libis-deps:$ORIGIN]
"""


class Policy(unittest.TestCase):
    def test_static_configuration(self):
        result = subprocess.run(["cmake", "-DLIBIS_BUILD_MEX=ON",
            "-DLIBIS_DEPENDENCY_LINKAGE=STATIC", "-P", root/"cmake/Dependencies.cmake"],
            text=True, capture_output=True)
        self.assertNotEqual(result.returncode, 0)
        self.assertIn("MEX requires shared GMP and MPFR", result.stderr)

    def test_windows(self):
        for variant in ("msvc", "clang-cl", "ucrt64", "clang64"):
            report = PE if variant in ("msvc","clang-cl") else PE.replace("Name: ", "Name: lib")
            links.verify(report, True, variant)
            for bad in ("gmp.lib", "gmp.dll.a", "gmp-9.dll", "mpfr-6.dll", "libgmp-10.dll"):
                with self.assertRaises(ValueError):
                    links.verify(report.replace("gmp-10.dll",bad), True, variant)
        with self.assertRaises(ValueError):
            links.verify(PE, True, "ucrt64")

    @patch("native_links.subprocess.check_output")
    def test_import_library(self, output):
        symbol = "__imp___gmpz_init"
        for name in ("gmp.lib", "libgmp.dll.a"):
            output.return_value = ("00000000 T " if name.endswith(".lib") else "00000000 I ") + symbol
            links.check_import_library(Path(name), symbol)
        for bad in ("gmp-10.dll", "libgmp.a"):
            with self.assertRaises(ValueError):
                links.check_import_library(Path(bad), symbol)
        for output.return_value in ("00000000 T __gmpz_init", " U "+symbol, " I "+symbol+"2"):
            with self.assertRaises(ValueError):
                links.check_import_library(Path("gmp.lib"), symbol)

    def test_linux(self):
        links.verify(ELF, False)
        for bad in ("/home/user", "", ".", "$ORIGIN:/tmp", "/usr/local/lib"):
            with self.assertRaises(ValueError):
                links.verify(ELF.replace("$ORIGIN/libis-deps",bad), False)
        for bad in ("libgmp.a","/tmp/libgmp.so.10","libgmp.so.9","libmpfr.so.6"):
            with self.assertRaises(ValueError):
                links.verify(ELF.replace("libgmp.so.10",bad), False)


def historical(storage):
    for ext, variants in (("mexw64", ("msvc","clang-cl","ucrt64","clang64")), ("mexa64",("clang",))):
        with ZipFile(storage/f"matlab/dist/preview/libis-matlab-R2026b-{ext}-UNVERIFIED.zip") as z:
            for variant in variants:
                for api in ("R2017b","R2018a"):
                    tail = f"R2026b/{ext}/{variant}/{api}/multi_mex.{ext}"
                    path = storage/"matlab/preview"/tail
                    if path.read_bytes() != z.read("matlab/bin/"+tail):
                        raise ValueError(tail)
                    report, windows = links.read(path)
                    names, paths = links.dependencies(report, windows)
                    if windows:
                        expected = ("lib" if variant in ("ucrt64","clang64") else "")+"mpfr-6.dll"
                        if [n for n in names if "gmp" in n or "mpfr" in n] != [expected]:
                            raise ValueError(names)
                        try:
                            links.verify(report, True, variant)
                        except ValueError as error:
                            if "Expected direct references" not in str(error):
                                raise
                        else:
                            raise AssertionError("Indirect GMP passed release check")
                    else:
                        links.verify(report, False)
                    print(variant, api, names, "RPATH/RUNPATH", paths)


if __name__ == "__main__":
    if sys.argv[1:2] == ["--historical"]:
        import argparse
        parser = argparse.ArgumentParser(description=__doc__)
        parser.add_argument("--historical", nargs="?", const=root, type=Path,
                            help="evaluation tree containing matlab/preview and matlab/dist")
        historical(parser.parse_args().historical)
    else:
        unittest.main()
