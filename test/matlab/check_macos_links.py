# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Reject ambiguous or embedded numerical dependencies before gateway delivery."""
from pathlib import Path
import sys
import unittest
from unittest.mock import patch

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "matlab/tools"))
import macos_links as links


class MacLinks(unittest.TestCase):
    def test_dependencies(self):
        gmp, mpfr = links.NAMES
        report = "gateway:\n" + "".join(f"\t@rpath/{n} (compatibility version 1.0.0)\n"
                                           for n in (gmp, mpfr))
        self.assertEqual(links.references(report)[gmp], "@rpath/" + gmp)
        for bad in ("gateway:", report.replace(gmp, "libgmp.3.dylib"),
                    report.replace(mpfr, "libmpfr.1.dylib"), report + "@rpath/" + gmp):
            with self.assertRaises(ValueError):
                links.references(bad)

    @patch("macos_links.subprocess.check_call")
    @patch("macos_links.output")
    def test_binary(self, output, call):
        deps = "gateway:\n" + "\n".join("@rpath/" + n for n in links.NAMES)
        paths = "\n".join(f"path {p} (offset 12)" for p in links.SEARCH)
        output.side_effect = [deps, paths, "0000 T _mexFunction"]
        links.inspect("gateway")
        call.assert_called_once_with(["/usr/bin/codesign", "--verify", "gateway"])
        for bad in ([deps.replace("@rpath", "/Users/dev"), paths], [deps, ""],
                    [deps, paths + "\npath /Users/dev (offset 12)"],
                    [deps, paths, "0000 T ___gmpz_init"], [deps, paths, "0000 t _mpfr_init"],
                    [deps, paths, "0000 t _emutls_key_destructor"]):
            output.side_effect = bad
            with self.assertRaises(ValueError):
                links.inspect("gateway")


if __name__ == "__main__":
    unittest.main()
