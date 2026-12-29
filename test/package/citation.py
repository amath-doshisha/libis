# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Keep the reviewed CFF fields and README in sync without requiring PyYAML."""
from pathlib import Path
import unittest

ROOT = Path(__file__).resolve().parents[2]
URL = "https://github.com/amath-doshisha/libis"


def check(cff, readme):
    # Pin this small YAML layout. Review new fields when release terms are settled.
    title = readme.splitlines()[0]
    if not title.startswith("# ") or "[CITATION.cff](CITATION.cff)" not in readme or URL + ".git" not in readme:
        raise ValueError("README title, citation link or repository missing")
    message = next((line for line in readme.splitlines() if line.startswith("If you use libis ")), "")
    if "please cite" not in message or "commit ID" not in message:
        raise ValueError("Missing citation guidance")
    expected = [
        "cff-version: 1.2.0", "type: software", f'title: "{title[2:]}"', "authors:",
        "  - given-names: Koichi", "    family-names: Kondo",
        "license: MIT", f'message: "{message}"', f'repository-code: "{URL}"',
    ]
    if cff.splitlines() != expected:
        raise ValueError("Review citation metadata and README together")


class Citation(unittest.TestCase):
    def test_metadata(self):
        cff = (ROOT / "CITATION.cff").read_text(encoding="utf-8")
        readme = (ROOT / "README.md").read_text(encoding="utf-8")
        check(cff, readme)
        for line in cff.splitlines():
            with self.subTest(missing=line), self.assertRaises(ValueError):
                check("\n".join(item for item in cff.splitlines() if item != line), readme)
        for extra in ("license: MIT", "version: 0.0.0", "title: duplicate"):
            with self.subTest(extra=extra), self.assertRaises(ValueError):
                check(cff + extra + "\n", readme)
        with self.assertRaises(ValueError):
            check(cff, readme.replace("(CITATION.cff)", "(missing.cff)"))


if __name__ == "__main__":
    unittest.main()
