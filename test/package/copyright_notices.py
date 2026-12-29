# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""COPY-01..10. Check project notices independently of permission to redistribute."""
from pathlib import Path
import re
import sys
import unittest

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT / "cmake/distribution"))
from license_bundle import source_documents, verify_documents
from mt_notice import check_mt_notice

OWNER = b"Koichi Kondo"
YEARS = b"2015-2026"
LINE = b"Copyright (c) " + YEARS + b" " + OWNER
FOREIGN = {"src/mt19937ar.c", "src/mt19937ar.h", "include/mt19937ar.h",
           "src/GeneralHashFunctions.c", "src/GeneralHashFunctions.h",
           "include/GeneralHashFunctions.h", "test/regression/HashTest.c"}


def read(name):
    return (ROOT / name).read_bytes().replace(b"\r\n", b"\n")


def validate(name, data):
    notices = re.findall(rb"(?im)^\s*(?:/\*|#|%)? *copyright +\(c\).*Koichi Kondo.*$", data)
    if name in FOREIGN:
        if notices or b"SPDX-License-Identifier:" in data:
            raise ValueError(name)
        return
    if len(notices) != 1 or data.count(LINE) != 1:
        raise ValueError(name)
    spdx = b"SPDX-License-Identifier: MIT"
    if len(re.findall(rb"(?m)^[ \t]*(?:/\*|#|%) *SPDX-License-Identifier:", data)) != 1:
        raise ValueError(name)
    if name.endswith(".m"):
        if not data.endswith(b"\n\n% " + LINE + b"\n% " + spdx + b"\n"):
            raise ValueError(name)
    else:
        first = data.splitlines()[int(data.startswith(b"#!"))]
        marker = b"/* " + LINE + b" */" if name.endswith((".c", ".h", ".rc", ".h.in")) else b"# " + LINE
        if first != marker or data.splitlines()[int(data.startswith(b"#!")) + 1] != marker.replace(LINE, spdx):
            raise ValueError(name)


class Copyright(unittest.TestCase):
    def test_01_owner(self):
        self.assertIn(OWNER, read("LICENSE"))

    def test_02_years(self):
        self.assertIn(YEARS, read("LICENSE"))

    def test_03_sources(self):
        paths = [ROOT / "CMakeLists.txt", ROOT / "Makefile"]
        for folder in ("src", "include", "test", "prog", "samples", "matlab", "docs",
                       "cmake", "lib", ".github/workflows"):
            for p in (ROOT / folder).rglob("*"):
                if p.is_file() and (p.name in ("Makefile", "CMakeLists.txt", "doxygen.config")
                                    or p.suffix in (".c", ".h", ".py", ".m", ".sh", ".mk",
                                                    ".in", ".cmake", ".rc", ".yml")):
                    paths.append(p)
        for p in paths:
            name = p.relative_to(ROOT).as_posix()
            with self.subTest(name=name):
                validate(name, read(name))

    def test_04_upstream(self):
        expected = b" ".join(read("cmake/licenses/GeneralHashFunctions.txt").split())
        for name in FOREIGN:
            if "mt19937" in name:
                check_mt_notice(read(name), name)
            else:
                self.assertIn(expected, b" ".join(read(name).replace(b"*", b" ").split()))

    def test_05_scope(self):
        for name in FOREIGN:
            validate(name, read(name))
            with self.assertRaises(ValueError):
                validate(name, b"/* " + LINE + b" */\n" + read(name))

    def test_06_headers(self):
        for name in read("cmake/public-headers.txt").decode().splitlines():
            self.assertEqual(read("src/" + name), read("include/" + name), name)

    def test_07_help(self):
        data = read("matlab/bin/libis_setup.m")
        self.assertTrue(data.splitlines()[1].startswith(b"% LIBIS_SETUP"))
        with self.assertRaises(ValueError):
            validate("f.m", b"% " + LINE + b"\nfunction f\n% help\nend\n")

    def test_08_docs(self):
        for name in ("LICENSE", "NOTICE.md", "README.md", "docs/guides/license.md",
                     "docs/guides/license.ja.md"):
            self.assertEqual(read(name).splitlines().count(LINE), 1, name)
        self.assertIn(b"MIT License", read("LICENSE"))

    def test_09_delivery(self):
        docs = source_documents(read)
        for name in ("LICENSE", "NOTICE.md"):
            damaged = dict(docs)
            damaged[name] = docs[name].replace(LINE, b"")
            with self.assertRaises(ValueError):
                verify_documents(read("cmake/legal.sha256"), damaged.__getitem__)

    def test_10_mutations(self):
        data = read("src/isys.h")
        for replacement in (b"", LINE + b"\n" + LINE, LINE.replace(YEARS, b"2026"),
                            LINE.replace(OWNER, b"Unknown")):
            with self.assertRaises(ValueError):
                validate("src/isys.h", data.replace(LINE, replacement))


if __name__ == "__main__":
    unittest.main()
