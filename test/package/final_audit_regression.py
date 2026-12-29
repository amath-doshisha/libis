# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise the local release audit without requiring saved production kits."""
from hashlib import sha256
import json
from pathlib import Path
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

import final_audit as audit


class FinalAudit(unittest.TestCase):
    def test_coverage(self):
        for actual in (["a"], ["a", "b", "b"], ["a", "b", "c"]):
            with self.assertRaises(ValueError):
                audit.exact(actual, {"a", "b"})
        audit.exact(["b", "a"], {"a", "b"})
        targets = (audit.ROOT / "cmake/distribution/targets.txt").read_text().splitlines()
        self.assertEqual({ext: len(audit.matrix(ext, targets)) for ext in audit.MEX},
                         {"mexmaca64": 8, "mexa64": 2, "mexw64": 8})

    def test_documents(self):
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "kit.zip"
            with ZipFile(path, "w") as z:
                z.writestr("share/doc/libis/NOTICE.md", b"old")
            docs = {"LICENSE": b"pending", "NOTICE.md": b"new"}
            with self.assertRaisesRegex(ValueError, "missing .*LICENSE.*changed .*NOTICE"):
                audit.document_gaps(path, "share/doc/libis/", docs)

    def test_exclusions(self):
        audit.tracked(["README.md", "lib/a.lib"], {"lib/a.lib"})
        for name in ("private/ex/a.c", "ChatGPT/log", "libmx.dll", "extern/mex.h",
                     "copy.zip", "extra.mexw64", "lib/libis.a", "libgmp.so.10"):
            with self.subTest(name=name), self.assertRaises(ValueError):
                audit.tracked([name], set())
        for name in ("matlab/preview/a", "UNVERIFIED.zip", "local-only.zip"):
            with self.assertRaises(ValueError):
                audit.release_exclusions([name])

    def test_mex_records(self):
        target = "linux/x86_64/clang"
        ext = "mexa64"
        expected = audit.matrix(ext, [target])
        record = dict(source="a"*40, GMP="6.3.0", MPFR="4.2.2", archive_sha256="b"*64)
        rows = [dict(file=name, api=api, target=target, library_sha256="b"*64,
                     source=record["source"], GMP=record["GMP"], MPFR=record["MPFR"],
                     sha256=sha256(api.encode()).hexdigest()) for name, (_, api) in expected.items()]
        with TemporaryDirectory() as tmp:
            root = Path(tmp)
            path = root / "test.zip"
            for row in rows:
                saved = root / row["file"].replace("matlab/bin/", "matlab/preview/")
                saved.parent.mkdir(parents=True, exist_ok=True)
                saved.write_bytes(row["api"].encode())

            def verify(entries):
                with ZipFile(path, "w") as z:
                    for row in rows:
                        z.writestr(row["file"], row["api"])
                    z.writestr("BUILD.json", json.dumps(dict(release=audit.RELEASE,
                                                            extension=ext, binaries=entries)))
                path.with_suffix(".sha256").write_text(audit.digest(path) + "  test.zip\n")
                audit.mex_kit(root, path, ext, expected, {target: record})

            verify(rows)
            for bad in (rows[:1], rows * 2, *([dict(rows[0], **{key: "wrong"}), rows[1]]
                        for key in ("api", "source", "target", "library_sha256", "GMP", "MPFR", "sha256"))):
                with self.assertRaises(ValueError):
                    verify(bad)
            saved.write_bytes(b"changed")
            with self.assertRaises(ValueError):
                verify(rows)


if __name__ == "__main__":
    unittest.main()
