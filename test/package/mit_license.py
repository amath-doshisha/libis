# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""MIT-T01..15. Exercise permissions separately from binary release readiness."""
from pathlib import Path
import sys
import unittest
from tempfile import TemporaryDirectory
from zipfile import ZipFile

import copyright_notices as notices
import license_audit as audit
import citation
from license_bundle import MIT_SHA256, digest, source_documents, verify_documents
from copyright_notices import read, ROOT
sys.path.insert(0, str(ROOT / "test/docs"))
import license_guides


class MIT(unittest.TestCase):
    def test_01_license(self):
        self.assertEqual(digest(read("LICENSE")), MIT_SHA256)
        audit.project(read)

    def test_02_holder(self):
        self.assertEqual(read("LICENSE").splitlines()[2], notices.LINE)

    def test_03_terms(self):
        data = read("LICENSE")
        for block in data.split(b"\n\n")[2:]:
            changed = data.replace(block, b"")
            manifest = read("cmake/legal.sha256").replace(MIT_SHA256.encode(), digest(changed).encode())
            with self.assertRaisesRegex(ValueError, "Unexpected project license"):
                verify_documents(manifest, lambda n: changed)

    def test_04_spdx(self):
        for name in ("src/isys.h", "test/Makefile", "samples/matlab/basic.m"):
            data = read(name)
            notices.validate(name, data)
            with self.assertRaises(ValueError):
                notices.validate(name, data.replace(b"Identifier: MIT", b"Identifier: MIT-0"))

    def test_05_third_party(self):
        audit.mt(read)
        audit.hashes(read)
        audit.lgpl_originals(read)

    def test_06_exclusions(self):
        for name in notices.FOREIGN:
            with self.assertRaises(ValueError):
                notices.validate(name, b"/* SPDX-License-Identifier: MIT */\n" + read(name))

    def test_07_guidance(self):
        license_guides.check()

    def test_08_citation(self):
        text = read("CITATION.cff").decode()
        self.assertIn("\nlicense: MIT\n", text)
        with self.assertRaises(ValueError):
            citation.check(text.replace("license: MIT", "license: MIT-0"), read("README.md").decode())

    def test_09_headers(self):
        notices.Copyright().test_06_headers()

    def test_10_help(self):
        notices.Copyright().test_07_help()

    def test_11_install(self):
        with TemporaryDirectory() as tmp:
            base = Path(tmp)
            for name, data in source_documents(read).items():
                p = base / "share/doc/libis" / name
                p.parent.mkdir(parents=True, exist_ok=True)
                p.write_bytes(data)
            audit.installed(base)
            (base / "share/doc/libis/LICENSE").write_bytes(b"MIT")
            with self.assertRaises(ValueError):
                audit.installed(base)

    def kit(self, matlab, altered=None):
        prefix = "" if matlab else "share/doc/libis/"
        files = {prefix + k: v for k, v in source_documents(read).items()}
        if matlab:
            for name in ("matlab/DISTRIBUTION.md", "matlab/DISTRIBUTION.ja.md"):
                # The kit verifier compares distribution terms byte for byte.
                files[name] = (ROOT / name).read_bytes()
            if altered:
                files[altered] += b"changed"
            files["BUILD.json"] = audit.json.dumps(dict(license_manifest_sha256=digest(
                read("cmake/legal.sha256")))).encode()
        with TemporaryDirectory() as tmp:
            path = Path(tmp) / "kit.zip"
            for data in (read("LICENSE"), b"MIT"):
                files[prefix + "LICENSE"] = data
                with ZipFile(path, "w") as z:
                    for name, content in files.items():
                        z.writestr(name, content)
                    z.writestr("SHA256SUMS", audit.pack.sums(files))
                if data == b"MIT":
                    with self.assertRaises(ValueError):
                        audit.kit_docs(path, matlab)
                else:
                    audit.kit_docs(path, matlab)

    def test_12_c_zip(self):
        self.kit(False)

    def test_13_matlab_zip(self):
        self.kit(True)

    def test_13a_windows_terms(self):
        # Simulate a Windows checkout without changing the working tree.
        from unittest.mock import patch
        original = Path.read_bytes
        def windows_bytes(path):
            data = original(path)
            if path in (ROOT / "matlab/DISTRIBUTION.md", ROOT / "matlab/DISTRIBUTION.ja.md"):
                return data.replace(b"\r\n", b"\n").replace(b"\n", b"\r\n")
            return data
        with patch.object(Path, "read_bytes", windows_bytes):
            self.kit(True)

    def test_13b_reject_changed_terms(self):
        # Recompute ZIP hashes so rejection must come from the terms check.
        for name in ("matlab/DISTRIBUTION.md", "matlab/DISTRIBUTION.ja.md"):
            with self.subTest(name=name):
                with self.assertRaisesRegex(ValueError, "Mismatched MEX distribution terms"):
                    self.kit(True, altered=name)

    def test_14_legacy(self):
        self.assertIn("旧バイナリに遡及適用しません", read("NOTICE.ja.md").decode())
        with self.assertRaisesRegex(ValueError, "local-only"):
            audit.distribution.verify_kit_docs(ROOT, read, dict(legacy_cpl_notice=True))

    def test_15_hold(self):
        with TemporaryDirectory() as tmp:
            (Path(tmp) / "unverified.zip").touch()
            with self.assertRaises(ValueError):
                audit.staging(Path(tmp))


if __name__ == "__main__":
    unittest.main()
