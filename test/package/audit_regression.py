# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Negative fixtures for LIC-01..12, independent of local binary inventories."""
import json
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory
import unittest
from zipfile import ZipFile

import license_audit as audit


class Audit(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.base = Path(tmp.name)

    def read(self, name):
        return (audit.ROOT / name).read_bytes()

    def test_sources(self):
        for check, name, token in (
            (audit.project, "LICENSE", b"Permission"),
            (audit.lgpl_originals, "cmake/licenses/GPL-3.0.txt", b"GNU"),
            (audit.mt, "include/mt19937ar.h", b"Nishimura"),
            (audit.hashes, "NOTICE.md", audit.UPSTREAM),
            (audit.hashes, "test/regression/HashTest.c", b"Permission"),
            (audit.obligations, "cmake/licenses/README.md", b"relinking"),
        ):
            with self.subTest(name=name):
                check(self.read)
                bad = self.read(name).replace(token, b"")
                with self.assertRaises(ValueError):
                    check(lambda key: bad if key == name else self.read(key))

    def test_dependencies(self):
        with self.assertRaises(ValueError):
            audit.versions(dict(GMP="unknown", MPFR="4.2.2"))
        links = {"gmp": [], "mpfr": ["libmpfr.dll"]}
        mode = audit.link_mode(links, "123 T __gmpfr_fprintf\n123 T mpfr_init")
        self.assertIn("gmp=indirect/unknown", mode)
        self.assertIn("mpfr=dynamic", mode)
        self.assertIn("gmp=embedded", audit.link_mode(links, "123 t ___gmpz_init"))

    def write_zip(self, files):
        path = self.base / "kit.zip"
        with ZipFile(path, "w") as z:
            for name, data in files.items():
                z.writestr(name, data)
            z.writestr("SHA256SUMS", audit.pack.sums(files))
        return path

    def test_delivery(self):
        docs = audit.source_documents(self.read)
        prefix = "share/doc/libis/"
        for name, data in docs.items():
            f = self.base / prefix / name
            f.parent.mkdir(parents=True, exist_ok=True)
            f.write_bytes(data)
        audit.installed(self.base)
        (self.base / prefix / "LICENSE").unlink()
        with self.assertRaises(ValueError):
            audit.installed(self.base)
        c = {prefix + k: v for k, v in docs.items()}
        audit.kit_docs(self.write_zip(c))
        c[prefix + "LICENSE"] = b"wrong"
        with self.assertRaises(ValueError):
            audit.kit_docs(self.write_zip(c))
        meta = dict(license_manifest_sha256=audit.digest(self.read("cmake/legal.sha256")),
                    redistribution="hold", preview=False, release="R2026b", extension="mexa64")
        name = "matlab/bin/R2026b/mexa64/gcc/R2018a/multi_mex.mexa64"
        meta["binaries"] = [dict(file=name, sha256=audit.pack.sha(b"stub"))]
        meta["dependency_policy"] = audit.distribution.policy()
        row = meta["binaries"][0]
        row.update(GMP="6.3.0", MPFR="4.2.2", direct_dependencies={"gmp":[], "mpfr":[]})
        row["dependency_details"] = audit.distribution.metadata(row)
        files = dict(docs, **audit.distribution.runtime(audit.ROOT))
        files.update({name: b"stub", "BUILD.json": json.dumps(meta).encode()})
        files.update(audit.distribution.kit_documents(audit.ROOT,meta["release"],meta["extension"]))
        path = self.write_zip(files)
        audit.kit_docs(path, True)
        audit.distribution.audit(path, audit.ROOT)
        for extra in ("extern/include/mex.h", "libmx.dll", "preview.zip"):
            with self.assertRaises(ValueError):
                audit.distribution.audit(self.write_zip({**files, extra: b"x"}), audit.ROOT)
        del files["licenses/LGPL-3.0.txt"]
        with self.assertRaises(ValueError):
            audit.kit_docs(self.write_zip(files), True)

    def test_scope(self):
        audit.staging(self.base)
        for name in ("UNVERIFIED.zip", "LOCAL-ONLY.zip", "renamed.zip", "multi_mex.mexw64"):
            f = self.base / name
            f.touch()
            with self.assertRaises(ValueError):
                audit.staging(self.base)
            f.unlink()
        for flags, code in (([], 0), (["--complete"], 1)):
            run = subprocess.run([sys.executable, "-B", audit.__file__, *flags],
                                 stdout=subprocess.PIPE, text=True)
            self.assertEqual(run.returncode, code, run.stdout)
            self.assertIn("LIC-12 NOT_RUN", run.stdout)
            self.assertIn("Redistribution HOLD", run.stdout)


if __name__ == "__main__":
    unittest.main()
