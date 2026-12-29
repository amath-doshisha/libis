# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise the candidate gate independently of the host MATLAB installation."""
from hashlib import sha256
import json
from pathlib import Path
import sys
import subprocess
from tempfile import TemporaryDirectory
import unittest
from unittest.mock import patch
from zipfile import ZipFile

ROOT = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(ROOT/"matlab/tools"))
import distribution
from dependency_metadata import CASES, candidate_record, metadata, mex_report, policy, trial_record
from license_bundle import verify_documents, digest, source_documents
from lgpl import external_archive
from pack import sums


class Preflight(unittest.TestCase):
    def setUp(self):
        temp = TemporaryDirectory()
        self.addCleanup(temp.cleanup)
        self.folder = Path(temp.name)
        self.zip = self.folder/"kit.zip"
        self.files = distribution.runtime(ROOT)
        self.files.update(source_documents(lambda n: (ROOT/n).read_bytes()))
        self.files.update(distribution.kit_documents(ROOT,"R2026b","mexa64"))
        name = "matlab/bin/R2026b/mexa64/clang/R2018a/multi_mex.mexa64"
        self.files[name] = b"inert test gateway"
        identity = sha256(self.files[name]).hexdigest()
        self.report = self.folder/(identity+".json")
        self.links = dict(gmp=["libgmp.so.10"], mpfr=["libmpfr.so.6"])
        self.row = dict(file=name, sha256=identity, target="linux/x86_64/clang",
                        api="R2018a", source="a"*40, library_sha256="b"*64, GMP="6.3.0", MPFR="4.2.2",
                        direct_dependencies=self.links)
        self.meta = dict(release="R2026b", extension="mexa64", preview=False, local_only=False,
                         legacy_cpl_notice=False, redistribution="hold", dependency_policy=policy(),
                         scope="Dependency-checked candidate", binaries=[self.row],
                         license_manifest_sha256=digest((ROOT/"cmake/legal.sha256").read_bytes()))
        runs = []
        for selected in CASES:
            paths = [self.folder/key for key in ("gmp","mpfr")]
            for p in paths:
                p.write_text(p.name + str(p.name in selected))
            runs.append(trial_record(paths, ["6.3.0","4.2.2"], "RESULT 1.4142135623730951",
                                     [i for i,p in enumerate(paths) if p.name in selected]))
        mex_report(self.folder, identity, runs)
        self.row["dependency_details"] = metadata(self.row, self.folder)

    def gate(self):
        files = dict(self.files)
        files["BUILD.json"] = json.dumps(self.meta).encode()
        with ZipFile(self.zip, "w") as z:
            for name, raw in files.items():
                z.writestr(name, raw)
            z.writestr("SHA256SUMS", sums(files))
        # Only the native tooling is substituted for the inert payload.
        with patch("distribution.check_gateway"), patch("distribution.check_abi", create=True), patch("native_links.inspect"), \
             patch("distribution.reject_embedded"), patch("lgpl.mex_links", return_value=self.links):
            distribution.preflight(self.zip, ROOT, self.folder)

    def test_license_and_manifest_changed_together(self):
        original = (ROOT/"cmake/legal.sha256").read_bytes()
        for name in distribution.NAMES:
            if name.startswith("licenses/") and name.endswith(".txt"):
                manifest = original.replace(digest(self.files[name]).encode(), digest(b"x").encode())
                with self.subTest(name=name), self.assertRaises(ValueError):
                    verify_documents(manifest, dict(self.files, **{name: b"x"}).__getitem__)

    def test_failed_retry(self):
        path = self.folder/"matlab/bin/R2026b/mexmaca64/appleclang/R2018a/multi_mex.mexmaca64"
        path.parent.mkdir(parents=True)
        path.write_bytes(b"inert")
        report = self.folder/(sha256(b"inert").hexdigest()+".json")
        for platform, entry in (("macos", self.folder), ("native", path)):
            report.write_text('{"status":"passed"}')
            tool = ROOT/f"test/matlab/{platform}_replacement.py"
            proc = subprocess.run([sys.executable, "-B", tool, "--reports", self.folder,
                                   path, entry, path, path, path, path], capture_output=True)
            self.assertNotEqual(proc.returncode, 0)
            self.assertEqual(json.loads(report.read_bytes())["status"], "incomplete")

    def test_c_kit_provenance(self):
        target = self.row["target"]
        binary = "lib/libis.a"
        lib = dict(target=target, archive=binary, configuration="Release static",
                   sha256=sha256(b"archive").hexdigest(), bundled_dependencies=[],
                   redistribution="hold", license_manifest_sha256=self.meta["license_manifest_sha256"])
        docs = {"share/doc/libis/"+name: self.files[name] for name in distribution.NAMES}
        with ZipFile(self.zip, "w") as z:
            for name, data in docs.items():
                z.writestr(name, data)
            z.writestr(binary, b"archive")
        with ZipFile(self.zip) as z:
            distribution.check_c_kit(ROOT, z, target, lib)
            for change in (dict(target="linux/aarch64/clang"), dict(bundled_dependencies=["gmp"]),
                           dict(sha256="0"*64), dict(license_manifest_sha256="0"*64),
                           dict(archive="../libis.a"), dict(redistribution="approved")):
                with self.subTest(change=change), self.assertRaises(ValueError):
                    distribution.check_c_kit(ROOT, z, target, dict(lib, **change))

    def test_binary_imports(self):
        gateway = Path(self.row["file"])
        header = "Format: elf64-x86-64"
        modern = "mxGetComplexDoubles_800 mexErrMsgIdAndTxt_800"
        for api, symbols in (("R2018a", modern), ("R2017b", "mxGetPi mexErrMsgIdAndTxt")):
            with patch("subprocess.check_output", side_effect=[header, symbols]):
                distribution.check_abi(gateway, api)
        for fmt, symbols in ((header, modern+" mxGetPi"), (header, "mxGetPi"),
                             ("Format: elf64-littleaarch64", modern)):
            with patch("subprocess.check_output", side_effect=[fmt, symbols]), self.assertRaises(ValueError):
                distribution.check_abi(gateway, "R2018a")

    def test_binary_identity(self):
        for field, value in (("target", "linux/aarch64/clang"), ("api", "R2017b"),
                             ("source", ""), ("library_sha256", "unknown")):
            with self.subTest(field=field), patch.dict(self.row, {field: value}), self.assertRaises(ValueError):
                self.gate()

    def test_inconsistent_modified_runtime(self):
        report = self.folder/(self.row["sha256"]+".json")
        data = json.loads(report.read_bytes())
        data["runs"][-1]["providers"]["mpfr"]["version"] = "4.1.0"
        report.write_text(json.dumps(data))
        with self.assertRaises(ValueError):
            metadata(self.row, self.folder)

    def test_trusted_report(self):
        self.gate()
        raw = self.report.read_bytes()
        self.report.unlink()
        with self.assertRaises(ValueError):
            self.gate()
        for altered in (raw+b" ", raw.replace(b'"passed"', b'"failed"')):
            self.report.write_bytes(altered)
            with self.assertRaises(ValueError):
                self.gate()
        self.row["dependency_details"] = metadata(self.row)
        with self.assertRaises(ValueError):
            self.gate()

    def test_exclusions(self):
        for flag in ("local_only", "preview", "test_only", "legacy_cpl_notice"):
            self.meta[flag] = True
            with self.assertRaises(ValueError):
                self.gate()
            self.meta[flag] = False
        for name in ("libgmp.so.10", "libmpfr-6.dll", "unlisted.mexw64"):
            self.files[name] = b"unexpected"
            with self.assertRaises(ValueError):
                self.gate()
            del self.files[name]
        self.files[self.row["file"]] += b"changed"
        with self.assertRaises(ValueError):
            self.gate()
        self.files[self.row["file"]] = b"inert test gateway"
        for name in ("licenses/LGPL-3.0.txt","licenses/GPL-3.0.txt"):
            value = self.files.pop(name)
            with self.assertRaises((KeyError,ValueError)):
                self.gate()
            self.files[name] = value

    def test_linkage(self):
        self.row["direct_dependencies"] = dict(self.links, gmp=["libgmp.so.9"])
        with self.assertRaises(ValueError):
            self.gate()
        self.row["direct_dependencies"] = dict(self.links, mpfr=[])
        with self.assertRaises(ValueError):
            self.gate()
        self.row["direct_dependencies"] = self.links
        self.row["GMP"] = "6.2.0"
        self.row["dependency_details"] = metadata(self.row, self.folder)
        with self.assertRaises(ValueError):
            self.gate()

    def test_static_archive(self):
        row = dict(GMP="6.3.0", MPFR="4.2.2", sha256="a"*64)
        row["dependency_details"] = metadata(row)
        candidate_record(row, None, mex=False)
        for symbol in ("__gmpz_init", "mpfr_init2"):
            with self.assertRaises(ValueError):
                external_archive([symbol])
            for ext, output in ((".mexa64", symbol), (".mexw64", "  Name: "+symbol)):
                with patch("subprocess.check_output", return_value=output), self.assertRaises(ValueError):
                    distribution.reject_embedded(Path("multi_mex"+ext))


if __name__ == "__main__":
    unittest.main()
