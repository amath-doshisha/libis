# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""The reporting path must not promote missing, unrelated or partial trials."""
from copy import deepcopy
import json
from pathlib import Path
import sys
from tempfile import TemporaryDirectory
import unittest

sys.path.insert(0, str(Path(__file__).resolve().parents[2]/"cmake/distribution"))
from dependency_metadata import CASES, KEYS, metadata, policy, candidate_record


class DependencyMetadata(unittest.TestCase):
    def setUp(self):
        tmp = TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.folder = Path(tmp.name)
        self.row = dict(GMP="6.3.0", MPFR="4.2.2", sha256="a"*64)
        self.path = self.folder/("a"*64+".json")
        runs = []
        for selected in CASES:
            providers = {k: dict(version=self.row[k.upper()], link="direct",
                                  path="/private/local/file", sha256=str(i+(2 if k in selected else 0))*64)
                         for i,k in enumerate(KEYS)}
            runs.append(dict(replaced=selected, providers=providers,
                             numerical=[f"53\t{i}\tPASS\t0x1" for i in range(36)]))
        self.report = dict(status="passed", replacement_tested=True, runs=runs,
                           modified_inputs=[dict(sha256=i*64) for i in "23"],
                           executable=dict(sha256="b"*64), libis=dict(sha256="a"*64))

    def result(self, report):
        self.path.write_text(json.dumps(report))
        return metadata(self.row, self.folder)

    def test_missing(self):
        self.assertEqual(policy(), {"license":"LGPL-3.0", "bundled":False, "linkage":"dynamic"})
        self.row["dependency_details"] = self.result(self.report)
        for result in (metadata(self.row), metadata(self.row, self.folder/"empty")):
            self.assertIsNone(result["evidence"])
            for key in ("GMP","MPFR"):
                self.assertIs(result[key]["replaceability_verified"], False)

    def test_client(self):
        result = self.result(self.report)
        self.assertEqual(result["scope"], "linked_client")
        self.assertNotIn("/private/", json.dumps(result))
        for key in ("GMP","MPFR"):
            self.assertIs(result[key]["replaceability_verified"], True)
            self.assertEqual(result[key]["version"], self.row[key])
        self.row["dependency_details"] = result
        metadata(self.row, audit=True)
        result["GMP"]["replaceability_verified"] = False
        with self.assertRaises(ValueError):
            metadata(self.row, audit=True)

    def test_invalid_reports(self):
        for mutate in (
            lambda r: r.update(status="failed"), lambda r: r.update(replacement_tested=False),
            lambda r: r["libis"].update(sha256="f"*64), lambda r: r["runs"].pop(),
            lambda r: r["runs"][1].update(replaced=[]),
            lambda r: r["modified_inputs"][0].update(sha256="0"*64),
            lambda r: r["runs"][1]["providers"]["mpfr"].update(sha256="9"*64),
            lambda r: r["runs"][0]["providers"]["gmp"].update(version="6.2.0"),
            lambda r: r["runs"][2]["numerical"].pop(),
            lambda r: r["runs"][3]["numerical"].reverse(),
        ):
            report = deepcopy(self.report)
            mutate(report)
            with self.assertRaises(ValueError):
                self.result(report)

    def test_client_binding(self):
        row=dict(self.row,dependency_details=self.result(self.report))
        candidate_record(row,self.folder,mex=False)
        for other in (dict(row,sha256='c'*64),dict(row,GMP='5.0.0')):
            with self.assertRaises(ValueError):
                candidate_record(other,self.folder,mex=False)
        with self.assertRaises(ValueError):
            candidate_record(row,self.folder,mex=True)

    def test_invalid_inventory(self):
        good=dict(self.row,dependency_details=metadata(self.row))
        for row in (self.row,dict(good,GMP='fixture'),dict(good,MPFR='1.0.0'),
                    dict(good,dependency_details={})):
            with self.assertRaises(ValueError):
                metadata(row,audit=True)

    def test_mex(self):
        self.row["direct_dependencies"] = dict(gmp=["libgmp.so.10"],mpfr=["libmpfr.so.6"])
        with self.assertRaises(ValueError):
            self.result(self.report)
        self.report["mex"] = self.report.pop("libis")
        for run in self.report["runs"]:
            run["numerical"] = ["RESULT 1.4142135623730951"]
        result = self.result(self.report)
        self.assertEqual(result["scope"], "mex")
        self.assertEqual(result["GMP"]["linkage"], "dynamic")
        self.row["direct_dependencies"]["gmp"] = []
        with self.assertRaises(ValueError):
            self.result(self.report)
        self.assertEqual(metadata(self.row)["GMP"]["linkage"], "unknown")


if __name__ == "__main__":
    unittest.main()
