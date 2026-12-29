# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Verify a complete local or downloaded libis kit against a trusted external list."""
import argparse
from hashlib import sha256
import json
from pathlib import Path
import re
from zipfile import ZipFile


def check(condition, message):
    if not condition:
        raise ValueError(message)


def checksums(text):
    result = {}
    for line in text.splitlines():
        digest, name = line.split("  ", 1)
        check(re.fullmatch("[0-9a-f]{64}", digest) and name not in result, line)
        check(re.fullmatch(r"[\w./-]+", name) and not Path(name).is_absolute()
              and ".." not in Path(name).parts, name)
        result[name] = digest
    return result


def verify(root, trusted, *, reviewed=False):
    manifest = trusted.read_bytes()
    check((root / "SHA256SUMS").read_bytes() == manifest, "unexpected release manifest")
    expected = checksums(manifest.decode())
    index = (root / "PACKAGES.md").read_text(encoding="utf-8")
    seen = set()
    targets = set()
    results = None
    if (root/"TESTS.json").is_file():
        report = json.loads((root/"TESTS.json").read_bytes())
        check(report["manifest_sha256"] == sha256(manifest).hexdigest(), "stale TESTS.json")
        results = report["targets"]
    for name in expected:
        check(sha256((root / name).read_bytes()).hexdigest() == expected[name], name)
        if not name.endswith(".zip"):
            continue
        with ZipFile(root / name) as archive:
            files = archive.namelist()
            inner = checksums(archive.read("SHA256SUMS").decode())
            check(len(files) == len(set(files)) and set(files) == set(inner) | {"SHA256SUMS"}, name)
            for path, digest in inner.items():
                check(sha256(archive.read(path)).hexdigest() == digest, path)
                check(not {"private", "ChatGPT", ".git"}.intersection(Path(path).parts), path)
            meta = json.loads(archive.read("BUILD.json"))
            if reviewed:
                check(meta.get("redistribution") == "reviewed" and
                      meta.get("bundled_dependencies")==[] and results is not None and
                      results[meta["target"]].get("redistribution")=="reviewed", "release metadata")
                result = results[meta["target"]]
                summary = dict(status="passed", **result["tests"], dependency_replacement="passed")
                check(meta.get("verification") == result.get("verification") == summary,
                      "release verification mismatch")
                for suffix, terms, guidance in (
                        ("", "See the included notices", "For `reviewed` C kits"),
                        (".ja", "第三者の条件は同梱の告知", "`reviewed` の C 静的版")):
                    page = archive.read("README"+suffix+".md").decode()
                    install = archive.read("INSTALL"+suffix+".md").decode()
                    check("[BUILD.json](BUILD.json)" in page and "report.json" not in page
                          and terms in page and "MIT License" in page and guidance in install
                          and "Local evaluation only" not in install and "ローカル検証用" not in install
                          and "External distribution is on hold" not in page and "外部配布は保留中" not in page,
                          "release guide mismatch")
            if "license_manifest_sha256" in meta or "redistribution" in meta:
                check(meta.get("redistribution") == ("reviewed" if reviewed else "hold"), "wrong redistribution state")
                names = ["LICENSE", "NOTICE.md", "NOTICE.ja.md", "THIRD-PARTY.md", "THIRD-PARTY.ja.md", "THIRD-PARTY.txt",
                         "licenses/GPL-3.0.txt", "licenses/GeneralHashFunctions.txt",
                         "licenses/LGPL-3.0.txt", "licenses/MT19937.txt", "licenses/README.md", "licenses/README.ja.md"]
                rows = []
                for leaf in names:
                    data = archive.read("share/doc/libis/" + leaf).replace(b"\r\n", b"\n")
                    rows.append(f"{sha256(data).hexdigest()}  {leaf}\n")
                check(sha256("".join(rows).encode()).hexdigest() == meta.get("license_manifest_sha256"),
                      "inconsistent license documents")
            if "dependency_policy" in meta:
                check(meta["bundled_dependencies"] == [], "unexpected bundled dependencies")
                for leaf in ("LICENSE", "THIRD-PARTY.md"):
                    check("share/doc/libis/" + leaf in inner, leaf)
                for leaf in ("GeneralHashFunctions.txt", "MT19937.txt", "GPL-3.0.txt", "LGPL-3.0.txt", "README.md", "README.ja.md"):
                    check("share/doc/libis/licenses/" + leaf in inner, leaf)
            target = meta["target"]
            if results is not None:
                row = results[target]
                check(row["zip_sha256"] == expected[name] and row["status"] == "passed"
                      and row["source"] == meta["source"]
                      and row["package_revision"] == meta["package_revision"]
                      and row["tests"] == {"samples": 7, "client": 2, "regression": 14}
                      and row["environment"], f"inconsistent test record for {target}")
            binary = target + "/" + Path(meta["archive"]).name
            check(target not in targets and binary in expected, target)
            targets.add(target)
            check(expected[binary] == inner[meta["archive"]] == meta["sha256"], binary)
            revision = meta["package_revision"]
            check(name == f"dist/libis-src{meta['source'][:8]}-pkg{revision[:8]}-{target.replace('/', '-')}.zip", name)
            check(f"Package {revision}\n" in index and
                  f"|[{target}]({binary})|[ZIP]({name})|{meta['source'][:8]}|" in index, target)
            for doc in ("README.md", "README.ja.md", "INSTALL.md", "INSTALL.ja.md"):
                for link in re.findall(r"\]\(([^)]+)\)", archive.read(doc).decode()):
                    check(link in inner, f"{doc}: {link}")
            check({"regression/CMakeLists.txt", "regression/numerical/interval_operations.c",
                   "regression/numerical/complex_qr.c", "regression/numerical/irpow.c",
                   "client/check.cmake", "client/diagnose.c", "client/kit.h.in", "client/main.c", "client/CMakeLists.txt", "share/doc/libis/NOTICE.md",
                   "share/doc/libis/THIRD-PARTY.txt", "lib/cmake/libis/libisConfig.cmake",
                   "share/libis/samples/CMakeLists.txt"} <= inner.keys(), name)
            seen.update((name, binary))
            print(target, len(inner), "files OK")
    if results is not None:
        check(set(results) == targets, "unexpected TESTS.json entries")
    check(seen and seen == set(expected), "unpaired archive or empty kit")
    check({p.relative_to(root).as_posix() for p in (root / "dist").glob("*.zip")} ==
          {name for name in seen if name.endswith(".zip")}, "unexpected ZIP set")
    check(index.count("|[ZIP](") == len(targets), "unexpected index entries")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("root", type=Path)
    parser.add_argument("trusted", type=Path, help="independently retained SHA256SUMS")
    args = parser.parse_args()
    selection=args.root.resolve().parent/'cmake/distribution/selection.json'
    plan=json.loads(selection.read_bytes()) if selection.is_file() else {}
    verify(args.root, args.trusted, reviewed=plan.get('phase')=='release')
