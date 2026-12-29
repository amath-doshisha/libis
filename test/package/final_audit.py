# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Read-only audit of the full local distribution inventory. Never publishes."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
from zipfile import ZipFile, BadZipFile

from license_audit import ROOT
import master
import candidate
import license_bundle
import verify_kit
from master import check, digest

# Saved evaluation matrix. Review explicitly when changing release or platforms.
MEX = {"mexmaca64": ("macos", False), "mexa64": ("linux", True),
       "mexw64": ("windows", True)}
# Historical snapshots only. New candidates supply the release in selection.json.
def legacy_release():
    names = {p.name.split('-')[2] for p in (ROOT/'matlab/dist').glob('libis-matlab-R*-mex*.zip')}
    return next(iter(names)) if len(names) == 1 else None


RELEASE = legacy_release()


def exact(actual, expected):
    actual = list(actual)
    check(len(actual) == len(set(actual)), "duplicate entries")
    check(set(actual) == set(expected),
          f"missing {sorted(set(expected)-set(actual))}, extra {sorted(set(actual)-set(expected))}")


def matrix(ext, targets):
    os_name, _ = MEX[ext]
    result = {}
    for target in targets:
        system, arch, compiler = target.split("/")
        if system != os_name or (system == "linux" and arch != "x86_64"):
            continue
        variant = "universal" if arch == "universal2" else compiler
        for api in ("R2017b", "R2018a"):
            name = f"matlab/bin/{RELEASE}/{ext}/{variant}/{api}/multi_mex.{ext}"
            check(name not in result, name)
            result[name] = (target, api)
    check(result, ext)
    return result


def mex_kit(root, path, ext, expected, records):
    check(path.with_suffix(".sha256").read_text().strip() == digest(path) + "  " + path.name,
          "MATLAB ZIP checksum")
    with ZipFile(path) as z:
        info = json.loads(z.read("BUILD.json"))
        check((info["release"], info["extension"]) == (RELEASE, ext), "wrong MEX platform")
        rows = info["binaries"]
        exact((r["file"] for r in rows), expected)
        exact((n for n in z.namelist() if ".mex" in n.lower()), expected)
        for row in rows:
            name = row["file"]
            target, api = expected[name]
            check((row["target"], row["api"]) == (target, api), name)
            record = records[target]
            check(row["library_sha256"] == record["archive_sha256"] and
                  all(row[k] == record[k] for k in ("source", "GMP", "MPFR")), target)
            saved = root / (name.replace("matlab/bin/", "matlab/preview/") if MEX[ext][1] else name)
            check(digest(saved) == row["sha256"] and z.read(name) == saved.read_bytes(), name)
    return f"{len(rows)} saved gateways"


def source_changes(revision):
    check(re.fullmatch("[0-9a-f]{40}", revision), "invalid revision")
    changed = subprocess.check_output(["git", "diff", "--name-only", revision, "--",
                                       "src", "include", "CMakeLists.txt", "cmake/Files.cmake"],
                                      cwd=ROOT, text=True)
    check(not changed, "changed since build: " + ", ".join(changed.splitlines()))


def document_gaps(path, prefix, docs):
    with ZipFile(path) as z:
        missing = sorted(n for n in docs if prefix + n not in z.namelist())
        altered = sorted(n for n in docs if n not in missing and
                         license_bundle.digest(z.read(prefix + n)) != license_bundle.digest(docs[n]))
    check(not missing and not altered, f"missing {missing}, changed {altered}")


def release_exclusions(names):
    blocked = [n for n in names if "preview" in n.lower().split("/") or
               "unverified" in n.lower() or "local-only" in n.lower()]
    check(not blocked, f"{len(blocked)} evaluation-only entries, including {blocked[:2]}")


def tracked(names, allowed):
    for name in names:
        low = name.lower()
        check(not low.startswith(("private/", "chatgpt/", "ex/")), name)
        check(Path(low).name not in ("mex.h", "matrix.h", "mexversion.c", "c_mexapi_version.c"),
              "unexpected SDK file " + name)
        if re.search(r"\.(zip|a|lib|dll|dylib|so(\.\d+)*|exe|mex\w+|o|obj)$", low):
            check(name in allowed, "unexpected payload " + name)


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--candidate", type=Path)
    parser.add_argument("--plan", type=Path)
    parser.add_argument("--work", type=Path)
    parser.add_argument("--probe", type=Path)
    parser.add_argument("--install", default=[], action="append", type=Path)
    parser.add_argument("--staging", type=Path)
    args = parser.parse_args()
    if args.candidate:
        if not args.work or not args.plan:
            parser.error("independent --plan and --work required")
        plan = candidate.selection(json.loads(args.plan.read_bytes()))
        count = candidate.audit(args.candidate, plan, args.work)
        print("PASS candidate", count, "files", plan)
        print("HOLD: content comparison only. License and runtime checks are separate.")
        return 2
    if not (args.install and args.probe and args.staging):
        parser.error("legacy audit requires --install, --probe and --staging")
    failures = []

    def audit(label, func, *params):
        try:
            value = func(*params)
            print("PASS", label, value if isinstance(value, str) else "")
        except (OSError, ValueError, KeyError, TypeError, BadZipFile, subprocess.CalledProcessError) as e:
            failures.append(label)
            print("FAIL", label, e)

    lib = ROOT / "lib"
    targets = (ROOT / "cmake/distribution/targets.txt").read_text().splitlines()
    records = json.loads((lib / "TESTS.json").read_bytes())["targets"]
    audit("C targets", exact, targets, records)
    audit("C saved checksums and tests", verify_kit.verify, lib, lib / "SHA256SUMS")
    audit("master inventory", master.verified, ROOT)
    for revision in sorted({row["source"] for row in records.values()}):
        audit("C build " + revision, source_changes, revision)
    c_zips = sorted((lib / "dist").rglob("*.zip"))
    allowed = {"lib/" + n for n in verify_kit.checksums((lib / "SHA256SUMS").read_text())}
    audit("C payloads", exact, (p.relative_to(ROOT).as_posix() for p in lib.rglob("*")
                                if p.suffix.lower() in (".lib", ".a", ".zip")), allowed)
    dist = ROOT / "matlab/dist"
    expected_files = set()
    gateways = set()
    for ext, (_, preview) in MEX.items():
        folder = dist / "preview" if preview else dist
        suffix = "-UNVERIFIED" if preview else ""
        path = folder / f"libis-matlab-{RELEASE}-{ext}{suffix}.zip"
        expected_files.update([path, path.with_suffix(".sha256")])
        expected = matrix(ext, targets)
        gateways.update(n.replace("matlab/bin/", "matlab/preview/") if preview else n for n in expected)
        audit(ext, mex_kit, ROOT, path, ext, expected, records)
    audit("MATLAB kits", exact, (p for p in dist.rglob("*") if p.is_file()
                                  and not master.ignored(p.name)), expected_files)
    audit("saved MEX", exact, (p.relative_to(ROOT).as_posix() for p in (ROOT / "matlab").rglob("*.mex*")
                               if p.is_file()), gateways)
    allowed.update(gateways)
    allowed.update(p.relative_to(ROOT).as_posix() for p in expected_files)
    names = subprocess.check_output(["git", "ls-files", "-z"], cwd=ROOT).decode().split("\0")[:-1]
    audit("release exclusions", release_exclusions, names)
    audit("tracked files", tracked, names, allowed)
    audit("tracked binaries", exact, set(names) & allowed, allowed)
    matlab_zips = sorted(dist.rglob("*.zip"))
    docs = license_bundle.source_documents(lambda n: (ROOT / n).read_bytes())
    for path in c_zips + matlab_zips:
        prefix = "share/doc/libis/" if path in c_zips else ""
        audit(path.name, document_gaps, path, prefix, docs)
    command = [sys.executable, "-B", Path(__file__).with_name("license_audit.py"),
               "--complete", "--probe", args.probe, "--staging", args.staging]
    for key, paths in (("--install", args.install), ("--c-zip", c_zips),
                       ("--matlab-zip", matlab_zips)):
        for path in paths:
            command.extend([key, path])
    sys.stdout.flush()
    if subprocess.call(command):
        failures.append("LIC-01..12")
    print("Failed groups:", ", ".join(failures) or "none")
    print("HOLD: legacy binaries, LGPL delivery, MEX rights and preview exclusions require review.")
    return 1 if failures else 2


if __name__ == "__main__":
    sys.exit(run())
