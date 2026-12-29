# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Local LIC-01..12 evidence. A passing audit never authorizes distribution."""
import argparse
import json
from pathlib import Path
import re
import subprocess
import sys
from tempfile import TemporaryDirectory
from zipfile import ZipFile, BadZipFile

ROOT = Path(__file__).resolve().parents[2]
sys.path[:0] = [str(ROOT / "cmake/distribution"), str(ROOT / "matlab/tools")]
import distribution
import lgpl
import pack
from license_bundle import MIT_SHA256, digest, source_documents, verify_documents
from mt_notice import check_mt_notice

UPSTREAM = b"2879f02a169e9494a4111bc6e2f00412d5dd3b919f8f6ac2b2eb5b3180e12c07"


def lgpl_originals(read):
    lgpl.licenses(lambda n: read("cmake/licenses/" + n))


def project(read):
    data = read("LICENSE")
    pack.require(digest(data) == MIT_SHA256
                 and (digest(data) + "  LICENSE").encode() in read("cmake/legal.sha256").splitlines(),
                 "unexpected project terms")
    return "MIT License"


def mt(read):
    for name in ("src/mt19937ar.c", "src/mt19937ar.h", "include/mt19937ar.h", "NOTICE.md"):
        check_mt_notice(read(name), name)


def hashes(read):
    notice = read("NOTICE.md")
    pack.require(UPSTREAM in notice and b"GeneralHashFunctions_-_C.zip" in notice
                 and b"MIT" in notice, "missing upstream identity or MIT notice")
    expected = b" ".join(read("cmake/licenses/GeneralHashFunctions.txt").split())
    for name in ("src/GeneralHashFunctions.c", "src/GeneralHashFunctions.h",
                 "include/GeneralHashFunctions.h", "test/regression/HashTest.c"):
        pack.require(expected in b" ".join(read(name).replace(b"*", b" ").split()), name)
    return "GeneralHashFunctions MIT " + UPSTREAM.decode()


def obligations(read):
    guide = source_documents(read)["licenses/README.md"]
    for token in (b"Minimal Corresponding Source", b"Corresponding Application Code",
                  b"Installation Information", b"Test replacement or relinking"):
        pack.require(token in guide, token)
    return "notices and checklist; replacement/relinking evidence HOLD"


def versions(row):
    for key in ("GMP", "MPFR"):
        pack.require(re.fullmatch(r"\d+\.\d+\.\d+", row[key]), key)
    return "GMP {GMP}, MPFR {MPFR}".format(**row)


def runtime(probe):
    output = subprocess.check_output([probe.resolve()], text=True)
    values = dict(re.findall(r"^(GMP|MPFR) header (\S+) runtime \2 link ", output, re.M))
    return "host headers/runtime " + versions(values)


def installed(prefix):
    docs = prefix / "share/doc/libis"
    return verify_documents((ROOT / "cmake/legal.sha256").read_bytes(),
                            lambda name: (docs / name).read_bytes())


def metadata(path):
    with ZipFile(path) as z:
        return json.loads(z.read("BUILD.json"))


def c_kit(path):
    pack.require(path.is_file(), "expected C ZIP")
    files = pack.read_stage(path)
    info = json.loads(files["BUILD.json"])
    target = info["target"]
    pack.require(target in (ROOT / "cmake/distribution/targets.txt").read_text().splitlines(),
                 "unknown platform")
    src = {name: (ROOT / name).read_bytes() for name in ("LICENSE", "NOTICE.md", "NOTICE.ja.md", "THIRD-PARTY.ja.md", "THIRD-PARTY.md")}
    for pattern in ("src/*.h", "src/mt19937ar.c", "src/sources.txt", "cmake/*.txt",
                    "cmake/legal.sha256", "cmake/*.cmake", "cmake/licenses/*",
                    "cmake/distribution/*.md", "cmake/distribution/client/*",
                    "cmake/distribution/regression/CMakeLists.txt", "samples/*",
                    "samples/c/**/*.c", "test/numerical/**/*.c"):
        for f in ROOT.glob(pattern):
            if f.is_file():
                src[f.relative_to(ROOT).as_posix()] = f.read_bytes()
    expected, _ = pack.assemble(files, src, info["package_revision"], target, audit=True)
    del expected["SHA256SUMS"]
    pack.require(files == expected, "unexpected C kit contents or metadata")
    return target + " static libis, external GMP/MPFR"


def link_mode(links, symbols):
    modes = []
    for lib in ("gmp", "mpfr"):
        # __gmpfr_fprintf is an MPFR import stub, not a GMP definition.
        prefix = r"_+gmp[zqfn]?_" if lib == "gmp" else r"_*mpfr_"
        defined = re.search(r"^[0-9a-fA-F]+ [Tt] " + prefix, symbols, re.M)
        if links[lib]:
            mode = "dynamic"
        elif defined:
            mode = "embedded (HOLD)"
        else:
            mode = "indirect/unknown (HOLD)"
        modes.append(lib + "=" + mode)
    return ", ".join(modes)


def kit_docs(path, matlab=False):
    pack.require(path.is_file(), "expected ZIP")
    files = pack.read_stage(path)
    if matlab:
        distribution.verify_kit_docs(ROOT, files.__getitem__, json.loads(files["BUILD.json"]))
    else:
        verify_documents((ROOT / "cmake/legal.sha256").read_bytes(),
                         lambda n: files["share/doc/libis/" + n])


def mex_versions(path):
    rows = metadata(path)["binaries"]
    pack.require(rows, "empty MEX inventory")
    return ", ".join(sorted({versions(r) for r in rows}))


def matlab_inventory(path):
    distribution.audit(path, ROOT)
    with ZipFile(path) as z:
        info = json.loads(z.read("BUILD.json"))
        folder = "preview" if info["preview"] else "bin"
        if info["preview"]:
            pack.require(z.read("README.md") == z.read("matlab/README.md"), "unexpected preview guide")
        for row in info["binaries"]:
            name = row["file"]
            saved = ROOT / name.replace("matlab/bin/", "matlab/" + folder + "/", 1)
            pack.require(z.read(name) == saved.read_bytes(), "unexpected gateway " + name)
    return "preview HOLD" if info["preview"] else "local HOLD"


def mex_links(path):
    distribution.audit(path, ROOT)
    counts = {}
    with TemporaryDirectory() as tmp, ZipFile(path) as z:
        for row in metadata(path)["binaries"]:
            f = Path(tmp).resolve() / Path(row["file"]).name
            f.write_bytes(z.read(row["file"]))
            distribution.check_gateway(f)
            links = lgpl.mex_links(f, True)
            pack.require(links == row["direct_dependencies"], row["file"])
            symbols = subprocess.check_output(["llvm-nm", "--defined-only", f], text=True)
            mode = link_mode(links, symbols)
            counts[mode] = counts.get(mode, 0) + 1
    return counts


def staging(folder):
    # No payload has been authorized for the current evaluation kits.
    pack.require(folder.is_dir() and not folder.is_symlink(), "expected staging directory")
    for f in folder.iterdir():
        raise ValueError(f"unapproved staging entry: {f}")
    return "empty release staging area"


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for key in ("install", "c-zip", "matlab-zip"):
        parser.add_argument("--" + key, type=Path, action="append", default=[])
    parser.add_argument("--probe", type=Path, help="trusted local license_versions executable")
    parser.add_argument("--staging", type=Path)
    parser.add_argument("--complete", action="store_true")
    args = parser.parse_args()
    read = lambda name: (ROOT / name).read_bytes()
    results = {i: [] for i in range(1, 13)}

    def check(i, label, func, *params):
        try:
            value = func(*params)
            result = ("PASS", label, value if isinstance(value, (str, dict)) else "")
        except (OSError, AttributeError, ValueError, TypeError, KeyError, BadZipFile, subprocess.CalledProcessError) as e:
            result = ("FAIL", label, str(e))
        results[i].append(result)

    check(1, "LICENSE", project, read)
    check(2, "third-party originals", lgpl_originals, read)
    check(3, "MT19937", mt, read)
    check(4, "upstream record", hashes, read)
    if args.probe:
        check(5, args.probe, runtime, args.probe)
    check(7, "LGPL", obligations, read)
    for prefix in args.install:
        check(8, prefix, installed, prefix)
    for path in args.c_zip:
        check(5, path, lambda: versions(metadata(path)))
        check(6, path, c_kit, path)
        check(9, path, kit_docs, path)
        # assemble compares the full C inventory as part of the archive check.
        results[11].append((results[6][-1][0], path, "C kit inventory and binary"))
    for path in args.matlab_zip:
        check(5, path, mex_versions, path)
        check(6, path, mex_links, path)
        check(10, path, kit_docs, path, True)
        check(11, path, matlab_inventory, path)
    if args.staging:
        check(12, args.staging, staging, args.staging)
    failed = False
    if not args.probe:
        results[5].insert(0, ("NOT_RUN", "host probe", ""))
    for i, rows in results.items():
        for status, label, detail in rows or [("NOT_RUN", "", "")]:
            print(f"LIC-{i:02} {status}", label, detail)
            failed |= status == "FAIL" or (args.complete and status == "NOT_RUN")
    print("Redistribution HOLD: legacy binaries, LGPL delivery and MATLAB terms require review.")
    return int(failed)


if __name__ == "__main__":
    sys.exit(main())
