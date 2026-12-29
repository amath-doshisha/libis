# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise CMake preflight and the C packer with isolated, damaged inputs."""
from pathlib import Path
import subprocess
import sys
from tempfile import TemporaryDirectory

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "cmake/distribution"))
from license_bundle import digest, source_documents, verify_documents
from pack import assemble


def run(cmake):
    read = lambda name: (root / name).read_bytes()
    manifest = read("cmake/legal.sha256")
    docs = source_documents(read)
    src = {name: read(name) for name in ("src/mt19937ar.c", "src/mt19937ar.h",
           "src/GeneralHashFunctions.h", "cmake/legal.sha256", "LICENSE", "NOTICE.md", "NOTICE.ja.md", "THIRD-PARTY.ja.md",
           "THIRD-PARTY.md", *("cmake/" + n for n in docs if n.startswith("licenses/")))}
    stage = {"share/doc/libis/" + n: data for n, data in docs.items()}
    verify_documents(manifest, lambda n: docs[n].replace(b"\r\n", b"\n"))
    with TemporaryDirectory(prefix="libis legal ") as tmp:
        base = Path(tmp)
        (base / "cmake/licenses").mkdir(parents=True)
        (base / "cmake/legal.sha256").write_bytes(manifest)
        script = base / "verify.cmake"
        script.write_text(read("cmake/CheckLegal.cmake.in").decode()
                          .replace("@CMAKE_CURRENT_SOURCE_DIR@", base.as_posix())
                          .replace("@CMAKE_CURRENT_BINARY_DIR@", base.as_posix())
                          .replace("@legal_digest@", digest(manifest)), encoding="utf-8")

        def preflight(ok):
            proc = subprocess.run([cmake, "-P", script], capture_output=True)
            if (proc.returncode == 0) != ok:
                raise AssertionError(proc.stderr)

        def dest(name):
            return base / ("cmake/" + name if name.startswith("licenses/") else name)

        for name, data in docs.items():
            dest(name).write_bytes(data)
        preflight(True)
        for name, data in docs.items():
            entry = "share/doc/libis/" + name
            for missing in (True, False):
                damaged = stage.copy()
                if missing:
                    dest(name).unlink()
                    del damaged[entry]
                else:
                    dest(name).write_bytes(data + b"changed")
                    damaged[entry] += b"changed"
                preflight(False)
                try:
                    assemble(damaged, src, "0" * 40, "fixture")
                except ValueError as error:
                    if name not in str(error):
                        raise
                else:
                    raise AssertionError(name)
            dest(name).write_bytes(data)
        preflight(True)
        (base / "cmake/legal.sha256").write_bytes(manifest + manifest)
        preflight(False)
    print("9 documents: missing and changed files rejected by CMake and packer")


if __name__ == "__main__":
    run(sys.argv[1])
