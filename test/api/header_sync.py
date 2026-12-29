# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise public header generation without touching the working tree."""
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[2]


sys.path.insert(0,str(root/'cmake/distribution'))
from master import verify_headers


def run(*args, fail=False):
    result = subprocess.run(args, cwd=tree, capture_output=True, timeout=30)
    if (result.returncode != 0) != fail:
        raise RuntimeError((args, result.returncode, result.stdout, result.stderr))


def verify():
    actual = {p.name: p.read_bytes() for p in public.glob("*.h")}
    expected = {name: (tree / "src" / name).read_bytes() for name in names}
    if actual != expected:
        raise RuntimeError("Public header set or contents differ")


# Static archive members and the Doxygen catalog use the basename.
src = root / "src"
paths = (src / "sources.txt").read_text(encoding="utf-8").splitlines()
actual = {p.relative_to(src).as_posix() for p in src.rglob("*.c")}
if set(paths) != actual:
    raise RuntimeError(f"Source manifest mismatch: {sorted(set(paths) ^ actual)}")
if len({Path(p).name.casefold() for p in paths}) != len(paths):
    raise RuntimeError("Duplicate C source filename in src/sources.txt")

with tempfile.TemporaryDirectory(prefix="libis headers ") as tmp:
    tree = Path(tmp)
    public = tree / "include"
    for file in ("cmake/Files.cmake", "cmake/private-headers.txt", "cmake/public-headers.txt", "src/Makefile", "src/sources.txt", "lib/legacy.mk"):
        (tree / file).parent.mkdir(exist_ok=True)
        shutil.copyfile(root / file, tree / file)
    names = (tree / "cmake/public-headers.txt").read_text(encoding="utf-8").splitlines()
    for name in names + (tree / "cmake/private-headers.txt").read_text().splitlines():
        shutil.copyfile(root / "src" / name, tree / "src" / name)
    (tree / "CMakeLists.txt").write_text(
        "cmake_minimum_required(VERSION 3.18)\nproject(headers NONE)\ninclude(cmake/Files.cmake)\n")
    configure = (sys.argv[1], "-S", ".", "-B", "build", "-G", sys.argv[2])
    run(*configure)
    verify()
    changed = tree / "src/isys.h"
    changed.write_bytes(changed.read_bytes() + b"\n/* updated */\n")
    (public / "is_array.h").unlink()
    (public / "is_dmat.h").write_bytes(b"stale")
    run(*configure)
    verify()
    extra = public / "unknown.h"
    extra.write_bytes(b"preserve")
    run(*configure, fail=True)
    if extra.read_bytes() != b"preserve":
        raise RuntimeError("Unexpected header modified")
    extra.unlink()
    if sys.platform != "win32" and shutil.which("make"):
        make = ("make", "-C", "src")
        (public / "isys.h").write_bytes(b"stale")
        run(*make, "check-headers", fail=True)
        if (public / "isys.h").read_bytes() != b"stale":
            raise RuntimeError("check-headers wrote a file")
        run(*make, "headers")
        verify()
        shutil.rmtree(public)
        run(*make, "headers")
        run(*make, "check-headers")
        verify()

    def reject():
        run(*configure, fail=True)
        if sys.platform != "win32" and shutil.which("make"):
            run("make", "-C", "src", "check-headers", fail=True)
        try:
            verify_headers(tree)
        except ValueError:
            return
        raise RuntimeError("invalid header layout accepted")

    verify_headers(tree)
    for file in (public/"notes.txt",public/"libis_storage.h",tree/"src"/"private_example.h"):
        file.write_bytes(b"preserve")
        reject()
        file.unlink()
    listing=tree/"cmake/private-headers.txt"
    original=listing.read_bytes()
    for line in ("isys.h","ISYS.h","../bad.h","missing.h"):
        listing.write_bytes(original+line.encode()+b"\n")
        reject()
    listing.write_bytes(original)
    original=changed.read_bytes()
    changed.write_bytes(original+b'\n#include "libis_storage.h"\n')
    (public/"isys.h").write_bytes(changed.read_bytes())
    reject()
    changed.write_bytes(original)
    (public/"isys.h").write_bytes(original)
    if sys.platform != "win32":
        link=public/"isys.h"
        link.unlink()
        link.symlink_to(changed)
        reject()
        link.unlink()
        link.write_bytes(original)
    verify_headers(tree)
