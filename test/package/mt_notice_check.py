# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check source and build notices, optionally auditing saved C and MATLAB kits."""
from pathlib import Path
import sys
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "cmake/distribution"))
from mt_notice import add_kit_notices, check_mt_notice


def reject(data, files):
    try:
        add_kit_notices(files, data, "negative test")
    except ValueError:
        return
    raise AssertionError("invalid or inconsistent notices accepted")


def check(build, archives):
    for name in ("src/mt19937ar.c", "src/mt19937ar.h", "include/mt19937ar.h"):
        check_mt_notice((root / name).read_bytes().split(b"*/", 1)[0], name)
    check_mt_notice((root / "NOTICE.md").read_bytes(), "NOTICE.md")
    data = build.read_bytes()
    files = {}
    add_kit_notices(files, data, build)
    add_kit_notices(files, files["THIRD-PARTY.txt"].replace(b"\n", b"\r\n"), build)
    reject(b"", {})
    for term in (b"Makoto Matsumoto", b"Takuji Nishimura", b"Mutsuo Saito",
                 b"1. Redistributions", b"2. Redistributions", b"3. The names",
                 b"AS IS", b"SUCH DAMAGE."):
        if term not in data:
            raise AssertionError(term)
        reject(data.replace(term, b""), {})
    reject(data + b"another license", files)
    for path in archives:
        with ZipFile(path) as kit:
            names = [n for n in kit.namelist() if n in
                     ("THIRD-PARTY.txt", "share/doc/libis/THIRD-PARTY.txt")]
            if len(names) != 1:
                raise AssertionError((path, names))
            check_mt_notice(kit.read(names[0]), path)
            if names[0].startswith("share/"):
                check_mt_notice(kit.read("include/mt19937ar.h"), path)
        print(path.name, "OK")


if __name__ == "__main__":
    check(Path(sys.argv[1]), map(Path, sys.argv[2:]))
