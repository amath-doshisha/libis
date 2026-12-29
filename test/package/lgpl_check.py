# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""LGPL packaging contracts; optional ZIP arguments audit local C/MATLAB builds."""
from pathlib import Path
import json
import sys
from unittest.mock import patch
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "cmake/distribution"))
from lgpl import FILES, external_archive, licenses, mex_links


def reject(call):
    try:
        call()
    except (KeyError, ValueError):
        return
    raise AssertionError("missing rejection")


def check(annotations):
    originals = {n: (root / "cmake/licenses" / n).read_bytes() for n in FILES}
    legal = licenses(originals.__getitem__)
    for name in FILES:
        damaged = originals.copy()
        del damaged[name]
        reject(lambda: licenses(damaged.__getitem__))
        damaged[name] = b"truncated"
        reject(lambda: licenses(damaged.__getitem__))
    if b"GNU LGPL version 3" not in annotations.read_bytes():
        raise AssertionError("missing GMP and MPFR license notice")
    external_archive(["_libis_test", "radd", "mpfrx"])
    for symbol in ("___gmpz_init", "_mpfr_init2", "__imp___gmpn_add"):
        reject(lambda: external_archive([symbol]))
    for libs in ("libgmp.so.10\nlibmpfr.so.6", "libgmp-10.dll\nmpfr-6.dll",
                 "@rpath/libgmp.10.dylib\n/opt/libmpfr.dylib"):
        with patch("lgpl.subprocess.check_output", return_value=libs):
            mex_links("gateway", False)
    for libs in ("", "libmpfr.so.6", "notlibgmp.so.10\nlibmpfr.so.6", "libgmp.10.dylib"):
        with patch("lgpl.subprocess.check_output", return_value=libs):
            reject(lambda: mex_links("gateway", False))
            mex_links("gateway", True)
    return legal


def audit(path, legal):
    with ZipFile(path) as kit:
        meta = json.loads(kit.read("BUILD.json"))
        mex = "binaries" in meta
        prefix = "" if mex else "share/doc/libis/"
        for name, content in legal.items():
            if kit.read(prefix + name).replace(b"\r\n", b"\n") != content:
                raise AssertionError(name)
        if b"GNU LGPL version 3" not in kit.read(prefix + "NOTICE.md"):
            raise AssertionError(path)
        if mex:
            for row in meta["binaries"]:
                links = row["direct_dependencies"]
                if not meta["local_only"] and not (links["gmp"] and links["mpfr"]):
                    raise AssertionError(row["file"])
        elif meta["bundled_dependencies"] != []:
            raise AssertionError(path)
        print(path.name, "OK")


if __name__ == "__main__":
    legal = check(Path(sys.argv[1]))
    for path in sys.argv[2:]:
        audit(Path(path), legal)
