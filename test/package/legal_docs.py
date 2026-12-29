# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Compare project status, component inventory and verbatim notices across deliveries."""
from pathlib import Path
import sys
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root / "cmake/distribution"))
from lgpl import licenses
from license_bundle import digest, MIT_SHA256
from mt_notice import check_mt_notice


def canonical():
    docs = licenses(lambda name: (root / "cmake/licenses" / name).read_bytes())
    for name in ("LICENSE", "THIRD-PARTY.md", "NOTICE.ja.md", "THIRD-PARTY.ja.md", "NOTICE.md"):
        docs[name] = (root / name).read_bytes().replace(b"\r\n", b"\n")
    if digest(docs["LICENSE"]) != MIT_SHA256:
        raise ValueError("Review project license status before changing permissions")
    for token in (b"MT19937", b"GeneralHashFunctions", b"GMP", b"MPFR", b"MATLAB", b"2688a5e8"):
        if token not in docs["THIRD-PARTY.md"]:
            raise ValueError(token)
    check_mt_notice(docs["licenses/MT19937.txt"], "MT19937.txt")
    check_mt_notice(docs["NOTICE.md"], "NOTICE.md")
    return docs


def verify(docs, read):
    for name, expected in docs.items():
        if read(name).replace(b"\r\n", b"\n") != expected:
            raise ValueError(name)


def main():
    docs = canonical()
    notices = Path(sys.argv[1]).read_bytes()
    check_mt_notice(notices, "THIRD-PARTY.txt")
    expected = docs["licenses/GeneralHashFunctions.txt"].split()
    for source in (notices, (root / "src/GeneralHashFunctions.c").read_bytes(),
                   (root / "test/regression/HashTest.c").read_bytes()):
        text = source.replace(b"*", b" ").split()
        if b" ".join(expected) not in b" ".join(text):
            raise ValueError("GeneralHashFunctions MIT notice mismatch")
    verify(docs, docs.__getitem__)
    for name in docs:
        for replacement in (None, b"incomplete"):
            bad = docs.copy()
            if replacement is None:
                del bad[name]
            else:
                bad[name] = replacement
            try:
                verify(docs, bad.__getitem__)
            except (KeyError, ValueError):
                continue
            raise AssertionError(name)
    print(len(docs), "documents verified, missing and truncated files rejected")
    for arg in sys.argv[2:]:
        path = Path(arg)
        if path.is_dir():
            verify(docs, lambda name: (path / name).read_bytes())
        else:
            with ZipFile(path) as z:
                base = "" if "matlab/DISTRIBUTION.md" in z.namelist() else "share/doc/libis/"
                verify(docs, lambda name: z.read(base + name))
        print(path.name, "OK")


if __name__ == "__main__":
    main()
