# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Compare the exact license set against the reviewed source revision."""
from hashlib import sha256
import re

from lgpl import FILES, TEXTS

MIT_SHA256 = "03baab3848c5973c9ea7cac8bc6930300ae542c184831321c5786e2ea00fc088"
NAMES = {"LICENSE", "NOTICE.md", "NOTICE.ja.md", "THIRD-PARTY.md", "THIRD-PARTY.ja.md", "THIRD-PARTY.txt",
         *("licenses/" + name for name in FILES)}
# An isolated local test may retain the original CPL notice of the f1191057 kits.
LEGACY_NOTICE = "6be94c1c301145d503ad706ddc58d3852d8a9f4d78c736856090646fd500dab5"


def digest(data):
    return sha256(data.replace(b"\r\n", b"\n")).hexdigest()


def verify_documents(manifest, read, *, legacy=False):
    expected = {}
    for line in manifest.decode("ascii").splitlines():
        checksum, name = line.split("  ", 1)
        if not re.fullmatch("[0-9a-f]{64}", checksum) or name in expected:
            raise ValueError(f"Invalid license manifest entry: {name}")
        expected[name] = checksum
    if set(expected) != NAMES:
        raise ValueError(f"License manifest mismatch: {sorted(set(expected) ^ NAMES)}")
    if expected["LICENSE"] != MIT_SHA256:
        raise ValueError("Unexpected project license in manifest")
    for name, checksum in TEXTS.items():
        if expected["licenses/" + name] != checksum:
            raise ValueError(f"Unexpected third-party license in manifest: {name}")
    if legacy:
        expected["THIRD-PARTY.txt"] = LEGACY_NOTICE
    for name, checksum in expected.items():
        try:
            contents = read(name)
        except (KeyError, FileNotFoundError) as error:
            raise ValueError(f"Missing license document: {name}") from error
        if digest(contents) != checksum:
            raise ValueError(f"License mismatch: {name}")
    return digest(manifest)


def source_notices(read):
    """Mirror the two source comments used by CMake, with LF line endings."""
    result = bytearray()
    for name in ("src/mt19937ar.c", "src/GeneralHashFunctions.h"):
        text = read(name).replace(b"\r\n", b"\n")
        result.extend(name.encode() + b"\n" + text[:text.index(b"*/") + 2] + b"\n\n")
    result.extend(b"GMP and GNU MPFR: GNU LGPL version 3. See licenses/README.md, "
                  b"licenses/LGPL-3.0.txt and licenses/GPL-3.0.txt.\n")
    return bytes(result)


def source_documents(read):
    docs = {name: read("cmake/" + name if name.startswith("licenses/") else name)
            for name in NAMES if name != "THIRD-PARTY.txt"}
    docs["THIRD-PARTY.txt"] = source_notices(read)
    verify_documents(read("cmake/legal.sha256"), docs.__getitem__)
    return docs
