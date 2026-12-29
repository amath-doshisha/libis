# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Third-party notices and GNU dependency checks for C and MATLAB kits."""
from hashlib import sha256
from pathlib import Path
import re
import subprocess

# Unmodified COPYING and COPYING.LESSER shipped with MPFR 4.2.2.
TEXTS = {
    "GPL-3.0.txt": "3972dc9744f6499f0f9b2dbf76696f2ae7ad8af9b23dde66d6af86c9dfb36986",
    "LGPL-3.0.txt": "e3a994d82e644b03a792a930f574002658412f62407f5fee083f2555c5f23118",
    # Copies extracted from the current libis source notices.
    "MT19937.txt": "d379e8f96e47d0d97dee9caab9acb5cb22a0f7a2d6390811b0bf7bc66350e10e",
    "GeneralHashFunctions.txt": "8da5069b450be574209144b7b572de014d1a9f1cde5188aa8af304af96d19b93",
}
FILES = (*TEXTS, "README.md", "README.ja.md")


def licenses(read):
    result = {}
    for name in FILES:
        data = read(name).replace(b"\r\n", b"\n")
        if name in TEXTS:
            if sha256(data).hexdigest() != TEXTS[name]:
                raise ValueError(f"Altered third-party license: {name}")
        elif not all(word in data for word in (b"GMP", b"MPFR", b"GNU LGPL version 3")):
            raise ValueError("Missing GMP/MPFR notice")
        result["licenses/" + name] = data
    return result


def external_archive(symbols):
    seen = False
    # Strip COFF decoration as well as the standard GMP leading underscores.
    for name in symbols:
        if name.endswith(":"):
            continue
        seen = True
        if re.match(r"^(?:imp_+)?(?:gmp[zqfn]?|gmpfr|mpfr)_", name.lstrip("_")):
            raise ValueError(f"Dependency implementation in libis archive: {name}")
    if not seen:
        raise ValueError("Missing symbol information for archive")


def direct_links(output):
    names = [line.strip().split("/")[-1].lower() for line in output.splitlines()]
    return {lib: sorted({name for name in names if re.fullmatch(
        rf"(?:lib)?{lib}(?:[-.]\d+)*\.(?:dylib|dll|so(?:\.\d+)*)", name)})
            for lib in ("gmp", "mpfr")}


def mex_links(path, local_only):
    output = subprocess.check_output(["llvm-readobj", "--needed-libs", Path(path)], text=True)
    links = direct_links(output)
    if not all(links.values()) and not local_only:
        raise ValueError(f"{path}: static or indirect/unverified dependency; "
                         "review LGPL relinking requirements. Use --local-only for tests.")
    return links
