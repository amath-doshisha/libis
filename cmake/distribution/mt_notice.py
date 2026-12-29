# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check the full MT19937 grant, three conditions and disclaimer before packaging."""
from hashlib import sha256

# Reviewed src/mt19937ar.c at 2688a5e8. Ignore formatting, not wording.
EXPECTED = "32dd74c54db76a3df8b173ad896efe581725f3e652c3be1722aa7698505509ef"


def check_mt_notice(data, origin):
    text = b" ".join(data.split())
    start = text.find(b"Copyright (C) 1997 - 2002, Makoto Matsumoto")
    last = b"SUCH DAMAGE."
    end = text.find(last, start)
    block = text[start:end + len(last)]
    # The original header omits a comma after Saito.
    block = block.replace(b"Mutsuo Saito All rights", b"Mutsuo Saito, All rights")
    if start < 0 or end < 0 or sha256(block).hexdigest() != EXPECTED:
        raise ValueError(f"{origin}: missing or altered MT19937 notice")


def add_kit_notices(files, notices, origin):
    check_mt_notice(notices, origin)
    clean = notices.replace(b"\r\n", b"\n")
    if files.setdefault("THIRD-PARTY.txt", clean) != clean:
        raise ValueError(f"{origin}: inconsistent third-party notices across C kits")
