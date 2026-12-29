# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Compare one native collect.py run with a matching saved reference."""
import argparse
from pathlib import Path
import re


def read(path):
    data = path.read_bytes().replace(b"\r\n", b"\n")
    if path.name == "test_func.out":
        data = re.sub(rb"0x[0-9a-fA-F]+", b"PTR", data)
    return data


def compare(base, actual):
    cases = sorted(path.stem for path in base.glob("*.exit"))
    if len(cases) != 30:
        raise SystemExit("Expected 30 saved cases")
    actual_cases = {path.stem for path in actual.glob("*.exit")}
    if actual_cases != set(cases):
        raise SystemExit("Regression case mismatch: " + ", ".join(sorted(actual_cases ^ set(cases))))
    reference = read(base / "reference.tsv")
    if len(reference.splitlines()) != 36 or reference != read(actual / "reference.tsv"):
        raise SystemExit("Precision reference mismatch")
    changed = []
    for case in cases:
        for suffix in (".exit", ".err", ".out"):
            name = case + suffix
            expected = read(base / name)
            if name == "test_bigint.out":
                # Older references mislabeled b^1 immediately after b^0.
                expected = expected.replace(b"\nc=b^0=1\nc=b^0=", b"\nc=b^0=1\nc=b^1=", 1)
            if expected != read(actual / name):
                changed.append(name)
    if changed:
        raise SystemExit("Review differences in " + ", ".join(changed))
    print("30 regression cases and 36 precision references match")


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("baseline", type=Path)
    parser.add_argument("results", type=Path)
    args = parser.parse_args()
    compare(args.baseline, args.results)
