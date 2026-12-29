# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Audit the public C headers and optionally a staged Unix installation."""
import argparse
from collections import Counter
import json
from pathlib import Path
import re
import subprocess
import sys


def inventory(path):
    names = Path(path).read_text(encoding="utf-8").splitlines()
    if not names or any(not re.fullmatch(r"[A-Za-z_][A-Za-z_0-9]*", n) for n in names):
        raise SystemExit(f"Empty or invalid API inventory: {path}")
    duplicates = [name for name, count in Counter(names).items() if count > 1]
    if duplicates:
        raise SystemExit(f"Duplicate entries in {path}: {duplicates}")
    return set(names)


def compare(label, expected, actual):
    if expected != actual:
        print(label, "missing", sorted(expected - actual))
        print(label, "extra", sorted(actual - expected))
        raise SystemExit(f"{label} differs")


def declarations(include, headers, flags, legacy=False):
    source = "#include <isys.h>\n#include <GeneralHashFunctions.h>\n"
    mode = "-D" if legacy else "-U"
    cmd = ["clang", "-I", str(include), *flags, mode + "LIBIS_DECLARE_UNIMPLEMENTED",
           "-Xclang", "-ast-dump=json", "-fsyntax-only", "-x", "c", "-"]
    tree = json.loads(subprocess.check_output(cmd, input=source, text=True))
    result = set()
    filename = None
    for node in tree["inner"]:
        # Clang omits the filename on successive locations in the same file.
        loc = node.get("loc", {})
        loc = loc.get("expansionLoc", loc)
        if "file" in loc:
            filename = Path(loc["file"]).resolve()
        if (node["kind"] == "FunctionDecl" and node.get("storageClass") != "static"
                and filename in headers):
            result.add(node["name"])
    return result


def definitions(archive):
    darwin = sys.platform == "darwin"
    cmd = ["nm", "-gU"] if darwin else ["nm", "-g", "--defined-only"]
    output = subprocess.check_output([*cmd, str(archive)], text=True)
    names = []
    for line in output.splitlines():
        fields = line.split()
        if len(fields) >= 3 and fields[-2] == "T":
            name = fields[-1]
            names.append(name[1:] if darwin and name.startswith("_") else name)
    duplicates = [name for name, count in Counter(names).items() if count > 1]
    if duplicates:
        raise SystemExit(f"Duplicate external definitions: {duplicates}")
    return set(names)


def main():
    parser = argparse.ArgumentParser()
    parser.add_argument("--archive", type=Path, help="Unix static archive for reverse checks")
    parser.add_argument("--prefix", type=Path, help="Dedicated CMake staging prefix")
    parser.add_argument("--baseline", type=Path, help="Previous public-symbols.txt for compatibility checks")
    args, flags = parser.parse_known_args()
    source = Path("src")
    include = args.prefix / "include" if args.prefix else Path("include")
    entries = Path("cmake/public-headers.txt").read_text(encoding="utf-8").splitlines()
    names = set(entries)
    if not names or len(names) != len(entries) or any(
            not re.fullmatch(r"[A-Za-z_][A-Za-z_0-9]*[.]h", name) for name in names):
        raise SystemExit("Invalid or duplicate public header name")
    for directory in {Path("include"), include}:
        compare("Public headers", names, {h.name for h in directory.glob("*.h")})
        for name in sorted(names):
            path = directory / name
            if path.read_bytes() != (source / name).read_bytes():
                raise SystemExit(f"Header mismatch: {path}")
    headers = {(include / name).resolve() for name in names}
    public = inventory("cmake/public-symbols.txt")
    invalid = sorted(name for name in public
                     if name.startswith("libis_libis_") or
                     not re.fullmatch(r"libis_[a-z][a-z0-9]*(?:_[a-z0-9]+)*", name))
    if invalid:
        raise SystemExit(f"Invalid public names: {invalid}")
    if args.baseline:
        previous = inventory(args.baseline)
        removed = sorted(previous - public)
        added = public - previous
        if removed:
            raise SystemExit(f"Removed API: {removed}")
        print("retained", len(previous), "new", len(added))
    unavailable = inventory("cmake/unavailable-symbols.txt")
    if public & unavailable:
        raise SystemExit(f"Conflicting API entries: {sorted(public & unavailable)}")
    compare("Public declarations", public, declarations(include, headers, flags))
    compare("Legacy-enabled declarations", public | unavailable,
            declarations(include, headers, flags, legacy=True))
    print("headers", len(names), "symbols", len(public), "legacy", len(unavailable))
    archive = args.archive
    if args.prefix and not archive:
        candidates = list(args.prefix.glob("lib*/libis.a"))
        if len(candidates) != 1:
            raise SystemExit("Expected one installed libis.a, specify --archive explicitly")
        archive = candidates[0]
    if archive:
        compare("Archive functions", public, definitions(archive))
        print("archive functions", len(public), archive)


if __name__ == "__main__":
    main()
