# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Normalize and verify macOS gateway references. Never modify dependency files."""
import argparse
from pathlib import Path
import re
import subprocess

NAMES = ("libgmp.10.dylib", "libmpfr.6.dylib")
SEARCH = ("@loader_path/libis-deps", "/opt/homebrew/opt/gmp/lib", "/opt/homebrew/opt/mpfr/lib")


def output(*cmd):
    return subprocess.check_output(cmd, text=True)


def references(report):
    links = [line.strip().split(" (compatibility version")[0] for line in report.splitlines()[1:]]
    result = {}
    for name in NAMES:
        stem = name.split(".")[0]
        matches = [path for path in links if Path(path).name.startswith(stem + ".")]
        if len(matches) != 1 or Path(matches[0]).name != name:
            raise ValueError(f"Expected exactly one direct {name} reference, found {matches}")
        result[name] = matches[0]
    return result


def inspect(path, fix=False):
    links = references(output("/usr/bin/otool", "-L", path))
    rpaths = re.findall(r"\bpath (.+?) \(offset \d+\)", output("/usr/bin/otool", "-l", path))
    if fix:
        args = []
        for name, old in links.items():
            if old != "@rpath/" + name:
                args.extend(["-change", old, "@rpath/" + name])
        for entry in SEARCH:
            if entry not in rpaths:
                args.extend(["-add_rpath", entry])
        if args:
            subprocess.check_call(["/usr/bin/install_name_tool", *args, path])
        subprocess.check_call(["/usr/bin/codesign", "--force", "--sign", "-", path])
        return inspect(path)
    if any(old != "@rpath/" + name for name, old in links.items()) or not set(SEARCH) <= set(rpaths):
        raise ValueError("Unexpected dependency paths")
    if any(p.startswith(("/Users/", "/private/tmp/", "/tmp/")) for p in rpaths):
        raise ValueError("Private build path in LC_RPATH")
    symbols = output("/usr/bin/nm", "-U", path)
    if re.search(r" [Tt] _+(?:gmp[zqfn]?|mpfr)_", symbols):
        raise ValueError("Embedded GMP or MPFR code")
    if "_emutls_key_destructor" in symbols:
        raise ValueError("Embedded GCC TLS destructor is unsafe when unloading the MEX")
    subprocess.check_call(["/usr/bin/codesign", "--verify", path])


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gateway", type=Path)
    parser.add_argument("--fix", action="store_true")
    args = parser.parse_args()
    inspect(args.gateway, args.fix)
