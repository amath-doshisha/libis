# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check the multi class's direct command routes without starting MATLAB."""
from pathlib import Path
import re

root = Path(__file__).resolve().parents[2] / "matlab"
gateway = (root / "multi_mex.c").read_text(encoding="utf-8")
# The MEX gateway includes C fragments directly. A new fragment must be
# reachable or explicitly classified as historical.
legacy = set(Path(__file__).with_name("legacy-sources.txt").read_text(encoding="utf-8").split())
fragments = {p.resolve() for p in (root / "c").glob("*.c")}
seen = set()
pending = [root / "multi_mex.c"]
while pending:
    source = pending.pop().resolve()
    if source in seen:
        continue
    seen.add(source)
    for include in re.findall(r'^\s*#\s*include\s*"([^"]+)"', source.read_text(encoding="utf-8"), re.M):
        path = (source.parent / include).resolve()
        if path.is_file() and root in path.parents:
            pending.append(path)
unlinked = {p.name for p in fragments - seen}
if unlinked != legacy:
    raise SystemExit(f"Review MEX source classification: {sorted(legacy ^ unlinked)}")
contracts = {}
for name, low, high, first, last in re.findall(
        r"^\s*COMMAND\((\w+),(\d+),(\w+),(\d+),(\d+)\),", gateway, re.M):
    if name in contracts:
        raise SystemExit(f"duplicate MEX command {name}")
    high = int(high) if high != "INT_MAX" else 2**31-1
    contracts[name] = int(low), high, int(first), int(last)
    if not 1 <= int(low) <= high or not 0 <= int(first) <= int(last) <= 4:
        raise SystemExit(f"invalid contract for {name}")
    handler = "multi_" + name
    if f'c/{handler}.c"' not in gateway or not re.search(
            rf"\bvoid\s+{handler}\s*\(", (root / "c" / (handler + ".c")).read_text(encoding="utf-8")):
        raise SystemExit(f"missing handler {handler}")
if not contracts:
    raise SystemExit("no MEX commands found")

# Check fixed-arity calls, allowing parentheses inside arguments. Variadic
# methods are tested separately with valid and invalid output counts.
def arguments(text):
    depth, count = 0, 0
    for i, char in enumerate(text):
        if char in "({[":
            depth += 1
        elif char == ")" and not depth:
            return None if "varargin" in text[:i] else count
        elif char in ")}]":
            depth -= 1
        elif char == "," and not depth:
            count += 1
    raise SystemExit(f"unterminated call {text}")

methods = sorted((root / "@multi").glob("*.m"))
if not methods:
    raise SystemExit("missing @multi methods")
used = set()
for path in methods + [root / (n + ".m") for n in ("imulti", "multi_cast", "fix2", "fix10")]:
    code = path.read_text(encoding="utf-8")
    code = re.sub(r"^\s*%.*$", "", code, flags=re.M)
    cmd = re.search(r"\bcmd\s*=\s*'(\w+)'", code)
    routes = set()
    for call in re.finditer(r"\b(multi[2345]?|multi_mex)\(\s*(?:'(\w+)'|cmd\b)", code):
        fn, literal = call.groups()
        if not literal and path.name == "multi.m":
            continue  # constructor forwards a dynamic command
        name = literal or (cmd and cmd[1])
        if name == "empty":
            continue  # constructor translates empty into set_zeros
        if name not in contracts:
            raise SystemExit(f"{path.name}: unregistered {name}")
        low, high, _, last = contracts[name]
        count = arguments(code[call.end():])
        if count is not None:
            count -= 2 if fn == "multi_mex" else 0
            if not low <= count <= high:
                raise SystemExit(f"{path.name}: {name} takes {low}..{high}, got {count}")
        if fn[-1].isdigit() and int(fn[-1]) > last:
            raise SystemExit(f"{path.name}: too many outputs for {name}")
        routes.add(name)
    used.update(routes)
    print(path.name, ",".join(sorted(routes)) or "MATLAB", sep="\t")

if set(contracts) - used:
    raise SystemExit(f"Review indirect or gateway-only commands: {sorted(set(contracts)-used)}")
print(len(methods), "class files,", len(contracts), "commands,", len(used), "direct routes")
