# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check the multi class's direct command routes without starting MATLAB."""
from pathlib import Path
import re

root = Path(__file__).resolve().parents[2] / "matlab"
gateway = (root / "multi_mex.c").read_text(encoding="utf-8")
# Every C fragment must be reachable through the gateway's quoted includes.
fragments = {p.resolve() for p in (root / "c").glob("*.[ch]")}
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
if unlinked:
    raise SystemExit(f"Unreachable MEX sources: {sorted(unlinked)}")
contracts = {}
point_only = set()
for name, low, high, first, last, point in re.findall(
        r"^\s*COMMAND\((\w+),(\d+),(\w+),(\d+),(\d+),([01])\),", gateway, re.M):
    if point == "1":
        point_only.add(name)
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
expected_points = set(("angle abs sqrt exp log log2 log10 elementary power mrdivide "
                       "mldivide inv eig eig_verify matgen_dhToda").split())
if point_only != expected_points:
    raise SystemExit(f"Point-only command mismatch: {sorted(point_only ^ expected_points)}")
for limit in range(2, 6):
    wrapper = (root / f"multi{limit}.m").read_text(encoding="utf-8")
    if f"multi.forwardRaw({limit},cmd,varargin{{:}})" not in wrapper:
        raise SystemExit(f"Incorrect output limit for multi{limit}")
for base in (2, 10):
    wrapper = (root / f"imulti_fix{base}.m").read_text(encoding="utf-8")
    if f"multi.commonPrefix(A,{base})" not in wrapper:
        raise SystemExit(f"Incorrect common prefix base {base}")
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
table = (root / "c/multi_elementary.c").read_text(encoding="utf-8")
elementary = set(re.findall(r'\{"(\w+)",', table.split("elementary_ops[]={")[1].split("};")[0]))
# Empty arrays bypass the element loop but must accept exactly its operation names.
enclosure = (root / "c/multi_enclose.c").read_text(encoding="utf-8")
empty_names = enclosure.split("const names[]={", 1)[1].split("};", 1)[0]
supported = set(re.findall(r'STR_EQ\(op,"(\w+)"\)', enclosure.split("static void multi_enclose")[0]))
supported.add("angle")
if set(re.findall(r'"(\w+)"', empty_names)) != supported:
    raise SystemExit("Empty interval operations differ from real_image")
forwarded = set()
dedicated = set()
class_code = (root / "@multi/multi.m").read_text(encoding="utf-8")
for route in ("if strcmp(name,'rand') || any(t=='dz')", "feval(['fix' num2str(base)]",
              "n=max(1,nargout)", "multi_mex(['set_' name]", "if n>limit"):
    if route not in class_code:
        raise SystemExit(f"Review dynamic route: {route}")
factories = re.findall(r"function a=(\w+)\(varargin\)\s+(?:%[^\n]*\s+)*a=multi\.create\('(\w+)'", class_code)
if sorted(factories) != sorted((n, n) for n in ("zeros", "ones", "nan", "inf", "rand", "eye")):
    raise SystemExit("Review factory forwarding")
used = set()
for path in methods + [root / (n + ".m") for n in ("imulti", "multi_cast", "fix2", "fix10", "imulti_fix2", "imulti_fix10")]:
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
    for route in re.finditer(r"multi\.(binaryAligned|binary|reduce|create)\('([a-z]+)'", code):
        helper, name = route.groups()
        # sameValues compares already promoted, same-shaped operands.
        same_values = (path.name == "multi.m" and helper == "binaryAligned" and name == "eq"
                       and code[:route.start()].rsplit("function ", 1)[-1].startswith("tf=sameValues(")
                       and code.startswith("multi.binaryAligned('eq',a,b,t,p,sx,sx,sx,true)", route.start()))
        if helper != "create" and path.stem != name and not same_values:
            raise SystemExit(f"{path.name}: incorrect forwarded operation {name}")
        if helper == "create" and name == "rand":
            continue  # MATLAB supplies the random samples.
        name = "set_" + name if helper == "create" else name
        if name not in contracts:
            raise SystemExit(f"{path.name}: unregistered {name}")
        low, high, _, _ = contracts[name]
        if not low <= 2 <= high or (helper == "reduce" and low != 1):
            raise SystemExit(f"{path.name}: unexpected {name} argument count")
        routes.add(name)
    for helper, name in re.findall(r"multi\.(elementaryValue|unaryValue|endpoint|predicate|truncateValue)\('([a-z0-9_]+)'", code):
        if path.stem != name:
            raise SystemExit(f"{path.name}: unexpected forwarded operation {name}")
        if helper == "elementaryValue" and name not in elementary and f"multi.elementaryValue('{name}',x,false)" not in code:
            raise SystemExit(f"{path.name}: invalid dedicated route {name}")
        if helper == "elementaryValue" and name not in elementary:
            dedicated.add(name)
        if helper == "elementaryValue" and name in elementary:
            if f"multi.elementaryValue('{name}',x,true)" not in code:
                raise SystemExit(f"{path.name}: invalid elementary route {name}")
            forwarded.add(name)
            routes.add("elementary")
            continue
        if name not in contracts:
            raise SystemExit(f"{path.name}: unregistered {name}")
        n = 2 if helper == "truncateValue" else 1
        if contracts[name] != (n, n, 0, 1):
            raise SystemExit(f"{path.name}: invalid forwarded contract for {name}")
        routes.add(name)
    used.update(routes)
    print(path.name, ",".join(sorted(routes)) or "MATLAB", sep="\t")

# M implements these through reversed or negated comparisons. Keep direct
# gateway compatibility covered separately in test_multi_dispatch.
for name in ("ge", "gt", "ne", "imulti_mag", "imulti_mig", "mrdivide"):
    n = 1 if name.startswith("imulti_") else 2
    if contracts.get(name) != (n, n, 0, 1):
        raise SystemExit(f"Invalid compatibility route: {name}")
    used.add(name)
if dedicated != {"sqrt", "log", "log2", "log10", "exp"}:
    raise SystemExit("Unexpected dedicated elementary routes")
if len(elementary) != 12:
    raise SystemExit("Unexpected grouped elementary operation count")
if forwarded != elementary:
    raise SystemExit(f"Missing elementary operations: {sorted(elementary-forwarded)}")
if set(contracts) - used:
    raise SystemExit(f"Review indirect or gateway-only commands: {sorted(set(contracts)-used)}")
print(len(methods), "class files,", len(contracts), "commands,", len(used), "checked routes")
