# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Record loaded providers and compare the same precision executable in four configurations."""
import argparse
from contextlib import contextmanager
from hashlib import sha256
import json
import os
from pathlib import Path
import platform
import re
import shutil
import subprocess
import sys
from tempfile import mkdtemp
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cmake/distribution"))
from lgpl import direct_links

KEYS = ("gmp", "mpfr")


def check(condition, message):
    if not condition:
        raise ValueError(message)


@contextmanager
def trial_directory():
    folder = Path(mkdtemp()).resolve()
    try:
        yield folder
    finally:
        # Windows may retain a DLL mapping briefly after the probe exits.
        for attempt in range(61):
            try:
                shutil.rmtree(folder)
                break
            except PermissionError:
                if os.name != "nt" or attempt == 60:
                    raise
                time.sleep(0.5)


def record(path):
    return dict(path=str(path), sha256=sha256(path.read_bytes()).hexdigest())


def inspect(reader, path):
    raw = subprocess.check_output([reader, "--needed-libs", path], text=True)
    arch = re.findall(r"^Arch: (.+)$", raw, re.M)
    check(arch, f"Unknown architecture: {path}")
    return dict(architectures=arch, references=direct_links(raw))


def relation(key, executable, providers):
    if executable[key]:
        return "direct"
    if any(links[key] for links in providers):
        return "indirect"
    raise ValueError(f"No dependency path to {key}")


def run(args, folder, changes, baseline):
    env = os.environ.copy()
    expected = {}
    for index in changes:
        key = KEYS[index]
        original = baseline["providers"][key]
        modified = args.modified[index]
        check(record(modified)["sha256"] != original["sha256"], f"{key} unchanged")
        # Use the loader's actual dependency name, even for versioned symlinks.
        aliases = {name for refs in baseline["references"] for name in refs[key]}
        check(len(aliases) == 1, f"Ambiguous loader names for {key}: {aliases}")
        dst = folder / aliases.pop()
        shutil.copy2(modified, dst)
        expected[key] = dst.resolve()
    if changes:
        variable = "PATH" if os.name == "nt" else (
            "DYLD_LIBRARY_PATH" if sys.platform == "darwin" else "LD_LIBRARY_PATH")
        env[variable] = os.pathsep.join(filter(None, [str(folder), env.get(variable)]))
    out = subprocess.check_output([args.probe], env=env, encoding="utf-8")
    paths = {}
    versions = {}
    rows = []
    for line in out.splitlines():
        fields = line.split("\t")
        if fields[0] == "PATH":
            paths[fields[1]] = Path(fields[2]).resolve(strict=True)
        elif fields[0] == "VERSION":
            check(fields[2] == fields[3], line)
            versions[fields[1]] = fields[3]
        else:
            check(len(fields) == 4 and fields[2] == "PASS", line)
            rows.append(line)
    check(len(rows) == 36 and set(paths) == set(versions) == set(KEYS), "Incomplete probe")
    executable = inspect(args.reader, args.probe)
    refs = [executable["references"]]
    if args.libis.suffix.lower() not in (".a", ".lib"):
        refs.append(inspect(args.reader, args.libis)["references"])
    providers = {}
    for key, path in paths.items():
        binary = inspect(args.reader, path)
        # llvm-readobj includes the Mach-O library's own install name.
        binary["references"][key] = []
        refs.append(binary["references"])
        providers[key] = dict(**record(path), **binary, version=versions[key])
    for i, key in enumerate(KEYS):
        providers[key]["link"] = relation(key, refs[0], refs[1:])
        if baseline:
            original = baseline["providers"][key]
            check(paths[key] == expected.get(key, Path(original["path"])), f"Wrong {key} provider")
            check(providers[key]["sha256"] == (record(args.modified[i])["sha256"]
                  if i in changes else original["sha256"]), f"Unexpected {key} bytes")
        elif os.name != "nt":
            check(paths[key] == args.libs[i].resolve(), f"Unexpected baseline {key}: {paths[key]}")
    return dict(providers=providers, references=refs, numerical=rows,
                replaced=[KEYS[i] for i in changes])


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    for flag in ("probe", "reader", "libis", "output"):
        parser.add_argument("--" + flag, type=Path, required=True)
    for flag in ("headers", "libs", "modified"):
        parser.add_argument("--" + flag, type=Path, nargs=2, required=flag != "modified")
    parser.add_argument("--reports", type=Path, help="local replacement report directory")
    args = parser.parse_args()
    inputs = [args.probe, args.libis, args.reader, *args.headers, *args.libs, *(args.modified or [])]
    outputs = [args.output]
    archive = record(args.libis)
    if args.reports:
        args.reports.mkdir(parents=True, exist_ok=True)
        outputs.append(args.reports / (archive["sha256"] + ".json"))
    for output in outputs:
        check(output.resolve() not in {p.resolve() for p in inputs}, "Report would overwrite an input")
        output.write_text('{"status":"incomplete"}\n', encoding="utf-8")
    if args.reports:
        check(args.modified, "Replacement fixtures required for packaging evidence")
    identity = record(args.probe)
    runs = []
    for changes in ([(), (0,), (1,), (0, 1)] if args.modified else [()]):
        with trial_directory() as temp:
            current = run(args, temp, changes, runs[0] if runs else None)
        check(identity == record(args.probe), "Executable changed")
        check(not runs or current["numerical"] == runs[0]["numerical"], "Precision results differ")
        runs.append(current)
        print(current["replaced"], "36 PASS", current["providers"])
    check(archive == record(args.libis), "Archive changed during trial")
    report = dict(status="passed", host=platform.platform(), cpu=platform.machine(), executable=identity,
                  modified_inputs=list(map(record, args.modified or [])),
                  libis=record(args.libis), headers=list(map(record, args.headers)),
                  link_inputs=list(map(record, args.libs)), runs=runs,
                  replacement_tested=len(runs) == 4)
    for output in outputs:
        output.write_text(json.dumps(report, indent=2) + "\n", encoding="utf-8")


if __name__ == "__main__":
    main()
