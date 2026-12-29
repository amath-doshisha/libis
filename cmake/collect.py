# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Capture the 30 numerical regression cases in isolated directories."""
import os
import re
from pathlib import Path
import subprocess
import sys
import tempfile

os.environ["LC_ALL"] = "C"
root = Path(sys.argv[1]).resolve()
out = Path("results")
out.mkdir(exist_ok=True)
count = 0
cases = []
for src in sorted((Path(__file__).resolve().parents[1] / "test/regression").glob("*.c")):
    name = src.stem
    exe = root / (name + (".exe" if os.name == "nt" else ""))
    if not exe.exists():
        sys.exit(f"Missing regression executable: {exe}")
    modes = [""]
    if name in ("test_deig", "test_reig", "test_zeig", "test_csolve", "test_rsolve"):
        modes.extend(["t3", "t4"])
    if name in ("test_csolve", "test_rsolve"):
        modes.append("c")
    for mode in modes:
        case = out / (name + ("_" + mode if mode else ""))
        cases.append(case.with_suffix(".out"))
        args = ["-" + mode, "-n", "6"] if mode else []
        with tempfile.TemporaryDirectory() as tmp:
            with case.with_suffix(".out").open("wb") as stdout, case.with_suffix(".err").open("wb") as stderr:
                try:
                    rc = subprocess.run([exe, *args], cwd=tmp, stdin=subprocess.DEVNULL,
                                        stdout=stdout, stderr=stderr, timeout=30).returncode
                except subprocess.TimeoutExpired:
                    rc = "timeout"
        case.with_suffix(".exit").write_text(str(rc))
        expected_exit = 1 if name == "test_array" else 0
        if rc != expected_exit:
            sys.exit(f"{case.name}: exit {rc}, expected {expected_exit}")
        count += 1
if count != 30:
    sys.exit(f"Expected 30 cases, got {count}")

precision = root / ("test_precision.exe" if os.name == "nt" else "test_precision")
with (out / "reference.tsv").open("wb") as table:
    subprocess.run([precision], stdout=table, timeout=30, check=True)

# Check invariant quantities independently of eigenvector signs and formatting.
for case in cases:
    name = case.stem
    data = case.read_text(errors="replace")
    if name.startswith(("test_deig", "test_reig", "test_zeig")):
        expected = 6 if name.endswith(("_t3", "_t4")) else 10
        if name in ("test_reig_t4", "test_deig_t4"):
            expected = 2
        pairs = re.search(r"Number of computed eigenpairs = (\d+)", data)
        error = re.search(r"max\(E\)=(\S+)", data)
        limit = 1e-70 if name.startswith("test_reig") else 1e-12
        if not pairs or int(pairs[1]) != expected or not error or not 0 <= float(error[1]) < limit:
            sys.exit(f"{name}: unexpected eigenpair count or residual")
    if name in ("test_dsolve", "test_zsolve"):
        error = re.search(r"\|\|x-x0\|\|=(\S+)", data)
        if not error or not 0 <= float(error[1]) < 1e-12:
            sys.exit(f"{name}: unexpected solution error")
