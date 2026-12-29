# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check file interchange and numerical results in a fresh working directory."""
import math
from pathlib import Path
import struct
import subprocess
import sys
import tempfile

bin_dir = Path(sys.argv[1]).resolve()


def run(tool, *args):
    result = subprocess.run([bin_dir / (tool + sys.argv[2]), *args], cwd=work,
                            stdout=subprocess.PIPE, check=True, timeout=20)
    return result.stdout.replace(b"\r\n", b"\n")


def check_spectrum(name):
    tag, size, *values = struct.unpack("=4si3d", (work / name).read_bytes())
    delta = math.sqrt(1.02)
    if tag != b"dvec" or size != 3 or not all(
            math.isclose(x, y, rel_tol=1e-12)
            for x, y in zip(sorted(values), [3-delta, 3, 3+delta])):
        raise ValueError((name, tag, size, values))


with tempfile.TemporaryDirectory() as directory:
    work = Path(directory)
    for i, values in enumerate(([4, 3, 2], [0.1, 0.1])):
        (work / f"A{i}.bin").write_bytes(struct.pack(
            "=4si" + "d"*len(values), b"dvec", len(values), *values))
    run("eig_dqds")
    check_spectrum("lambda.bin")
    run("dqds_rmulti", "-form", "1", "-indiag", "A0.bin", "A1.bin", "-out", "multi.bin")
    check_spectrum("multi.bin")
    text = run("solve_newton", "-eqs", "{x-1,y-2,z-3}")
    solution = text.split(b"Solution:=\n", 1)[1].splitlines()[:3]
    if list(map(float, solution)) != [1, 2, 3]:
        raise ValueError(text)
    run("matgen", "-n", "3", "-entry", "1,3,1", "-o", "sym.dat")
    run("dqds_rmulti", "-in", "sym.dat")
    run("mateig", "sym.dat", "-rhpeig", "-o-val", "r.dat", "-o-vec", "v.dat",
        "-o-val-e", "err.dat")
    if b"succeeded" not in run("mateig_krawczyk", "r.dat", "v.dat", "sym.dat"):
        raise ValueError("Eigenpair verification failed")
    same = run("matshow2", "-input1", "sym.dat", "-input2", "sym.dat")
    # MPFR and CRT output can be flushed in different orders on Windows.
    maxima = [line for line in same.splitlines() if line.startswith(b"Output_coeff_Error_max:")]
    if len(maxima) != 1 or float(maxima[0].rsplit(b"=", 1)[-1]) != 0:
        raise ValueError(same)
    run("imatshow2", "-input1", "r.dat", "-input2", "r.dat", "-interval1", "err.dat", "-vv")
    if b"Size: m=3" not in run("matgen_dhToda", "-n", "3", "-M", "1"):
        raise ValueError("Unexpected Toda size")

    # The second vector and its radii must follow the same permutation.
    for name, equations in (("a", "{x-3,y-1}"), ("b", "{x-1,y-3}"),
                            ("ra", "{x-0.25,y-0.125}"), ("rb", "{x-0.125,y-0.25}")):
        run("solve_newton", "-eqs", equations, "-o-x", name)
    args = ("-input1", "a", "-interval1", "ra", "-vv", "-prec", "96")
    def difference(values, radii):
        output = run("imatshow2", *args, "-input2", values, "-interval2", radii)
        if b"Precision: 96\n" not in output:
            raise ValueError(output)
        return output.split(b"Output_Error=\n", 1)[1].splitlines()[:2]

    ordered = difference("a", "ra")
    if ordered != difference("b", "rb") or len(ordered) != 2:
        raise ValueError("The interval comparison depends on input order")
    if [float(row.split(b"|")[1]) for row in ordered] != [0.5, 0.25]:
        raise ValueError(ordered)
    for tool, arguments in (
        ("imatshow2", (*args, "-input2", "r.dat")),
        ("imatshow2", (*args, "-input2", "b", "-interval2", "missing.dat")),
        ("mateig", ("sym.dat", "-rhpeig", "-o-log", "sym.dat/log")),
        ("mateig_krawczyk", ("r.dat", "v.dat", "sym.dat", "-o-result", "sym.dat/result")),
    ):
        result = subprocess.run([bin_dir / (tool + sys.argv[2]), *arguments], cwd=work,
                                capture_output=True, timeout=20)
        if result.returncode != 1 or not result.stderr:
            raise ValueError((tool, arguments, result.returncode, result.stderr))
