# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Evaluate residuals independently of the Krawczyk outcome."""
import cmath
import re
import subprocess
import sys

for case, proof_status in [(0, 3), (2, 0)]:
    result = subprocess.run([sys.argv[1], "-eq", str(case), "--require-proof"],
                            stdout=subprocess.PIPE, timeout=30)
    block = result.stdout.split(b"x*==", 1)[1].split(b"#", 1)[0]
    x, y = [complex(float(a), float(b)) for a, b in
            re.findall(rb"\(([^,]+),\s*([^)]+)\)", block)]
    if case == 0:
        t = 1.5*(x+y)
        residual = (x-cmath.sin(t), y-cmath.cos(t))
    else:
        residual = (2*x*x+y, x+2*y+5)
    if not all(abs(r) <= 1e-12 for r in residual):
        raise ValueError((case, "approximation", residual))
    if result.returncode != proof_status:
        raise ValueError((case, "verification", result.returncode))
