# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Syntax check the C API using a GCC-compatible compiler driver."""
from pathlib import Path
import argparse
import subprocess

parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('compiler')
parser.add_argument('includes', nargs='+')
parser.add_argument('--cxx', action='store_true')
args = parser.parse_args()
root = Path(__file__).resolve().parents[2]
prereq = set('is_csolve_newton.h is_iceig.h is_print.h is_rsolve_newton.h is_zeig.h '
             'is_zhpeig.h is_zhshldr.h is_zsolve.h is_ztestmat.h'.split())
headers = (root/'cmake/public-headers.txt').read_text().splitlines()
language = 'c++' if args.cxx else 'c'
standard = 'c++17' if args.cxx else 'c11'
command = [args.compiler, '-x', language, '-std='+standard, '-fsyntax-only',
           '-I'+str(root/'include'), *['-I'+p for p in args.includes], '-']
for name in headers:
    source = '#include <isys.h>\n' if name in prereq else ''
    source += f'#include <{name}>\n'*2
    subprocess.run(command, input=source.encode(), check=True)
print(language, len(headers), 'double includes passed')
