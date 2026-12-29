# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Check direct providers of trusted Linux gateways without calling MATLAB."""
import argparse
import ctypes
import os
from pathlib import Path
import subprocess
import sys


class Info(ctypes.Structure):
    _fields_ = [("file", ctypes.c_char_p), ("base", ctypes.c_void_p),
                ("symbol", ctypes.c_char_p), ("address", ctypes.c_void_p)]


def probe(gateway, expected):
    module = ctypes.CDLL(str(gateway.resolve()), mode=os.RTLD_LOCAL | os.RTLD_LAZY)
    dladdr = ctypes.CDLL("libdl.so.2").dladdr
    dladdr.argtypes = (ctypes.c_void_p, ctypes.POINTER(Info))
    for name, path in zip(("__gmpz_init", "mpfr_get_version"), expected):
        info = Info()
        if not dladdr(getattr(module, name), ctypes.byref(info)):
            raise RuntimeError(name)
        provider = Path(os.fsdecode(info.file)).resolve(strict=True)
        if provider != path.resolve(strict=True):
            raise ValueError(f"{name} provided by {provider}, expected {path}")
        print(gateway, name, provider, flush=True)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("gateway", type=Path)
    parser.add_argument("expected", nargs=2, type=Path, help="expected GMP then MPFR files")
    parser.add_argument("--directory", type=Path, help="optional directory of replacement libraries")
    args = parser.parse_args()
    if args.directory:
        env = dict(os.environ, LD_LIBRARY_PATH=str(args.directory.resolve(strict=True)))
        subprocess.run([sys.executable, __file__, args.gateway, *args.expected], env=env, check=True)
    else:
        probe(args.gateway, args.expected)
