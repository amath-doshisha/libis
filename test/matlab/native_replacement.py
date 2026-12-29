# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise one trusted Windows/Linux MEX with matching and modified libraries."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import mkdtemp
from contextlib import contextmanager
import time

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cmake/distribution"))
from dependency_metadata import mex_report, trial_record

source = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(source/"matlab/tools"))
from native_links import inspect

BATCH = """
root=getenv('LIBIS_SOURCE');
addpath(fullfile(root,'matlab'),fullfile(root,'test','matlab'),fullfile(root,'samples','matlab'));
addpath(getenv('LIBIS_GATEWAY'),'-begin');
assert(strcmp(which('multi_mex'),fullfile(getenv('LIBIS_GATEWAY'),['multi_mex.' mexext])));
d=multi_mex('libis_dependencies');
fprintf('PROVIDER\\t%s\\t%s\\t%s\\t%s\\n',d.gmp,d.mpfr,d.gmp_version,d.mpfr_version);
test_multi_gateway;basic;interval_basics;
fprintf('RESULT %.17g\\n',double(sqrt(multi(2))));
clear multi_mex
"""


def digest(path):
    return sha256(path.read_bytes()).digest()


@contextmanager
def workdir():
    folder = Path(mkdtemp()).resolve()
    try:
        yield folder
    finally:
        # Windows may retain a DLL mapping briefly after MATLAB exits.
        for attempt in range(61):
            try:
                shutil.rmtree(folder)
                break
            except PermissionError:
                if os.name != "nt" or attempt == 60:
                    raise
                time.sleep(0.5)


def trial(args):
    identity = digest(args.gateway).hex()
    mex_report(args.reports, identity, [])
    names, _ = inspect(args.gateway)
    for normal, modified in zip(args.normal, args.modified):
        if digest(normal) == digest(modified):
            raise ValueError(f"Identical fixture {modified}")
    runs = []
    baseline = None
    for choices in ((0,0), (1,0), (0,1), (1,1)):
        with workdir() as folder:
            gateway = folder/args.gateway.name
            shutil.copyfile(args.gateway, gateway)
            deps = folder if os.name == "nt" else folder/"libis-deps"
            deps.mkdir(exist_ok=True)
            expected = [deps/n for n in names]
            for i, dst in enumerate(expected):
                shutil.copyfile((args.normal,args.modified)[choices[i]][i], dst)
            key = "PATH" if os.name == "nt" else "LD_LIBRARY_PATH"
            env = dict(os.environ, LIBIS_GATEWAY=str(folder), LIBIS_SOURCE=str(source))
            env[key] = os.pathsep.join(filter(None, [str(deps),env.get(key)]))
            wait = ["-wait"] if os.name == "nt" else []
            run = subprocess.run([str(args.matlab.resolve()), *wait, "-batch", BATCH], cwd=folder,
                                 env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT,
                                 text=True, errors="replace", timeout=600)
            print(choices, run.stdout, flush=True)
            run.check_returncode()
            lines = run.stdout.splitlines()
            row, = [s.split("\t") for s in lines if s.startswith("PROVIDER\t")]
            value, = [s for s in lines if s.startswith("RESULT ")]
            if len(row)!=5 or [Path(p).resolve() for p in row[1:3]] != expected:
                raise ValueError(f"Unexpected providers {row}, expected {expected}")
            if digest(gateway).hex()!=identity or (baseline and value!=baseline):
                raise ValueError("Gateway changed or numerical mismatch")
            runs.append(trial_record(expected, row[3:], value, [i for i,c in enumerate(choices) if c]))
            baseline = value
            print("PASS", choices, flush=True)
    mex_report(args.reports, identity, runs)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path, help="local evidence directory")
    parser.add_argument("matlab", type=Path)
    parser.add_argument("gateway", type=Path)
    parser.add_argument("normal", type=Path, nargs=2, help="original GMP then MPFR")
    parser.add_argument("modified", type=Path, nargs=2, help="modified GMP then MPFR")
    trial(parser.parse_args())
