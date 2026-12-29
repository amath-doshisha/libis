# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise trusted macOS gateways in fresh MATLAB processes, without rebuilding."""
import argparse
from hashlib import sha256
import os
from pathlib import Path
import shutil
import subprocess
import sys
from tempfile import TemporaryDirectory

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "cmake/distribution"))
from dependency_metadata import mex_report, trial_record

sys.path.insert(0, str(Path(__file__).resolve().parents[2] / "matlab/tools"))
from macos_links import NAMES, inspect

BATCH = """
root=getenv('LIBIS_TRIAL');
addpath(fullfile(root,'matlab'),fullfile(root,'test','matlab'),fullfile(root,'samples','matlab'));
entries=dir(fullfile(root,'matlab','bin',['R' version('-release')],mexext,'*','*',['multi_mex.' mexext]));
assert(~isempty(entries));
for k=1:numel(entries)
    clear multi_mex
    folder=entries(k).folder;
    addpath(folder,'-begin');
    assert(strcmp(which('multi_mex'),fullfile(folder,entries(k).name)));
    d=multi_mex('libis_dependencies');
    fprintf('PROVIDER\\t%s\\t%s\\t%s\\t%s\\t%s\\n',folder,d.gmp,d.mpfr,d.gmp_version,d.mpfr_version);
    test_multi_gateway;basic;interval_basics;
    fprintf('RESULT %.17g\\n',double(sqrt(multi(2))));
    clear multi_mex
    rmpath(folder);
end
"""


def digest(path):
    return sha256(path.read_bytes()).hexdigest()


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--reports", type=Path, help="local evidence directory")
    parser.add_argument("matlab", type=Path)
    parser.add_argument("root", type=Path, help="extracted kit or isolated test tree")
    parser.add_argument("normal", type=Path, nargs=2, help="normal GMP then MPFR")
    parser.add_argument("modified", type=Path, nargs=2, help="modified GMP then MPFR")
    args = parser.parse_args()
    gateways = sorted((args.root / "matlab/bin").glob("*/mexmaca64/*/*/multi_mex.mexmaca64"))
    if not gateways:
        raise ValueError("No macOS arm64 gateways")
    identities = {}
    for file in gateways:
        identities[file] = digest(file)
        mex_report(args.reports, identities[file], [])
    for base, alt in zip(args.normal, args.modified):
        if digest(base) == digest(alt):
            raise ValueError(f"Unchanged fixture {alt}")
    baseline = None
    with TemporaryDirectory() as tmp:
        root = Path(tmp).resolve()
        for folder in ("matlab", "samples/matlab", "test/matlab"):
            for file in (args.root / folder).rglob("*.m"):
                dst = root / file.relative_to(args.root)
                dst.parent.mkdir(exist_ok=True, parents=True)
                shutil.copy2(file, dst)
        binaries = {}
        for file in gateways:
            inspect(file)
            dst = root / file.relative_to(args.root)
            (dst.parent / "libis-deps").mkdir(exist_ok=True, parents=True)
            shutil.copy2(file, dst)
            binaries[dst] = identities[file]
            if digest(dst) != identities[file]:
                raise ValueError(f"Gateway changed during staging: {file}")
        trials = {path: [] for path in binaries}
        for selected in ((), (0,), (1,), (0, 1)):
            expected = [(args.modified if i in selected else args.normal)[i].resolve() for i in range(2)]
            for dst in binaries:
                for i, name in enumerate(NAMES):
                    link = dst.parent / "libis-deps" / name
                    link.unlink(missing_ok=True)
                    if i in selected:
                        link.symlink_to(expected[i])
            print("Replaced", selected, flush=True)
            (root / "libis_trial.m").write_text(BATCH, encoding="utf-8")
            result = subprocess.run([args.matlab, "-batch", "libis_trial"], cwd=root, encoding="utf-8",
                                    env=dict(os.environ, LIBIS_TRIAL=str(root)),
                                    stdout=subprocess.PIPE, stderr=subprocess.STDOUT, timeout=480)
            print(result.stdout, flush=True)
            result.check_returncode()
            rows = result.stdout.splitlines()
            actual = []
            loaded = []
            for line in rows:
                if line.startswith("PROVIDER\t"):
                    _, folder, gmp, mpfr, gv, mv = line.split("\t")
                    paths = [Path(gmp).resolve(), Path(mpfr).resolve()]
                    if paths != expected:
                        raise ValueError(f"Unexpected providers {paths}, expected {expected}")
                    loaded.append((paths, [gv, mv]))
                    actual.append(Path(folder) / "multi_mex.mexmaca64")
            if sorted(actual) != sorted(binaries) or any(digest(p) != h for p,h in binaries.items()):
                raise ValueError("Incomplete coverage or modified gateway")
            values = [line for line in rows if line.startswith("RESULT ")]
            if len(values) != len(binaries) or (baseline is not None and values != baseline):
                raise ValueError("Numerical mismatch")
            for file, (paths, versions), value in zip(actual, loaded, values):
                trials[file].append(trial_record(paths, versions, value, selected))
            baseline = values
            print("PASS", selected, len(values), "gateways", flush=True)
        for file, identity in binaries.items():
            mex_report(args.reports, identity, trials[file])


if __name__ == "__main__":
    main()
