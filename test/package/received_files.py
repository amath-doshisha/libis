# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Run only on a generated tree. Each fault is confined to an isolated copy."""
from pathlib import Path
import argparse
import shutil
import subprocess
import sys
import tempfile

def run(tree):
    with tempfile.TemporaryDirectory() as tmp:
        kit=Path(tmp).resolve()/'kit'
        shutil.copytree(tree,kit,ignore=shutil.ignore_patterns('.git'))
        def check(expected):
            result=subprocess.run([sys.executable,'-B','cmake/distribution/master.py','check','--files'],
                                  cwd=kit,capture_output=True)
            if result.returncode!=expected:
                raise ValueError(result.stderr.decode(errors='replace'))
        check(0)
        def inputs(*options,expected=1):
            result=subprocess.run([sys.executable,'-B','cmake/distribution/master.py','verify',*options],
                                  cwd=kit,capture_output=True)
            if result.returncode!=expected:
                raise ValueError((options,result.stderr))
        inputs('--build-inputs',expected=0)
        for name in ('INPUTS.json','DELIVERY.json'):
            (kit/name).rename(kit.parent/name)
        inputs('--source')
        inputs('--build-inputs')
        for name in ('INPUTS.json','DELIVERY.json'):
            (kit.parent/name).rename(kit/name)
        for name in ('INPUTS.json','matlab/tools/native_links.py','matlab/tools/macos_links.py',
                     'matlab/tools/local_dependencies.py'):
            path=kit/name
            saved=path.read_bytes()
            path.write_bytes(saved+b' ')
            inputs('--build-inputs')
            path.write_bytes(saved)
        for name in ('matlab/make.m','matlab/README.md','matlab/multi_mex.c','matlab/BUILD.md',
                     'matlab/tools/native_links.py','matlab/tools/package.py','matlab/bin/libis_doctor.m',
                     'lib/README.md','include/isys.h','DELIVERY.json'):
            f=kit/name
            hold=kit.parent/'hold'
            f.rename(hold)
            check(1)
            hold.rename(f)
            print('Rejected missing',name)
        for name in ('matlab/dist/extra.zip','matlab/dist/extra.sha256',
                     'matlab/bin/R2000b/multi_mex.mexmaca64','lib/unlisted.lib'):
            f=kit/name
            f.parent.mkdir(parents=True,exist_ok=True)
            f.touch(exist_ok=False)
            check(1)
            f.unlink()
            print('Rejected extra',name)
        check(0)

if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('tree',type=Path)
    run(p.parse_args().tree)
