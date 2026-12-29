# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Local MATLAB ZIP acceptance. Run only on trusted, independently checked inputs."""
import argparse
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
from zipfile import ZipFile

root = Path(__file__).resolve().parents[2]
sys.path.insert(0, str(root/'matlab/tools'))
from distribution import audit, runtime


def run():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('archive', type=Path)
    parser.add_argument('--matlab', default='matlab')
    mode = parser.add_mutually_exclusive_group(required=True)
    mode.add_argument('--stable', help='latest stable release confirmed by maintainer')
    mode.add_argument('--development', action='store_true',
                      help='test current helpers on a temporary legacy kit, never release evidence')
    args = parser.parse_args()
    if not shutil.which(args.matlab):
        sys.exit('START_FAILED no MATLAB executable: '+args.matlab)
    if args.stable:
        audit(args.archive, root)
    with tempfile.TemporaryDirectory() as tmp, ZipFile(args.archive) as z:
        kit = Path(tmp).resolve()/'kit with spaces'
        meta = json.loads(z.read('BUILD.json'))
        release = meta['release']
        if meta.get('preview') or not re.fullmatch(r'R[0-9]{4}[ab]', release):
            sys.exit('Unsupported release or preview')
        if args.stable and (args.stable != release or meta.get('legacy_cpl_notice') or meta.get('local_only')):
            sys.exit('Not a current stable kit')
        sums = {}
        for line in z.read('SHA256SUMS').decode().splitlines():
            h, name = line.split('  ', 1)
            if (not re.fullmatch(r'[a-zA-Z0-9_.@/-]+', name) or name.startswith('/')
                    or '..' in name.split('/') or name in sums or sha256(z.read(name)).hexdigest() != h):
                sys.exit('Invalid entry '+name)
            sums[name] = h
        if sorted(z.namelist()) != sorted([*sums, 'SHA256SUMS']):
            sys.exit('Unexpected kit contents')
        z.extractall(kit)
        if args.development:
            print('DEVELOPMENT ONLY: extracted legacy kit with current setup helpers', flush=True)
            runtime(root)
            for name in ('libis_setup.m', 'libis_check.m', 'libis_unsetup.m', 'libis_identity.m', 'libis_stable.m'):
                shutil.copyfile(root/'matlab/bin'/name, kit/'matlab/bin'/name)
        env = dict(os.environ, LIBIS_TEST_ROOT=str(kit), MATLABPATH='')
        def session(code):
            result = subprocess.run([args.matlab, '-batch',
                "disp('LIBIS_MATLAB_STARTED');r=getenv('LIBIS_TEST_ROOT');disp(version);"
                "b=fileread(fullfile(r,'BUILD.json'));m=jsondecode(b);"
                "assert(strcmp(m.release,['R' version('-release')]) && strcmp(m.extension,mexext));"
                "addpath(fullfile(r,'matlab','bin'));" +
                ("libis_stable(m.release);" if args.stable else "") + code],
                cwd=tmp, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT)
            log = result.stdout.decode(errors='replace')
            print(log, flush=True)
            if result.returncode:
                status = 'TEST_FAILED' if 'LIBIS_MATLAB_STARTED' in log.splitlines() else 'START_FAILED'
                sys.exit(status+' MATLAB exit '+str(result.returncode))
        if args.stable:
            snippet=(kit/'README.md').read_text(encoding='utf-8').split('```matlab\n',1)[1].split('\n```',1)[0]
            if not snippet.startswith("root = '/absolute/path/to/kit';"):
                raise ValueError('review MATLAB README')
            (Path(tmp)/'kit_example.m').write_text(snippet.replace("'/absolute/path/to/kit'","getenv('LIBIS_TEST_ROOT')"),encoding='utf-8')
            session("kit_example;assert(isequal([double(imulti_mid(v)) double(imulti_rad(v))],[5 3]));libis_doctor;clear v;libis_unsetup")
        session("libis_setup;libis_check;set_default_prec(128);"
                "x=multi('0.25');assert(abs(double(sin(x).^2+cos(x).^2)-1)<1e-14);"
                "assert(double(trace(multi([1 2;3 4])))==5);"
                "addpath(fullfile(r,'test','matlab'));test_multi_binaries"+("(true)" if args.stable else ""))
        session("libis_setup;libis_check;try,libis_setup('absent');error('unexpected');"
                "catch e,assert(strcmp(e.identifier,'libis:missing'));end")
        if args.development:
            # Simulate one supplied API, none, and a prior local build in separate sessions.
            platform = kit/'matlab/bin'/release/meta['extension']
            sample = next(platform.glob('*/R2017b/multi_mex.*'))
            backup = Path(tmp)/'saved gateways'
            rel = sample.relative_to(platform)
            platform.rename(backup)
            sample.parent.mkdir(parents=True)
            shutil.copyfile(backup/rel, sample)
            broken = sample.parent.parent/'R2018a'/sample.name
            broken.parent.mkdir(exist_ok=True)
            broken.write_bytes(b'invalid test file')
            session("f=libis_setup;assert(contains(f,'R2017b'));libis_check;"
                    "libis_unsetup;assert(~isappdata(0,'libisActiveGateway'))")
            broken.unlink()
            sample.unlink()
            local = kit/'build'/('mex-'+release+'-'+meta['extension']+'-R2017b')/'Release'
            local.mkdir(parents=True)
            shutil.copyfile(backup/rel, local/sample.name)
            session("libis_identity(fullfile(r,'build',['mex-' m.release '-' mexext '-R2017b'],"
                    "'Release',['multi_mex.' mexext]),'record');"
                    "try,libis_setup;error('unexpected');"
                    "catch e,assert(strcmp(e.identifier,'libis:missing'));end;"
                    "libis_setup('local','R2017b');libis_check")
        print('PASS', 'development only' if args.development else 'candidate', release,
              meta['extension'], sha256(args.archive.read_bytes()).hexdigest())


if __name__ == '__main__':
    run()
