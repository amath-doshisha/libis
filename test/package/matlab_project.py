# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Run MATLAB twice from a separate project. Source build requires explicit opt-in."""
import argparse
import json
import sys
import os
from pathlib import Path
import shutil
import subprocess
import tempfile
import time
from contextlib import contextmanager


@contextmanager
def project_directory():
    # MATLAB helpers on Windows may briefly retain a handle to the project.
    tmp = tempfile.TemporaryDirectory()
    try:
        yield tmp.name
    finally:
        for attempt in range(21):
            try:
                tmp.cleanup()
                break
            except PermissionError as exc:
                if os.name != 'nt' or getattr(exc, 'winerror', None) != 32 or attempt == 20:
                    raise
                time.sleep(0.25)


root=Path(__file__).resolve().parents[2]
p=argparse.ArgumentParser(description=__doc__)
p.add_argument('--matlab',default='matlab')
p.add_argument('--build-confirmed',metavar='LATEST_STABLE')
p.add_argument('--cmake-arg',action='append',default=[])
p.add_argument('--confirmation',type=Path)
p.add_argument('--extension',required=True)
p.add_argument('--development',action='store_true')
a=p.parse_args()
if a.build_confirmed:
    if not a.confirmation:
        p.error('supply --confirmation JSON')
    sys.path.insert(0,str(root/'cmake/distribution'))
    from candidate import confirmation
    proof=json.loads(a.confirmation.read_bytes())
    confirmation(a.build_confirmed,proof)
    from master import matlab_options
    options=matlab_options(a.cmake_arg)
    print('OPTIONS',json.dumps(options),flush=True)
    print('STABLE',json.dumps(proof,sort_keys=True),flush=True)
if not shutil.which(a.matlab):
    raise SystemExit('START_FAILED no MATLAB executable')
if a.development and a.build_confirmed:
    p.error('development uses existing gateways only')
with project_directory() as tmp:
    project=Path(tmp)/'自作 project'
    shutil.copytree(root/'samples/matlab/project',project)
    env=dict(os.environ,LIBIS_SKIP_STARTUP='1' if a.build_confirmed else os.environ.get('LIBIS_SKIP_STARTUP', ''),MATLABPATH='',LIBIS_ROOT=str(root),LIBIS_EXT=a.extension,
             LIBIS_OPTIONS=json.dumps(options) if a.build_confirmed else "",LIBIS_UPDATE=proof['update'] if a.build_confirmed else '',LIBIS_MATLAB_STABLE=a.build_confirmed or '')
    code="""disp('LIBIS_MATLAB_STARTED'); assert(strcmp(mexext,getenv('LIBIS_EXT')));
r=getenv('LIBIS_ROOT');addpath(fullfile(r,'matlab','bin'));
assert(strcmp(which('setup_shared_libis'),fullfile(pwd,'setup_shared_libis.m')));
assert(~isfile(fullfile(pwd,'setup_libis.m')));"""
    def session(script):
        run=subprocess.run([a.matlab,'-batch',code.replace('\n',' ')+script],cwd=project,env=env,
                stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True,encoding="utf-8",errors="backslashreplace",timeout=850)
        print(run.stdout,'exit',run.returncode,flush=True)
        if run.returncode or 'PROJECT_OK' not in run.stdout.splitlines():
            raise SystemExit('TEST_FAILED' if 'LIBIS_MATLAB_STARTED' in run.stdout.splitlines() else 'START_FAILED')
    def prepare_startup(command):
        guide=(root/'matlab/README.md').read_text(encoding='utf-8')
        if '    '+command not in guide.splitlines():
            raise ValueError('Missing manual setup example in MATLAB guide')
        # Exercise the documented manual setup in the isolated project only.
        (project/'startup.m').write_text(
            "addpath(fullfile(getenv('LIBIS_ROOT'),'matlab','bin'));\n"+command+"\n",encoding='utf-8')
    if a.development:
        prepare_startup("libis_setup")
        session("libis_verify;run('startup.m');run('startup.m');my_calculation;libis_unsetup;"
                "addpath(fullfile(r,'matlab','bin'));libis_setup('appleclang','R2017b');my_calculation;libis_unsetup;"
                "addpath(fullfile(r,'matlab','bin'));libis_setup('appleclang','R2018a');before=which('multi_mex');"
                "try,libis_setup('absent');error('expected rejection');catch e,assert(strcmp(e.identifier,'libis:missing'));end;"
                "assert(strcmp(before,which('multi_mex')));libis_check;libis_unsetup")
    if a.build_confirmed:
        if any((root/'matlab/bin').rglob('multi_mex.*')) or (root/'build').exists():
            raise SystemExit('Use a fresh source-only tree')
        verify = (";addpath(fullfile(r,'test','matlab'),fullfile(r,'samples','matlab'));"
                  "assert(strcmp(libis_sha256(uint8('abc')),'ba7816bf8f01cfea414140de5dae2223b00361a396177a9cb410ff61f20015ad'));"
                  "test_multi_gateway;basic;interval_basics;cancellation;linear_system;"
                  "machine_epsilon;matrix_conversion;prescribed_spectrum;"
                  "fig=plot_eigenvalues('off');assert(isgraphics(fig));close(fig);"
                  "f=which('multi_mex');i=libis_identity(f);d=multi_mex('libis_dependencies');"
                  "b=jsondecode(fileread(fullfile(fileparts(f),'libis-local-build.json')));"
                  "assert(strcmp(b.gateway,i.gateway)&&strcmp(b.classHash,i.classHash)&&"
                  "strcmp(b.GMP,d.gmp_version)&&strcmp(b.MPFR,d.mpfr_version));"
                  "disp(['LOCAL_BUILD ' jsonencode(b)]);")
        session("addpath(fullfile(r,'matlab'));assert(strcmp(which('make'),fullfile(r,'matlab','make.m')));u=regexp(version,'Update [0-9]+','match','once');assert(strcmp(u,getenv('LIBIS_UPDATE')) || (isempty(u) && strcmp(getenv('LIBIS_UPDATE'),'Initial')));make('R2018a',getenv('LIBIS_MATLAB_STABLE'),jsondecode(getenv('LIBIS_OPTIONS')));my_calculation"+verify)
        prepare_startup("libis_setup('local','R2018a')")
        session("run('startup.m');setup_shared_libis(r,true);libis_doctor;my_calculation"+verify+"libis_unsetup")
    else:
        start="setup_shared_libis(r,false);"+("" if a.development else "libis_doctor;")+"my_calculation;"
        session(start+"addpath(fullfile(r,'test','matlab'));test_multi_binaries"+("" if a.development else "(true)"))
        session(start+"libis_unsetup;assert(~isappdata(0,'libisActiveGateway'))")

if not a.development:
    print('MATLAB PASS '+('MATLAB:source:' if a.build_confirmed else 'MASTER:')+a.extension)
