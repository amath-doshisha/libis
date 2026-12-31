# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Test an active machine's local R2018a build without changing user settings."""
import os
from pathlib import Path
import subprocess
import sys
import tempfile

ROOT = Path(__file__).resolve().parents[2]


def session(code, folder, dest):
    env = dict(os.environ, MATLABPATH=str(folder), LIBIS_TEST_SOURCE=str(ROOT), LIBIS_TEST_DEST=str(dest))
    (folder / 'exercise_install.m').write_text(code, encoding='utf-8')
    subprocess.run([sys.argv[1], '-batch', 'exercise_install'], cwd=folder, env=env, check=True, timeout=300)


with tempfile.TemporaryDirectory() as tmp:
    folder = Path(tmp).resolve()
    dest = folder / 'ローカル copy'
    session("""
root=getenv('LIBIS_TEST_SOURCE');
dest=getenv('LIBIS_TEST_DEST');
addpath(fullfile(root,'matlab','bin'));
libis_setup('local','R2018a');
original=path;
libis_install(dest);
assert(strcmp(path,original));
for bad={dest,fullfile(root,'unused-install-test')}
    try
        libis_install(bad{1});
        error('Unexpected install success');
    catch err
        assert(strcmp(err.identifier,'libis:destination'));
    end
end
libis_unsetup;
""", folder, dest)
    if (dest / 'matlab/make.m').exists() or (dest / 'src').exists():
        raise ValueError('Unexpected build tools in runtime')
    moved = folder / '移動後 copy'
    dest.rename(moved)
    # The startup folder belongs to this test, never to the user's profile.
    guide = (ROOT / 'README.md').read_text(encoding='utf-8')
    example = "libis_setup('local','R2018a')"
    if example not in guide.splitlines():
        raise ValueError('Review the manual restart instructions')
    startup = folder / 'startup.m'
    personal = "setappdata(0,'libisTestStartup',true);\n"
    startup.write_text(personal + "addpath(fullfile(getenv('LIBIS_TEST_DEST'),'matlab','bin'));\n"
                       + example + "\n", encoding='utf-8')
    session("""
assert(isappdata(0,'libisTestStartup') && isappdata(0,'libisActiveGateway'));
root=getenv('LIBIS_TEST_DEST');
libis_doctor;
for name={'multi','multi_mex','libis_check'}
    assert(startsWith(which(name{1}),[root filesep]));
end
assert(double(trace(multi([1 2;3 4])))==5);
addpath(fullfile(root,'samples','matlab'));
basic; cancellation;
delete(fullfile(getenv('LIBIS_TEST_DEST'),'samples','matlab','basic.m'));
try
    libis_verify;
    error('Missing sample accepted');
catch err
    assert(strcmp(err.identifier,'libis:missingFile'));
end
libis_unsetup;
disp('LOCAL_INSTALL_OK');
""", folder, moved)

    startup.write_text(personal, encoding='utf-8')
    session("""
assert(isappdata(0,'libisTestStartup') && ~isappdata(0,'libisActiveGateway'));
assert(~startsWith(which('multi_mex'),getenv('LIBIS_TEST_DEST')));
disp('STARTUP_REMOVAL_OK');
""", folder, moved)
