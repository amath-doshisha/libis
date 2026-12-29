# Copyright (c) 2015-2026 Koichi Kondo
# SPDX-License-Identifier: MIT
"""Exercise libis_verify in an isolated copy. Pass the MATLAB executable as argv[1]."""
from pathlib import Path
import os
import shutil
import subprocess
import sys
import tempfile

root = Path(__file__).resolve().parents[2]
cases = r"""
addpath(fullfile(pwd,'matlab','bin'));
libis_verify;
assert(strcmp(libis_sha256(uint8([])),'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855'));
folder='samples/matlab/';
addpath(fullfile(pwd,'samples','matlab'));
file=[folder 'my_libis_calculation.m'];
touchFile(file);
lastwarn('');
libis_verify;
[msg,id]=lastwarn;
assert(strcmp(id,'libis:extraSample') && contains(msg,file));
delete(file);
for name=["startup","finish","pathdef","libis_check","multi","sin"]
    file=folder+name+".m";
    touchFile(file);
    if any(name==["startup","finish","pathdef"])
        expect('libis:startupFile',file);
    else
        expect('libis:nameConflict',file);
    end
    delete(file);
end
for extra=["matlab/bin/my_extra.m","matlab/@multi/my_extra.m","test/matlab/test_activation_paths.m"]
    touchFile(extra);
    expect('libis:unregisteredFile',extra);
    delete(extra);
end
list='matlab/runtime.sha256';
original=fileread(list);
lines=splitlines(string(original));
writeText(list,original+"bad entry"+newline);
expect('libis:manifest',"line "+(nnz(lines~="")+1));
writeText(list,original+lines(1)+newline);
expect('libis:duplicateChecksum',extractAfter(lines(1),66));
sample='samples/matlab/basic.m';
writeText(list,join(lines(~endsWith(lines,sample)),newline));
expect('libis:unregisteredFile',sample);
writeText(list,original);
movefile(sample,[sample '.bak']);
expect('libis:missingFile',sample);
writeText(sample,'changed');
expect('libis:changed',sample);
touchFile(sample);
expect('libis:changed',sample);
delete(sample);
movefile([sample '.bak'],sample);
libis_verify;
disp('RUNTIME_TESTS_OK');

function writeText(file,text)
fid=fopen(file,'w'); assert(fid>=0); fprintf(fid,'%s',text); fclose(fid);
end

function touchFile(file)
fid=fopen(file,'w'); assert(fid>=0); fclose(fid); rehash;
end

function expect(id,part)
try
    libis_verify;
catch e
    assert(strcmp(e.identifier,id) && contains(e.message,part), '%s: %s',e.identifier,e.message);
    disp(e.identifier);
    return
end
error('Expected %s',id);
end
"""

if __name__ == '__main__':
    # Inspect the original directories before a manifest-only copy hides omissions.
    sys.path.insert(0, str(root/'matlab/tools'))
    from distribution import runtime
    runtime(root)
    with tempfile.TemporaryDirectory() as temp:
        cwd = Path(temp)
        manifest = Path('matlab/runtime.sha256')
        for name in [manifest, *(line[66:] for line in (root/manifest).read_text().splitlines())]:
            (cwd/name).parent.mkdir(parents=True, exist_ok=True)
            shutil.copyfile(root/name, cwd/name)
        (cwd/'startup.m').write_text('% isolated test session\n')
        (cwd/'runtime_cases.m').write_text(cases)
        subprocess.run([sys.argv[1], '-sd', temp, '-batch', 'runtime_cases'], cwd=temp,
                       env=dict(os.environ, MATLABPATH=temp), check=True, timeout=240)
