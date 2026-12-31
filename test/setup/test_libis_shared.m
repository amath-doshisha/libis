function test_libis_shared(target,api)
% TEST_LIBIS_SHARED  Exercise isolated snapshots, tampering and recovery.
% Run with the chosen source gateway active. Detaches it on success.
scratch=tempname;
root=fullfile(scratch,'共有 folder');
mkdir(root);
cleanup=onCleanup(@()rmdir(scratch,'s'));
a=libis_shared('publish',root,'a',target,api);
b=libis_shared('publish',root,'b',target,api);
assert(isequal(a,libis_shared('publish',root,'a',target,api)));
reject(@()libis_shared('start',root,a),'libis:shadow');
libis_unsetup
prior=path;
environment=getenv('PATH');
profile=fullfile(scratch,'local.mat');
libis_shared('profile',root,a,profile);
reject(@()libis_shared('profile',root,a,profile),'libis:profile');
reject(@()libis_shared('profile',root,a,fullfile(root,'local.mat')),'libis:profile');
assert(strcmp(libis_shared('status',profile).decision,'ready'));
info=libis_shared('status',root,a);
assert(strcmp(info.decision,'ready'));
reject(@()libis_shared('start',root,[a,b]),'libis:target');
reject(@()libis_shared('start',root,a,'other',api),'libis:target');
wrong=a;wrong.extension='wrong';
reject(@()libis_shared('start',root,wrong),'libis:target');
wrong=a;wrong.providers{1}=fullfile(root,'versions','a','common.json');
reject(@()libis_shared('start',root,wrong),'libis:rebuild');
base=fullfile(root,'versions','a');
bin=fullfile(base,a.relative);
for name={fullfile(base,'COMMON_READY'),fullfile(bin,'READY'), ...
        fullfile(base,'samples','matlab','basic.m'),fullfile(base,'test','matlab','test_multi_six.m')}
    file=name{1};
    movefile(file,fullfile(scratch,'held'));
    reject(@()libis_shared('start',root,a),'libis:pending');
    movefile(fullfile(scratch,'held'),file);
end
for name={fullfile(bin,'environment.json'),fullfile(bin,['multi_mex.' mexext]), ...
        fullfile(base,'matlab','@multi','multi.m'),fullfile(bin,'libis-build.json')}
    file=name{1};
    copyfile(file,fullfile(scratch,'original'));
    fid=fopen(file,'ab');fwrite(fid,1);fclose(fid);
    reject(@()libis_shared('start',root,a),'libis:conflict');
    movefile(fullfile(scratch,'original'),file,'f');
end
extra=fullfile(bin,['copy.' mexext]);
copyfile(fullfile(bin,['multi_mex.' mexext]),extra);
reject(@()libis_shared('start',root,a),'libis:conflict');
delete(extra)
assert(strcmp(environment,getenv('PATH')) && strcmp(prior,path) && ~isappdata(0,'libisActiveGateway'));
for pin=[a,b,a]
    tic
    if strcmp(pin.generation,'a')
        state=libis_shared('start',profile);
    else
        state=libis_shared('start',root,pin);
    end
    fprintf('Shared start %.3f s\n',toc)
    assert(strcmp(environment,getenv('PATH')) && strcmp(which('multi_mex'),state.file))
    reject(@()libis_shared('start',root,pin),'libis:shadow');
    for tag='dzrcRC'
        x=multi.from(reshape(1:16,[2 2 2 2]),tag);
        assert(isequal(double(x+x),reshape(2:2:32,[2 2 2 2])));
        for other='dzrcRC'
            y=multi.from(1,other);
            assert(isequal(double(x+y),reshape(2:17,[2 2 2 2])))
        end
    end
    clear x y
    libis_shared('stop');
    assert(strcmp(environment,getenv('PATH')) && strcmp(prior,path) && ~isfolder(state.folder) && isempty(which('multi_mex')));
end
disp('SHARED RECOVERY PASS')
end

function reject(op,id)
try
    op();
catch err
    assert(strcmp(err.identifier,id),'Expected %s, got %s: %s',id,err.identifier,err.message);
    return
end
error('Expected rejection %s',id)
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
