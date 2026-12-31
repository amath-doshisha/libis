function check_start()
% CHECK_START Verify silent and verbose startup and shutdown in a fresh MATLAB session.
% Run from the source root or a test installation with a working local MEX.
% 新規セッションで起動・解除時の無表示、詳細表示、戻り値と演算を検査します。
if isfile(fullfile(pwd,'setup','commands.json'))
    for language={'en','ja'}
        text=evalc('libis(''help'',language{1},''full'');');
        assert(~contains(text,'--') && contains(text,"'overwrite','dry-run'"));
    end
    current=evalc('libis(''copy'',''parent'',tempdir,''overwrite'',''dry-run'');');
    mixed=evalc('libis(''copy'',''--parent'',tempdir,''overwrite'',''dry-run'');');
    assert(strcmp(current,mixed));
    legacy=evalc('libis(''copy'',''--parent'',tempdir,''--overwrite'',''--dry-run'');');
    assert(strcmp(current,legacy) && contains(current,'overwrite') && ~contains(current,'--overwrite'));
    for args={{'status','dest',tempdir},{'build','parent',tempdir}, ...
            {'update','overwrite'},{'copy','fresh'},{'status','fresh','--fresh'}}
        rejected=false;
        try
            libis(args{1}{:},'dry-run');
        catch err
            rejected=contains(err.message,'requires') || contains(err.message,'Duplicate option.');
        end
        assert(rejected,'Expected local rejection before calling Python.');
    end
end
initial=libis('status');
assert(strcmp(initial.state,'inactive'),'Use a fresh MATLAB session.');
cleanup=onCleanup(@stop_test);
for verboseFirst=[false true]
    if verboseFirst
        check_report();
    else
        assert(isempty(evalc('libis(''start'');')));
    end
    for k=1:20
        assert(isempty(evalc('libis(''start'');')));
    end
    check_report();
    assert(isempty(evalc('state=libis("start");')));
    assert(strcmp(state.state,'active'));
    text=evalc('libis(''status'');');
    assert(~isempty(state.activePath) && contains(text,state.activePath));
    assert(isempty(state.selectedPath) || contains(text,state.selectedPath));
    assert(~contains(text,'local  local') && ~contains(text,'(default )'));
    reported=[];
    output=evalc('reported=libis(''status'');');
    assert(isempty(output),output);
    assert(isequal(reported,state));
    assert(all(isfield(state,{'candidateVerified','nextVersion'})));
    if strcmp(state.source,'local') && ~isempty(state.version) && ...
            strcmp(state.version,state.nextVersion)
        assert(state.candidateVerified==strcmp(state.activePath, ...
            fullfile(state.selectedPath,state.nextVersion)));
    end
    assert(double(trace(multi([1 2;3 4])))==5);
    if strcmp(which('libis'),fullfile(pwd,'libis.m'))
        check_move(state);
    end
    if verboseFirst
        text=evalc('libis(''stop'',''verbose'');');
        assert(startsWith(text,'libis inactive') && strcmp(text,evalc('libis(''status'');')));
    else
        assert(isempty(evalc('libis(''stop'');')));
    end
    assert(isempty(evalc('libis(''stop'');')));
    stopped=[];
    text=evalc('stopped=libis("stop","verbose");');
    assert(strcmp(stopped.state,'inactive') && isempty(stopped.activePath));
    assert(strcmp(stopped.selectedPath,initial.selectedPath));
    assert(strcmp(text,evalc('libis(''status'');')));
end
end

function check_report()
text=evalc('libis(''start'',''verbose'');');
assert(startsWith(text,'libis active'));
assert(strcmp(text,evalc('libis(''status'');')));
assert(~contains(extractBefore(text,newline),'  ') && ~contains(text,'(default )'));
report=evalc('state=libis("start","verbose");');
assert(strcmp(report,text) && strcmp(state.state,'active'));
end

function stop_test()
state=libis('stop');
assert(strcmp(state.state,'inactive'));
end

function check_move(state)
source=pwd;
gateway=which('multi_mex');
classFile=which('multi');
restore=onCleanup(@() cd(source));
cd(tempdir);
assert(strcmp(which('libis'),fullfile(source,'libis.m')));
assert(strcmp(which('multi_mex'),gateway) && strcmp(which('multi'),classFile));
assert(isequal(libis('status'),state));
assert(isempty(evalc('libis(''start'');')));
assert(double(trace(multi(eye(2))))==2);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
