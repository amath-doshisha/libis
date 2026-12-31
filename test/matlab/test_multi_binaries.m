function test_multi_binaries(checkProviders)
% Run inside the source tree or an extracted evaluation kit.
if nargin<1, checkProviders=false; end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
previous=path;
cleanup=onCleanup(@() path(previous));
addpath(fullfile(root,'matlab','bin'),fullfile(root,'samples','matlab'));
bins=dir(fullfile(root,'matlab','bin',['R' version('-release')],mexext,'*','*',['multi_mex.' mexext]));
% A source build places its gateway under build/, outside the packaged tree.
local=isempty(bins);
apis={};
if local
    for choice={'R2018a','R2017b'}
        folder=fullfile(root,'build',['mex-R' version('-release') '-' mexext '-' choice{1}]);
        leaf=['multi_mex.' mexext];
        if isfile(fullfile(folder,'Release',leaf)), folder=fullfile(folder,'Release'); end
        if isfile(fullfile(folder,leaf))
            bins(end+1,1)=dir(fullfile(folder,leaf));
            apis{end+1}=choice{1};
        end
    end
end
assert(~isempty(bins),'No MEX built for this release and platform.');
for k=1:numel(bins)
    if local
        target='local';
        api=apis{k};
    else
        [parent,api]=fileparts(bins(k).folder);
        [~,target]=fileparts(parent);
    end
    fprintf('Testing %s %s\n',target,api);
    file=libis_setup(target,api);
    assert(strcmp(file,fullfile(bins(k).folder,bins(k).name)));
    if checkProviders, libis_doctor; end
    previousMode=get_default_round_mode();
    resetMode=onCleanup(@() set_default_round_mode(previousMode));
    set_default_round_mode(-1);
    libis_check();
    assert(get_default_round_mode()==-1);
    clear resetMode
    test_multi_gateway();
    basic();
    interval_basics();
    precision = get_default_prec();
    matrix_conversion();
    linear_system();
    cancellation();
    machine_epsilon();
    prescribed_spectrum();
    for tag='dzrcRC'
        empty=multi.zeros(0,1,'Type',tag);
        assert(get_type(sample_bidiag_lower(empty))==tag);
        assert(get_type(sample_bidiag_upper(multi.from([1 2],tag)))==tag);
        assert(contains(evalc('disp(empty)'),'0 x 1'));
    end
    for n=[2 3]
        [A,L,U]=sample_matTN(imulti([1 3]),n,5-n);
        assert(get_type(A)=='R' && size(L,3)==(5-n)*(n-1)+1 && size(U,3)==n*(4-n)+1);
    end
    A=sample_matTN(imulti(2,3),1,1);
    assert(imulti0(A)<=2 && imulti1(A)>=3);
    assert(get_default_prec() == precision);
    % Do not create a visible figure during automated tests.
    fig = plot_eigenvalues('off');
    close(fig);
    clear multi_mex
    rmpath(bins(k).folder);
    fprintf('PASS %s %s\n',target,api);
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
