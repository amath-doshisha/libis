function test_multi_binaries(checkProviders)
% Run inside the source tree or an extracted evaluation kit.
if nargin<1, checkProviders=false; end
root=fileparts(fileparts(fileparts(mfilename('fullpath'))));
previous=path;
cleanup=onCleanup(@() path(previous));
addpath(fullfile(root,'matlab','bin'),fullfile(root,'samples','matlab'));
bins=dir(fullfile(root,'matlab','bin',['R' version('-release')],mexext,'*','*',['multi_mex.' mexext]));
assert(~isempty(bins),'No MEX built for this release and platform.');
for k=1:numel(bins)
    [parent,api]=fileparts(bins(k).folder);
    [~,target]=fileparts(parent);
    fprintf('Testing %s %s\n',target,api);
    file=libis_setup(target,api);
    assert(strcmp(file,fullfile(bins(k).folder,bins(k).name)));
    if checkProviders, libis_doctor; end
    test_multi_gateway();
    basic();
    interval_basics();
    precision = get_default_prec();
    matrix_conversion();
    linear_system();
    cancellation();
    machine_epsilon();
    prescribed_spectrum();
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
