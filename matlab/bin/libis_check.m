function file=libis_check()
% LIBIS_CHECK Verify the active class, selected binary and three calculations.
file=which('multi_mex');
base=fileparts(mfilename('fullpath'));
assert(isappdata(0,'libisActiveGateway'),'libis:setup','Run libis_setup first.');
active=getappdata(0,'libisActiveGateway');
assert(strcmp(active.base,base) && strcmp(file,active.file) && ...
    strcmp(which('multi'),fullfile(fileparts(base),'@multi','multi.m')), ...
    'libis:shadow','Different installation on path. Run libis_unsetup or restart MATLAB.');
libis_identity(file);
fprintf('MATLAB %s / %s / %s\n%s\n',version,computer('arch'),mexext,file);
assert(double(multi(2)+multi(3))==5,'libis:calculation','Scalar sum failed.');
assert(isequal(double(multi([1 2;3 4])*multi([1;1])),[3;7]),'libis:calculation','Matrix product failed.');
x=imulti(2,8);
assert(double(imulti_mid(x))==5 && double(imulti_rad(x))==3,'libis:calculation','Interval failed.');
disp('libis OK')
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
