function libis_unsetup()
% LIBIS_UNSETUP Detach this session's libis paths without editing startup.m.
key='libisActiveGateway';
base=fileparts(mfilename('fullpath'));
dirs={base,fileparts(base)};
if isappdata(0,key)
    active=getappdata(0,key);
    assert(strcmp(active.base,base),'libis:shadow','Run libis_unsetup from the active installation.');
    dirs=[dirs active.folders];
    rmappdata(0,key);
end
clear multi_mex
for folder=unique(dirs)
    if any(strcmp(strsplit(path,pathsep),folder{1})), rmpath(folder{1}); end
end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
