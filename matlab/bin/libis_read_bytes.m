function bytes=libis_read_bytes(file,id,message)
% LIBIS_READ_BYTES  Read all binary bytes with a caller-specific open error.
%   Verify the byte count before returning. Never normalize line endings.
fid=fopen(file,'rb');
if isempty(id)
    assert(fid>=0,message,file);
else
    assert(fid>=0,id,message,file);
end
cleanup=onCleanup(@() fclose(fid));
if isempty(id), id='libis:identity'; end
entry=dir(file);
assert(isscalar(entry) && ~entry.isdir,id,'Cannot read %s.',file);
% Read the declared size so EOF does not count as a read error.
[bytes,count]=fread(fid,entry.bytes,'*uint8');
[~,err]=ferror(fid);
assert(err==0 && count==entry.bytes,id,'Cannot read %s.',file);
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
