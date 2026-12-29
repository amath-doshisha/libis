function value=libis_sha256(bytes)
% LIBIS_SHA256 Hash raw bytes without requiring Java on Windows.
assert(isa(bytes,'uint8'),'Expected raw bytes.');
if ispc
    md=System.Security.Cryptography.SHA256.Create();
    cleanup=onCleanup(@() md.Dispose());
    digest=uint8(md.ComputeHash(bytes(:)));
else
    md=java.security.MessageDigest.getInstance('SHA-256');
    if ~isempty(bytes)
        md.update(typecast(bytes(:),'int8'));
    end
    digest=typecast(md.digest(),'uint8');
end
value=lower(reshape(dec2hex(digest,2).',1,[]));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
