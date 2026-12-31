function A=matgen_dhToda(N,M,lambda,c)
% MATGEN_DHTODA  Construct a matrix from positive ascending spectral data.
%   A=matgen_dhToda(N,M,lambda,c) uses positive integers N,M and equal-length
%   real vectors of strictly increasing positive nodes and positive weights.
%   R encloses the generated family. Each exact construction has spectrum
%   lambda. Arbitrary independent choices of output entries need not.
%   For point data with m nodes, (N+M)*(m-1)+N*M+1 must be below 2^31-1.
if ~isreal(lambda) || ~isreal(c)
    error('libis:multi:unsupported','Expected real spectral data.');
end
if get_type(lambda,c)=='R'
    A=libis_dht_interval(N,M,lambda,c);
    return
end
if ~any(size(lambda)==1) || ~any(size(c)==1) || numel(size(lambda))~=2 || numel(size(c))~=2
    error('libis:multi:shape','Expected vectors.');
end
l=multi.from(lambda,'r'); w=multi.from(c,'r');
p=multi.pairPrecision(l,w);
A=multi(multi_mex('matgen_dhToda',p,0,N,M,l.data,w.data));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
