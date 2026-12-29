function value=norm(x,p)
% The default vector norm is Euclidean. Matrix spectral norms are unsupported.
if nargin<2, p=2; end
if isa(p,'double') && isreal(p) && isscalar(p) && floor(p)==p
    S=size(x);
    if length(S)==2 && (S(1)==1 || S(2)==1)
        % vector
        if p==Inf
            value=max(abs(x));
        elseif p==1
            value=sum(abs(x));
        elseif p==2
            value=sqrt(sum(abs(x).^2));
        elseif p>1
            value=(sum(abs(x).^p))^(1/p);
        else
            error('@multi/norm(x,p)');
        end
    elseif length(S)==2
        % matrix
        if p==Inf
            value=max(sum(abs(x),2));
        elseif p==1
            value=max(sum(abs(x),1));
        else
            error('@multi/norm(x,p)');
        end        
    else
        error('@multi/norm(x,p): x should be vector.');
    end
elseif isa(p,'char') && strcmp(p,'fro')
    % Frobenius
    value=sqrt(sum(abs(x).^2,'all'));
else
    error('@multi/norm(x,p)');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
