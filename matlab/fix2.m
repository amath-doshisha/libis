% y=fix2(x,digits)
function y=fix2(x,digits)
cmd='fix2';
if ~(nargin==2 && isa(digits,'double') && isreal(digits) && (numel(digits)==1 || numel(digits)==numel(x)))
    error('y=fix2(x,digits)');
end
if isa(x,'double')
    if isscalar(digits)
        if digits<0
            digits=0;
        end
        if isreal(x)
            a=2.^(floor(log2(abs(x)))-digits+1);
            y=fix(x./a).*a;
        else
            ar=2.^(floor(log2(abs(real(x))))-digits+1);
            ai=2.^(floor(log2(abs(imag(x))))-digits+1);
            y=fix(real(x)./ar).*ar+sqrt(-1)*(fix(imag(x)./ai).*ai);
        end
    else
        y=zeros(size(x));
        i=1;
        while i<=numel(x)
            if isreal(x(i))
                a=2.^(floor(log2(abs(x(i))))-digits(i)+1);
                y(i)=fix(x(i)./a).*a;
            else
                ar=2.^(floor(log2(abs(real(x))))-digits(i)+1);
                ai=2.^(floor(log2(abs(imag(x))))-digits(i)+1);
                y(i)=fix(real(x(i))./ar).*ar+sqrt(-1)*(fix(imag(x(i))./ai).*ai);
            end
            i=i+1;
        end
    end
elseif isa(x,'multi')
    y=multi(cmd,x.data,digits);
else
    error('y=fix2(x,digits)');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
