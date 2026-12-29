% y=fix10(x,digits)
function y=fix10(x,digits)
cmd='fix10';
if ~(nargin==2 && isa(digits,'double') && isreal(digits) && (numel(digits)==1 || numel(digits)==numel(x)))
    error('y=fix10(x,digits)');
end
if isa(x,'double')
    if isscalar(digits)
        if digits<0
            digits=0;
        end
        if isreal(x)
            a=10.^(floor(log10(abs(x)))-digits+1);
            y=fix(x./a).*a;
        else
           ar=10.^(floor(log10(abs(real(x))))-digits+1);
           ai=10.^(floor(log10(abs(imag(x))))-digits+1);
           y=fix(real(x)./ar).*ar+sqrt(-1)*(fix(imag(x)./ai).*ai);
        end
    else
        y=zeros(size(x));
        i=1;
        while i<=numel(x)
            if isreal(x(i))
                a=10.^(floor(log10(abs(x(i))))-digits(i)+1);
                y(i)=fix(x(i)./a).*a;
            else
                ar=10.^(floor(log10(abs(real(x))))-digits(i)+1);
                ai=10.^(floor(log10(abs(imag(x))))-digits(i)+1);
                y(i)=fix(real(x(i))./ar).*ar+sqrt(-1)*(fix(imag(x(i))./ai).*ai);
            end 
            i=i+1;
        end
    end
elseif isa(x,'multi')
    y=multi(cmd,x.data,digits);
else
    error('y=fix10(x,digits)');
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
