function [B,digits]=imulti_fix10(A)
if ~isa(A,'multi')
    A=imulti(A);
end
if ~(get_type(A)=='R' || get_type(A)=='C')
    A=imulti(A);
end
mid=imulti_mid(A);
rad=imulti_rad(A);
prec=get_prec(A);
prec_max=max(prec,[],'all');
digits=double(-floor(log10(abs(rad./mid))));
i=1;
while i<=numel(digits)
    if ~isfinite(digits(i))
        digits(i)=floor(log10(2^prec(i)))+1;
    end
    i=i+1;
end
A0=imulti0(A);
A1=imulti1(A);
A0=fix10(A0,digits);
A1=fix10(A1,digits);
tf=(A0==A1);
k=1;
while k<=prec_max && ~prod(tf,'all')
    i=1;
    while i<=numel(A)
        if ~tf(i)
            digits(i)=digits(i)-1;
            A0(i)=fix10(A0(i),digits(i));
            A1(i)=fix10(A1(i),digits(i));                       
            tf(i)=(A0(i)==A1(i));
        end
        i=i+1;
    end
    k=k+1;
end
B=A0;

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
