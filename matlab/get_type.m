function c=get_type(x,y)
if nargin==1
    if ~isa(x,'multi')
        if isa(x,'double') && isreal(x)
            c='d';
        elseif isa(x,'double') && ~isreal(x)
            c='z';
        else
            error('get_type(???)');
        end
    elseif isa(x,'multi')
        if is_type_r1(x)
            c='r';
        elseif is_type_c1(x)
            c='c';
        elseif is_type_r2(x)
            c='R';
        elseif is_type_c2(x)
            c='C';
        else
            error('get_type(???)');
        end
    else
        error('get_type(???)');
    end
elseif nargin==2
    if ischar(x)
        cx=x;
    else
        cx=get_type(x);
    end
    if ischar(y)
        cy=y;
    else
        cy=get_type(y);
    end
    if (cx=='C' || cy=='C')
        c='C';
    elseif (cx=='R' && (cy=='d' || cy=='r' || cy=='R')) || (cy=='R' && (cx=='d' || cx=='r' || cx=='R'))
        c='R';
    elseif (cx=='R' && (cy=='z' || cy=='c')) || (cy=='R' && (cx=='z' || cx=='c'))
        c='C';
    elseif cx=='c' || cy=='c'
        c='c';
    elseif (cx=='r' && (cy=='d' || cy=='r' )) || (cy=='r' && (cx=='d' || cx=='r'))
        c='r';
    elseif (cx=='r' && cy=='z') || (cy=='r' && cx=='z')
        c='c';
    elseif cx=='z' || cy=='z'
        c='z';
    elseif (cx=='d' && cy=='d')
        c='d';
    else
        error('get_type(???,???)');
    end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
