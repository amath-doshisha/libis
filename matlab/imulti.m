function y=imulti(lo,hi)
% IMULTI  Construct finite real or rectangular intervals from ordered bounds.
%   imulti(x)   imulti(lo,hi)
%   For two inputs use equal-sized point arrays with lo <= hi separately
%   in the real and imaginary components.
if nargin==1
    if ~isa(lo,'multi') && ~isa(lo,'double'), lo=multi(lo); end
    y=multi.from(lo,get_type(lo,'R'));
    return
end
[a,b,t,p]=multi.align(lo,hi);
if any(t=='RC') || ~isequal(size(a),size(b))
    error('libis:multi:shape','Bounds must be equally sized point arrays.');
end
if any(t=='rc') && ~isempty(a)
    % The gateway checks finite, ordered original components before rounding.
    [raw,valid]=multi_mex('get_imulti',p,0,a.data,b.data);
    if valid
        get_default_round_mode();
        y=multi(raw);
        return
    end
    % Preserve the error priority for reversed versus nonfinite bounds.
    if all(isfinite(a) & isfinite(b),'all'), get_default_round_mode(); end
    error('libis:multi:domain','Invalid interval bounds.');
end
valid=all(isfinite(a) & isfinite(b),'all');
if valid
    if any(t=='dr')
        % Keep the mode check formerly performed by component extraction.
        get_default_round_mode();
        valid=all(a<=b,'all');
    else
        valid=all(real(a)<=real(b) & imag(a)<=imag(b),'all');
    end
end
if ~valid
    error('libis:multi:domain','Invalid interval bounds.');
end
y=multi(multi_mex('get_imulti',p,0,a.data,b.data));
if isempty(y), y=multi.from(y,get_type(y),'Precision',p); end
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
