function y=repmat(x,varargin)
% REPMAT  Repeat the stored array along each axis, preserving type and precision.
%   repmat(x,n), repmat(x,[m n ...]) or repmat(x,m,n,...).
%   Each count must fit int32 even on an empty axis.
if isempty(varargin), error('libis:multi:shape','Expected repetition counts.'); end
for k=1:numel(varargin)
    validateattributes(varargin{k},{'numeric'},{'real','vector','nonempty','finite','integer','nonnegative'});
    if numel(varargin)>1 && ~isscalar(varargin{k})
        error('libis:multi:shape','Use one vector or scalar counts.');
    end
    varargin{k}=double(varargin{k}(:).');
end
r=[varargin{:}];
if isscalar(r), r=[r r]; end
s=size(x);
n=max(numel(r),numel(s));
r(end+1:n)=1; s(end+1:n)=1;
% Each repeat count must fit even when its corresponding axis is empty.
if any(r>double(intmax('int32')))
    error('libis:multi:shape','Repetition count exceeds the supported layout.');
end
multi.checkShape(s.*r);
y=x;
y.emptyPrecision=bits(x);
y.data=repmat(x.data,r);
y=multi.preserveComplex(y,get_type(x));
end

% Copyright (c) 2015-2026 Koichi Kondo
% SPDX-License-Identifier: MIT
