function k = dfdet_key(D)
%DFDET_KEY  A key of a design for the caches of the general engine: its coefficients, breaks, the form of its
%   coefficients and its statistic, in full precision.  DFDET_KEY(v) of a numeric array v: its numbers, bit by bit.
if isnumeric(D), k = bits(D); return, end
c = cell(1,numel(D.C)); for j = 1:numel(c), c{j} = [sprintf('%d,',size(D.C{j})) bits(D.C{j})]; end
k = [bits(D.br) '|' c{:} '|' sprintf('%d|',D.loc) D.detrend];
end

function k = bits(v)
% the bytes of the numbers as letters, two a byte (much cheaper than their digits for a path of many regimes)
b = double(typecast(double(v(:).'),'uint8')); h = floor(b/16); k = char(65 + reshape([h; b - 16*h],1,[]));
end
