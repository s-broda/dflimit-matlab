function [f,info] = ltratio_pdf_old(x,cas,c,opts)
%LTRATIO_PDF_OLD  Limiting density of the Dickey-Fuller t-ratio.
%
%   f = LTRATIO_PDF(x,cas,c,opts): the density of the limit of the t-ratio;
%   arguments and options as in LTRATIO_CDF (opts.method 'auto', 'single',
%   'double' or, for a fixed start g0 ~= 0 in cases DU, DT, 'contour').  In
%   case DK with c0 > 0 the density is infinite at x = -sqrt(2 c0), where the
%   two support edges of the kernel merge (a logarithmic singularity), and
%   Inf is returned there.
%
%   See also LTRATIO_CDF, LTRATIO_ICDF, LTRATIO_MOM, TR_CONTOUR.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
[f,info] = ltratio_dist(x,cas,c,opts,'pdf');
end
