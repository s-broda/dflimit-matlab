function [f,info] = ltratio_pdf(x,cas,c,opts)
%LTRATIO_PDF  Limiting density of the Dickey-Fuller t-ratio.
%
%   f = LTRATIO_PDF(x,cas,c,opts): the density of the limit of the t-ratio by
%   the formula along parabolas (DFDET_PAR); arguments and options as in
%   LTRATIO_CDF.  In case DK with c0 > 0 the density is infinite at
%   x = -sqrt(2 c0) (-sqrt(2 (1 + g0^2) c0) with a fixed start), where the two
%   support edges of the kernel merge (a logarithmic singularity), and Inf is
%   returned there.  The old programs: LTRATIO_PDF_OLD.
%
%   See also LTRATIO_CDF, LTRATIO_ICDF, DFDET_PDF.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
if isstruct(opts) && isfield(opts,'rho') && ~isempty(opts.rho) && ~isequal(opts.rho,1)
    if isfield(opts,'shortcuts'), opts = rmfield(opts,'shortcuts'); end      % (none with a normal component)
    [f,info] = ltratio_pdf_old(x,cas,c,opts); return            % (a normal component: the general engine, as before)
end
[D,o] = dfdet_par('spec','ltratio_pdf',cas,opts);
[f,info] = dfdet_par('dist','ltratio_pdf',2,D,x,c,o,'ltratio:args');
end
