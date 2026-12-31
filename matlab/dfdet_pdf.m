function [f,info] = dfdet_pdf(x,D,c,opts)
%DFDET_PDF  Limiting density of the t-ratio for any deterministic terms (the formula along parabolas).
%
%   f = DFDET_PDF(x,D,c,opts): the density of the limit of the t-ratio by the
%   formula along parabolas (DFDET_PAR); arguments and options as in
%   DFDET_CDF.  For a design whose numerator has rank one (no deterministic
%   terms, GLS detrending) with c0 > 0 the density is infinite at
%   x* = -2 sqrt(lam c0) (lam = 1/2, or 1/2 + g0^2/2 with a fixed start), and
%   Inf is returned there; elsewhere it is continuous.  Non-finite x: f = 0
%   at -Inf and +Inf, NaN at NaN.  The old engines: DFDET_PDF_OLD.
%
%   Example: dfdet_pdf(-3.5, dfdet_perron('A', [0.3 0.6]))
%
%   See also DFDET_CDF, DFDET_ICDF, DFDET_PAR.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
if isstruct(opts) && isfield(opts,'rho') && ~isempty(opts.rho) && ~isequal(opts.rho,1)
    if isfield(opts,'shortcuts'), opts = rmfield(opts,'shortcuts'); end      % (none with a normal component)
    f = dfdet_pdf_old(x,D,c,opts); info = struct('method','general','nhanded',0); return   % (a normal component: the general engine)
end
[f,info] = dfdet_par('dist','dfdet_pdf',2,D,x,c,opts);
end
