function [q,info] = dfdet_icdf(p,D,c,opts)
%DFDET_ICDF  Quantiles of the limiting t-ratio for any deterministic terms (the formula along parabolas).
%
%   q = DFDET_ICDF(p,D,c,opts): the limit of the p-quantile of the t-ratio,
%   p in (0,1) (an array), by the formula along parabolas (DFDET_PAR): a
%   bracket by steps that double from opts.x0 (-1.5), then Newton's method on
%   DFDET_CDF with DFDET_PDF, safeguarded by bisection, to |dx| < opts.tol
%   (1e-11).  verified = true checks F(q) = p by the old checked evaluation
%   (as in DFDET_CDF; NaN with the warning dfdet:verified where they differ
%   by more than vtol).  The other options as in DFDET_CDF; a normal component
%   (rho ~= 1) through DFDET_ICDF_OLD (with its own defaults of x0 and tol
%   where they are not given; by the same formula with the shift of the
%   argument wherever it covers the law, DFDET_COV).  info.F holds the
%   distribution function at q.
%
%   Examples
%      dfdet_icdf([0.01 0.05 0.10], dfdet_perron('C', 0.3))   % critical values with a break at 0.3
%      dfdet_icdf(0.05, dfdet_detrend_first(dfdet_perron('B', 0.5)))
%      dfdet_icdf(0.05, dfdet_trend(1), 0, struct('gls', -13.5))   % the DF-GLS test
%
%   See also DFDET_CDF, DFDET_PDF, DFDET_PAR, DFDET_ICDF_OLD, LTRATIO_ICDF.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
if isstruct(opts) && isfield(opts,'rho') && ~isempty(opts.rho) && ~isequal(opts.rho,1)
    if isfield(opts,'shortcuts'), opts = rmfield(opts,'shortcuts'); end      % (none with a normal component)
    q = dfdet_icdf_old(p,D,c,opts); info = struct('method','general'); return   % (a normal component: the general engine)
end
[q,info] = dfdet_par('quantile','dfdet_icdf',D,p,c,opts);
end
