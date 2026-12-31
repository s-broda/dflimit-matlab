function [q,info] = dfdet_icdf_each(p,D,c,opts)
%DFDET_ICDF_EACH  Quantiles of the limiting t-ratio for many laws in one call.
%
%   q = DFDET_ICDF_EACH(p,D,c,opts) is DFDET_ICDF for N laws at once: each of
%   p, D, c and of the options c0, g0, gls and vol is either one value, the
%   same for all laws, or a list of N values, as for DFDET_CDF_EACH.  q has the
%   shape of the first list, q(i) the quantile of the i-th law; an element of
%   p may itself be an array (p = {[0.01 0.05 0.10]}: the same for every law),
%   and q is then a cell array.  The options x0 and tol of the search are as
%   in DFDET_ICDF, one value for all laws.
%
%   Examples
%      dfdet_icdf_each(0.05, D, 0, struct('vol', {V}))      % a critical value for each variance path of the cell array V
%      dfdet_icdf_each(0.05, {dfdet_trend(0), dfdet_trend(1)})
%      dfdet_icdf_each({[0.01 0.05 0.10]}, dfdet_trend(1), 0, struct('gls', [-7 -13.5]))
%
%   See also DFDET_ICDF, DFDET_CDF_EACH.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
W = dfdet_par('laws','dfdet_icdf_each',D,p,c,opts);
[V,info] = dfdet_par('each','dfdet_icdf_each',3,W);
q = dfdet_par('gather',W,V);
end
