function [F,info] = dfdet_cdf_each(x,D,c,opts)
%DFDET_CDF_EACH  The limiting distribution function of the t-ratio for many laws in one call.
%
%   F = DFDET_CDF_EACH(x,D,c,opts) is DFDET_CDF for N laws at once.  Each of
%   x, D, c and of the options c0, g0, gls and vol is either one value, the
%   same for all laws, or a list of N values, whose i-th elements make up the
%   i-th law: an array of numbers (x, c, c0, g0, gls), a cell array (any of
%   them) or an array of structures (vol).  F has the shape of the first list,
%   F(i) the value of the i-th law.  c defaults to 0; opts.start is one value
%   for all laws.  At least one of the arguments must be a list, and all lists
%   have one length.
%
%   An element of x may itself be an array of arguments: x is then a cell array
%   (x = {[-3 -2]}: the same arguments for every law), and F a cell array with
%   the values of each law in the shape of its arguments.  A vector c is one
%   value a law, not one a regime as in DFDET_CDF: values of c by regime are
%   an element of a cell array (c = {[0 -5]}: the same for every law).
%
%   Equal laws are computed once.  When there are more than eight of them the
%   laws are not kept in the cache of laws.  opts.shortcuts as in DFDET_CDF.
%   A normal component (rho) and verified = true are for DFDET_CDF.  With the
%   folder of the MEX file ahead on the path (LTRATIO_CROUTE('on')) all laws go
%   to the C engine in one call, which spreads them over its threads.
%   [F,info] = ...: the method, the engine, the number of different laws and
%   nhanded, the values taken from the old engines (with the MEX file NaN for
%   more than eight laws; the warning dfdet:parabola says so in any case).
%
%   Examples
%      D = dfdet_perron('C', 0.5);
%      for i = 1:N, V{i} = variance_profile(y{i}, D); end
%      dfdet_cdf_each(tau, D, 0, struct('vol', {V}))    % a p-value for each series, with its own variance path
%      dfdet_cdf_each(-3.41, dfdet_trend(1), -30:0)     % the local power curve of the 5% test
%      dfdet_cdf_each({[-4 -3 -2]}, dfdet_trend(1), [-10 0])
%
%   See also DFDET_CDF, DFDET_ICDF_EACH, VARIANCE_PROFILE, DFDET_LOCAL_POWER.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
W = dfdet_par('laws','dfdet_cdf_each',D,x,c,opts);
[V,info] = dfdet_par('each','dfdet_cdf_each',1,W);
for j = 1:numel(V), V{j} = min(max(V{j},0,'includenan'),1,'includenan'); end
F = dfdet_par('gather',W,V);
end
