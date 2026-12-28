function D = dfdet_weight_first(D)
%DFDET_WEIGHT_FIRST  The design for GLS detrending with the first observation weighted (Elliott, 1999).
%
%   D = DFDET_WEIGHT_FIRST(D): in the regression of the quasi-differenced data
%   on the quasi-differenced trend functions, abar = 1 + cbar/n, the first
%   observation has the weight (1 - abar^2)^{1/2} instead of one, the weight of
%   a stationary start.  Used with opts.gls = cbar (cbar = -10 in Elliott,
%   1999, for an intercept and for a linear trend), as DFDET_DETREND_FIRST(D)
%   is used without it: DFDET_CDF, DFDET_PDF, DFDET_ICDF, DFDET_LOCAL_POWER,
%   the coefficient statistic and the functions of V, with a zero or a
%   stationary start and, for the distribution of the t-ratio, with a
%   volatility path (opts.vol); and in PT_CDF, PT_PDF, PT_QUANTILE, PT_POWER,
%   PT_ENVELOPE it is the point-optimal statistic against a stationary start.
%   At the unit root the law does not depend on the start when the span of the
%   trend functions contains an intercept.  A fixed start that is not zero is
%   refused (its limit is not derived), and so is the design without opts.gls.
%
%   Example: the 5% critical value and the power at c = -10 with a trend
%      D = dfdet_weight_first(dfdet_trend(1));
%      q = dfdet_icdf(0.05, D, 0, struct('gls',-10))                          % -3.1725
%      dfdet_cdf(q, D, -10, struct('gls',-10,'start','stationary'))           % 0.2378
%
%   See also DFDET_DETREND_FIRST, DFDET_CDF, PT_ENVELOPE.
if ~isstruct(D) || ~isfield(D,'br'), error('dfdet:args','dfdet_weight_first: D must be a design (DFDET_DETERM).'); end
if strcmp(D.detrend,'first'), error('dfdet:args','dfdet_weight_first: the design is that of the statistic that detrends first (dfdet_detrend_first); GLS detrending detrends first already.'); end
if strcmp(D.detrend,'weighted'), return, end
D.name = [D.name ' (first observation weighted)'];
D.detrend = 'weighted';
end
