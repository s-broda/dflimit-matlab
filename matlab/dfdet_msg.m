function m = dfdet_msg(id)
%DFDET_MSG  The texts of the argument errors of the general engine (the messages of DFDet.jl).
switch id
    case 'first_gls', m = 'GLS detrending (opts.gls = cbar) detrends first already: use the design itself, not dfdet_detrend_first(D), with gls';
    case 'first_mom', m = 'the moments of the statistic that detrends first (dfdet_detrend_first) are not implemented (not validated)';
    case 'gls_origin', m = 'GLS detrending (opts.gls = cbar) with a start that is not zero: the limit is derived if the span of the trend functions contains a continuous function that is one at the origin (an intercept is the main instance) and for trend functions that vanish at the origin, but not for a level that is present only before a break (the trend functions do not vanish at the origin, every continuous function of their span does); the design';
    case 'weight_gls', m = 'dfdet_weight_first(D) weights the first observation of the regression of GLS detrending: give opts.gls = cbar with it';
    case 'weight_fixed', m = 'GLS detrending with the first observation weighted (dfdet_weight_first): a fixed start that is not zero is not implemented (its limit is not derived); start = ''zero'' and ''stationary'' are';
    case 'pt_weight', m = 'the point-optimal statistic with the first observation weighted (dfdet_weight_first) needs a constant in the span of the trend functions: without it the law at the unit root depends on the first observation';
    case 'pt_start', m = 'the point-optimal statistic is implemented for the zero start only: it is a quadratic form of its own and not a function of the pair (U_g, V_g) of the GLS-detrended t-ratio, for which the stationary start is computed, and its transform has no term for a start; start = ''fixed'' (g0 ~= 0) and start = ''stationary'' are not supported (the test of Elliott, 1999, against a stationary start is that of dfdet_weight_first(D))';
    case 'pt_fixed', m = 'the point-optimal statistic with the first observation weighted (dfdet_weight_first) takes start = ''zero'' or ''stationary'', not a fixed start that is not zero';
    case 'pt_env', m = 'with the first observation weighted (dfdet_weight_first) the envelope is that under the stationary start: give opts.start = ''stationary''';
    case 'stat_c', m = 'the stationary start needs c < 0';
    case 'vol_stat', m = 'with a volatility path (vol) the stationary start is that of the first regime, J(0) ~ N(0, omega_1^2/(-2 c_1)), which needs c < 0 on the first regime';
    case 'vol_fixed', m = 'with a volatility path (vol) the inversion on paths does not compute the distribution with a fixed start (g0 ~= 0): its paths are laid for a constant variance and persistence, and under regimes they fail or lose accuracy for starts of moderate size; dfdet_cdf, dfdet_pdf, dfdet_icdf and the t-ratio functions compute it by the formula along parabolas, without verified = true';
    case 'vol_fixed_cg', m = 'with a volatility path (vol) and a fixed start the largest |c| times |g0| / omega_1 (omega scaled so that the mean of its square is one) must be at most 500';
    otherwise, m = id;
end
end
