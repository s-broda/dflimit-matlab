function [F,info] = dfdet_cdf(x,D,c,opts)
%DFDET_CDF  Limiting distribution function of the t-ratio for any deterministic terms (the formula along parabolas).
%
%   F = DFDET_CDF(x,D,c,opts) is the limit as n -> Inf of P[t <= x] for the
%   least squares t-ratio t of phi = 1 + c0/n (opts.c0, default 0) in the
%   regression of y_t on d(t/n) and y_{t-1} (or, for a design built by
%   DFDET_DETREND_FIRST, the statistic that detrends first), y_t = beta' d(t/n)
%   + u_t, u_t = phi u_{t-1} + e_t, under phi = 1 + c/n (c defaults to 0).
%   D is the design of the deterministic terms (DFDET_TREND, DFDET_PERRON,
%   DFDET_FDESIGN, DFDET_LTREND, DFDET_DESIGN_FROM_MATRIX, DFDET_DETERM).  x
%   may be an array; F has its shape.
%
%   The limit is (U - c0 V)/sqrt(V) with U = int Jt dJ and V = int Jt^2, Jt the
%   residual of the Ornstein-Uhlenbeck process J on the regressors.  It is
%   computed by one method for every design, c and c0, the formula along
%   parabolas of the lead paper's inversion formula (DFDET_PAR: the
%   characteristic function of (U, V) integrated along the parabolas
%   w = omega u^2 - c0 u, tabulated once for a law in log|omega|, and a value
%   one integral of a fixed kernel; the laws built are kept in a cache of
%   eight, which DFDET_CACHE('clear') empties).
%
%   Every start is computed for the one-step regression, the statistic that
%   detrends first and GLS detrending, with and without vol (the stationary
%   start is that of the first regime), except: GLS detrending with a start
%   that is not zero where the trend functions do not vanish at the origin
%   while every continuous function of their span does (a level that is present
%   only before a break); a fixed start with DFDET_WEIGHT_FIRST; GLS
%   detrending with a fixed start and an intercept beyond |c g0| (int
%   delta_0^2)^{1/2} = 200 (50 with c0 ~= 0), delta_0 the function of the span
%   that is one at the origin; and a fixed start with vol beyond max |c| |g0| /
%   omega_1 = 500, or with verified = true.  Where the formula's own check
%   fails for a fixed start with vol or with GLS detrending the value is NaN,
%   with the warning dfdet:parabola.
%
%   Options: c0 (the local null value, 0); start ('zero', the default, 'fixed'
%   with J(0) = g0, y_0 = g0 sigma sqrt(n), or 'stationary', J(0) ~ N(0,
%   -1/(2c)), c <= -1e-4); g0 (0; g0 ~= 0 implies the fixed start); gls (GLS
%   detrending at abar = 1 + gls/n, gls = cbar < 0; with DFDET_WEIGHT_FIRST(D)
%   the first observation weighted, Elliott, 1999); vol, a volatility path
%   (VOLPATH; c a number or a vector of one value per regime); rho, a normal component
%   (rho ~= 1: the covariate-augmented t-ratio, the predictive regression;
%   through DFDET_CDF_OLD, which takes its options, whose opts.method 'auto'
%   computes by the same formula with the shift of the argument wherever it
%   covers the law, DFDET_COV); verified (false: one evaluation; true: every value a second
%   time by the old checked evaluation, the classical engine with
%   verified = true for the classical cases DK, DU, DT, SK, SU, ST, DG, the
%   general engine's checked inversion on paths otherwise: the formula's
%   values where the two agree within vtol, 1e-9, NaN with the warning
%   dfdet:verified where they differ by more or the second has no value; an
%   error where the old engines refuse the case), vtol, and with verified = true the rules phi, hfac, rule of the old
%   evaluation.  c must be at most 12 (every element of a vector c): beyond,
%   the transform is not resolved in double precision and an error is raised;
%   with a fixed start (g0 ~= 0) at most 4 (beyond, the method's table is not
%   resolved in some designs, a function design from c = 4.5 and an
%   intercept from c = 6: an error); at least -550.  The
%   options method and engine were removed (an error names them; the old
%   engines with their options: DFDET_CDF_OLD).  Where the method's guard
%   trips (its table left unresolved or, with a fixed start, the exponent of
%   the transform not reproduced at a node of its grid), the value is taken
%   from the old engines by a fixed rule, with the warning dfdet:parabola that
%   names the case and the reason (DFDET_PAR); with a fixed start or under
%   regimes it is NaN instead, with the same warning (above the unit root from
%   g0 = 13 at c = 4, 15 at c = 3 and 24 at c = 2 on, later with more trend
%   functions, and from g0 of about 60 to 100 at smaller c, with c0 far above c
%   in single laws from 13; at and below it from |c g0| of about 800 or g0 of
%   about 100, with no deterministic terms and c0 = c near zero from g0 = 30).
%   The three laws without a parameter (no deterministic terms, an intercept,
%   a linear trend; c = c0 = 0, a zero start, a constant variance) come from
%   fixed polynomials (DFDET_CLASSIC); opts.shortcuts = false or
%   LTRATIO_SWITCH('shortcuts',false): from the formula, as every other law.
%   Non-finite x: F = 0 at -Inf, 1 at +Inf, NaN at NaN.  F is returned in
%   [0, 1] (far in the tails the rounding left values up to about 1e-10 outside,
%   which are set to 0 or 1, as in the C engine).
%   With the folder of the MEX file of the C engine ahead on the path
%   (LTRATIO_CROUTE('on')) the call is handed, after the checks, to the C
%   engine's port of the same formula (DFDET_PAR); LTRATIO_SWITCH('mex',
%   false) keeps it in MATLAB.  info: method ('parabola'), engine ('C' or
%   'MATLAB'), nhanded (values the guard refused: taken from the
%   old engines, or NaN), time.
%
%   Examples
%      dfdet_cdf(-3.5, dfdet_perron('C', 0.3))                  % break in level and slope at 0.3
%      dfdet_cdf(-3.5, dfdet_perron('C', 0.3), -10)             % its power at c = -10
%      dfdet_cdf(-2.9, dfdet_trend(1), -5, struct('gls', -13.5)) % the DF-GLS test
%      dfdet_cdf(-2, dfdet_trend(2), -5, struct('start', 'stationary'))
%
%   See also DFDET_PDF, DFDET_ICDF, DFDET_PAR, DFDET_CDF_OLD, LTRATIO_CDF.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
if isstruct(opts) && isfield(opts,'rho') && ~isempty(opts.rho) && ~isequal(opts.rho,1)
    if isfield(opts,'shortcuts'), opts = rmfield(opts,'shortcuts'); end      % (none with a normal component)
    F = dfdet_cdf_old(x,D,c,opts); info = struct('method','general','nhanded',0);   % (a normal component: the general engine)
else
    [F,info] = dfdet_par('dist','dfdet_cdf',1,D,x,c,opts);
end
F(F < 0) = 0; F(F > 1) = 1;                            % (into [0, 1], NaN kept: the rounding far in the tails, as dfl_det_dist)
end
