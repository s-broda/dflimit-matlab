function [F,info] = ltratio_cdf(x,cas,c,opts)
%LTRATIO_CDF  Limiting distribution function of the Dickey-Fuller t-ratio.
%
%   F = LTRATIO_CDF(x,cas,c,opts) is the limit as n -> Inf of P[t <= x] for
%   the least squares t-ratio t of the hypothesis phi = phi0 in the Gaussian
%   first-order autoregression y_t = alpha + delta t + phi y_{t-1} + sigma e_t
%   under the local alternatives phi = 1 + c/n, phi0 = 1 + c0/n (opts.c0,
%   default 0: the Dickey-Fuller tests of phi = 1), no drift.  cas is the
%   case: the initial observation, Deterministic (fixed) or Stationary, and
%   the deterministic terms of the regression, intercept Known to be zero,
%   Unknown intercept, or intercept and Trend:
%      'DK'  y_0 fixed, regression of y_t on y_{t-1}         (tau)
%      'DU'  y_0 fixed, regression on 1, y_{t-1}               (tau_mu)
%      'DT'  y_0 fixed, regression on 1, t, y_{t-1}            (tau_tau)
%      'SK', 'SU', 'ST'  the same regressions with y_0 drawn from the
%            stationary distribution (c < 0)
%   With a fixed start y_0 = g0 sigma sqrt(n) (opts.g0, default 0; cases DK,
%   DU, DT), the start enters the limit through the Ornstein-Uhlenbeck process
%   started at g0.  The case 'DG' is the GLS-detrended trend case of Elliott,
%   Rothenberg and Stock (1996), detrended at cbar = -13.5 (zero start).  cas
%   may also be a design of the general engine (DFDET_TREND, DFDET_PERRON,
%   ...; with opts.start, opts.g0, opts.gls): a design that is a classical
%   case (LTRATIO_SPEC) is that case.  c defaults to 0 (the unit root).  x may
%   be an array.
%
%   The limit is tau = (U - c0 V)/sqrt(V), with U = int_0^1 J~ dJ and
%   V = int_0^1 J~^2 dr, J the Ornstein-Uhlenbeck process dJ = cJ dr + dW
%   and J~ its residual on the deterministic terms of the regression.  It is
%   computed by one method for every case, c and c0, the formula along
%   parabolas (DFDET_PAR), as DFDET_CDF computes it for the case's design;
%   the laws built are cached (eight; DFDET_CACHE('clear') empties the cache).
%   c must be at most 12 (beyond, the transform is not resolved in double
%   precision, and an error is raised) and at least -550; with a fixed start
%   (g0 ~= 0) at most 4 (beyond, the method's table is not resolved for some
%   designs, and an error is raised).  opts.vol (VOLPATH; c a vector of one value per
%   regime) as in DFDET_CDF; opts.rho ~= 1 (a normal component, CADF_C0,
%   PREDICTIVE_C0) goes through LTRATIO_CDF_OLD (the general engine, the C
%   router with the MEX folder ahead), whose opts.method 'auto' computes by the
%   same formula with the shift of the argument wherever it covers the law
%   (c from -550 to 12, to 4 with a fixed start; DFDET_COV).
%   opts.verified = true: every value a second time by the classical programs'
%   checked evaluation (LTRATIO_CDF_OLD with engine 'classical' and
%   verified = true; for a design that is not a classical case, or with vol,
%   the general engine's checked inversion): the formula's values where the
%   two agree within opts.vtol (1e-9), NaN with the warning dfdet:verified where
%   they differ by more or the second has no value; an error where the old
%   programs refuse the case.  The options method and
%   engine were removed (an error names them): the representations of the
%   classical programs, their options and the router remain in
%   LTRATIO_CDF_OLD, LTRATIO_PDF_OLD, LTRATIO_ICDF_OLD.  Where the method's
%   guard trips (its table left unresolved or, with a fixed start, the
%   exponent of the transform not reproduced at a node of its grid), the value
%   is taken from the old engines with the warning dfdet:parabola; with a fixed
%   start or under regimes it is NaN instead, with the same warning (above the
%   unit root from g0 = 13 at c = 4, 15 at c = 3 and 24 at c = 2 on, and from
%   g0 of about 60 to 100 at smaller c, with c0 far above c in single laws from
%   13; at and below it from |c g0| of about 800 or g0 of about 100, in case DK
%   with c0 = c near zero from g0 = 30).
%   Non-finite x: 0 at -Inf, 1 at Inf, NaN at NaN.  F is returned in [0, 1]
%   (far in the tails the rounding left values up to about 1e-10 outside, which
%   are set to 0 or 1, as in the C engine).  With the folder of the
%   MEX file of the C engine ahead on the path (LTRATIO_CROUTE('on')) the
%   call is handed, after the checks, to the C engine's port of the same
%   formula (DFDET_PAR; the same values to rounding, warnings, errors and
%   info); LTRATIO_SWITCH('mex', false) keeps it in MATLAB.  info: method
%   ('parabola'), engine ('C' or 'MATLAB'), nhanded, time.
%
%   Examples
%      ltratio_cdf(-2.86, 'DU')                       % P[tau_mu <= -2.86] at the unit root
%      ltratio_cdf(-1.94087, 'DK', -5)                % power of the 5% test of tau at c = -5
%      ltratio_cdf(-3.41, 'ST', -10)                  % trend case, stationary start
%      ltratio_cdf(0, 'DK', 2, struct('c0',2))        % t-ratio centered at the true value
%      ltratio_cdf(-2, 'DU', -5, struct('g0',1.5))    % fixed start of 1.5 sigma sqrt(n)
%
%   See also LTRATIO_PDF, LTRATIO_ICDF, LTRATIO_MOM, DFDET_CDF, DFDET_PAR, LTRATIO_CDF_OLD.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
if isstruct(opts) && isfield(opts,'rho') && ~isempty(opts.rho) && ~isequal(opts.rho,1)
    if isfield(opts,'shortcuts'), opts = rmfield(opts,'shortcuts'); end      % (none with a normal component)
    [F,info] = ltratio_cdf_old(x,cas,c,opts);                   % (a normal component: the general engine, as before)
else
    [D,o] = dfdet_par('spec','ltratio_cdf',cas,opts);
    [F,info] = dfdet_par('dist','ltratio_cdf',1,D,x,c,o,'ltratio:args');
end
F(F < 0) = 0; F(F > 1) = 1;                            % (into [0, 1], NaN kept: the rounding far in the tails, as dfl_engine_dist)
end
