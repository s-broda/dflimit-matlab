% The exact limiting distribution of the Dickey-Fuller t-ratio
% Version 0.7.0 28-Dec-2026
%
% MATLAB programs accompanying
%
%   Bao, Y., Broda, S. A. and Kan, R., "Exact Limiting Distributions of Unit Root t-Ratios," working
%   paper, 2026, SSRN https://doi.org/10.2139/ssrn.7745921
%   (the lead paper: the general engine, dfdet_*, and the inversion formula
%   on paths), and its companion paper
%
%   Bao, Y., Broda, S. A. and Kan, R., "Low-Rank Representations of the
%   Classical Dickey-Fuller Limits, with an Extension to Predictive
%   Regressions," working paper, 2026, SSRN
%   https://doi.org/10.2139/ssrn.7725619
%   (the classical cases: the line and the conditional integral, regions of
%   the plane and the applications).
%
% Model: y_t = alpha + delta*t + phi*y_{t-1} + sigma*e_t, t = 1..n, e_t i.i.d.
% N(0,1), no drift, phi = 1 + c/n, and t the least squares t-ratio of the
% hypothesis phi = 1 + c0/n (c0 = 0: the Dickey-Fuller tests of phi = 1) from
% the regression of y_t on y_{t-1} and the deterministic terms.  As n -> Inf,
% t => (U - c0 V)/sqrt(V), U = int J~ dJ, V = int J~^2, J the Ornstein-
% Uhlenbeck process dJ = cJ dr + dW started at g0 = y_0/(sigma sqrt(n)), J~
% its residual on the deterministic terms.  Seven cases, selected by a
% two-letter code (D: deterministic, i.e. fixed, start; S: stationary start):
%   'DK'  regression of y_t on y_{t-1}          (tau),      start g0 (opts.g0)
%   'DU'  regression on 1 and y_{t-1}            (tau_mu),   start g0
%   'DT'  regression on 1, t and y_{t-1}         (tau_tau),  start g0
%   'SK', 'SU', 'ST'  the same regressions with y_0 from the stationary
%         distribution, J(0) ~ N(0, -1/(2c)), c <= -1e-4
%   'DG'  the GLS-detrended trend case of Elliott, Rothenberg and Stock
%         (cbar = -13.5), zero start: the DF-GLS tests
% The default start is g0 = 0, the standard local-to-unity setting.
%
% Limiting distribution, quantiles and moments of t
%   ltratio_cdf   - distribution function P[t <= x]
%   ltratio_pdf   - density of t
%   ltratio_icdf  - quantiles (asymptotic critical values) of t
%   ltratio_mom   - moments E[t^j], j = 1..p
%   ltratio_cdf, ltratio_pdf, ltratio_icdf (and dfdet_cdf, dfdet_pdf,
%   dfdet_icdf for any design) compute by one method, the formula along
%   parabolas of the lead paper's inversion formula (dfdet_par), for every
%   case, design, c <= 12 (c <= 4 with a fixed start) and c0; options c0 (the
%   local null value, 0), g0 (fixed start, 0), vol (volpath), rho (a normal component, by the same
%   formula with the shift of the argument wherever it covers the law, dfdet_cov), verified (false: one evaluation; true: every value a second time
%   by the old checked engines; where they differ by more than vtol, 1e-9,
%   NaN with a warning).  The options method and engine were removed (an error names
%   them); the classical programs' representations, their router and their
%   options remain in ltratio_cdf_old, ltratio_pdf_old, ltratio_icdf_old.
%   The cases are DK, DU, DT (zero or fixed start), SK, SU, ST (stationary
%   start) and DG (the GLS-detrended trend case of Elliott, Rothenberg and
%   Stock, cbar = -13.5: zero start, line integral only, no moments).
%   ltratio_cdf_old, ltratio_pdf_old, ltratio_icdf_old - the functions of
%                   version 0.5.0 (opts.method: 'auto', the fastest exact
%                   representation that one evaluation gives to well below 1e-5,
%                   ltratio_method; 'single' (or 'line') and 'double' (or
%                   'conditional') the line and the conditional integral;
%                   'contour' the contour integral for a fixed start in cases
%                   DU, DT; opts.engine and the router of the two engines;
%                   verified with error estimates and fallbacks), kept for the
%                   functions of the companion paper, for verified = true and
%                   for the values the formula hands on
%   ltratio_method - the automatic choice of the representation (ltratio_cdf_old)
%   ltratio_brittle - the warning of the one-evaluation default in a brittle regime
%   ltratio_rules - the rules of one evaluation of the contour and the conditional integral (November 2026)
%   ltratio_switch - the switches of the quantile searches (the start from jets, F and f from one pass), of the hand-over
%                   to the MEX file and of the fast route of the formula along parabolas
%   ltratio_rangecheck - the final check of a distribution function (an error outside [0, 1] by more than 1e-8)
%
% The line integral representation (the inversion in the argument of U is
% explicit and one integral along the line Re t = tau remains)
%   dfx_core      - the engine: the transforms Phi_x(t), their partition into
%                   a smooth and an oscillating part, the trapezoidal and
%                   Filon rules on the line, the saddle factor for c > 0, the
%                   kernel along the parabola for c0 ~= 0, the moments
%   dfx_cdf, dfx_pdf, dfx_quantile, dfx_moments, dfx_tstar
%                 - front ends of dfx_core by model number (1, 2, 3 = K, U, T)
%                   and opts.start ('zero' or 'stationary'); a MATLAB port of
%                   the Julia implementation DFExact.jl
%   dfx_series    - Taylor coefficients of the determinants for the port
%   dfx_test      - the port against the stored reference values of DFExact.jl
%
% The conditional integral representation (the inner inversion in the
% argument of V along a path through a saddle point, the outer integral
% over V)
%   tr_limdist    - distribution function and density: the probability of a
%                   region of the plane in case DK (zero or fixed start; the
%                   inner probability is an error function), the form for
%                   the t-ratio with a zero or a stationary start in the
%                   other cases (closed-form Bessel integrands), the
%                   probability of a region with the noncentral probability
%                   for a fixed start in cases DU, DT
%   tr_limmom     - moments of the limit (any c, c0, start) as one-dimensional
%                   integrals of the moment generating function
%   tr_cflim      - the joint moment generating function of (U, V) with a
%                   zero start (the Nabeya-Tanaka determinants),
%                   its roots in the argument of U and its Girsanov forms
%   tr_nsstart    - the initial-value term of a fixed start in closed form
%                   (Nabeya and Sorensen's determinants in
%                   cases DU, DT; the Riccati solution in case DK)
%   tr_jbstart    - the tilted law of J(1) given the start, case DK
%   nt_series     - Taylor coefficients of the Nabeya-Tanaka determinants
%                   (generated by gen_series.py, Python with sympy)
%   faddeeva      - the Faddeeva function (complex error function)
%
% The contour integral representation (the inversion formula on paths
% around the singularities of the moment generating function, with the
% integral over v in closed form, the line in the argument of U replaced
% by two U-shaped paths around the roots of D(., t) and the line in t by a hyperbola: a double
% integral with an explicit integrand; a fixed start in cases DU, DT)
%   tr_contour    - distribution function and density (one evaluation; with
%                   opts.verified an error estimate from two evaluations on
%                   different paths with different rules, refined together; a port of tr_contour
%                   of julia/DFExact.jl; the roots and P(t) from dfx_core)
%
% The applications (local power, confidence sets and the weighted-average-power
% test in the companion paper; the same functions with the same arguments as in the
% Julia engine julia/DFExact.jl, with a zero or a stationary start as stated)
%   adfmax_cdf, adfmax_pdf, adfmax_icdf
%                 - the ADFmax test of Leybourne (1995), the larger of the
%                   forward and the reversed t-ratio: distribution function,
%                   density and quantiles of its limit (|R| - 1/2)/sqrt(V),
%                   cases DU, DT (zero start) and SU, ST (stationary start)
%   adfmax_dist   - argument checks of adfmax_cdf and adfmax_pdf
%   tr_adfmax     - the engine: the conditional integral over the region
%                   |R| <= 1/2 + x sqrt(V)
%   coef_cdf, coef_icdf, coef_pdf, coef_mom
%                 - the coefficient statistic n(phi^ - phi_0), whose limit
%                   is (U - c0 V)/V: distribution function, quantiles,
%                   density and moments (by default the single inversion
%                   and the jets of Bao and Kan, below)
%   ltratio_region - the probability of a region {U <= g(V)} of the plane,
%                   case DK, zero start: a line, the parabola of the t-ratio,
%                   the boundary of the weighted-average-power test of
%                   the companion paper, or any function g
%   tr_region     - its engine (the conditional integral with the boundary
%                   a(V) = 1/2 + g(V))
%   ltratio_lincdf - the distribution of the linear form U - aV, or of V,
%                   case DK or the GLS trend case DG (inversion formula;
%                   for small |a| and c > 0 a conditional integral)
%   tr_gilpelaez  - its engine (Gil-Pelaez)
%   tr_linexact   - its route where the inversion is not trusted: the region
%                   {U <= aV + b} (case DK), tr_lincond (case DG)
%   tr_lincond    - the conditional integral given R = U + 1/2
%   power_envelope - the asymptotic power envelope of Elliott, Rothenberg and
%                   Stock (1996), case DK (= DU) or DG
%   ltratio_bisect - bisection (as ltratio_bisect of julia/DFExact.jl)
%   gls_parts, lam_gls - the GLS-detrended trend case at a given cbar
%
% The general engine (any deterministic terms: polynomial trends of any order, breaks in level and slope at
% several known dates, smooth functions of t/n; the joint moment generating function of U and V through a small
% determinant, its roots in the argument of U followed along an outer contour in t, and the inversion on paths
% around the roots, a double integral of functions in closed form; a port of the Julia engine DFLimit.DFDet)
%   dfdet_trend, dfdet_perron, dfdet_fdesign, dfdet_ltrend, dfdet_design_from_matrix, dfdet_detrend_first, dfdet_weight_first, dfdet_determ
%                 - the designs: polynomial trends, Perron's models A, B, C with one or several breaks, regressors
%                   given by a function (Chebyshev interpolants per piece), the orthonormal Legendre trend, the
%                   design of a regressor matrix (its breaks detected), the statistic that detrends first, GLS
%                   detrending with the first observation weighted (Elliott, 1999), and any piecewise polynomial
%                   regressors
%   dfdet_jumps   - the breaks at which a design jumps (the regressors discontinuous there; the engine's rule, a
%                   difference above 1e-12 between the pieces), as against kinks and computational breaks
%   dfdet_cdf, dfdet_pdf, dfdet_icdf, dfdet_mom
%                 - distribution function, density, quantiles and moments of the limiting t-ratio for a design
%                   (options c0, start 'zero', 'fixed' with g0, 'stationary', gls = cbar for GLS detrending,
%                   vol, rho, verified); the first three by the formula along parabolas (dfdet_par), c <= 12
%                   (c <= 4 with a fixed start)
%   dfdet_cdf_each, dfdet_icdf_each
%                 - the distribution function and the quantiles for many laws in one call: x (or p), D, c, c0, g0, gls and
%                   vol one value for all laws or a list with an element a law (a power curve, the p-values of many
%                   series each with its own variance path)
%   dfdet_par     - the formula along parabolas: the characteristic function of (U, V) integrated along the
%                   parabolas w = omega u^2 - c0 u, tabulated once for a law in log|omega| (Filon panels in z,
%                   lazy Chebyshev tables, on the side where the parabola turns the split by a ray from the turn), a value one integral
%                   of a fixed kernel in y; the checks, the cache of eight laws (dfdet_cache('clear')), verified
%                   and what follows where its guard trips (a table unresolved, or with a fixed start the nodes'
%                   checks of the transform failed): the old engines' value, or NaN with a fixed start or under
%                   regimes, with a warning (a port of
%                   src/DFPar.jl of DFLimit.jl); a normal component by the shift of the argument (the
%                   transform on the line Im omega = (1 - rho^2)/(2 rho^2) as the Poisson average of the law's
%                   real-axis table; dfdet_par('shift', ...), the cache of eight shifted laws)
%   dfdet_cdf_old, dfdet_pdf_old, dfdet_icdf_old - the general engine's inversion on paths as in version 0.5.0
%                   (method 'auto' or 'paths', the rules of one evaluation, opts.rule, phi, hfac, ...), kept for
%                   the other functions, a normal component (whose default is the shift of the argument on the
%                   formula, dfdet_cov), verified = true and the values handed on
%   dfdet_method  - the option method of dfdet_cdf_old, dfdet_pdf_old, dfdet_icdf_old (the inversion on paths;
%                   why the line integral of the C engine is not ported to these programs)
%   dfdet_coef_cdf, dfdet_coef_pdf, dfdet_coef_icdf - the coefficient statistic
%   dfdet_lin_cdf, dfdet_lin_pdf, dfdet_lin_icdf - the linear form U - aV
%   dfdet_v_cdf, dfdet_v_pdf - the denominator V
%   dfdet_adfmax_cdf, dfdet_adfmax_pdf, dfdet_adfmax_icdf - ADFmax
%   dfdet_power_envelope, dfdet_local_power, dfdet_region - the envelope (no deterministic terms, intercept,
%                   linear trend), local power of the left-tailed tests, regions bounded by lines and parabolas
%   pt_cdf, pt_pdf, pt_quantile, pt_power, pt_envelope
%                 - the point-optimal statistic of Elliott, Rothenberg and Stock and the Gaussian power envelope
%                   for any design, and with dfdet_weight_first(D) those of Elliott (1999) under a stationary
%                   start (one inversion of its characteristic function: by default up to c = 4 the
%                   single inversion of Bao and Kan with the branch from the pivots, dfdet_kan; opts.method 'grid'
%                   the fixed grid of Gil-Pelaez, dfdet_qgrid)
%   dfdet_kan     - the general engine's transform with the branch of the square root of its determinant from the
%                   pivots of the precision matrix, and the single inversion of the point-optimal statistic
%   dfdet_ptmethod - the option method of the point-optimal functions
%   lm_cdf, lm_quantile, lm_power - the LM statistic (Schmidt and Phillips; with breaks, Lee and Strazicich)
%   mza_cdf, mza_quantile, msb_cdf, msb_quantile - MZ_alpha and MSB of Ng and Perron with GLS detrending
%
% The extensions of the limit (the general engine; the options vol and rho of dfdet_cdf, dfdet_pdf, dfdet_icdf,
% ltratio_cdf, ltratio_pdf, ltratio_icdf)
%   volpath       - volatility (and persistence) regimes between known dates: opts.vol, with c a number or a
%                   vector of one value per regime (every c in [-480, 0]; least squares or GLS detrending, the
%                   statistic that detrends first, a zero, a stationary, that of the first regime, or a fixed
%                   start, this by the formula along parabolas alone; the volatility
%                   transform, from six regimes on by two sweeps over the regimes, at a cost linear in their
%                   number, dfdet_step)
%   variance_profile - the variance profile of a series estimated with one regime per observation, as a
%                   volatility path: the p-value of the t-ratio when the variance changes in an unknown way
%                   (the lead paper's proposition "An estimated variance path"; residuals 'null', the unit
%                   root imposed, or 'level')
%   cadf_c0, predictive_c0 - the local null values of the covariate-augmented t-ratio of Hansen (1995) and of
%                   the t-ratio of the slope in a predictive regression, with opts.rho: the limit
%                   rho tau_c0 + sqrt(1 - rho^2) Z (opts.method 'auto', 'shift', 'lines' or 'mixture'; 'auto'
%                   takes the shift of the argument, the formula along parabolas at x/rho with the transform
%                   on the line Im omega = (1 - rho^2)/(2 rho^2), wherever it covers the law: c from -550 to
%                   12, to 4 with a fixed start)
%   hegy_t3_cdf, hegy_t3_pdf, hegy_t3_quantile - the first seasonal t-ratio of Hylleberg, Engle, Granger and
%                   Yoo at a harmonic frequency, any design (the sum of the residues on the outer contour)
%   dfdet_vol, dfdet_cov, dfdet_t3, dfdet_ext, ltratio_ext - their engines and dispatch
%   dfdet_tree    - the transform at imaginary arguments, all of them at once, by blocks of regimes that are merged
%                   beforehand: dfdet_par takes its grid from it (ltratio_switch('fast',false): one evaluation of
%                   dfdet_mgf a node, for comparison)
%   dfdet_classic, dfdet_classic_coefs - the three laws of the t-ratio without a parameter (no deterministic terms,
%                   an intercept, a linear trend; c = c0 = 0) from fixed polynomials (opts.shortcuts = false or
%                   ltratio_switch('shortcuts',false): from the formula)
%   dfdet_step    - the transform under regimes by two sweeps (the backward and the forward solution of the
%                   paper's differential equation, the covariance kernel as their Green's function), taken from
%                   six regimes on (dfdet_step('min')): a path with one regime per observation is practical
%   ext_test      - the extensions against the Julia engine (validation/ext_ref.txt; the regimes by two
%                   sweeps and the variance profile, validation/step_ref.txt) and the MEX file
%   start_test    - the starts of the three t-ratios with and without regimes, the first observation weighted and
%                   the point-optimal statistic under a stationary start (validation/start_ref.txt)
%   farstart_test - fixed starts near zero and far from it against values computed apart from the programs
%                   (validation/farstart_ref.txt), the cases that return NaN, and the transform under regimes
%   spans_test    - the law depends on the span of the trend functions alone: polynomial trends of high order
%                   (validation/spans_ref.txt), dependent and nearly dependent trend functions
%   nodes_test    - the merged blocks above the unit root and for many trend functions, and the side on which the
%                   parabola turns, against the Julia package (validation/nodes_ref.txt)
%   startgrid_test - fixed starts above the unit root and with a large c0, and the laws without a value
%                   (validation/startgrid_ref.txt)
%   dfdet_prep    - the prepared design: the functionals ell, the matrices A, B of U + 1/2 and V - int J^2, the
%                   roots and their signs (least squares, GLS, the point-optimal and the LM statistics)
%   dfdet_model, dfdet_startmodel - the design with its start (the shift of the fixed start, the extended
%                   matrices of the stationary start), cached
%   dfdet_gls     - GLS detrending: its directions and matrices, how the trend functions meet the origin, and the
%                   matrices of the starts that are not zero
%   dfdet_span    - the span of the trend functions from the singular values of their coefficients: an orthonormal
%                   basis, and the design in such a basis where its trend functions are ill conditioned
%   dfdet_gram, dfdet_span_has_constant - the Gram matrix of piecewise polynomials, and whether a constant lies in
%                   the span of a design
%   dfdet_sigma   - the covariance Sigma(theta) of ell under the tilted Ornstein-Uhlenbeck law
%   dfdet_mgf, dfdet_dval, dfdet_logmgf, dfdet_fixe1 - the joint moment generating function: log D_V(t), the
%                   roots, the data of the fixed start, the determinant, its value at points (s, t)
%   dfdet_tstar   - t_*, the first zero of D_V
%   dfdet_cpath   - the outer contour (hyperbola or vertical line) with the roots and log P continued along it
%   dfdet_contour - the U-shapes around the root groups, the closed-form v-kernels, the outer sum, Filon's
%                   rule on the line
%   dfdet_verify  - the checked computation (opts.verified)
%   dfdet_rules   - the rules of one evaluation of the inversion on paths by regions (opts.rule; November 2026)
%   dfdet_farwarn - the warning of the brittle region far above the unit root (c > 5.5)
%   dfdet_dist, dfdet_stat, dfdet_args, dfdet_xspec, dfdet_qgrid, dfdet_ptf, dfdet_lmpath, dfdet_newton,
%   dfdet_cache, dfdet_key, dfdet_peval, dfdet_msg - dispatch, argument checks, parabola terms, the grid of the
%                   point-optimal statistic and its inversion at a point, the path of the LM statistic's V, the
%                   safeguarded Newton's method, the caches, helpers
%   dfdet_make_paths - the path tables dfdet_paths.mat of cases DK, DU, DT at the unit root (from the tables of
%                   the Julia package)
%
% The devices of Bao and Kan (Yong Bao and Raymond Kan, "Exact Finite-Sample Distribution and Moments of the
% Least Squares Estimator in First-Order Autoregressions: O(1) Algorithms"): the joint characteristic function of
% the limit pair of the six classical cases in closed forms free of cancellation on both sides of the unit root,
% with the branch of the square root fixed at each point, in Taylor-mode arithmetic (jets); a statistic that
% rejects on a half-plane by one inversion along a ray, adaptive quadrature over decades with the tail completed by
% repeated integration by parts from a jet of order eight; the moments from one jet per node.  The default of
% coef_cdf, coef_icdf, coef_pdf, coef_mom (the six cases up to c = 20), ltratio_lincdf (case DK for a ~= 0 and
% -100 <= c <= 4, the other classical cases through their designs up to c = 2), power_envelope (case DK, c <=
% -1e-4) and ltratio_mom (the six cases up to c = 20), with opts.method 'inversion' ('jets'), 'engine' (the
% computation of before), opts.tol, opts.verified and the error estimates as a second output; the same rules as the
% Julia package and the C router.  The engines' P(t), M0(t) and roots take their branches at each point too
% (dfx_core('tparts')).
%   kan_core      - the transform, the jets, the single inversion, the density of a ratio, the moments, the
%                   closed form at zero, the adaptive Gauss-Kronrod quadrature (the algorithm of QuadGK.jl)
%   kan_route     - the rules of the single inversion in the user-level routines
%
% The two engines.  (ltratio_cdf, ltratio_pdf, ltratio_icdf compute by the formula along parabolas and take no
% opts.engine; what follows applies to ltratio_cdf_old, ltratio_pdf_old, ltratio_icdf_old and to the other
% routines.)  The user-level routines ltratio_cdf_old, ltratio_pdf_old, ltratio_icdf_old, ltratio_mom, coef_cdf,
% coef_icdf, coef_pdf, adfmax_cdf, adfmax_pdf, adfmax_icdf, ltratio_lincdf, power_envelope and ltratio_region take
% opts.engine: 'classical' (the programs above), 'general' (the general engine) or 'auto' (the default: the
% engine of ltratio_engine, by the timings of the two MATLAB engines), and a design of the general engine in
% place of the case (a classical design is its case; any other goes to the general engine).  With the folder of
% the MEX file of the C engine ahead of these programs on the path, a call with a design or a case string
% ('auto' by default for both) without options of the MATLAB engines goes to the C router instead (its rule, both
% engines in C: ltratio_croute).  Where the rule takes the general engine for a case string the two engines agree
% to about 1e-9; opts.engine = 'classical' gives the classical programs.
%   ltratio_engine - the rule of opts.engine = 'auto'
%   ltratio_croute - the hand-over to the C router of the MEX file
%   ltratio_spec, ltratio_route - the design, start and case of a computation; helpers of the router
%
% Validation
%   kan_test      - the devices of Bao and Kan (kan_core, dfdet_kan, the user-level routines with their defaults,
%                   the point-optimal statistic, the branch at the point of dfx_core) against the values of the
%                   Julia package (validation/kan_ref.txt, the file c/test/kan_ref.txt of the C engine's test)
%   par_test      - the formula along parabolas (dfdet_par and the six functions on it) against the Julia
%                   package (validation/par_ref.txt, written by validation/par_ref.jl from DFLimit.jl,
%                   version 0.6.0), Psi itself, the refusals and the behaviour of the Julia tests; the
%                   reference values of dfdet_test and ext_test by the new functions; and a normal component by
%                   the shift of the argument (validation/shift_ref.txt, written by validation/shift_ref.jl)
%   fast_test     - the fast route of the formula along parabolas (dfdet_tree, ltratio_switch('fast')) against the
%                   route before it, law by law, dfdet_cdf_each, dfdet_icdf_each and dfdet_classic
%   dfdet_test    - the general engine and the router against the Julia engine DFLimit.DFDet
%                   (validation/det_ref.txt, written by validation/det_ref.jl), with a failure count
%   ltratio_test  - validation suite with a failure count: the two
%                   representations against each other over the six cases,
%                   both sides of the unit root and the local null value;
%                   exact values (P[tau <= 0] in closed form, P[tau_mu <= 0]
%                   from the coefficient statistic, a one-dimensional
%                   inversion at c0 ~= 0, the asymptotic critical values of
%                   MacKinnon); the initial observation (continuity at a
%                   zero start, the stationary start as the Gauss-Hermite
%                   average over a fixed start, the closed-form noncentral
%                   probability in case DK, the rank-two structure of the
%                   initial-value term); moments (Nabeya's values, the two
%                   moment routines, the integral of the density); the
%                   density against differences of the distribution function;
%                   argument checks; the applications against the Julia
%                   engine; the contour integral against the Julia engine
%                   (a fixed start in cases DU, DT); the default against
%                   verified and the warnings.  About seven minutes (35 s on
%                   the MEX drop-ins).
%   validation/   - the script behind the accuracy tables of earlier versions of the Supplementary Material,
%                   the timings behind the automatic choice of the representation and the reference
%                   values of dfx_test; the reference values of dfdet_test (det_ref.jl, det_ref.txt) and the
%                   timings behind the choice of engine (engine_table_matlab.m, engine_table_matlab.txt); the
%                   reference values of par_test (par_ref.jl, par_ref.txt; shift_ref.jl, shift_ref.txt for a
%                   normal component) and the timings of the formula
%                   along parabolas against the old route (par_timing.m, par_timing.txt) and of its turning side
%                   against the windowed split of the first port (turn_timing.m, turn_timing.txt), and of the laws
%                   that were handed to the old engines before (open_timing.m, open_timing.txt; nohand_timing.m,
%                   nohand_timing.txt)
%
% Reproduction of the companion paper: not part of this package.  Its replication
% package has the scripts that recompute its tables, the numbers it quotes and
% the data of its figures on these programs (ltratio_paper.m, with
% mackinnon94_p.m) and on the Julia package DFLimit.jl.
%
% Example
%   ltratio_icdf([0.01 0.05 0.10],'DU')              % asymptotic critical values of tau_mu
%   ltratio_cdf(-2.86157,'DU',-5)                    % limiting power of the 5% test at c = -5
%   ltratio_cdf(-2.86157,'SU',-5)                    % the same with a stationary start
%   ltratio_cdf(-2.86157,'DU',-5,struct('g0',1.5))   % fixed start y_0 = 1.5 sigma sqrt(n)
%   ltratio_cdf(0,'DK',2,struct('c0',2))             % t-ratio centered at the true value
%   ltratio_mom(4,'DT')                              % first four moments of tau_tau
%   adfmax_icdf(0.05,'DU')                           % 5% critical value of ADFmax with a constant
%   coef_cdf(-14.0936,'DU',-10)                      % power of the 5% coefficient test at c = -10
%   coef_mom(1,'DK')                                 % -1.7814: the mean of n(phi^ - 1) at the unit root
%   dfdet_icdf(0.05,dfdet_perron('C',0.3))           % 5% critical value with a break in level and slope at 0.3
%   dfdet_cdf(-3.5,dfdet_perron('C',0.3),-10)        % its power at c = -10
%   ltratio_cdf_old(-2,'DU',-5,struct('method','double')) % case DU by the conditional integral (version 0.5.0)
%
% Requirements.  Base MATLAB (R2019b or later); runs on GNU Octave (tested
% with Octave 8), more slowly.
%
% License: MIT (see LICENSE).  Please cite the lead paper when using the
% programs, and the companion paper as well where you use the representations
% of the classical cases.
