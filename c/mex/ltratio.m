function varargout = ltratio(what,varargin)
%LTRATIO  The limiting Dickey-Fuller t-ratio distributions from the C engine (MEX file LTRATIO_MEX), self-contained.
%
%   F = LTRATIO('cdf',x,cas,c,opts)    P[t <= x]     (LTRATIO_CDF of the MATLAB programs)
%   f = LTRATIO('pdf',x,cas,c,opts)    density       (LTRATIO_PDF)
%   q = LTRATIO('icdf',p,cas,c,opts)   quantiles     (LTRATIO_ICDF)
%   [v,info] = LTRATIO('cdf'|'pdf'|'icdf',...)  info.method ('parabola'), info.nhanded (the values the guard refused:
%                                      from the old engines, or NaN), info.time; for 'icdf' also info.F (the distribution function
%                                      at q) and info.conv (|F - p| < 1e-6)
%   F = LTRATIO('cdf_old',x,cas,c,opts), f = LTRATIO('pdf_old',...), q = LTRATIO('icdf_old',...)   the old computation
%                                      (LTRATIO_CDF_OLD, LTRATIO_PDF_OLD, LTRATIO_ICDF_OLD): the representations of the
%                                      classical engine and the router over the two engines, with opts.method and
%                                      opts.engine (below)
%   m = LTRATIO('mom',p,cas,c,opts)    moments 1..p
%   P = LTRATIO('lincdf',b,a,cas,c,opts)   P[U - aV <= b], cases 'DK' and 'DG' (a = NaN: P[V <= b], case DK), or a design
%   P = LTRATIO('envelope',c,cas,opts)     the power envelope of Elliott, Rothenberg and Stock, cases 'DK' ('DU') and 'DG'
%   F = LTRATIO('coefcdf',y,cas,c,opts)    the coefficient statistic n(phi^ - phi0): distribution function, also
%   f = LTRATIO('coefpdf',y,cas,c,opts)    the density, the quantiles (opts.tol, 1e-9) and the moments 1..p (cas a
%   y = LTRATIO('coeficdf',p,cas,c,opts)   case or a design)
%   m = LTRATIO('coefmom',p,cas,c,opts)
%   [v,err] = LTRATIO(...)              the error estimates of the single inversion of Bao and Kan (coefcdf, coefpdf,
%                                      coeficdf, coefmom, mom, lincdf, envelope; NaN where the engines computed)
%   n = LTRATIO('threads'[,n])         the number of threads (sets it with n); by default all processors, on Windows at most 64
%   on = LTRATIO('shortcuts'[,on])     1 (the default): fixed coefficients for the three laws without a parameter and
%                                      polynomials fitted to the values for calls with many arguments; 0: every value by
%                                      the method.  With on: sets it, and returns the setting before; the field
%                                      shortcuts of opts (true, false) says it for one call
%   LTRATIO('clear')                   empties the caches of the engine (the laws of the formula along parabolas, eight,
%                                      among them; DFDET_CACHE('clear') of the MATLAB programs)
%   n = LTRATIO('handed',cas,c,opts)   the values that the cached law of (cas, c, opts) has refused so far (from the old
%                                      engines, or NaN: the guard, below; -1 where the law is not in the cache)
%   v = LTRATIO('switch',name[,v])     the switches of the quantile searches: 'mom_start' (the start from the moments
%                                      from jets of Bao and Kan) and 'dist2' (F and f from one pass of the general
%                                      engine's paths where the rule gives a Newton step's point to it); 1 (on, the
%                                      default) or 0 (the computation of before), set with v; 'step_min', the number of
%                                      regimes from which a volatility path takes the transform by two sweeps, whose
%                                      cost is linear in the number of regimes (6; Inf turns it off, 2 takes it always)
%   V = LTRATIO('profile',y,D,lags,residuals)   the variance profile of the series y for the design D, one regime per
%                                      observation, as a volatility path for opts.vol (the fields breaks and omega,
%                                      and lam, om as VOLPATH has them): the squared residuals of the differences on the
%                                      differenced trend functions and then on their own lags lags (residuals 'null',
%                                      the default, the unit root imposed; 'level' those of the regression with the
%                                      lagged level), the estimator of the lead paper's proposition "An estimated
%                                      variance path"; VARIANCE_PROFILE of the MATLAB programs, the same rule
%   D = LTRATIO('design',kind,...)     a design of the general engine (any deterministic terms): kind 'trend' p,
%                                      'perron' model lam ('A', 'B', 'C', breaks lam), 'ltrend' p, 'matrix' X [TB],
%                                      'first' D (the statistic that detrends first), 'weight' D (GLS
%                                      detrending with the first observation weighted, Elliott, 1999: with
%                                      opts.gls = cbar), 'fun' f K [breaks]
%   lam = LTRATIO('jumps',D)           the breaks at which the design D jumps, the regressors discontinuous there (a
%                                      row, increasing, empty if none; the others are kinks or computational breaks),
%                                      by the engine's rule: the polynomials of the two pieces differ at the break by
%                                      more than 1e-12 for some regressor (dfl_design_jumps; DFDET_JUMPS of the MATLAB
%                                      programs)
%   F = LTRATIO(what,x,D,c,opts)       with a design D in place of the case (opts.start 'zero', 'fixed' (with
%                                      opts.g0), 'stationary'; opts.gls = cbar for GLS detrending): cdf, pdf, icdf by
%                                      the formula along parabolas as for a case; mom, and cdf_old, pdf_old, icdf_old, by
%                                      the router over the two engines (opts.engine 'auto', the default, 'classical'
%                                      or 'general'; opts.method 'auto', 'line' (the line integral with the explicit
%                                      kernel: for a design that is a classical case the classical one) or 'paths' (the
%                                      general engine's inversion on paths around the roots))
%   v = LTRATIO('det',fn,D,args...,opts)  the general engine's functions (fn as in LTRATIO_MEX('det', ...): coefcdf,
%                                      coefpdf, coeficdf, lincdf, linpdf, linicdf, adfcdf, adfpdf, adficdf, power,
%                                      envelope, ptcdf, ptpdf, pticdf, ptpower, ptenvelope, coefgp (coef_cdf_gp),
%                                      lmcdf, lmicdf, mzacdf, mzaicdf, msbcdf, msbicdf, and cdf, pdf, icdf (the formula
%                                      along parabolas, dfl_det_dist, dfl_det_quantile: opts.method, opts.rule,
%                                      opts.hfac, opts.n, opts.ntail are refused, rule and hfac allowed with
%                                      verified), cdf_old, pdf_old, icdf_old (the old functions dfl_det_dist_old,
%                                      dfl_det_quantile_old) and mom, without the router; the point-optimal functions
%                                      and coefgp take method (0 automatic: the
%                                      single inversion of Bao and Kan up to c = 4, 5 for coefgp; 5 the inversion, 7 the
%                                      fixed grid), tol, N, umax after their arguments, and return the error estimates
%                                      as a second output; opts.rule the rule of one evaluation of the old functions'
%                                      paths, 'auto' (the default), 'present' (the rule before November 2026), 'thin',
%                                      'inner', 'outer', 'fine', 'finestep', and opts.hfac, opts.n, opts.ntail, which
%                                      override it; t3cdf, t3pdf (x c), t3icdf (p c x0 tol): the first seasonal
%                                      t-ratio of Hylleberg, Engle, Granger and Yoo, any design, with opts.c0, opts.vol)
%   The extensions of the limit (cdf, pdf, icdf with a case or a design, their _old forms, and 'det'): opts.vol a
%   volatility path, a structure with the fields breaks (the regime boundaries in (0, 1)) and omega (the standard
%   deviations; VOLPATH of the MATLAB programs makes one), c then a number or a vector of one value per regime (cdf,
%   pdf, icdf: every c at most 12; the _old forms: every c in [-480, 0], opts.method 'auto' or 'paths'); opts.gls, a
%   design that detrends first and the stationary start, cases SU, ST and opts.start = 'stationary', as without it, the
%   stationary start being that of the first regime, which needs c < 0 there; a fixed start, g0 ~= 0, with more
%   than one regime by cdf, pdf, icdf alone (the _old forms and verified refuse it); opts.rho a normal component, the limit rho tau_c0 + sqrt(1 - rho^2) Z of the
%   covariate-augmented t-ratio (c0 = CADF_C0(c, rho, R)) and of the predictive regression (c0 = PREDICTIVE_C0(c, rho,
%   b)), rho in [-1, 1] (cdf, pdf, icdf with opts.rho ~= 1 are their _old forms, with every option of these,
%   opts.method 'auto', 'shift', 'lines' or 'mixture'; 'auto' takes the shift of the argument, the formula along
%   parabolas at x/rho with the transform on the line Im omega = (1 - rho^2)/(2 rho^2), wherever it covers the law: c
%   from -550 to 12, to 4 with a fixed start), by the general engine for the case or the design (opts.engine =
%   'classical' refuses them).
%
%   The t-ratio's distribution: 'cdf', 'pdf' and 'icdf' compute by one method for every case and design, every c and
%   c0, start, GLS detrending, the statistic that detrends first and a volatility path with a scalar or a vector c, the
%   formula along parabolas (dfl_det_dist and dfl_det_quantile of the C engine, a port of DFPar.jl of DFLimit.jl; DFDET_PAR
%   of the MATLAB programs), with the arguments and options of LTRATIO_CDF, LTRATIO_PDF and LTRATIO_ICDF of the MATLAB
%   programs: cas a case string (below; its start and detrending are in its code, so opts.start and opts.gls are refused,
%   and g0 ~= 0 outside cases DK, DU, DT) or a design, c (0) at most 12 (beyond, the transform is not resolved in double
%   precision: an error; with a fixed start, g0 ~= 0, at most 4: beyond, the table is not resolved for g0 of order one)
%   and at least -550, and opts with the fields c0 (0), g0 (0), start and gls (a design), vol, verified (false; true: every value a second time by the old
%   checked engines, the classical engine with verified = 1 for a classical case without vol, the general engine's
%   checked inversion on paths otherwise: the formula's values where the two agree within vtol, 1e-9, the density
%   relative to max(1, f); NaN with the warning dfdet:verified where they differ by more or the second evaluation has no
%   value, and NaN for a quantile whose check fails; an error where the old engines refuse the case; with
%   it phi, hfac and rule, the rules of the old inversion on paths, are allowed), vtol, rho (1), and for 'icdf' x0 (-1.5,
%   the start of a bracket by doubling steps, then Newton's method safeguarded by bisection) and tol (1e-11, |dx| <
%   tol max(1, |x|)).  The options method and engine were removed (an error names them, unless opts.rho ~= 1); other
%   options are refused.  Where the method leaves its table of Psi unresolved (c0 near c above the unit root without
%   deterministic terms), the value is taken from the old engines by a fixed rule
%   (the classical engine for a classical case, the general engine's inversion on paths otherwise), with the warning
%   dfdet:parabola; with a fixed start or under regimes it is NaN, with the same warning.
%   The laws built are cached (eight; LTRATIO('clear') empties the cache); a vector of 16 points or more is spread over the threads.  Non-finite x: 0 at -Inf, 1 (cdf) or 0 (pdf) at Inf, NaN at NaN.
%
%   The old computation ('cdf_old', 'pdf_old', 'icdf_old', and 'mom'), with the arguments of LTRATIO_CDF_OLD,
%   LTRATIO_PDF_OLD, LTRATIO_ICDF_OLD and LTRATIO_MOM of the MATLAB programs: cas is
%   'DK', 'DU', 'DT', 'SK', 'SU', 'ST' or 'DG' (the GLS-detrended trend case: zero start, the line integral only, no
%   moments), c defaults to 0 (at least -550), opts is a structure with the fields c0 (0), g0 (0), engine ('auto', the
%   default: the router over the two engines; 'classical', 'general'), method
%   ('auto', the default: the faster representation at each x, the contour integral with a fixed start g0 ~= 0 in
%   cases DU, DT (a point it flags gets the conditional integral's value, and the line integral's where that is
%   flagged too), the line integral at c0 = 0, with a fixed start in case DK and with c0 > 0 at x >= 0, the
%   conditional integral otherwise with c0 ~= 0, and for the values below 1e-3 of the line and the contour integral;
%   'single' or 'line', the line integral representation; 'double' or 'conditional', the conditional integral
%   representation; 'contour', the contour integral representation, a double integral with an explicit integrand,
%   for a fixed start g0 ~= 0 in cases DU, DT only)
%   and, for 'icdf_old', tol (1e-10).  The coefficient statistic, 'mom', 'lincdf' and 'envelope' take by default the
%   devices of Yong Bao and Raymond Kan, "Exact Finite-Sample Distribution and Moments of the Least Squares Estimator in
%   First-Order Autoregressions: O(1) Algorithms" in the six classical cases where they are checked (one inversion of the
%   closed-form characteristic function along the ray of the half-plane; the moments from one jet per node; see the
%   README): opts.method 'auto' (the default), 'inversion' ('jets' for the moments) forces them, 'engine' the engines'
%   computation of before (and for 'coefcdf', 'coeficdf' the t-ratio's representations); opts.tol their tolerance (1e-12;
%   for the moments 1e-10 relative), opts.verified recomputes by the engines the values whose estimate exceeds it.  'lincdf' and
%   'envelope' take the arguments of LTRATIO_LINCDF and POWER_ENVELOPE, with the fields cbar (-13.5, case DG of
%   'lincdf'), alpha (0.05, 'envelope'), N (60000) and umax (4000) of opts.  Nothing but
%   this file and the MEX file is needed; with the MATLAB programs on the path too, DFX_CORE, TR_LIMDIST, TR_CONTOUR
%   and TR_LIMMOM next to this file replace their engines, so that LTRATIO_CDF and the others run on the C engine.
%
%   Examples
%      ltratio('icdf', [0.01 0.05 0.10], 'DU')              % asymptotic critical values of tau_mu
%      ltratio('cdf', -2.86157, 'DU', -5)                   % limiting power of the 5% test at c = -5
%      ltratio('cdf', -2, 'DU', -5, struct('g0', 1.5))      % fixed start
%      ltratio('pdf', [-1 0 1], 'DK', 2, struct('c0', 2))   % t-ratio centered at the true value
%      ltratio('cdf', -3, ltratio('design','perron','C',0.5), -10)   % a level and slope break at 0.5
%      ltratio('cdf_old', -2, 'DU', -5, struct('g0', 1.5, 'method', 'contour'))   % the old contour integral
%      ltratio('mom', 4, 'SU', -5)                          % moments
%      ltratio('lincdf', -0.2639, -3.5, 'DK', 0)            % 0.05: the size of the point-optimal test at cbar = -7
%      ltratio('envelope', [-5 -10], 'DG')                  % the power envelope of the trend case
if strcmpi(what,'threads'), varargout{1} = ltratio_mex('threads', varargin{:}); return, end
if strcmpi(what,'shortcuts'), varargout{1} = ltratio_mex('shortcuts', varargin{:}); return, end
if ~isempty(varargin) && isstruct(varargin{end}) && isfield(varargin{end},'shortcuts')      % (for this call: the setting before, afterwards)
    if ~isempty(varargin{end}.shortcuts)
        sc = ltratio_mex('shortcuts', double(logical(varargin{end}.shortcuts))); back = onCleanup(@() ltratio_mex('shortcuts', sc)); %#ok<NASGU>
    end
    varargin{end} = rmfield(varargin{end}, 'shortcuts');
end
if strcmpi(what,'switch'), varargout{1} = ltratio_mex('switch', varargin{:}); return, end
if strcmpi(what,'clear'), ltratio_mex('clear'); return, end
if strcmpi(what,'handed')                             % the guard's count of a cached law (-1: not in the cache)
    if nargin < 2, error('ltratio:args','usage: n = ltratio(''handed'', cas, c, opts)'); end
    c = 0; if nargin > 2 && ~isempty(varargin{2}), c = varargin{2}; end
    opts = struct; if nargin > 3 && ~isempty(varargin{3}), opts = varargin{3}; end
    [d,c1,ov] = parspec('ltratio_handed','cdf',varargin{1},c,opts,false);
    varargout{1} = ltratio_mex('det', 'handed', d{:}, c1, ov); return
end
if strcmpi(what,'lincdf')                             % the linear form U - aV, zero start (LTRATIO_LINCDF)
    if nargin < 4, error('ltratio:args','usage: ltratio(''lincdf'', b, a, cas, c, opts)'); end
    b = varargin{1}; a = varargin{2}; cas = varargin{3}; if ~isstruct(cas), cas = upper(char(cas)); end
    c = 0; if nargin > 4 && ~isempty(varargin{4}), c = varargin{4}; end
    if isstruct(varargin{3})                          % a design: the router (the six classical cases by the single inversion)
        D = varargin{3}; opts = struct; if nargin > 5 && ~isempty(varargin{5}), opts = varargin{5}; end
        o = detvec(rmmethod(opts));
        spec = {D.br, D.C, double(D.loc), double(D.first), nz(o(2),0), nz(o(3),0), o(4)};
        [P,E] = ltratio_mex('route', 'lincdf', engcode(opts), 0, spec{:}, double(b), double(c), double(a), NaN, imethod(opts,'lincdf'), getf(opts,'tol',NaN), getf(opts,'verified',0));
        varargout{1} = reshape(P, size(b)); varargout{2} = reshape(E, size(b)); return
    end
    if ~any(strcmp(cas,{'DK','DG'})), error('ltratio:args','ltratio_lincdf: the case must be DK or DG.'); end
    opts = struct; if nargin > 5 && ~isempty(varargin{5}), opts = varargin{5}; end
    model = 1; if strcmp(cas,'DG'), model = 4; end
    E = NaN(size(b));
    if ~isfield(opts,'N') && ~isfield(opts,'umax')    % (the C router, opts.engine 'auto' by default)
        [P,E] = ltratio_mex('route', 'lincdf', engcode(opts), [model 0 0], double(b), double(c), double(a), getf(opts,'cbar',NaN), imethod(opts,'lincdf'), getf(opts,'tol',NaN), getf(opts,'verified',0));
    else
        P = ltratio_mex('lincdf', double(b), double(a), model, double(c), getf(opts,'cbar',-13.5), [getf(opts,'N',NaN) getf(opts,'umax',NaN)]);
    end
    varargout{1} = reshape(P, size(b)); varargout{2} = reshape(E, size(b)); return
end
if strcmpi(what,'envelope')                           % the power envelope of Elliott, Rothenberg and Stock (POWER_ENVELOPE)
    if nargin < 2, error('ltratio:args','usage: ltratio(''envelope'', c, cas, opts)'); end
    c = varargin{1}; cas = 'DK'; if nargin > 2 && ~isempty(varargin{2}), cas = upper(char(varargin{2})); end
    if strcmp(cas,'DU'), cas = 'DK'; end
    if ~any(strcmp(cas,{'DK','DG'})), error('ltratio:args','power_envelope: the case must be DK (or DU) or DG.'); end
    opts = struct; if nargin > 3 && ~isempty(varargin{3}), opts = varargin{3}; end
    model = 1; if strcmp(cas,'DG'), model = 4; end
    E = NaN(size(c));
    if ~isfield(opts,'N') && ~isfield(opts,'umax')    % (the C router, opts.engine 'auto' by default)
        [P,E] = ltratio_mex('route', 'envelope', engcode(opts), [model 0 0], double(c), getf(opts,'alpha',0.05), imethod(opts,'envelope'), getf(opts,'tol',NaN), getf(opts,'verified',0));
    else
        P = ltratio_mex('envelope', double(c), model, getf(opts,'alpha',0.05), [getf(opts,'N',NaN) getf(opts,'umax',NaN)]);
    end
    varargout{1} = reshape(P, size(c)); varargout{2} = reshape(E, size(c)); return
end
if any(strcmpi(what,{'coefcdf','coefpdf','coeficdf','coefmom'}))   % the coefficient statistic by the router
    if nargin < 3, error('ltratio:args','usage: ltratio(''%s'', y, cas, c, opts)',lower(what)); end
    x = varargin{1}; cas = varargin{2};
    c = 0; if nargin > 3 && ~isempty(varargin{3}), c = varargin{3}; end
    opts = struct; if nargin > 4 && ~isempty(varargin{4}), opts = varargin{4}; end
    o = detvec(rmmethod(opts)); eng = engcode(opts); c0 = nz(o(1),0);
    if isstruct(cas)
        spec = {0, cas.br, cas.C, double(cas.loc), double(cas.first), nz(o(2),0), nz(o(3),0), o(4)};
    else
        [model,stat] = casecode(cas); g0 = nz(o(3),0); st = 0; if stat, st = 2; elseif g0 ~= 0, st = 1; end
        spec = {[model st g0]};
    end
    im = imethod(opts,lower(what)); vf = getf(opts,'verified',0);
    switch lower(what)
        case 'coefcdf', [v,E] = ltratio_mex('route', 'coefcdf', eng, spec{:}, double(x), double(c), double(c0), im, getf(opts,'tol',NaN), vf);
        case 'coefpdf', [v,E] = ltratio_mex('route', 'coefpdf', eng, spec{:}, double(x), double(c), double(c0), im, getf(opts,'tol',NaN), vf);
        case 'coeficdf', [v,E] = ltratio_mex('route', 'coeficdf', eng, spec{:}, double(x), double(c), double(c0), getf(opts,'tol',1e-9), im, vf);
        case 'coefmom', [v,E] = ltratio_mex('route', 'coefmom', eng, spec{:}, double(x), double(c), double(c0), im, getf(opts,'tol',NaN));
    end
    if ~strcmpi(what,'coefmom'), v = reshape(v, size(x)); E = reshape(E, size(x)); end
    varargout{1} = v; varargout{2} = E; return
end
if strcmpi(what,'profile')                            % the variance profile of a series (dfl_variance_profile)
    if nargin < 3, error('ltratio:args','usage: V = ltratio(''profile'', y, D, lags, residuals)'); end
    y = varargin{1}; D = varargin{2};
    lags = 0; if nargin > 3 && ~isempty(varargin{3}), lags = varargin{3}; end
    res = 'null'; if nargin > 4 && ~isempty(varargin{4}), res = lower(char(varargin{4})); end
    if ~any(strcmp(res,{'null','level'})), error('ltratio:args','variance_profile: residuals must be ''null'' (the unit root imposed) or ''level'' (the regression with the lagged level)'); end
    if ~(isstruct(D) && isfield(D,'br')), error('ltratio:args','the design must be a structure made by ltratio(''design'', ...)'); end
    [b,om] = ltratio_mex('det', 'profile', D.br, D.C, double(D.loc), double(D.first), double(y(:).'), double(lags), double(strcmp(res,'level')));
    varargout{1} = struct('lam',[0 b 1],'om',om,'breaks',b,'omega',om); return
end
if strcmpi(what,'design')                             % a design of the general engine (dfl_design)
    if nargin < 2, error('ltratio:args','usage: D = ltratio(''design'', kind, ...)'); end
    kind = lower(char(varargin{1})); a = varargin(2:end);
    switch kind
        case {'trend','ltrend'}, [br,C,loc,first] = ltratio_mex('design', kind, double(a{1}));
        case 'perron'
            m = find(upper(char(a{1})) == 'ABC'); if isempty(m), error('ltratio:args','perron: model A, B or C.'); end
            [br,C,loc,first] = ltratio_mex('design', 'perron', m, double(a{2}));
        case 'matrix', TB = []; if numel(a) > 1, TB = double(a{2}); end; [br,C,loc,first] = ltratio_mex('design', 'matrix', double(a{1}), TB);
        case 'first', D = a{1}; [br,C,loc,first] = ltratio_mex('design', 'first', D.br, D.C, D.loc, D.first);
        case 'weight', D = a{1}; [br,C,loc,first] = ltratio_mex('design', 'weight', D.br, D.C, D.loc, D.first);
        case 'fun', b = []; if numel(a) > 2, b = double(a{3}); end; [br,C,loc,first] = ltratio_mex('design', 'fun', a{1}, double(a{2}), b);
        otherwise, error('ltratio:args','the kind of design must be trend, perron, ltrend, matrix, first, weight or fun.');
    end
    varargout{1} = struct('br',br,'C',C,'loc',loc,'first',first); return
end
if strcmpi(what,'jumps')                              % the breaks at which a design jumps (dfl_design_jumps)
    if nargin < 2, error('ltratio:args','usage: lam = ltratio(''jumps'', D)'); end
    D = varargin{1};
    if ~(isstruct(D) && isfield(D,'br')), error('ltratio:args','the design must be a structure made by ltratio(''design'', ...)'); end
    varargout{1} = ltratio_mex('jumps', D.br, D.C, double(D.loc), double(D.first)); return
end
if strcmpi(what,'det')                                % a function of the general engine with a design
    if nargin < 3, error('ltratio:args','usage: ltratio(''det'', fn, D, args..., opts)'); end
    fn = lower(char(varargin{1})); D = varargin{2}; args = varargin(3:end);
    o = NaN(1,10); eo = struct;
    if ~isempty(args) && isstruct(args{end}), eo = args{end}; o = detvec(eo); args = args(1:end-1); end
    % (the extensions of the limit: rho and the volatility path after the ten options; c a vector with the path)
    cv = []; if numel(args) >= 2 && any(strcmp(fn,{'cdf','pdf','icdf','cdf_old','pdf_old','icdf_old','t3cdf','t3pdf','t3icdf'})) && numel(args{2}) > 1, cv = args{2}; args{2} = cv(1); end
    ev = extvec(eo,cv); if ~isempty(ev), o = [o ev]; end
    nexp = struct('t3cdf',2,'t3pdf',2,'t3icdf',4,'cdf',2,'pdf',2,'icdf',4,'cdf_old',2,'pdf_old',2,'icdf_old',4,'coefcdf',2,'coefpdf',2,'coeficdf',4,'mom',2,'lincdf',3,'linpdf',3,'linicdf',5, ...
        'adfcdf',2,'adfpdf',2,'adficdf',4,'power',3,'envelope',2,'ptcdf',9,'ptpdf',9,'pticdf',8,'ptpower',9,'ptenvelope',8,'coefgp',6, ...
        'lmcdf',2,'lmicdf',2,'mzacdf',3,'mzaicdf',3,'msbcdf',5,'msbicdf',5);
    if ~isfield(nexp,fn), error('ltratio:args','unknown function %s of the general engine.',fn); end
    for k = 1:numel(args), args{k} = double(args{k}); end
    args(end+1:nexp.(fn)) = {[]};
    % (a second output: the error estimates of the single inversion for ptcdf, ptpdf, pticdf and coefgp, the power for
    % ptpower; none for the other functions)
    E = [];
    if any(strcmp(fn,{'ptcdf','ptpdf','pticdf','ptpower','coefgp'})), [v,E] = ltratio_mex('det', fn, D.br, D.C, double(D.loc), double(D.first), args{:}, o);
    else, v = ltratio_mex('det', fn, D.br, D.C, double(D.loc), double(D.first), args{:}, o); end
    if ~isempty(args) && ~any(strcmp(fn,{'mom','ptpower'})), v = reshape(v, size(args{1})); if numel(E) == numel(v), E = reshape(E, size(v)); end, end
    varargout{1} = v; varargout{2} = E; return
end
if nargin < 3, error('ltratio:args','usage: ltratio(what, x, cas, c, opts)'); end
w = lower(char(what)); rw = w;                        % (rw: the router's name of the function)
if any(strcmp(w,{'cdf','pdf','icdf'}))
    o4 = struct; if nargin > 4 && ~isempty(varargin{4}), o4 = varargin{4}; end
    if ~(isstruct(o4) && isfield(o4,'rho') && ~isempty(o4.rho) && ~isequal(double(o4.rho),1))
        % (the formula along parabolas, with the interface of LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF)
        [varargout{1:max(nargout,1)}] = pardist(w, varargin{:}); return
    end
    rw = [w '_old'];                                  % (a normal component, rho ~= 1: the old functions, as before)
elseif any(strcmp(w,{'cdf_old','pdf_old','icdf_old'}))
    w = w(1:end-4);                                   % (the old computation)
end
what = w;
if isstruct(varargin{2})                              % a design: the router over the two engines
    x = varargin{1}; D = varargin{2};
    c = 0; if nargin > 3 && ~isempty(varargin{3}), c = varargin{3}; end
    opts = struct; if nargin > 4 && ~isempty(varargin{4}), opts = varargin{4}; end
    if strcmpi(what,'mom'), o = detvec(rmmethod(opts)); else, o = detvec(opts); end
    eng = engcode(opts);
    c0 = o(1); if isnan(c0), c0 = 0; end
    st = o(2); if isnan(st), st = 0; end
    g0 = o(3); if isnan(g0), g0 = 0; end
    spec = {D.br, D.C, double(D.loc), double(D.first), st, g0, o(4)};
    rm = 0; if ~isnan(o(6)), rm = [0 1 4 8 9]; rm = rm(o(6) + 1); end   % (the router's codes: 1 the line integral, 4 the general engine's paths, 8, 9 the methods of rho)
    ev = extvec(opts,c); if ~isempty(ev), ev = [getf(opts,'verified',0) ev]; c = c(1); end   % (the extensions of the limit)
    switch lower(what)
        case {'cdf','pdf'}, v = ltratio_mex('route', rw, eng, 0, spec{:}, double(x), double(c), double(c0), rm, ev);
        case 'icdf', tol = getf(opts,'tol',1e-10); v = ltratio_mex('route', rw, eng, 0, spec{:}, double(x), double(c), double(c0), tol, rm, ev);
        case 'mom', [v,E] = ltratio_mex('route', 'mom', eng, 0, spec{:}, double(x), double(c), double(c0), imethod(opts,'mom'), getf(opts,'tol',NaN), getf(opts,'verified',0)); varargout{2} = E;
        otherwise, error('ltratio:args','with a design, what must be cdf, pdf, icdf, cdf_old, pdf_old, icdf_old or mom (the other functions: ltratio(''det'', ...)).');
    end
    if ~strcmpi(what,'mom'), v = reshape(v, size(x)); end
    varargout{1} = v; return
end
x = varargin{1}; cas = upper(char(varargin{2}));
if strcmp(cas,'DG')                                   % the GLS-detrended trend case (model 4): zero start, the line integral only
    model = 4; stat = 0;
elseif numel(cas) == 2 && any(cas(1) == 'DS') && any(cas(2) == 'KUT')
    model = find('KUT' == cas(2)); stat = double(cas(1) == 'S');
else
    error('ltratio:args','the case must be DK, DU, DT, SK, SU, ST or DG.');
end
c = 0; if nargin > 3 && ~isempty(varargin{3}), c = varargin{3}; end
opts = struct; if nargin > 4 && ~isempty(varargin{4}), opts = varargin{4}; end
c0 = 0; if isfield(opts,'c0') && ~isempty(opts.c0), c0 = opts.c0; end
g0 = 0; if isfield(opts,'g0') && ~isempty(opts.g0), g0 = opts.g0; end
ev = extvec(opts,c);
if ~isempty(ev) && any(strcmpi(what,{'cdf','pdf','icdf'}))   % the extensions of the limit: the general engine for the case
    st = 0; if stat, st = 2; elseif g0 ~= 0, st = 1; end
    rm = 0; if isfield(opts,'method') && ~isempty(opts.method)
        k = find(strcmpi(char(opts.method),{'auto','single','line','double','conditional','contour','paths','lines','mixture','shift'}));
        if isempty(k), error('ltratio:args','opts.method must be ''auto'', ''paths'', ''shift'', ''lines'' or ''mixture'' with opts.vol or opts.rho.'); end
        rm = [0 1 1 2 2 3 4 8 9 10]; rm = rm(k);
    end
    ev = [getf(opts,'verified',0) ev]; c = c(1);
    switch lower(what)
        case {'cdf','pdf'}, v = ltratio_mex('route', rw, engcode(opts), [model st g0], double(x), double(c), double(c0), rm, ev);
        case 'icdf', v = ltratio_mex('route', rw, engcode(opts), [model st g0], double(x), double(c), double(c0), getf(opts,'tol',1e-10), rm, ev);
    end
    varargout{1} = reshape(v, size(x)); return
end
method = 0;
if isfield(opts,'method') && ~isempty(opts.method) && ~strcmpi(what,'mom')
    switch lower(char(opts.method))
        case 'auto', method = 0;
        case {'single','line'}, method = 1;                 % the line integral representation
        case {'double','conditional'}, method = 2;          % the conditional integral representation
        case 'contour', method = 3;                         % the contour integral representation (a fixed start in cases DU, DT)
        otherwise, error('ltratio:args','opts.method must be ''auto'', ''single'' (''line''), ''double'' (''conditional'') or ''contour''.');
    end
end
verified = isfield(opts,'verified') && ~isempty(opts.verified) && logical(opts.verified);
if strcmpi(what,'mom')                                % the moments by the router: the jets by default, the circles with 'engine'
    st = 0; if stat, st = 2; elseif g0 ~= 0, st = 1; end
    [v,E] = ltratio_mex('route', 'mom', engcode(opts), [model st g0], double(x), double(c), double(c0), imethod(opts,'mom'), getf(opts,'tol',NaN), double(verified));
    varargout{1} = v; varargout{2} = E; return
end
if any(strcmpi(what,{'cdf','pdf','icdf'}))           % the router over the two engines (opts.engine 'auto' by default)
    eng = engcode(opts); st = 0; if stat, st = 2; elseif g0 ~= 0, st = 1; end
    if eng ~= 1 && (method ~= 0 || verified), eng = 1; end   % (a representation named, or the checked computation: the classical engine)
    if eng == 1
        % (the classical engine: opts.engine = 'classical', a method named or the checked computation)
    else
        switch lower(what)
            case {'cdf','pdf'}, v = ltratio_mex('route', rw, eng, [model st g0], double(x), double(c), double(c0));
            case 'icdf', v = ltratio_mex('route', rw, eng, [model st g0], double(x), double(c), double(c0), getf(opts,'tol',1e-10));
        end
        if ~strcmpi(what,'mom'), v = reshape(v, size(x)); end
        varargout{1} = v; return
    end
end
if ~verified && any(strcmpi(what,{'cdf','pdf','icdf'}))   % the warning of a brittle regime of the one-evaluation default
    bm = ltratio_mex('brittle', 2, model, double(c), double(c0), double(g0), stat, method);
    if ~isempty(bm), warning('ltratio:brittle','%s',bm); end
end
switch lower(what)
    case 'cdf'
        varargout{1} = ltratio_mex('dist', 2, double(x), model, double(c), double(c0), double(g0), stat, method, double(verified));
    case 'pdf'
        varargout{1} = ltratio_mex('dist', 1, double(x), model, double(c), double(c0), double(g0), stat, method, double(verified));
    case 'icdf'
        tol = 1e-10; if isfield(opts,'tol') && ~isempty(opts.tol), tol = opts.tol; end
        [q,Fq,it,conv] = ltratio_mex('icdf', double(x), model, double(c), double(c0), double(g0), stat, method, double(tol), double(verified));
        varargout{1} = q; if nargout > 1, varargout{2} = struct('F',Fq,'iter',it,'conv',logical(conv)); end
        if ~all(conv(:)), warning('ltratio:icdf','ltratio: Newton''s method did not converge at %d of %d points.',nnz(~conv),numel(conv)); end
    case 'mom'
        varargout{1} = ltratio_mex('mom', double(x), model, double(c), double(c0), double(g0), stat);
    otherwise
        error('ltratio:args','what must be cdf, pdf, icdf, cdf_old, pdf_old, icdf_old, mom, lincdf, envelope, coefcdf, coefpdf, coeficdf, coefmom, profile, design, jumps, det, threads, switch or clear.');
end
end
function v = getf(o,f,d), if isfield(o,f) && ~isempty(o.(f)), v = double(o.(f)); else, v = d; end, end
function o = detvec(opts)                             % [c0 start g0 gls verified method rule hfac n ntail] of the general engine (NaN: the default)
o = NaN(1,10);
if isfield(opts,'c0') && ~isempty(opts.c0), o(1) = opts.c0; end
if isfield(opts,'g0') && ~isempty(opts.g0), o(3) = opts.g0; if opts.g0 ~= 0, o(2) = 1; end, end
if isfield(opts,'start') && ~isempty(opts.start)
    s = opts.start;
    if ischar(s) || isstring(s)
        k = find(strcmpi(char(s),{'zero','fixed','stationary'})); if isempty(k), error('ltratio:args','opts.start must be ''zero'', ''fixed'' or ''stationary''.'); end
        o(2) = k - 1;
    else, o(2) = s; end
end
if isfield(opts,'gls') && ~isempty(opts.gls), o(4) = opts.gls; end
if isfield(opts,'verified') && ~isempty(opts.verified), o(5) = double(logical(opts.verified)); end
if isfield(opts,'method') && ~isempty(opts.method), o(6) = gmethod(opts.method); end
if isfield(opts,'rule') && ~isempty(opts.rule)                % (the rule of one evaluation of the t-ratio's paths)
    k = find(strcmpi(char(opts.rule),{'auto','present','thin','inner','outer','fine','finestep'}));
    if isempty(k), error('ltratio:args','opts.rule must be ''auto'', ''present'', ''thin'', ''inner'', ''outer'', ''fine'' or ''finestep'' (the rules of one evaluation of the inversion on paths).'); end
    o(7) = k - 1;
end
for f = {'hfac','n','ntail'}, if isfield(opts,f{1}) && ~isempty(opts.(f{1})), o(7 + find(strcmp(f{1},{'hfac','n','ntail'}))) = double(opts.(f{1})); end, end
end
function m = gmethod(s)                               % opts.method of the general engine: 0 'auto', 1 'line', 2 'paths', 3 'lines', 4 'mixture', 5 'shift'
k = find(strcmpi(char(s),{'auto','line','paths','lines','mixture','shift'}));
if isempty(k), error('ltratio:args','with a design opts.method must be ''auto'', ''line'' (the line integral with the explicit kernel) or ''paths'' (the inversion on paths around the roots), with opts.rho ''shift'', ''lines'' or ''mixture''.'); end
m = k - 1;
end
function v = extvec(opts,c)                            % the extensions of the limit: [rho nreg breaks omega c] or [] without them
v = [];
rho = 1; if isfield(opts,'rho') && ~isempty(opts.rho), rho = double(opts.rho); end
V = []; if isfield(opts,'vol') && ~isempty(opts.vol), V = opts.vol; end
if isempty(V)
    if numel(c) > 1, error('ltratio:args','c is a vector (one value per regime): that needs a volatility path, opts.vol.'); end
    if rho ~= 1, v = rho; end
    return
end
if ~(isstruct(V) && isfield(V,'breaks')), error('ltratio:args','opts.vol must be a volatility path, a structure with the fields breaks and omega (VOLPATH).'); end
b = double(V.breaks(:).'); om = ones(1,numel(b) + 1); if isfield(V,'omega') && ~isempty(V.omega), om = double(V.omega(:).'); end
if numel(om) ~= numel(b) + 1, error('ltratio:args','volpath: one standard deviation omega per regime: %d for %d break dates, %d given',numel(b) + 1,numel(b),numel(om)); end
v = [rho numel(om) b om];
if numel(c) > 1
    if numel(c) ~= numel(om), error('ltratio:args','c must be a number or a vector with one value per regime of the volatility path (%d), not %d',numel(om),numel(c)); end
    v = [v double(c(:).')];
end
end
function e = engcode(opts)                            % opts.engine: 0 auto, 1 classical, 2 general
e = 0;
if isfield(opts,'engine') && ~isempty(opts.engine)
    k = find(strcmpi(char(opts.engine),{'auto','classical','general'})); if isempty(k), error('ltratio:args','opts.engine must be ''auto'', ''classical'' or ''general''.'); end
    e = k - 1;
end
end
function v = nz(x,d), if isnan(x), v = d; else, v = x; end, end
function o = rmmethod(o), if isfield(o,'method'), o = rmfield(o,'method'); end, end
function [model,stat] = casecode(cas)                 % the model and the start of a case string
cas = upper(char(cas)); stat = 0;
if strcmp(cas,'DG'), model = 4;
elseif numel(cas) == 2 && any(cas(1) == 'DS') && any(cas(2) == 'KUT'), model = find('KUT' == cas(2)); stat = double(cas(1) == 'S');
else, error('ltratio:args','the case must be DK, DU, DT, SK, SU, ST or DG.'); end
end
function m = imethod(opts,what)                       % opts.method of the functions with the devices of Bao and Kan (dfl_inv_opts)
m = 0;
if ~isfield(opts,'method') || isempty(opts.method), return, end
s = lower(char(opts.method)); rep = any(strcmp(what,{'coefcdf','coeficdf'}));
switch s
    case 'auto', m = 0;
    case {'inversion','jets'}, m = 5;
    case 'engine', m = 6;
    case {'single','line'}, if rep, m = 1; else, m = -1; end
    case {'double','conditional'}, if rep, m = 2; else, m = -1; end
    case 'contour', if rep, m = 3; else, m = -1; end
    case 'paths', if rep, m = 4; else, m = -1; end
    otherwise, m = -1;
end
if m < 0
    extra = ''; if rep, extra = ', or a representation of the t-ratio (''line'', ''conditional'', ''contour'', ''paths'')'; end
    error('ltratio:args','%s: opts.method must be ''auto'', ''inversion'' (the single inversion of Bao and Kan; ''jets'' for the moments) or ''engine'' (the engines'' computation)%s.',what,extra);
end
end
function [v,info] = pardist(w,x,cas,c,opts)
% the t-ratio's distribution function ('cdf'), density ('pdf') or quantiles ('icdf') by the formula along parabolas
% (ltratio_mex('det', ...): dfl_det_dist, dfl_det_quantile), with the arguments, options, checks and outputs of
% LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF of the MATLAB programs (DFDET_PAR: par_check, par_spec, par_dist, par_quantile)
t0 = tic; fn = ['ltratio_' w]; q = strcmp(w,'icdf');
if nargin < 4 || isempty(c), c = 0; end
if nargin < 5 || isempty(opts), opts = struct; end
[d,c1,ov,vp] = parspec(fn,w,cas,c,opts,q);
h0 = ltratio_mex('det', 'handed', d{:}, c1, ov);
if ~q
    if ~(isnumeric(x) && isreal(x)), error('ltratio:args','%s: x must be real.',fn); end
    v = zeros(size(x));
    if ~isempty(x), v = reshape(ltratio_mex('det', w, d{:}, double(x(:)), c1, ov, vp), size(x)); end
    if nargout > 1, info = struct('method','parabola','nhanded',handed(h0,d,c1,ov),'time',toc(t0)); end
else
    p = x;
    if ~(isnumeric(p) && isreal(p) && ~isempty(p) && all(p(:) > 0 & p(:) < 1)), error('ltratio:args','%s: p must lie in (0, 1).',fn); end
    x0 = getf(opts,'x0',-1.5); tol = getf(opts,'tol',1e-11);
    if ~(isscalar(x0) && isfinite(x0)), error('ltratio:args','%s: x0 must be a finite real scalar.',fn); end
    if ~(isscalar(tol) && tol > 0 && isfinite(tol)), error('ltratio:args','%s: tol must be a positive finite number.',fn); end
    v = reshape(ltratio_mex('det', 'icdf', d{:}, double(p(:)), c1, x0, tol, ov, vp), size(p));
    if nargout > 1
        % (the distribution function at q: one evaluation, without the check of verified)
        of = ov; of(5) = 0; of(7) = NaN; of(8) = NaN;
        Fq = reshape(ltratio_mex('det', 'cdf', d{:}, v(:), c1, of), size(p));
        info = struct('method','parabola','F',Fq,'conv',abs(Fq - p) < 1e-6,'nhanded',handed(h0,d,c1,ov),'time',toc(t0));
    end
end
end
function n = handed(h0,d,c1,ov)                       % the values the guard handed on in this call (dfl_det_par_handed)
n = max(ltratio_mex('det', 'handed', d{:}, c1, ov), 0) - max(h0, 0);
end
function [d,c1,ov,vp] = parspec(fn,w,cas,c,opts,q)
% the checks, and the arguments of LTRATIO_MEX('det', ...) of the formula along parabolas: d = {br, C, loc, first}, c1 the
% c of the call, ov = [c0 start g0 gls verified method rule hfac n ntail] with the volatility path after it, vp = [vtol phi]
parcheck(fn,w,c,opts,q);
% the design, the start and the detrending: a case string has them in its code, a design takes opts.start, g0, gls
g0 = getf(opts,'g0',0);
if ~(isnumeric(g0) && isscalar(g0) && isreal(g0) && isfinite(g0)), error('ltratio:args','%s: g0 must be a finite real scalar.',fn); end
c0 = getf(opts,'c0',0);
if ~(isnumeric(c0) && isscalar(c0) && isreal(c0) && isfinite(c0)), error('ltratio:args','%s: c0 must be a finite real scalar.',fn); end
if ischar(cas) || isstring(cas)
    cs = upper(char(cas));
    if ~any(strcmp(cs,{'DK','DU','DT','SK','SU','ST','DG'})), error('ltratio:args','%s: the case must be one of DK, DU, DT, SK, SU, ST, DG.',fn); end
    if (isfield(opts,'start') && ~isempty(opts.start)) || (isfield(opts,'gls') && ~isempty(opts.gls))
        error('ltratio:args','%s: opts.start and opts.gls apply to a design; a case string has its start in its code (D: zero or fixed g0, S: stationary) and case DG its GLS detrending.',fn);
    end
    if g0 ~= 0 && any(strcmp(cs,{'SK','SU','ST','DG'})), error('ltratio:args','%s: g0 (a fixed start) applies to cases DK, DU, DT only.',fn); end
    if strcmp(cs,'DG')
        D = ltratio('design','trend',1); st = 0; gls = -13.5;
    else
        D = ltratio('design','trend',find('KUT' == cs(2)) - 2); gls = NaN;
        st = 0; if cs(1) == 'S', st = 2; elseif g0 ~= 0, st = 1; end
    end
else
    D = cas;
    if ~(isstruct(D) && all(isfield(D,{'br','C','loc','first'})))
        error('ltratio:args','%s: the case must be one of DK, DU, DT, SK, SU, ST, DG, or a design made by ltratio(''design'', ...).',fn);
    end
    s = ''; if isfield(opts,'start') && ~isempty(opts.start), s = opts.start; end
    if ~(ischar(s) || isstring(s)), error('ltratio:args','%s: opts.start must be ''zero'', ''fixed'' or ''stationary''.',fn); end
    s = lower(char(s)); if isempty(s), if g0 ~= 0, s = 'fixed'; else, s = 'zero'; end, end
    st = find(strcmp(s,{'zero','fixed','stationary'})) - 1;
    if isempty(st), error('ltratio:args','%s: opts.start must be ''zero'', ''fixed'' or ''stationary''.',fn); end
    if st == 2 && g0 ~= 0, error('ltratio:args','%s: g0 (a fixed start) and start = ''stationary'' exclude each other.',fn); end
    if st == 0 && g0 ~= 0, error('ltratio:args','%s: g0 ~= 0 (a fixed start) and start = ''zero'' exclude each other.',fn); end
    if st == 1 && g0 == 0, st = 0; end
    gls = getf(opts,'gls',NaN);
end
% (a fixed start, g0 ~= 0, above c = 4: the table is not resolved for g0 of order one and the old engines are not
% reliable there; PAR_CMAX_FIXED of DFPar.jl, as DFDET_PAR and DFL_PAR_CMAX_FIXED of the C engine)
if st == 1 && g0 ~= 0 && max(c(:)) > 4
    error('ltratio:args',['%s: c = %s with a fixed start (g0 = %g): with a fixed start the distribution is computed for c <= 4 ' ...
        '(beyond, the formula''s table is not resolved and the old engines are not reliable).'],fn,mat2str(c(:).'),g0);
end
% the options of the engine: [c0 start g0 gls verified method rule hfac n ntail], the volatility path after them, and
% [vtol phi] of verified
verified = isfield(opts,'verified') && ~isempty(opts.verified) && logical(opts.verified);
rl = NaN;
if isfield(opts,'rule') && ~isempty(opts.rule)
    rl = find(strcmpi(char(opts.rule),{'auto','present','thin','inner','outer','fine','finestep'})) - 1;
    if isempty(rl), error('ltratio:args','%s: opts.rule must be ''auto'', ''present'', ''thin'', ''inner'', ''outer'', ''fine'' or ''finestep'' (the rules of the old inversion on paths).',fn); end
end
ev = extvec(opts,c); c1 = double(c(1));
ov = [double(c0) st double(g0) double(gls) double(verified) NaN rl getf(opts,'hfac',NaN) NaN NaN ev];
vp = [getf(opts,'vtol',NaN) getf(opts,'phi',NaN)];
d = {D.br, D.C, double(D.loc), double(D.first)};
end
function parcheck(fn,w,c,opts,q)
% the checks of DFDET_PAR('check') (par_check of DFDet.jl): the removed options method and engine, the options of the
% old inversion on paths only with verified, no other options, c in [-550, 12]
if ~isstruct(opts), error('ltratio:args','%s: opts must be a structure.',fn); end
for f = {'engine','method'}
    if isfield(opts,f{1}) && ~isempty(opts.(f{1}))
        error('ltratio:args',['%s: the option %s was removed: the t-ratio''s distribution has one method, the formula along ' ...
            'parabolas (the old engines and their options: ltratio(''%s_old'', ...)).'],fn,f{1},w);
    end
end
verified = isfield(opts,'verified') && ~isempty(opts.verified) && logical(opts.verified);
ok = {'c0','g0','start','gls','vol','rho','verified','vtol'};
if q, ok = [ok {'x0','tol'}]; end
for f = fieldnames(opts)'
    k = f{1};
    if any(strcmp(k,ok)) || isempty(opts.(k)), continue, end
    if any(strcmp(k,{'phi','hfac','rule'}))
        if verified, continue, end
        error('ltratio:args','%s: unknown option %s (a rule of the old engines'' inversion on paths: it applies to the check of verified = true only).',fn,k);
    end
    error('ltratio:args','%s: unknown option %s.',fn,k);
end
if ~(isnumeric(c) && isreal(c) && ~isempty(c) && all(isfinite(c(:))))
    error('ltratio:args','%s: c must be a finite real scalar (or, with opts.vol, a vector of them).',fn);
end
if any(c(:) > 12)
    error('ltratio:args','%s: c = %s: the distribution is computed for c <= 12 (beyond, the transform is not resolved in double precision).',fn,mat2str(c(:).'));
end
if any(c(:) < -550), error('ltratio:args','%s: c must be at least -550 (the range in which the formula is checked).',fn); end
end
