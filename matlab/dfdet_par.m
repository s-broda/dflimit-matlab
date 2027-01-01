function varargout = dfdet_par(op,varargin)
%DFDET_PAR  The distribution of the limiting t-ratio by the formula along parabolas (the module DFPar of DFLimit.jl).
%
%   The characteristic function of (U, V) on the parabolas w = om u^2 - c0 u of
%   the plane gives
%      P(T <= q) = 1/2 - pi^{-3/2} Im{ e^{-i sg pi/4} 2 int_0^inf exp(i sg y^2)
%                  Psi(sg q^2/(4 y^2)) dy },   sg = -sign(q),
%      Psi(om)   = int_0^inf [ phi(u, om u^2 - c0 u) - 1{u < 1} ] du/u,
%   and the density the same with dPsi/dlog|om| in place of Psi, times -2/q;
%   where the parabola turns (sg c0 > 0) Psi is split into
%   S + exp(-i lam c0/om) A with S and A smooth: at the turn u_m = u*/2 of
%   the parabola (u* = c0/om, where it meets w = 0 again), the split closed
%   by the steepest-descent ray of exp(-i lam u) from the turn (on which w
%   stays real), below a break in log|om| (above it S = Psi and A = 0).  A
%   law (a design with its c, c0, start, detrending and variance path) is
%   set up once: the transform
%   (DFDET_TREE, or DFDET_MGF) on a grid in z = sqrt(-i t) (interpolated in z^2 near zero),
%   and Psi tabulated lazily in L = log|om| on Chebyshev leaves (the tables
%   built where an argument needs them, an asymptotic fit above); a value is
%   then one integral over y by a fixed rule.  Every rule and constant is that
%   of src/DFPar.jl of DFLimit.jl (version 0.6.0, 2 December 2026, with the
%   turning side of 3 December 2026), which
%   documents them; the MATLAB code evaluates the nodes of a whole stretch
%   of a parabola, and the values of Psi a table asks for, at once instead
%   of one at a time.
%
%   The transform at all nodes of the grid comes from blocks of regimes that
%   are merged once per law (DFDET_TREE), for every law.  On the side where the
%   parabola does not turn (c <= 0) the values of Psi are taken by arrays of
%   arguments that share their panels, on leaves of up to 65 points, and a
%   value of F or f there is one sum with the local polynomials of the
%   finished table.  A value does not depend on the others of its call.
%   LTRATIO_SWITCH('fast',false) returns to one evaluation of DFDET_MGF a
%   node and one plan of panels an argument, for comparison; the laws of the
%   two routes are cached apart.
%   Under regimes the transform always comes from the blocks.  With a fixed start the
%   grid follows the phase of the start's factor (STARTPHASE), and the rule in
%   y the distance of the mass of T from zero in units of its spread (NHSTART,
%   NHGLS, YCHIRP); at and below the unit root without regimes, with
%   at most twelve trend functions of a degree up to seven, twelve nodes of
%   the blocks are checked.
%
%   [v,info] = DFDET_PAR('dist',fn,which,D,x,c,opts): which = 1 the distribution
%   function, 2 the density at the points x (any array; the values in its
%   shape), for the design D and c (a vector with opts.vol) with the options
%   c0, start, g0, gls, vol (VOLPATH), verified, vtol (and with verified the
%   rules phi, hfac, rule of the old evaluation); fn names the calling
%   function in the messages.  info.nhanded counts the values handed to the
%   old engines (below).
%   [q,info] = DFDET_PAR('quantile',fn,D,p,c,opts): the p-quantiles (an array):
%   a bracket by doubling steps from opts.x0 (-1.5), then Newton's method
%   safeguarded by bisection to |dx| < opts.tol (1e-11); info.F the
%   distribution function at q.
%   W = DFDET_PAR('laws',fn,D,x,c,opts), [V,info] = DFDET_PAR('each',fn,kind,W),
%   F = DFDET_PAR('gather',W,V): the steps of DFDET_CDF_EACH (kind 1) and
%   DFDET_ICDF_EACH (kind 3): the lists sorted by law, the values of the laws
%   one law after the other, and the values in the order of the lists.
%   DFDET_PAR('check',fn,c,opts,quantile,errid): the checks of the options and
%   of c (par_check and par_args of DFDet.jl): the options method and engine
%   were removed (an error that names them), c <= 12, c >= -550 (and, in the
%   law's arguments, c <= 4 with a fixed start g0 ~= 0).
%   Q = DFDET_PAR('law',D,c,opts): the law (cached; DFDET_CACHE('clear')
%   empties the cache of eight laws).
%   [psi,dpsi,lb] = DFDET_PAR('psi',Q,L,sg): Psi and dPsi/dL at om = sg e^L
%   of the law Q (on the side where the parabola turns: S and A, split below
%   the break lb of the table; DFDET_PAR('psi',Q,L,sg,split) with the split
%   given), for checks; lb = DFDET_PAR('break',Q,sg) the break alone.
%
%   [F,f,ok] = DFDET_PAR('shift',D,x,c,rho,c0,start,g0,which): a normal
%   component, T = rho tau_c0 + sqrt(1 - rho^2) Z with 0 < rho < 1 (DFDET_COV),
%   by the shift of the argument: the parabolic transform of T is that of
%   tau_c0 at (om + i (1 - rho^2)/2)/rho^2 up to a real constant, so P(T <= x)
%   is the formula along parabolas at x/rho with the transform on the line
%   Im om = (1 - rho^2)/(2 rho^2), on which it is the Poisson average of the
%   real-axis table that the law of tau_c0 holds (the section "a normal
%   component: the shift of the argument" of src/DFPar.jl); which = 1 F, 2 f,
%   3 both at the finite points x (the other output []); ok false (nothing
%   computed) where the law's real tables are not resolved.  The shifted laws
%   are cached as the laws are ('parslaw', eight).
%
%   The values: |q| < 0.1 by the Chebyshev series of F and f through the
%   formula on [-0.2, 0.2] (gapfit); elsewhere the formula.  The guard: where
%   a stretch of the table that the value at q reads is left unresolved beyond
%   2e-8 (a few fixed starts with a large g0, most of them above the unit
%   root), or, with a fixed start, where the integrals above the unit root need
%   exponentials beyond the range of double precision (STARTPHASE) or the
%   exponent s N(s)/P(s) from
%   the coefficients stored at a node differs from the direct evaluation by
%   more than 1e-9 or the transform from them has a modulus above exp(1e-8)
%   (the nodes' checks at s = +-i u from below the smallest pole to far
%   beyond the largest, made when the law is set up), the value is NaN with a
%   fixed start or with regimes, for which the old engines are not dependable
%   there, with the warning dfdet:parabola once for each case, naming the
%   check that failed; in the other cases it is taken from the old engines by
%   the fixed rule of DFPar.jl (handval): the
%   classical engine (LTRATIO_DIST with engine 'classical') for a classical
%   case, the general engine's inversion on paths (DFDET_CDF_OLD,
%   DFDET_PDF_OLD) otherwise or where the classical one refuses, with the
%   same warning, naming the engine as well;
%   where the inversion on paths has no value either, NaN with a second
%   warning dfdet:parabola.
%   verified = true computes every value a second time by the old checked
%   evaluation (the classical engine with verified = true for a classical
%   case without vol, the general engine's checked inversion otherwise).
%   Where the two agree within vtol (1e-9; the density relative to
%   max(1, f)) the formula's values are returned; where they differ by more,
%   or the second evaluation has no value, NaN is returned there with the
%   warning dfdet:verified, which names the largest difference and both
%   values (until 19 December 2026 the formula's value was returned); a
%   quantile whose check fails is NaN.  Where the old engines refuse the
%   case, an error.
%
%   With the folder of the MEX file of the C engine ahead of these programs on
%   the path (LTRATIO_CROUTE('on'), as for the old functions), 'dist' and
%   'quantile' hand the call, after the checks above, to the C engine's port of
%   the same module (LTRATIO_MEX('det', 'cdf' | 'pdf' | 'icdf', ...):
%   dfl_det_dist, dfl_det_quantile, its own cache of eight laws, the guard and
%   verified as above, the warnings dfdet:parabola and dfdet:verified once per
%   call), with info.engine = 'C' ('MATLAB' otherwise); LTRATIO_SWITCH('mex',
%   false) keeps them in MATLAB.  The two agree to rounding (5.6e-15 in F on
%   the checks of PAR_MEX_CHECK).
%
%   See also DFDET_CDF, DFDET_PDF, DFDET_ICDF, LTRATIO_CDF, DFDET_MGF, LTRATIO_SWITCH.
switch op
    case 'dist', [v,info] = par_dist(varargin{:}); varargout = {v,info};
    case 'quantile', [q,info] = par_quantile(varargin{:}); varargout = {q,info};
    case 'check', par_check(varargin{:}); varargout = {};
    case 'spec', [D,o] = par_spec(varargin{:}); varargout = {D,o};
    case 'laws', varargout = {par_laws(varargin{:})};         % (many laws in one call: DFDET_CDF_EACH, DFDET_ICDF_EACH)
    case 'each', [v,info] = par_each(varargin{:}); varargout = {v,info};
    case 'gather', varargout = {par_gather(varargin{:})};
    case 'law'
        [D,c,opts] = varargin{1:3};
        [c,c0,start,g0,gls,vol] = law_args('dfdet_par',D,c,opts);
        varargout = {law_get(D,c,c0,start,g0,gls,vol)};
    case 'psi'
        Q = varargin{1}; L = varargin{2}; sg = varargin{3}; sp = [];
        if numel(varargin) > 3, sp = varargin{4}; if isscalar(sp), sp = repmat(logical(sp),1,numel(L)); end, end
        [p,d,lb] = psid(Q,L,sg,sp);
        varargout = {p,d,lb};
    case 'break'                                     % (the break of the table on the turning side sg: Inf on the monotone side)
        Q = varargin{1}; sg = varargin{2}; T = tabof(Q,sg); varargout = {T.lb};
    case 'shift'                                     % (a normal component by the shift of the argument: DFDET_COV)
        [F,f,ok] = shift_dist(varargin{:}); varargout = {F,f,ok};
    case 'slaw'                                      % (the shifted law, for checks)
        [D,c,rho,c0,start,g0] = varargin{1:6}; varargout = {slaw_get(D,c,c0,start,g0,rho)};
    case 'sval'                                      % (the shifted (Psi, dPsi/dL) at sg e^L + i eta, for checks)
        S = varargin{1}; L = varargin{2}; sg = varargin{3}; [v,d] = svalv(S,reshape(L,1,[]),sg); varargout = {reshape(v,size(L)),reshape(d,size(L))};
    case 'value'                                     % (F at x of the law of (D, c, opts), c above the limit of the public functions allowed, for checks)
        [D,c,opts,x] = varargin{1:4}; o = opts; if isfield(o,'g0'), o = rmfield(o,'g0'); end
        [c,c0,~,~,gls] = law_args('dfdet_par',D,c,o); g0 = getf(opts,'g0',0); st = {'zero','fixed'}; varargout = {pvals(parab2(D,c,c0,st{1 + (g0 ~= 0)},g0,gls,[]),x,1)};
    case 'consts', varargout = {kc()};
    case 'warnreset', handwarn([],'',''); varargout = {};     % (the warnings dfdet:parabola given again, for the tests)
    case 'dev'
        % (for the tests: old = DFDET_PAR('dev',name,v) sets the switch NCIRC (false: the fixed start's numerator from the one
        % circle, as before 19 December 2026; NCIRC of DFPar.jl) or the guard's thresholds of the nodes' checks CHKMAX,
        % PHIMAX (1e-9, 1e-8), or that of the table, UNRESMAX (2e-8), and returns the value before; v = [] the default;
        % DFDET_CACHE('clear') after it, as the laws built keep their nodes)
        nm = upper(char(varargin{1})); K = kc();
        if ~any(strcmp(nm,{'NCIRC','CHKMAX','PHIMAX','UNRESMAX'})), error('dfdet:args','dfdet_par: the switches are NCIRC, CHKMAX, PHIMAX and UNRESMAX.'); end
        old = K.(nm);
        if numel(varargin) > 1
            v = varargin{2};
            if isempty(v), dflt = struct('UNRESMAX',2e-8,'NCIRC',true,'CHKMAX',1e-9,'PHIMAX',1e-8); v = dflt.(nm); end
            if strcmp(nm,'NCIRC'), v = logical(v); else, v = double(v); end
            K.(nm) = v; kc(K);
        end
        varargout = {old};
    otherwise, error('dfdet:args','dfdet_par: unknown operation %s.',op);
end
end

% =====================================================================================================================
% The public layer (par_check, par_args, par_law, par_dist, par_quantile, par_verify of DFPar.jl)
% =====================================================================================================================
function par_check(fn,c,opts,quantile,errid)
% the removed options method and engine, the options without meaning outside verified = true, c in [-550, 12]
if nargin < 4 || isempty(quantile), quantile = false; end
if nargin < 5 || isempty(errid), errid = 'dfdet:args'; end
if ~isstruct(opts), error(errid,'%s: opts must be a structure.',fn); end
old = [fn '_old'];
for f = {'engine','method'}
    if isfield(opts,f{1}) && ~isempty(opts.(f{1}))
        error(errid,['%s: the option %s was removed: the t-ratio''s distribution has one method, the formula along parabolas ' ...
            '(the old engines and their options: %s).'],fn,f{1},old);
    end
end
verified = isfield(opts,'verified') && ~isempty(opts.verified) && logical(opts.verified);
ok = {'c0','g0','start','gls','vol','rho','verified','vtol','shortcuts'};
if quantile, ok = [ok {'x0','tol'}]; end
vk = {'phi','hfac','rule'};
for f = fieldnames(opts)'
    k = f{1};
    if any(strcmp(k,ok)) || isempty(opts.(k)), continue, end
    if any(strcmp(k,vk))
        if verified, continue, end
        error(errid,'%s: unknown option %s (a rule of the old engines'' inversion on paths: it applies to the check of verified = true only).',fn,k);
    end
    error(errid,'%s: unknown option %s.',fn,k);
end
if ~(isnumeric(c) && isreal(c) && ~isempty(c) && all(isfinite(c(:))))
    error(errid,'%s: c must be a finite real scalar (or, with opts.vol, a vector of them).',fn);
end
if any(c(:) > 12)
    error(errid,'%s: c = %s: the distribution is computed for c <= 12 (beyond, the transform is not resolved in double precision).',fn,mat2str(c(:).'));
end
if any(c(:) < -550), error(errid,'%s: c must be at least -550 (the range in which the formula is checked).',fn); end
end

function [D,o] = par_spec(fn,cas,opts)
% the design and the options of a call of LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF: a case string (DK, DU, DT with a fixed
% start g0; SK, SU, ST the stationary start; DG GLS detrending at -13.5), whose start and detrending are in its code
% (opts.start and opts.gls are refused, and g0 ~= 0 outside cases DK, DU, DT), or a design with opts.start, opts.g0,
% opts.gls (LTRATIO_SPEC; par_ltratio and par_spec_dist of DFLimit.jl)
if ~isstruct(opts), error('ltratio:args','%s: opts must be a structure.',fn); end
if ischar(cas) || isstring(cas)
    ltratio_route('case',cas,opts);
    g0 = getf(opts,'g0',0);
    if ~(isnumeric(g0) && isscalar(g0) && isreal(g0) && isfinite(g0)), error('ltratio:args','%s: g0 must be a finite real scalar.',fn); end
    if g0 ~= 0 && any(strcmpi(char(cas),{'SK','SU','ST','DG'})), error('ltratio:args','%s: g0 (a fixed start) applies to cases DK, DU, DT only.',fn); end
end
S = ltratio_spec(cas,opts);
D = S.D; o = opts;
o.start = S.start; o.g0 = S.g0; o.gls = S.gls;
end

function [c,c0,start,g0,gls,vol] = law_args(fn,D,c,opts,errid)
% par_args of DFDet.jl and the checks of the model (the design, the start, GLS detrending, the statistic that detrends
% first), with the messages of the general engine
if nargin < 5 || isempty(errid), errid = 'dfdet:args'; end
if ~(isstruct(D) && isfield(D,'br') && isfield(D,'C') && isfield(D,'detrend')), error(errid,'%s: the design must be a structure built by dfdet_determ, dfdet_trend, dfdet_perron, ...',fn); end
c = double(c);
c0 = getf(opts,'c0',0);
if ~(isnumeric(c0) && isscalar(c0) && isreal(c0) && isfinite(c0)), error(errid,'%s: c0 must be a finite real scalar.',fn); end
g0 = getf(opts,'g0',0);
if ~(isnumeric(g0) && isscalar(g0) && isreal(g0) && isfinite(g0)), error(errid,'%s: g0 must be a finite real scalar.',fn); end
c0 = double(c0); g0 = double(g0);
vol = getf(opts,'vol',[]);
if ~isempty(vol) && ~(isstruct(vol) && isfield(vol,'lam') && isfield(vol,'om')), error(errid,'%s: vol must be a volatility path, volpath(breaks, omega).',fn); end
if ~isscalar(c) && isempty(vol), error(errid,'%s: c is a vector (one value per regime): that needs a volatility path, opts.vol = volpath(breaks, omega).',fn); end
start = getf(opts,'start','');
if isempty(start), if g0 ~= 0, start = 'fixed'; else, start = 'zero'; end, end
if ~(ischar(start) || isstring(start)), error(errid,'%s: start must be ''zero'', ''fixed'' or ''stationary''.',fn); end
start = lower(char(start));
if ~any(strcmp(start,{'zero','fixed','stationary'})), error(errid,'%s: start must be ''zero'', ''fixed'' or ''stationary''.',fn); end
if strcmp(start,'stationary') && g0 ~= 0, error(errid,'%s: g0 (a fixed start) and start = ''stationary'' exclude each other.',fn); end
% (a fixed start, g0 ~= 0, above c = 4: up to there the ten designs tried resolve, with the peak scaled by the start's
% essential singularity, the turn's step capped by its scale and the panels summed to the grid's first edge above the
% unit root; with two breaks or more that also takes the coefficients of the start's numerator from several circles,
% nodedata below, since 19 December 2026; beyond, some designs' tables are not resolved, and the old engines are not
% reliable there; PAR_CMAX_FIXED of DFPar.jl)
if strcmp(start,'fixed') && g0 ~= 0 && max(c(:)) > 4
    error(errid,['%s: c = %s with a fixed start (g0 = %g): with a fixed start the distribution is computed for c <= 4 ' ...
        '(beyond, the formula''s table is not resolved and the old engines are not reliable).'],fn,mat2str(c(:).'),g0);
end
if strcmp(start,'stationary') && min(c(:)) > -1e-4
    error(errid,'%s: a stationary start needs c < 0, and requires c <= -1e-4: closer to zero its variance -1/(2c) is too large for the quadrature.',fn);
end
if strcmp(start,'fixed') && g0 == 0, start = 'zero'; end
if ~strcmp(start,'fixed'), g0 = 0; end              % (a zero start named with g0: the zero start, as DFDET_ARGS)
gls = getf(opts,'gls',[]);
if ~isempty(gls)
    if ~(isnumeric(gls) && isscalar(gls) && isreal(gls) && isfinite(gls) && gls < 0), error(errid,'%s: GLS detrending needs opts.gls = cbar < 0 (a finite number).',fn); end
    gls = double(gls);
    if strcmp(D.detrend,'first'), error(errid,'%s: %s.',fn,dfdet_msg('first_gls')); end
end
if isempty(gls) && strcmp(D.detrend,'weighted'), error(errid,'%s: %s.',fn,dfdet_msg('weight_gls')); end
if isempty(vol)
    % (the range of the model: with deterministic terms and a fixed start c <= 10, DFDET_CMAX; startmodel of DFDet.jl; no
    % longer reached, as c <= 12, and c <= 4 with a fixed start, are checked before)
    b = dfdet_cmax(D,start,g0);
    if c > b
        error(errid,['%s: c = %g: with deterministic terms and a fixed start the transform is computed up to c = %g ' ...
            '(above, the roots of the transform are no longer resolved in double precision).'],fn,c,b);
    end
end
end

function Q = law_get(D,c,c0,start,g0,gls,vol)
% the law from the cache of eight (the last used kept), or built (par_law of DFDet.jl)
Q = []; key = law_key(D,c,c0,start,g0,gls,vol);
v = dfdet_cache('get','parlaw',key);
if ~isempty(v), Q = v; return, end
Q = parab2(D,c,c0,start,g0,gls,vol);
Q.key = key;
dfdet_cache('put','parlaw',key,Q);
end

function k = law_key(D,c,c0,start,g0,gls,vol)
if ~strcmp(start,'fixed'), g0 = 0; end
if isempty(gls), gls = NaN; end
if isempty(vol), vs = 'novol'; else, vs = [dfdet_key(vol.lam) '|' dfdet_key(vol.om)]; end
fs = ''; if ~ltratio_switch('fast'), fs = 'node|'; end
k = [fs dfdet_key(D) '|c' dfdet_key(c) '|' start dfdet_key([c0 g0 gls]) '|' vs];
end

function law_put(Q)
% the law with its tables filled by an evaluation back into the cache
dfdet_cache('put','parlaw',Q.key,Q);
end

function [v,info] = par_dist(fn,which,D,x,c,opts,errid)
% the formula's values at x (which = 1 the distribution function, 2 the density), and with verified the check
if nargin < 7 || isempty(errid), errid = 'dfdet:args'; end
t0 = tic;
if nargin < 6 || isempty(opts), opts = struct; end
par_check(fn,c,opts,false,errid);
[c,c0,start,g0,gls,vol] = law_args(fn,D,c,opts,errid);
if ~(isnumeric(x) && isreal(x)), error(errid,'%s: x must be real.',fn); end
x = double(x);
verified = logical(getf(opts,'verified',false));
vtol = getf(opts,'vtol',1e-9);
if par_c()
    % (the folder of the MEX file ahead on the path: the C engine's formula, after the checks above)
    [d,ov,vp] = mexargs(fn,D,c,c0,start,g0,gls,vol,opts,errid);
    v = zeros(size(x)); w = {'cdf','pdf'}; back = cshorts(opts); %#ok<NASGU>
    h0 = ltratio_mex('det','handed',d{:},c(1),ov);
    if ~isempty(x)
        try, v = reshape(ltratio_mex('det',w{which},d{:},x(:),c(1),ov,vp),size(x)); catch ME, mexerr(ME,fn,errid); end
    end
    info = struct('method','parabola','engine','C','nhanded',max(ltratio_mex('det','handed',d{:},c(1),ov),0) - max(h0,0),'time',toc(t0));
    return
end
if shorts(opts) && ~verified, k = dfdet_classic('law',D,c,c0,start,gls,vol); else, k = []; end
if ~isempty(k)                                       % (a law without a parameter: fixed polynomials)
    w = {'cdf','pdf'}; v = dfdet_classic(w{which},k,x); info = struct('method','parabola','engine','MATLAB','nhanded',0,'time',toc(t0)); return
end
Q = law_get(D,c,c0,start,g0,gls,vol);
n0 = Q.neng;
[v,Q] = pvals(Q,x,which);
law_put(Q);
if verified
    % (the finite arguments, and not the density's infinite value at x*, as the C engine: NaN where the check fails)
    k = find(isfinite(x(:)) & ~(which == 2 & isinf(v(:))));
    bad = par_verify(fn,which,v(k),D,x(k),c,c0,start,g0,gls,vol,vtol,opts,errid);
    v(k(bad)) = NaN;
end
info = struct('method','parabola','engine','MATLAB','nhanded',Q.neng - n0,'time',toc(t0));
end

function [q,info] = par_quantile(fn,D,p,c,opts,errid)
if nargin < 6 || isempty(errid), errid = 'dfdet:args'; end
t0 = tic;
if nargin < 5 || isempty(opts), opts = struct; end
par_check(fn,c,opts,true,errid);
[c,c0,start,g0,gls,vol] = law_args(fn,D,c,opts,errid);
if ~(isnumeric(p) && isreal(p) && ~isempty(p) && all(p(:) > 0 & p(:) < 1)), error(errid,'%s: p must lie in (0, 1).',fn); end
x0 = getf(opts,'x0',-1.5); tol = getf(opts,'tol',1e-11);
if ~(isnumeric(x0) && isscalar(x0) && isreal(x0) && isfinite(x0)), error(errid,'%s: x0 must be a finite real scalar.',fn); end
if ~(isnumeric(tol) && isscalar(tol) && isreal(tol) && tol > 0 && isfinite(tol)), error(errid,'%s: tol must be a positive finite number.',fn); end
verified = logical(getf(opts,'verified',false));
vtol = getf(opts,'vtol',1e-9);
if par_c()
    % (the folder of the MEX file ahead on the path: the C engine's quantiles, then F at q by one evaluation)
    [d,ov,vp] = mexargs(fn,D,c,c0,start,g0,gls,vol,opts,errid); back = cshorts(opts); %#ok<NASGU>
    h0 = ltratio_mex('det','handed',d{:},c(1),ov);
    try
        q = reshape(ltratio_mex('det','icdf',d{:},double(p(:)),c(1),double(x0),double(tol),ov,vp),size(p));
        Fq = zeros(size(p));
        if nargout > 1
            of = ov; of(5) = 0; of(7) = NaN; of(8) = NaN;
            Fq = reshape(ltratio_mex('det','cdf',d{:},q(:),c(1),of),size(p));
        end
    catch ME
        mexerr(ME,fn,errid);
    end
    info = struct('method','parabola','engine','C','F',Fq,'conv',abs(Fq - p) < 1e-6, ...
        'nhanded',max(ltratio_mex('det','handed',d{:},c(1),ov),0) - max(h0,0),'time',toc(t0));
    return
end
if shorts(opts) && ~verified && x0 == -1.5 && tol == 1e-11, k = dfdet_classic('law',D,c,c0,start,gls,vol); else, k = []; end
if ~isempty(k)
    q = dfdet_classic('icdf',k,double(p)); Fq = dfdet_classic('cdf',k,q);
    info = struct('method','parabola','engine','MATLAB','F',Fq,'conv',abs(Fq - p) < 1e-6,'nhanded',0,'time',toc(t0)); return
end
Q = law_get(D,c,c0,start,g0,gls,vol);
n0 = Q.neng;
q = zeros(size(p)); Fq = q;
for k = 1:numel(p)
    [q(k),Q] = pquantile(Q,double(p(k)),double(x0),double(tol));
end
if nargout > 1, for k = 1:numel(p), [Fq(k),Q] = pcdf(Q,q(k)); end, end
law_put(Q);
if verified
    % (F at the quantile by the old checked evaluation against p: NaN for a quantile whose check fails)
    for k = 1:numel(p)
        if par_verify(fn,1,double(p(k)),D,q(k),c,c0,start,g0,gls,vol,vtol,opts,errid), q(k) = NaN; Fq(k) = NaN; end
    end
end
info = struct('method','parabola','engine','MATLAB','F',Fq,'conv',abs(Fq - p) < 1e-6,'nhanded',Q.neng - n0,'time',toc(t0));
end

function W = par_laws(fn,D,x,c,opts)
% the lists of DFDET_CDF_EACH and DFDET_ICDF_EACH (x the probabilities there) checked and sorted by law: law{j} the j-th
% different law as {D,c,c0,start,g0,gls,vol}, arg{j} its arguments in a row, at{j} the elements of the lists that they
% belong to; n and sz the number and the shape of the elements, cl whether an element of x may be an array
q = strcmp(fn,'dfdet_icdf_each'); id = 'dfdet:args';
if ~isstruct(opts), error(id,'%s: opts must be a structure (for a cell array V as an option: struct(''vol'', {V})).',fn); end
if numel(opts) ~= 1
    error(id,'%s: opts must be one structure: a cell array V goes into it as struct(''vol'', {V}), or by opts.vol = V.',fn);
end
ok = {'c0','g0','start','gls','vol','shortcuts'}; if q, ok = [ok {'x0','tol'}]; end
for f = fieldnames(opts)'
    if ~any(strcmp(f{1},ok)) && ~isempty(opts.(f{1}))
        error(id,'%s: unknown option %s (the options are %s; a normal component and verified: %s).',fn,f{1},strjoin(ok,', '),fn(1:end-5));
    end
end
A = {D, x, c, getf(opts,'c0',0), getf(opts,'g0',0), getf(opts,'gls',[]), getf(opts,'vol',[])}; n = 0; sz = [1 1]; any1 = false;
for k = 1:7
    if isstruct(A{k}), A{k} = num2cell(A{k}); if k == 1 && numel(A{1}) > 1, error(id,'%s: several designs go into a cell array.',fn); end
    elseif ~iscell(A{k}), if isempty(A{k}) && k > 2, A{k} = {A{k}}; else, A{k} = num2cell(A{k}); end
    end
    m = numel(A{k});
    if m == 1, continue, end
    if any1 && m ~= n, error(id,'%s: the lists must have one length, an element a law; there are the lengths %d and %d.',fn,n,m); end
    if ~any1, any1 = true; n = m; sz = size(A{k}); end
end
if ~any1, error(id,'%s: at least one argument must be a list, an element a law (one law: %s).',fn,fn(1:end-5)); end
at = @(k,i) A{k}{min(i,numel(A{k}))};
start = getf(opts,'start',''); x0 = getf(opts,'x0',-1.5); tol = getf(opts,'tol',1e-11);
if ~(isnumeric(x0) && isscalar(x0) && isreal(x0) && isfinite(x0)), error(id,'%s: x0 must be a finite real scalar.',fn); end
if ~(isnumeric(tol) && isscalar(tol) && isreal(tol) && tol > 0 && isfinite(tol)), error(id,'%s: tol must be a positive finite number.',fn); end
W = struct('law',{{}},'arg',{{}},'at',{{}},'key',{{}},'n',n,'sz',sz,'cl',iscell(x),'shape',{cell(1,n)},'x0',double(x0),'tol',double(tol),'shorts',shorts(opts));
seen = containers.Map('KeyType','char','ValueType','double');
for i = 1:n
    o = struct('c0',at(4,i),'start',start,'g0',at(5,i),'gls',at(6,i),'vol',at(7,i)); Di = at(1,i); xi = at(2,i); ci = at(3,i);
    if isscalar(o.gls) && isnan(o.gls), o.gls = []; end
    par_check(fn,ci,o); [ci,c0,st,g0,gls,vol] = law_args(fn,Di,ci,o);
    if q
        if ~(isnumeric(xi) && isreal(xi) && ~isempty(xi) && all(xi(:) > 0 & xi(:) < 1)), error(id,'%s: p must lie in (0, 1).',fn); end
    elseif ~(isnumeric(xi) && isreal(xi)), error(id,'%s: x must be real.',fn);
    end
    k = law_key(Di,ci,c0,st,g0,gls,vol);
    if isKey(seen,k), j = seen(k);
    else, j = numel(W.law) + 1; seen(k) = j; W.law{j} = {Di,ci,c0,st,g0,gls,vol}; W.key{j} = k; W.arg{j} = zeros(1,0); W.at{j} = zeros(1,0);
    end
    W.arg{j} = [W.arg{j}, double(xi(:).')]; W.at{j} = [W.at{j}, i]; W.shape{i} = size(xi);
end
end

function [V,info] = par_each(fn,kind,W)
% the values of the laws of PAR_LAWS, a law after the other: kind 1 the distribution function, 3 the quantiles
t0 = tic; m = numel(W.law); V = cell(1,m); keep = m <= 8; nh = 0;
if par_c(), [V,nh] = each_c(fn,kind,W); info = struct('method','parabola','engine','C','laws',m,'nhanded',nh,'time',toc(t0)); return, end
for j = 1:m
    L = W.law{j}; x = W.arg{j};
    if W.shorts && (kind == 1 || (W.x0 == -1.5 && W.tol == 1e-11)), k = dfdet_classic('law',L{1:4},L{6:7}); else, k = []; end
    if ~isempty(k), w = {'cdf','','icdf'}; V{j} = dfdet_classic(w{kind},k,x); continue, end
    Q = dfdet_cache('get','parlaw',W.key{j});
    if isempty(Q), Q = parab2(L{:}); Q.key = W.key{j}; end
    n0 = Q.neng;
    if kind == 1, [V{j},Q] = pvals(Q,x,1);
    else, v = zeros(size(x)); for k = 1:numel(x), [v(k),Q] = pquantile(Q,x(k),W.x0,W.tol); end, V{j} = v;
    end
    nh = nh + Q.neng - n0; if keep, law_put(Q); end
end
info = struct('method','parabola','engine','MATLAB','laws',m,'nhanded',nh,'time',toc(t0));
end

function [V,nh] = each_c(fn,kind,W)
% the laws of PAR_LAWS through the MEX file, all of them in one call over its threads (LTRATIO_MEX('each', ...): an element
% an argument, the elements of one law share its tables).  nh: the values handed to the old engines, which the C engine counts
% in the laws of its cache; it keeps the laws of a call with at most eight, so that nh is NaN for more.  A search of the
% quantiles with its own x0 or tol goes law by law
m = numel(W.law); V = cell(1,m); nh = 0; so = struct('shortcuts',W.shorts);
if kind == 3 && ~(W.x0 == -1.5 && W.tol == 1e-11)
    for j = 1:m
        L = W.law{j}; o = struct('c0',L{3},'start',L{4},'g0',L{5},'gls',L{6},'vol',L{7},'shortcuts',W.shorts,'x0',W.x0,'tol',W.tol);
        [V{j},r] = par_quantile(fn,L{1},W.arg{j},L{2},o); nh = nh + r.nhanded;
    end
    return
end
d = cell(1,m); o = cell(1,m); c = zeros(1,m); n = cellfun(@numel,W.arg); k = repelem(1:m,n); back = cshorts(so); %#ok<NASGU>
for j = 1:m, L = W.law{j}; [d{j},o{j}] = mexargs(fn,L{:},so,'dfdet:args'); c(j) = L{2}(1); end
if m <= 8, h0 = handed_c(d,c,o); end
w = {'cdf','','icdf'};
try, v = ltratio_mex('each',w{kind},d(k),[W.arg{:}],c(k),o(k)); catch ME, mexerr(ME,fn,'dfdet:args'); end
if m <= 8, nh = handed_c(d,c,o) - h0; else, nh = NaN; end
V = mat2cell(v(:).',1,n);
end

function h = handed_c(d,c,o)
% the guard's count of the C engine over the laws of its cache
h = 0; for j = 1:numel(d), h = h + max(ltratio_mex('det','handed',d{j}{:},c(j),o{j}),0); end
end

function back = cshorts(opts)
% opts.shortcuts for the calls of the C engine that follow, until back is cleared
on = shorts(opts); back = [];
if on ~= (ltratio_mex('shortcuts') ~= 0), sc = ltratio_mex('shortcuts',double(on)); back = onCleanup(@() ltratio_mex('shortcuts',sc)); end
end

function tf = shorts(opts)
% whether the call may take the fixed polynomials of the laws without a parameter: opts.shortcuts, by default the switch
tf = logical(getf(opts,'shortcuts',ltratio_switch('shortcuts')));
end

function F = par_gather(W,V)
% the values V{j} of the laws in the order and the shape of the lists
C = cell(1,W.n);
for j = 1:numel(V)
    o = 0; for i = W.at{j}, m = prod(W.shape{i}); C{i} = reshape(V{j}(o+(1:m)),W.shape{i}); o = o + m; end
end
F = reshape(C,W.sz); if ~W.cl, F = reshape([C{:}],W.sz); end
end

function tf = par_c()
% whether the t-ratio's functions hand their calls to the C engine: the folder of the MEX file ahead of these programs on
% the path (LTRATIO_CROUTE('on'), as for the old functions) and the switch LTRATIO_SWITCH('mex') on (the default)
tf = ltratio_switch('mex') && ltratio_croute('on');
end

function [d,ov,vp] = mexargs(fn,D,c,c0,start,g0,gls,vol,opts,errid)
% the arguments of LTRATIO_MEX('det', ...) for the law: the design {br, C, loc, first}, the options [c0 start g0 gls
% verified method rule hfac n ntail] with the variance path after them ([rho nreg breaks omega c]), and [vtol phi]
d = ltratio_croute('design',D);
st = find(strcmp(start,{'zero','fixed','stationary'})) - 1;
gl = NaN; if ~isempty(gls), gl = gls; end
rl = NaN; r = getf(opts,'rule','');
if ~isempty(r)
    rl = find(strcmpi(char(r),{'auto','present','thin','inner','outer','fine','finestep'})) - 1;
    if isempty(rl), error(errid,'%s: opts.rule must be ''auto'', ''present'', ''thin'', ''inner'', ''outer'', ''fine'' or ''finestep'' (the rules of the old inversion on paths).',fn); end
end
ov = [c0 st g0 gl double(logical(getf(opts,'verified',false))) NaN rl double(getf(opts,'hfac',NaN)) NaN NaN];
if ~isempty(vol)
    if isfield(vol,'breaks'), b = vol.breaks; else, b = vol.lam(2:end-1); end
    if isfield(vol,'omega') && ~isempty(vol.omega), om = vol.omega; else, om = vol.om; end
    ov = [ov 1 numel(om) double(b(:).') double(om(:).')];
    if ~isscalar(c), ov = [ov double(c(:).')]; end
end
vp = [double(getf(opts,'vtol',NaN)) double(getf(opts,'phi',NaN))];
end

function mexerr(ME,fn,errid)
% an error of the C engine (after the checks of these programs: a case the engine refuses) in the words of these
% programs: the calling function's name, g0, verified = true
if ~strncmp(ME.identifier,'ltratio:',8), rethrow(ME); end
m = regexprep(ME.message,'^(dist_cdf|dist_pdf|dist_quantile|ltratio_cdf|ltratio_pdf|ltratio_icdf)',fn);
m = strrep(strrep(strrep(m,'gamma0 != 0','g0 ~= 0'),'(gamma0 = ','(g0 = '),'verified = 1','verified = true');
error(errid,'%s',m);
end

function bad = par_verify(fn,which,v,D,xs,c,c0,start,g0,gls,vol,vtol,opts,errid)
% verified = true: the values v (which = 1 the distribution function, 2 the density) at xs a second time by the old checked
% evaluation.  Where the two differ by more than vtol (the density relative to max(1, f)), or the second evaluation has no
% value (NaN), the value is not verified: bad is true there (the caller returns NaN), and the warning dfdet:verified names
% the largest difference with both values, and one the arguments at which the second evaluation has no value.  (Until
% 19 December 2026 the formula's value was returned with the warning; in the laws with a fixed start and two breaks or
% more that were wrong then, it was the wrong one of the two.  Neither value is the checked one when they differ, so none
% is returned; a larger vtol accepts a looser agreement.)  Where the old engines refuse the case, an error
cas = '';
if isempty(vol) && isscalar(c)
    S = ltratio_spec(D,struct('start',start,'g0',g0,'gls',gls)); cas = S.case;
end
if isempty(cas)
    eng = 'the general engine''s checked inversion on paths';
else
    eng = sprintf('the classical engine (case %s, verified = true)',cas);
end
try
    if ~isempty(cas)
        o = struct('c0',c0,'g0',g0,'verified',true,'engine','classical');
        if which == 1, md = 'cdf'; else, md = 'pdf'; end
        w = ltratio_dist(xs,cas,c,o,md);
    else
        o = struct('c0',c0,'start',start,'g0',g0,'gls',gls,'vol',vol,'verified',true,'vtol',vtol);
        for f = {'phi','hfac','rule'}, if isfield(opts,f{1}) && ~isempty(opts.(f{1})), o.(f{1}) = opts.(f{1}); end, end
        if which == 1, w = dfdet_cdf_old(xs,D,c,o); else, w = dfdet_pdf_old(xs,D,c,o); end
    end
catch ME
    if ~(strncmp(ME.identifier,'ltratio:',8) || strncmp(ME.identifier,'dfdet:',6) || strncmp(ME.identifier,'dfx:',4)), rethrow(ME); end
    error(errid,'%s: verified = true: there is no second evaluation of this case (the old engines refuse it: %s)',fn,ME.message);
end
w = w(:); v = v(:); xs = xs(:);
if which == 2, d = abs(v - w)./max(1,abs(w)); else, d = abs(v - w); end
bad = ~(d <= vtol) & ~(isnan(v) & isnan(w) & isnan(xs));     % (a NaN argument stays NaN)
kb = find(bad & ~isnan(d));
if ~isempty(kb)
    [dm,i] = max(d(kb)); k = kb(i); s = ''; if numel(kb) > 1, s = 's'; end
    warning('dfdet:verified',['%s, verified = true: the formula along parabolas and %s differ by %.3g at x = %.17g (%.17g and %.17g), ' ...
        'more than vtol = %g; NaN is returned at the %d argument%s where they differ by more'],fn,eng,dm,xs(k),v(k),w(k),vtol,numel(kb),s);
end
kn = find(bad & isnan(w) & ~isnan(v));
if ~isempty(kn)
    s = ''; if numel(kn) > 1, s = 's'; end
    warning('dfdet:verified','%s, verified = true: %s has no value at %d argument%s (the first: x = %.17g); NaN is returned there',fn,eng,numel(kn),s,xs(kn(1)));
end
end

% =====================================================================================================================
% Constants of the rules
% =====================================================================================================================
function K = kc(Kn)
% the constants (kc(K) replaces them: the development switches of DFDET_PAR('dev', ...))
persistent KK
if nargin > 0, KK = Kn; K = KK; return, end
if ~isempty(KK), K = KK; return, end
K = struct;
K.NG = 16;
[K.GX,K.GW] = gauss(16);
NG = K.NG;
R = zeros(NG); I = zeros(NG);
for g = 1:NG
    p = legendre(NG,K.GX(g));
    for n = 0:NG-1
        f = (2*n + 1)*p(n+1);
        switch mod(n,4)
            case 0, R(n+1,g) = f;
            case 1, I(n+1,g) = f;
            case 2, R(n+1,g) = -f;
            case 3, I(n+1,g) = -f;
        end
    end
end
K.PLR = R; K.PLI = I;
K.AF = 10; K.DEXT = 7;
K.XW = extweights(K,1,K.DEXT); K.XW2 = extweights(K,2,K.DEXT);
K.BARYG = zeros(1,NG);
for g = 1:NG, K.BARYG(g) = 1/prod(K.GX(g) - K.GX([1:g-1, g+1:NG])); end
K.PKW = [1 6]; K.PKWM = 0.25; K.PKDOM = 0.25; K.PKD = 16; K.RESMAX = 0.5; K.ZSF = 5e-3; K.FPF = 0.25; K.KG = 40; K.NTAU = 20;
K.CP2MAX = 12;
% (the range of GLS detrending with a fixed start and trend functions that do not vanish at the origin, see PARAB2: found
% against the sum over the nodes itself, 19 December 2026, DFLimit.jl)
K.GLSCG = 200; K.GLSCG0 = 50;
K.TFP = true; K.TFPZ = 0.5; K.TFPH = 1;
% (the turning side by the ray at the turn, psid_ray of DFPar.jl: the turn's step in z at most TZSTEP grid panels, its
% panels at most THMAX wide in theta; no split where lam u* <= THB; a zero of P near the ray where |P(sc)| < BRK_TAU
% max(1, |sc|^r |P_r|), the break BRK_DELTA below the first such L; the ray by Gauss-Laguerre (32 points) where lam u_m >=
% LAGMIN and that ratio stays above RAYTAU)
K.TZSTEP = 2; K.THMAX = 0.5; K.THB = 1.5; K.BRK_TAU = 0.3; K.BRK_DELTA = 0.15; K.RAYTAU = 0.35; K.LAGMIN = 6;
% (the ray: the Laguerre rule only where the integrand falls by less than RAYFALL a unit of lam s, and with a fixed start
% where lam |P/P'|/(1 + |g0^2 s N/P|) >= RAYLAGM, its panels then at most RAYHF/lam wide; a fixed start's break where the
% integrand rises by RAYGROW along the ray; the turn's step with a fixed start at most TURNF times the scale of
% exp(g0^2 s N/P), at least TURNHMIN; A's part by panels in y to APANF times its rule's end where A dies out)
K.RAYFALL = 0.2; K.RAYLAGM = 4; K.RAYHF = 4; K.RAYMIN = 1e-290; K.RAYGROW = 3; K.TURNF = 3; K.TURNHMIN = 1e-5; K.APANF = 4;
J = diag(2*(1:32) - 1) + diag(1:31,1) + diag(1:31,-1);
[V,E] = eig(J); [K.LGx,ix] = sort(diag(E)); V = V(:,ix); K.LGw = V(1,:)'.^2;
% (a fixed start: w_k L_m(x_k) for m = 30, 31, L_m the Laguerre polynomials, the last coefficients of an integrand from its
% values at the nodes; the rule is taken where they are below RAYLTOL of the first value.  The ray's panels: the largest change
% of the log of the integrand over one)
a = ones(32,1); b = 1 - K.LGx; for m = 1:30, d = ((2*m + 1 - K.LGx).*b - m*a)/(m + 1); a = b; b = d; end
K.LGt = K.LGw.*[a b]; K.RAYLTOL = 1e-7; K.RAYVAR = 10;
% (the grid with a fixed start, STARTPHASE: the octaves [2^j, 2^(j+1)], j = GVO0 to 2, that its phase may ask to be finer; finer
% where that phase turns by more than STARTK radians a unit of log z^2, the quadratic part left on half a panel at most
% STARTRES radians; GSUBUP panels an octave at least above the unit root; the rules on [0, e] while the phase there is at
% most FIXPH.  Above the unit root the crest (STARTPHASE): below e^CRESTFINE the start's rule is on whatever the phase is, with twice
% the resolution, and below e^CRESTMIN there is no value, since E is zero below e^-700 and the start's factor is cut at e^700, so
% that their product, of order one, is lost (F was off by up to 2e-3 there, without a sign))
K.GVO0 = -6; K.STARTK = 16; K.STARTRES = 1/16; K.GSUBUP = 8; K.FIXPH = 3; K.CRESTFINE = -200; K.CRESTMIN = -650;
% (GLS detrending with the start in the denominator, c > 0: the largest ratio of the panels above z = 1; with 1.5 F was off by up
% to 1e-5 at g0 < 1)
K.RATIOGLS = 1.3;
% (the rule in y with a fixed start: NHSTART, YCHIRP from NCCHIRP half periods on, and NHUP from NCUP)
K.SDMIN = 0.01; K.NCCHIRP = 25; K.NCUP = 16;
% (the break of a fixed start's turning side, SETTLE: what the leaf that ends at it may leave unresolved; where its base interval
% leaves more than BRKFIRST, each step must leave less than a tenth of the last; the break not below lam u* = BRKLOW.  A leaf
% below the break gets 65 points only where 33 leave less than NEAR65.  APANOK: |A| below ANEG from its break on is negligible)
K.BRKTOL = 1e-9; K.BRKFIRST = 1e-5; K.BRKLOW = 800; K.NEAR65 = 1e-5; K.ANEG = 1e-14;
K.LG0 = -45; K.LTOP = 54; K.WB = 1;
K.BASES = [-45 -21 -12 -8 -5 -2 1 4 7 12 18 27 36 45 54];
K.NB = numel(K.BASES) - 1; K.DMAX = 5; K.MTF = 10;
[K.CC9x,K.CC9] = ccdata(9); [K.CC17x,K.CC17] = ccdata(17); [K.CC33x,K.CC33] = ccdata(33); [K.CC65x,K.CC65] = ccdata(65);
K.UM9 = umat(9,K.MTF*8 + 1); K.UM17 = umat(17,K.MTF*16 + 1); K.UM33 = umat(33,K.MTF*32 + 1); K.UM65 = umat(65,K.MTF*64 + 1);
K.LTOP0 = 12; K.NASY = 10; K.WF = K.WB/2^K.DMAX;
K.NMAP = round((K.LTOP - K.LG0)/K.WB)*2^K.DMAX;
K.TTOL = 2e-12; K.TTOLD = 3e-11;
% (the fill of the table by shared panels, PSIB: the cells in L on which the first panel is chosen, the largest number of
% nodes times arguments taken together)
K.PSCELL = 3; K.PSMAX = 40000;
% (a value from the table by its polynomials, YTAB: NYV values together)
K.NYV = 40;
K.NHALF = 64; K.MUS = 0.05; K.LA1 = 24;
% (the rules in y of the turning side: at most NHMAX half periods, NGC2 points on the chirp's half periods merged into S's
% rule, YBPAR the (osub, nfh, ngyf) of the base rules YNS; the tails by the DE rule of Ooura and Mori, h = 1/8)
K.NHMAX = 512; K.NGC2 = 12; K.ADEPH = 0.5; K.YBPAR = [1 0 10; 2 2 16; 3 6 24; 4 10 40];
[K.DExc,K.DEwc,K.DExs,K.DEws] = derule(0.125);
[K.GA8x,K.GA8w] = gauss(8);
K.QG = 0.2; K.NGAP = 16; K.UNRESMAX = 2e-8;
% (the guard's checks at the nodes with a fixed start, expchk: the exponent from the stored coefficients against the linear
% system's at most CHKMAX (624 laws with a fixed start, c from -30 to 4, up to eight breaks: 1.5e-11 at most in DFLimit.jl;
% the ten laws that were wrong until 19 December 2026 by the one circle: 3.9e-8 to 3.4e-3), the log of the transform's
% modulus at most PHIMAX (the weaker check: above it in three of those ten laws only); NCIRC false takes the start's
% numerator from the one circle, as before 19 December 2026, for the tests: DFDET_PAR('dev', ...))
K.CHKMAX = 1e-9; K.PHIMAX = 1e-8; K.NCIRC = true;
% (the nodes that BLOCKCHK compares)
K.NBCHK = 12;

% (a normal component by the shift of the argument: the expansion in i eta/x above log(eta) + SLTAY, the real tables read
% from log(eta) - SLLOW, the window of half-width SW_R in L about log|x| from |x| = SW_X eta, the chirp's phase on a fixed
% panel at most SPHMAX)
K.SLTAY = 9; K.SLLOW = 18; K.SW_R = 0.5; K.SW_X = 2; K.SPHMAX = 6;
KK = K;
end

function [x,w] = gauss(n)
% Gauss-Legendre nodes and weights on [-1, 1] (Golub-Welsch, the nodes increasing), cached
persistent GC
if isempty(GC), GC = {}; end
if n <= numel(GC) && ~isempty(GC{n}), x = GC{n}{1}; w = GC{n}{2}; return, end
k = (1:n-1)';
b = k./sqrt(4*k.^2 - 1);
[V,E] = eig(diag(b,1) + diag(b,-1));
[x,ix] = sort(diag(E)); V = V(:,ix);
w = 2*V(1,:)'.^2;
GC{n} = {x,w};
end

function p = legendre(n,x)
% P_0 .. P_{n-1} at x
p = zeros(n,1); p(1) = 1; if n > 1, p(2) = x; end
for k = 2:n-1, p(k+1) = ((2*k - 1)*x*p(k) - (k - 1)*p(k-1))/k; end
end

function w = extweights(K,gsub,d)
% the integral over [0, e/2] of the degree-d Legendre fit (L2 on [e/2, e]) of the values at the nodes of the gsub
% panels of ratio 2^(1/gsub) that make up [e/2, e], in the variable of [e/2, e] (so times e/4); z = 0 is xi = -3
Qv = zeros(d + 1,1); Qv(1) = 2;
for n = 1:d
    pa = legendre(n + 2,-1); pb = legendre(n + 2,-3);
    Qv(n+1) = ((pa(n+2) - pa(n)) - (pb(n+2) - pb(n)))/(2*n + 1);
end
ed = 2.^((0:gsub)/gsub - 1);
w = zeros(K.NG*gsub,1); i = 0;
for k = 1:gsub
    a = 4*ed(k) - 3; b = 4*ed(k+1) - 3; hk = (b - a)/2; mk = (a + b)/2;
    for g = 1:K.NG
        xi = mk + hk*K.GX(g); Wj = hk*K.GW(g);
        P = legendre(d + 1,xi);
        s = 0; for n = 0:d, s = s + (2*n + 1)/2*P(n+1)*Qv(n+1); end
        i = i + 1; w(i) = Wj*s;
    end
end
end

function [x,M] = ccdata(n)
% Chebyshev points of the second kind on [-1, 1] (increasing), and the matrix values -> coefficients
x = -cos(pi*(0:n-1)'/(n - 1));
M = zeros(n);
for j = 0:n-1
    for k = 0:n-1
        cj = 1; if j == 0 || j == n - 1, cj = 2; end
        ck = 1; if k == 0 || k == n - 1, ck = 2; end
        M(j+1,k+1) = 2/((n - 1)*cj*ck)*cos(pi*j*(n - 1 - k)/(n - 1));
    end
end
end

function U = umat(n,mt)
% the mt uniform points of [-1, 1] from the Chebyshev coefficients: mt x n
U = zeros(mt,n);
for i = 1:mt
    t = acos(min(max(2*(i - 1)/(mt - 1) - 1,-1),1));
    for j = 0:n-1, U(i,j+1) = cos(j*t); end
end
end

function [xc,wc,xs,ws] = derule(h)
% the double-exponential rule of Ooura and Mori (1999) for Fourier-type integrals (DERULE of DFPar.jl):
%   int_0^inf f(t) e^{i s t} dt = M h sum_k [f(M phi(t_k)) phi'(t_k) cos(M phi(t_k))]_{t_k = (k - 1/2) h}
%                                 + i s M h sum_k [f(M phi(t_k)) phi'(t_k) sin(M phi(t_k))]_{t_k = k h},   M h = pi,
%   phi(t) = t/(1 - exp(-2t - alpha (1 - e^{-t}) - beta (e^t - 1))), beta = 1/4, alpha = beta/sqrt(1 + M log(1 + M)/(4 pi));
% the nodes x = M phi and the weights M h phi' cos (wc) and M h phi' sin (ws) where the weight exceeds 1e-17 (the sine
% and cosine of M phi near k pi from M (phi - t), without cancellation)
M = pi/h; beta = 0.25; alpha = beta/sqrt(1 + M*log(1 + M)/(4*pi)); a = 2 + alpha + beta; b = ((alpha - beta) + a^2)/2;
xc = zeros(0,1); wc = xc; xs = xc; ws = xc;
for k = -600:600
    t = (k - 0.5)*h; [ph,dph,dl] = phid(t); x = M*ph;
    if t > 1, w = M*h*dph*((-1)^k*sin(M*dl)); else, w = M*h*dph*cos(x); end
    if isfinite(w) && abs(w) > 1e-17 && x > 0, xc(end+1,1) = x; wc(end+1,1) = w; end %#ok<AGROW>
    t = k*h; [ph,dph,dl] = phid(t); x = M*ph;
    if t > 1, w = M*h*dph*((-1)^k*sin(M*dl)); else, w = M*h*dph*sin(x); end
    if isfinite(w) && abs(w) > 1e-17 && x > 0, xs(end+1,1) = x; ws(end+1,1) = w; end %#ok<AGROW>
end
    function [ph,dph,dl] = phid(t)
        % (phi, phi', phi - t; near 0, D = a t - b t^2 + ...)
        if abs(t) < 1e-8, ph = 1/(a - b*t); dph = b/a^2; dl = 1/a - t; return, end
        Ee = exp(-2*t - alpha*(1 - exp(-t)) - beta*(exp(t) - 1)); D = 1 - Ee;
        ph = t/D; dph = (D - t*Ee*(2 + alpha*exp(-t) + beta*exp(t)))/D^2; dl = t*Ee/D;
    end
end

% =====================================================================================================================
% The Filon factor
% =====================================================================================================================
function J = sphj(K,a)
% j_n(a), n = 0..NG-1 (rows), for |a| >= AF (columns): upward recurrence for |a| > NG + 1/2, Miller's backward recurrence
% with the normalisation sum (2n+1) j_n^2 = 1 below
NG = K.NG; a = a(:).'; x = abs(a); J = zeros(NG,numel(a));
up = x > NG + 0.5;
if any(up)
    xu = x(up); sx = sin(xu); cx = cos(xu);
    Ju = zeros(NG,numel(xu));
    Ju(1,:) = sx./xu; Ju(2,:) = sx./(xu.*xu) - cx./xu;
    for n = 1:NG-2, Ju(n+2,:) = (2*n + 1)./xu.*Ju(n+1,:) - Ju(n,:); end
    J(:,up) = Ju;
end
dn = ~up;
if any(dn)
    xd = x(dn); m = numel(xd); Jd = zeros(NG,m);
    Nm = NG + 26; fp = zeros(1,m); fc = 1e-150*ones(1,m); S = zeros(1,m);
    for n = Nm:-1:1
        S = S + (2*n + 1)*fc.*fc;
        fm = (2*n + 1)./xd.*fc - fp;
        if n - 1 <= NG - 1, Jd(n,:) = fm; end
        fp = fc; fc = fm;
    end
    S = S + fc.*fc;
    sc = 1./sqrt(S);
    sx = sin(xd); cx = cos(xd); j0 = sx./xd; j1 = sx./(xd.*xd) - cx./xd;
    big = abs(j0) >= abs(j1);
    fl = (big & sign(j0) ~= sign(Jd(1,:))) | (~big & sign(j1) ~= sign(Jd(2,:)));
    sc(fl) = -sc(fl);
    J(:,dn) = Jd.*sc;
end
neg = a < 0;
if any(neg), J(2:2:NG,neg) = -J(2:2:NG,neg); end
end

function Kf = filonK(K,a)
% K_g(a) = sum_n (2n+1) i^n j_n(a) P_n(x_g) (NG x numel(a)): the Filon factor; e^{i a x_g} for |a| < AF
a = a(:).';
Kf = complex(zeros(K.NG,numel(a)));
sm = abs(a) < K.AF;
if any(sm), Kf(:,sm) = cisx(K.GX*a(sm)); end
bg = ~sm;
if any(bg)
    J = sphj(K,a(bg));
    Kf(:,bg) = complex(K.PLR.'*J,K.PLI.'*J);
end
end

function z = cisx(x)
z = complex(cos(x),sin(x));
end

% =====================================================================================================================
% The grid in z and the data (parab2, grid2, nodedata of DFPar.jl)
% =====================================================================================================================
function Q = parab2(D,c,c0,start,g0,gls,vol)
% the setup: the transforms on the grid in z (interpolated in z^2 near zero); nothing of Psi is computed here
K = kc();
VM = [];
if ~isempty(vol)
    [VM,c1] = dfdet_vol('args','dfdet_par',D,c,struct('vol',vol),start,g0,gls,false,true);
    if isempty(VM), c = c1; end
end
if isempty(VM)
    Mo = dfdet_startmodel(D,c,start,g0,gls); cc = double(c);
else
    Mo = VM; cc = 0;
end
fixed = strcmp(Mo.start,'fixed');
if fixed, g02 = Mo.g0^2; lam = 0.5 + Mo.kappa*g02; else, g02 = 0; lam = 0.5; end
% (a fixed start: finer panels from |c g0| = 25 and from |c g0| = 80, the transforms at every node from 25; with regimes the
% start counts in units of the standard deviation of the first one, the finer panels are taken always and the finest from 60
% on, since by the thresholds above some laws of moderate size were left unresolved, with F off by up to 7e-2; DFPar.jl)
cg = 0; cs = [25 80];
if fixed, cg = abs(min(c)*Mo.g0); if ~isempty(VM), cg = cg/VM.om(1); cs = [0 60]; end, end
lvl = fixed*((cg >= cs(1)) + (cg >= cs(2)));
% (GLS detrending with the start in the denominator, DFDET_GLS: its range, |c g0| (int delta_0^2)^{1/2}; the norm of B y - bq/2
% = s is that of delta_0)
shifted = fixed && Mo.cq ~= 0;
if shifted
    cgd = cg*norm(Mo.B*Mo.yb - Mo.bq/2);
    if c0 == 0, cgm = K.GLSCG; else, cgm = K.GLSCG0; end
    if ~(cgd <= cgm*(1 + 1e-12))                            % (a value at the limit itself, up to rounding)
        error('dfdet:args',['GLS detrending with a fixed start and trend functions that do not vanish at the origin: the largest |c| times ' ...
            '|g0| (int delta_0^2)^{1/2}, delta_0 the function of the span that is one at the origin (with regimes over omega_1), must be ' ...
            'at most %g, and %g with c0 ~= 0; it is %.4g here.'],K.GLSCG,K.GLSCG0,cgd);
    end
end
if ~fixed, gsub = 1; else, gs3 = [2 4 6]; gsub = gs3(lvl+1); end
ru3 = [1.5 1.2 1.1]; ph3 = [4 2 1]; zg = 2;
ratio_up = ru3(lvl+1); phmax = ph3(lvl+1); interp = lvl == 0;
% (the transforms by the merged blocks of DFDET_TREE, all nodes together; LTRATIO_SWITCH('fast',false):
% one evaluation of DFDET_MGF a node, and the table one argument after the other)
fast = ltratio_switch('fast'); Tr = [];
if fast && K.NCIRC, Tr = dfdet_tree('model',D,c,Mo,gls,1e-13); end
if fixed && isempty(Tr), fast = false; end           % (a fixed start without blocks: that route as a whole as well)
if isempty(Tr), dat = @(t) mgfdat(Mo,cc,t,fixed); else, dat = @(t) treedat(Tr,t); end
gv = ones(1,9); fine = false; dbl = true; ups = fixed && isempty(VM) && double(c(1)) > 0;                        % (the panels that the octaves from 2^GVO0 up need for the start's phase)
if shifted
    % the start adds Vm = g0^2 Im cf'(0) to the mean of V, and the transform the factor exp(i z^2 Vm) about: the geometric
    % panels end at z = 1 (above it the grid counts that phase), each with at most 6 radians of it
    [~,f1] = dat(1e-4); Vm = g02*abs(imag(f1))/1e-4;
    zg = 1; gv = min(max(ceil(2*log(2)*Vm*4.^(K.GVO0+1:K.GVO0+9)/6),1),40);
elseif fixed
    [Kv,Kup,crest] = startphase(K,dat,g02,1e-13,max(abs(double(c(:)))),ups); dbl = crest >= K.CRESTMIN;
    low = dbl && crest < K.CRESTFINE;                % (where the crest counts, twice the resolution: the two exponents are large and nearly cancel)
    fine = dbl && (max([Kv Kup]) > K.STARTK || low); % (a law without a value: the coarsest grid will do)
    if fine, gv = min(max(ceil(log(2)/2*sqrt(Kv/(K.STARTRES/(1 + low)))),1),40*(1 + 9*low)); end
    % (above the unit root the peak at u_c lies in the octaves below as well, where the start's phase is small)
    if fine && ups, gsub = max(gsub,K.GSUBUP*(1 + low)); end
    if max(gv) > gsub || fine, interp = false; end
end
if shifted && ups, ratio_up = min(ratio_up,K.RATIOGLS); end
if isempty(Tr)
    G = grid2(K,Mo,cc,fixed,g02,1e-13,zg,ratio_up,phmax,K.NTAU,interp,gsub,shifted,gv,fine);
else
    G = grid2b(K,Tr,fixed,g02,1e-13,zg,ratio_up,phmax,K.NTAU,interp,gsub,double(c0),shifted,gv,fine);
    % (the closed form is a reference at and below the unit root, for a few trend functions of low degree and without regimes)
    if fixed && isempty(VM) && cc <= 0 && ~shifted && Mo.P.p <= 12 && Mo.P.deg <= 7, [G.chk,G.lphi] = blockchk(G,Mo,cc,g02); end
end
Q = G; Q.fast = fast; Q.gmax = max(gsub,G.gmax);
Q.g02 = g02; Q.lam = lam; Q.c0 = double(c0);
% (lam and the scale of the start's factor in u: the phase about u = 0; the half periods of the rule in y, how far out the
% mass of T lies, at least and at most, and the half periods to where its factor dies out)
Q.nul = lam; if g02 ~= 0 && G.r > 0, Q.nul = lam + g02*abs(G.N(1,1)); end
Q.nh = K.NHALF; Q.mlo = 0; Q.mt = 0; Q.nc = 0;
if shifted && c0 ~= 0
    [Q.nh,Q.mlo,Q.mt,Q.nc] = nhgls(K,dat,abs(Mo.g0),double(c0),G.vm);
elseif fixed
    g1 = abs(Mo.g0); if ~isempty(VM), g1 = g1/VM.om(1); end
    [Q.nh,Q.mlo,Q.mt,Q.nc] = nhstart(K,double(c(:)).',g1,double(c0),G.vm);
end
if fixed && max(double(c(:))) > 0, [Q.mlo,Q.mt,Q.nc] = nhup(K,Q,shifted); end
if ~dbl, Q.chk = Inf; end                            % (no value: NODESOK, GUARDWHY)
Q.tabs = {[],[]}; Q.gap = [];
Q.D = D; Q.c = c; Q.start = start; Q.g0 = g0; Q.gls = gls; Q.vol = vol;
if gsub == 1, Q.xw = K.XW; elseif gsub == 2, Q.xw = K.XW2; else, Q.xw = extweights(K,gsub,K.DEXT); end
Q.gsub = gsub;
if isempty(VM), Q.cpk = max(double(c),0); else, Q.cpk = 0; end
Q.zm = sqrt(G.taum); if fixed && G.taum == 0, Q.zm = 1; end
Q.neng = 0;
Q.cmin = min(c(:))*max(1,g02);
Q.fixed = fixed; Q.invol = ~isempty(VM);
[Q.pkY,Q.pkR,Q.pkok] = peakroots(K,G.C,G.z,G.r,isempty(VM) && isscalar(c) && c > 0);
Q.key = '';
end

function [lD,cf,C,N] = mgfdat(Mo,cc,tau,fixed)
% log D_V (its real part; the imaginary one modulo 2 pi) and the start's part cf of the exponent at t = i tau, by DFDET_MGF, and the
% coefficients of P and N
if nargout > 2, [~,~,mu] = dfdet_mgf(Mo,cc,complex(0,1e-6)); [lD,C,N,cf] = nodedata(Mo,cc,tau,numel(mu),fixed,[0 0]); return, end
lD = complex(zeros(1,numel(tau))); cf = lD;
for k = 1:numel(tau), [~,lD(k),~,fx] = dfdet_mgf(Mo,cc,complex(0,tau(k))); cf(k) = fx.cf; end
end

function [lD,cf,C,N] = treedat(Tr,tau)
% the same by the merged blocks
[lD,C,N,cf] = dfdet_tree('eval',Tr,tau);
end

function [Kv,Kup,crest] = startphase(K,dat,g02,tol,cmax,up)
% the turning of a fixed start's factor exp(g0^2 cf): K radians a unit of log z^2, about z^2 g0^2 times the integral of the
% start's square; the panels' rule follows a linear phase, and leaves K (log 2/gsub)^2/4 of a quadratic one.  Kv: the largest K
% in each octave [2^j, 2^(j+1)], j = GVO0 to 2, where the integrand is not yet negligible.  Kup: above these octaves, where the
% panels follow a linear phase in z, the part of K that is not linear, z^2 |phase''|/2, up to z = |c|, beyond which the phase
% is linear.  (The levels by |c g0| do not see it: the phase is large for a large g0 at a small |c| too: no deterministic
% terms, c = -2.7, g0 = 29 had F off by 5e-5 and an intercept, c = c0 = -6.7, g0 = 12 by 8e-8 until December 2026, without a
% warning; startphase of DFPar.jl)
%
% Above the unit root (up: one regime, c > 0) a node counts also where the largest over u of the transform of U and V is not
% negligible (UPCREST): far from zero U is about c V, and where the transform of V alone has fallen to 1e-60 the factor exp(g0^2 s
% N/P) brings it back; crest is the log of the least modulus of V's transform at which that happens.  V is of the order g0^2
% e^{2c}/2c there, and the whole integrand can lie below the octaves from 2^GVO0 up: octaves are added in front of Kv while the
% lowest turns by more than STARTK (until January 2027 the rule saw nothing there, and the law was left on the coarsest grid)
no = 9; ku = 4*max(K.GVO0 + no,ceil(log2(max(cmax,1)))); zs = 2.^((4*K.GVO0:ku)/4);
[on,ic,m] = live(zs); crest = min(0,m);
Kv = zeros(1,no); Kup = 0; du = log(2)/4; q = [0, g02*abs(diff(ic))*(2/log(2))]; k1 = max(q(2:5));
for k = 2:numel(zs)
    if ~on(k-1), continue, end
    o = floor((k - 2)/4) + 1;
    if o > no
        Kup = max(Kup,g02*abs((ic(k) - 2*ic(k-1) + ic(k-2))/du^2 - (ic(k) - ic(k-2))/(2*du))/2);
    else
        Kv(o) = max(Kv(o),q(k));
    end
end
j = K.GVO0;
while up && k1 > K.STARTK && j > -K.KG + 1
    j = j - 1; [on,ic,m] = live(2.^(j + (0:4)/4)); crest = min(crest,m);
    q = g02*abs(diff(ic))*(2/log(2)); k1 = max(q); Kv = [max([0, q(on(1:4))]), Kv]; %#ok<AGROW>
end
    function [on,ic,m] = live(z)
        % the nodes that count, Im cf there, and the least log modulus among those (but the last) that count by the second test only
        if up, [lD,cf,C,N] = dat(z.^2); else, [lD,cf] = dat(z.^2); end
        v = -real(lD)/2 + g02*real(cf); ic = imag(cf); on = v > log(tol); m = 0; if ~up, return, end
        k = find(~on); k = k(v(k) + upcrest(C(:,k),N(:,k),g02) > log(tol)); on(k) = true; m = min([0, v(k(k < numel(z)))]);
    end
end

function b = upcrest(C,N,g02)
% the largest over u, of either sign, of the log of |P(iu)^{-1/2} exp(g0^2 iu N(iu)/P(iu))| at the nodes whose coefficients are the
% columns of C and N, not below zero: a scan, and a golden section about its best
r = size(C,1) - 1; n = size(C,2); b = zeros(1,n); if r == 0 || n == 0, return, end
    function v = f(x,sg)
        s = 1i*sg*exp(x); Pv = C(r+1,:); for m = r:-1:1, Pv = Pv.*s + C(m,:); end
        Nv = N(r,:); for m = r-1:-1:1, Nv = Nv.*s + N(m,:); end
        v = g02*real(s.*Nv./Pv) - log(abs(Pv))/2;
    end
g = 0.6180339887498949; xs = (-40:20)/2;
for sg = [-1 1]
    V = zeros(numel(xs),n); for i = 1:numel(xs), V(i,:) = f(xs(i),sg); end
    [v,i] = max(V,[],1); lo = xs(i) - 0.5; hi = lo + 1;
    x1 = hi - g*(hi - lo); x2 = lo + g*(hi - lo); f1 = f(x1,sg); f2 = f(x2,sg);
    for it = 1:20
        k = f1 > f2; hi(k) = x2(k); lo(~k) = x1(~k);
        y1 = x1; h1 = f1; x1(~k) = x2(~k); f1(~k) = f2(~k); x2(k) = y1(k); f2(k) = h1(k);
        x1(k) = hi(k) - g*(hi(k) - lo(k)); x2(~k) = lo(~k) + g*(hi(~k) - lo(~k));
        y = x2; y(k) = x1(k); h = f(y,sg); f1(k) = h(k); f2(~k) = h(~k);
    end
    b = max([b; v; f1; f2],[],1);
end
end

function [nh,mlo,mhi,nc] = nhstart(K,c,g,c0,vm)
% the half periods nh of the rule in y with a fixed start at g (units of the first regime's standard deviation), and how far
% out the mass of T lies (mlo to mhi).  Where T is concentrated, about m with a spread sd << |m|, Psi(q^2/(4 y^2)) has a factor
% exp(-i y^2 (m/q)^2), which at q near m cancels the turning of the kernel, and the integrand dies out only like
% exp(-2 (sd (m/q)^2 y^2/m)^2): Euler's averages of a rule that ends before it see no alternating series.  To 1e-13 at
% (m/q)^2 y^2 = 3.9 |m|/sd (nc half periods).  For a large g, T = z1 + (c - c0) sqrt(V) with sqrt(V) = a^{1/2} g + z2, a = int
% e^{2cr} dr, z1 and z2 normal, so with b = 2c and d = c - c0: m = d a^{1/2} g and sd^2 = 1 + 2 d (e^b/a - 1)/b + d^2 (1 + e^b -
% 2 e^b/a)/b^2; with g^2 + 1 for g^2 the mass of a zero start is covered too, whose 64 half periods are enough down to c =
% -500.  With trend functions T is less concentrated, and the length of no deterministic terms is enough.  The mass of T itself
% lies at |c - c0| vm^{1/2}, vm the mean of V, the start's part included (nhstart of DFPar.jl)
n = 0;
for ci = c
    b = 2*ci; d = ci - c0;
    if abs(b) < 1e-4, a = 1; c1 = 0.5; else, a = expm1(b)/b; c1 = (exp(b)/a - 1)/b; end
    if abs(b) < 1e-2, v2 = 1/3; else, v2 = (1 + exp(b) - 2*exp(b)/a)/b^2; end
    n = max(n,abs(d)*sqrt(a*(1 + g*g))/sqrt(max(1 + 2*d*c1 + d*d*v2,K.SDMIN)));
end
nc = ceil(min(3.9*n/pi,K.NHMAX - 21)); nh = min(max(32*ceil((nc + 21)/32),K.NHALF),K.NHMAX);
mlo = min(abs(c - c0))*sqrt(vm); mhi = max(abs(c - c0))*sqrt(vm);
end

function [nh,mlo,mhi,nc] = nhgls(K,dat,g,c0,vm)
% the same with the start in the denominator (GLS detrending, DFDET_GLS) and c0 ~= 0: the start stays in V, U is not near c V,
% and T = U/sqrt(V) - c0 sqrt(V) lies about |c0| vm^{1/2}, up to U/sqrt(V), of the order |g|/2, with the spread |c0| sd(V)/(2
% vm^{1/2}), sd(V) from the modulus of the transform near zero.  (By the formula above an intercept with c = -20, g0 = 2, c0 =
% -5, cbar = -7 had 4 half periods for 60, and F off by 5e-4; nhgls of DFPar.jl)
t = 0.1/vm; [lD,cf] = dat(t); vv = max(real(lD) - 2*g*g*real(cf),0)/t^2;
m = abs(c0)*sqrt(vm); sd = sqrt(c0^2*vv/(4*vm) + K.SDMIN);
nc = ceil(min(3.9*m/sd/pi,K.NHMAX - 21)); nh = min(max(32*ceil((nc + 21)/32),K.NHALF),K.NHMAX);
mlo = max(m - g/2,0); mhi = m + g/2;
end

function [mlo,mt,nc] = nhup(K,Q,shifted)
% the same above the unit root: the factor dies out later than the two formulas say (F at q between zero and the mass was off by up
% to 3e-7 with 25 half periods, and with fewer the half periods of the factor were not merged in at all), so from NCUP half periods
% on twice as many, and at least as many as are merged in.  With the start in the denominator (GLS detrending) the mass lies at m =
% E U/(E V)^{1/2} - c0 (E V)^{1/2}, the means from the node nearest to 1e-3 R_t^{1/2}: U is near c V there, |c0| (E V)^{1/2} is not
% near m, and the merged half periods were the wrong ones (F off by up to 3e-4).  For large c the two terms nearly cancel: m to
% 1/500 of them.  (nhup of DFPar.jl)
mlo = Q.mlo; mt = Q.mt; nc = Q.nc;
if nc >= K.NCUP, nc = max(2*nc,K.NCCHIRP + 1); end
if shifted
    [~,k] = min(abs(Q.z - 1e-3*sqrt(Q.Rt))); sv = sqrt(Q.vm); m = abs(Q.g02*real(Q.N(1,k)/Q.C(1,k))/sv - Q.c0*sv);
    er = abs(Q.c0)*sv/500; mlo = max(m - er,0); mt = m + er;
end
end

function [e,kfin,gmax] = geoedges(K,zgp,gsub,gv)
% the edges of the geometric part, 0 and 2^-KG to zgp, gsub panels an octave, or gv (the octaves [2^j, 2^(j+1)] up to j =
% GVO0 + 8, its last entry, which stands for those above as well) where that is more; the first edge above which it is more (Inf: none); the panels of the
% finest octave
j = -K.KG:round(log2(zgp))-1; m = ones(size(j)); i = min(j - K.GVO0 - 8,0) + numel(gv); u = i >= 1; m(u) = gv(i(u)); gmax = max(m);
if gmax <= gsub, e = [0, zgp*2.^(-(gsub*(K.KG + round(log2(zgp))):-1:0)/gsub)]; kfin = Inf; return, end
m = max(m,gsub); e = cell(1,numel(j));
for i = 1:numel(j), e{i} = 2^(j(i) + 1)*2.^(-(m(i)-1:-1:0)/m(i)); end
kfin = 2 + sum(m(1:find(m > gsub,1)-1)); e = [0, 2^-K.KG, e{:}];
end

function fp = fixpanels(K,edges,np0,cf,g02)
% a fixed start without the interpolation: the panels p whose rules on [0, edges(p+1)] are taken from transforms of their own,
% for the edges below one up to which the start's phase g0^2 Im cf (cf at the grid's nodes) stays below FIXPH, one edge in half
% an octave.  (Without them every value of Psi sums the panels down to its extrapolation)
fp = zeros(1,0);
for p = 2:np0
    e = edges(p+1); if ~(e < 1 && g02*abs(imag(cf(K.NG*p))) <= K.FIXPH), break, end
    if isempty(fp) || e >= 1.4*edges(fp(end)+1), fp(end+1) = p; end %#ok<AGROW>
end
end

function [Y,R,ok] = peakroots(K,C,zs,r,on)
% the peak's root at every node of the grid (laws with the peak above the unit root, c > 0; otherwise empty): the root
% s_1 = 1/mu_1 of P(s) of least modulus (Newton from -C_1/C_2 until |ds| <= 1e-12 |s|, then one step more), as z^2 mu_1
% (Y), and the coefficients of R(s) = P(s)/(1 - mu_1 s) (deflated from the top, where the division by the large mu_1 is
% stable); a panel is ok where Newton settles and mu_1 dominates the other roots at its 16 nodes (Fujiwara's bound on them,
% 2 max_m |R_{m+1}|^(1/m) <= PKDOM |mu_1|; else the root found may change from node to node: a break at c = 2 has four
% roots of one size).  P is near zero at the peak, 1e-4 of its terms at c = 10, and one root behaves like c/t (a double
% pole of C_2 at z = 0), so P's coefficients interpolated in z (to 5e-11 relative) left P off by 1e-7; z^2 mu_1 and R's
% coefficients interpolate to 1e-14 (peakroots of DFLimit.jl, src/DFPar.jl; BARYGATHER)
NG = K.NG; n = numel(zs); np = floor(n/NG);
if ~(on && r >= 1), Y = complex(zeros(1,0)); R = complex(zeros(0,0)); ok = false(1,0); return, end
s = -C(1,:)./C(2,:); good = false(1,n); act = true(1,n);
for it = 1:40                                        % (Newton at all nodes together, each to its own end)
    k = find(act); if isempty(k), break, end
    ds = nstep(C(:,k),r,s(k)); s(k) = s(k) - ds;
    bad = ~isfinite(s(k)); act(k(bad)) = false;
    cv = ~bad & abs(ds) <= 1e-12*abs(s(k));
    kc = k(cv);
    if ~isempty(kc)
        s(kc) = s(kc) - nstep(C(:,kc),r,s(kc)); good(kc) = isfinite(s(kc)); act(kc) = false;
    end
end
ok = true(1,np); pnode = floor((0:n-1)/NG) + 1;
ok(pnode(~good)) = false;
mu = 1./s; Y = zs.^2.*mu; Y(~good) = 0;
R = complex(zeros(r,n));
R(r,:) = -C(r+1,:)./mu;
for m = r:-1:2, R(m-1,:) = (R(m,:) - C(m,:))./mu; end
B = zeros(1,n);
for m = 1:r-1, B = max(B,abs(R(m+1,:)).^(1/m)); end
dom = 2*B <= K.PKDOM*abs(mu);
ok(pnode(good & ~dom)) = false;
R(:,~good) = 0;
end

function ds = nstep(C,r,s)
% the Newton step P(s)/P'(s) for the polynomials of the columns of C
Pv = C(r+1,:); Pd = complex(zeros(size(s)));
for m = r:-1:1, Pd = Pd.*s + Pv; Pv = Pv.*s + C(m,:); end
ds = Pv./Pd;
end

function G = grid2(K,Mo,cc,fixed,g02,tol,zg,ratio_up,phmax,ntau,interp,gsub,shifted,gv,fine)
% the grid in z and the data at its nodes
NG = K.NG; GX = K.GX;
tp = 1e-6; [~,ld1,mu1] = dfdet_mgf(Mo,cc,complex(0,tp)); r = numel(mu1);
EV = -imag(ld1)/(2*tp);                               % (log D_V = -2 t E V + ..., the probe well inside |t| << 1/E V)
if EV*tp > 1e-5
    tp = 1e-5/EV; [~,ld1,mu1] = dfdet_mgf(Mo,cc,complex(0,tp)); EV = -imag(ld1)/(2*tp);
end
if EV > 0, Rt = 1/(2*EV); else, Rt = 1; end
mumax = 1.25*max([1e-3; abs(mu1(:))]);
% the interpolated stretch: tau in [0, tau_m], tau_m = t*/2 at most (t* >= 1/(2 E V)), and z <= 8
if interp, taum = min(Rt/2,64); else, taum = 0; end
% the edges: geometric from 2^-KG to z_g = max(zg, a power of 2 above sqrt(tau_m)), then the panels above
zgp = zg; while zgp < sqrt(taum), zgp = zgp*2; end
[edges,kfin,gmax] = geoedges(K,zgp,gsub,gv);
np0 = numel(edges) - 1;
zs = (edges(1:np0) + edges(2:np0+1))/2 + (edges(2:np0+1) - edges(1:np0))/2.*GX;     % NG x np0
zs = zs(:).';
nG = numel(zs);
lD = complex(zeros(1,nG)); Cz = complex(zeros(r+1,nG)); Nz = complex(zeros(r,nG)); cfz = complex(zeros(1,nG));
ji = find(zs.^2 <= taum); jd = find(zs.^2 > taum);
nint = 0; ck = [0 0];                                    % (the nodes' checks, expchk: the exponent, log of the modulus)
fz = zeros(1,0); fE = complex(zeros(1,0)); fC = complex(zeros(r+1,0)); fN = complex(zeros(r,0)); fp = zeros(1,0);
if taum > 0
    kk = 1:ntau;
    tn = taum*(1 - cos(pi*(kk - 0.5)/ntau))/2;              % increasing
    tz = sqrt(tn);
    [Lv,Cv,Nv,cfv,ck] = nodedata(Mo,cc,tz.^2,r,fixed,ck);
    Lv = unwrapim(Lv,0);                                   % (from D_V(0) = 1)
    bw = (-1).^kk.*sin(pi*(kk - 0.5)/ntau);
    [lD(ji),Cz(:,ji),Nz(:,ji),cfz(ji)] = tauinterp(zs(ji),tn,bw,Lv,Cv,Nv,cfv,r);
    nint = ntau;
    % the rules on [0, e] for the geometric edges e < 1 within the interpolated stretch (see psid)
    for p = 2:np0
        e = edges(p+1);
        if e < 1 && e*e <= taum, fp(end+1) = p; end %#ok<AGROW>
    end
    nf = numel(fp);
    ef = edges(fp + 1);
    fz = ef/2 + ef/2.*GX; fz = fz(:).';
    [flD,fC,fN,fcf] = tauinterp(fz,tn,bw,Lv,Cv,Nv,cfv,r);
    fE = exp(-flD/2 + g02*fcf)./fz;
    if nf == 0, fz = zeros(1,0); end
end
[lD(jd),Cz(:,jd),Nz(:,jd),cfz(jd),ck] = nodedata(Mo,cc,zs(jd).^2,r,fixed,ck);
ndirect = numel(jd);
vm = EV;                                                % (the mean of V, the start's part included, from the node nearest to 1e-3 sqrt(R_t))
if fixed, [~,kv] = min(abs(zs - 1e-3*sqrt(Rt))); vm = vm + g02*abs(imag(cfz(kv)))/zs(kv)^2; end
if fixed && taum == 0
    fp = fixpanels(K,edges,np0,cfz,g02);
    if ~isempty(fp)
        ef = edges(fp+1); fz = ef/2 + ef/2.*GX; fz = fz(:).'; [sz,ix] = sort(fz); nf = numel(fz);
        flD = complex(zeros(1,nf)); fcf = flD; fC = complex(zeros(r+1,nf)); fN = complex(zeros(r,nf));
        [l,fC(:,ix),fN(:,ix),fcf(ix),ck] = nodedata(Mo,cc,sz.^2,r,fixed,ck); flD(ix) = unwrapim(l,0);
        fE = exp(-flD/2 + g02*fcf)./fz; ndirect = ndirect + nf;
    end
end
fslot = zeros(1,numel(edges) + 400);
fslot(fp) = 1:numel(fp);
[lD,prev] = unwrapim(lD,0);
% the panels above z_g, one at a time: ratio <= ratio_up, the phase of D_V^{-1/2} below phmax a panel
zz = zs; LL = lD; CF = cfz; CC = Cz; NN = Nz;
zlo = edges(end);
while true
    n = numel(zz);
    rate = abs(imag(LL(n)) - imag(LL(n-1)))/(2*(zz(n) - zz(n-1))) + 0.05;
    % (GLS detrending with a fixed start in the denominator: far below the unit root V is concentrated near g0^2 int
    % delta_0^2, and the phase g0^2 Im cf of the start's mean shift is the larger one)
    if shifted, rate = rate + g02*abs(imag(CF(n)) - imag(CF(n-1)))/(zz(n) - zz(n-1)); end
    h = min(zlo*(ratio_up - 1),phmax/rate);
    if fine, h = min(h,2*sqrt(K.STARTRES/(g02*abs(imag(CF(n)) - imag(CF(n-1)))/(zz(n)^2 - zz(n-1)^2) + 1e-3))); end   % (the start's quadratic phase, STARTPHASE)
    zhi = zlo + h;
    zn = (zlo + zhi)/2 + h/2*GX.';
    [lb,cb,nb,fb,ck] = nodedata(Mo,cc,zn.^2,r,fixed,ck);
    ndirect = ndirect + NG;
    [lb,prev] = unwrapim(lb,prev);
    zz = [zz zn]; LL = [LL lb]; CF = [CF fb]; CC = [CC cb]; NN = [NN nb]; %#ok<AGROW>
    edges(end+1) = zhi; zlo = zhi; %#ok<AGROW>
    mx = max(abs(exp(-real(lb)/2 + g02*real(fb))));
    if mx < tol && zhi > 8, break, end
    if zhi > 1e4, break, end
end
LEv = -LL/2 + g02*CF;
fslot(end+1:numel(edges)) = 0;
G = struct('edges',edges,'z',zz,'E',exp(LEv)./zz,'LE',LEv,'C',CC,'N',NN,'r',r,'Rt',Rt,'mumax',mumax,'taum',taum, ...
    'nint',nint,'ndirect',ndirect,'fslot',fslot,'fz',fz,'fE',fE,'fC',fC,'fN',fN,'mu0',mu1(:),'chk',ck(1),'lphi',ck(2),'vm',vm,'kfin',kfin,'gmax',gmax);
end

function G = grid2b(K,Tr,fixed,g02,tol,zg,ratio_up,phmax,ntau,interp,gsub,c0,shifted,gv,fine)
% GRID2 with the transforms by the merged blocks (DFDET_TREE): the same nodes, all of them in one evaluation.  The panels
% above z_g are laid out beforehand, with the phase of D_V^{-1/2} from its leading term, half the sum of the regimes' Im
% theta times their lengths (with c0 from its values at 48 points), and with a fixed start whose phase counts (shifted, fine)
% that of the start, from its values at 192 points; the grid ends at the first panel that
% is below tol.  The nodes' checks of a fixed start: BLOCKCHK
NG = K.NG; GX = K.GX; M = Tr.M; r = M.r;
tp = 1e-6; [ld1,C1] = dfdet_tree('eval',Tr,tp); EV = -imag(ld1)/(2*tp);
if EV*tp > 1e-5, tp = 1e-5/EV; [ld1,C1] = dfdet_tree('eval',Tr,tp); EV = -imag(ld1)/(2*tp); end
mu1 = dfdet_tree('roots',C1);
if EV > 0, Rt = 1/(2*EV); else, Rt = 1; end
mumax = 1.25*max([1e-3; abs(mu1(:))]);
if interp, taum = min(Rt/2,64); else, taum = 0; end
zgp = zg; while zgp < sqrt(taum), zgp = zgp*2; end
[edges,kfin,gmax] = geoedges(K,zgp,gsub,gv); np0 = numel(edges) - 1;
c = M.c(:); o2 = M.om2(:); len = M.L(:);
if all(c == c(1)) && all(o2 == o2(1)), c = c(1); o2 = o2(1); len = sum(len); end
dphi = []; cfi = []; zcfi = Inf;
    function p = phase(z)
        % Im log D_V at i z^2: its leading term, and with c0 what is left of it, interpolated (dphi)
        p = sum(len.*imag(sqrt(c.^2 - 2i*z.^2.*o2)),1);
        if ~isempty(dphi), p = p + ppval(dphi,log(z)); end
    end
    function e = above(e,zend)
        % the edges e with those of further panels, up to zend: the slope of the phase from the last two nodes of a panel
        while e(end) < zend
            zl = e(end); hp = (zl - e(end-1))/2; z = [zl - hp*(1 - GX(NG-1)), zl - hp*(1 - GX(NG))]; p = phase(z);
            rate = abs(p(2) - p(1))/(2*(z(2) - z(1))) + 0.05; h = Inf;
            if ~isempty(cfi)
                f = g02*abs(diff(ppval(cfi,log(min(z,zcfi)))));       % (the start's phase, as in GRID2)
                if shifted, rate = rate + f/(z(2) - z(1)); end
                if fine, h = 2*sqrt(K.STARTRES/(f/(z(2)^2 - z(1)^2) + 1e-3)); end
            end
            e(end+1) = zl + min([zl*(ratio_up - 1), phmax/rate, h]); %#ok<AGROW>
        end
    end
    function z = reach(lv)
        % where sum l (Re theta + c), the leading term of log |D_V|, attains lv
        za = 0; z = 8; f = @(z) sum(len.*(real(sqrt(complex(c.^2,-2*z^2*o2))) + c));
        while f(z) < lv && z < 1e4, za = z; z = 2*z; end
        for it = 1:12, m = (za + z)/2; if f(m) < lv, za = m; else, z = m; end, end
    end
lt = 2*log(1/tol); zend = max(reach(lt + 2),8);
if c0 ~= 0 || any(c > 0)
    % (the ray of the turning side sees the panels' edges: a per cent moves the density by 1e-10 far below the unit root)
    zp = exp(linspace(log(0.9*edges(end-1)),log(min(1.6*zend,sqrt(Tr.tcap))),48)); lp = dfdet_tree('eval',Tr,zp.^2);
    d = imag(lp) - phase(zp); d = d - 2*pi*cumsum([round(d(1)/(2*pi)), round(diff(d)/(2*pi))]); dphi = spline(log(zp),d);
end
if shifted || fine
    zp = exp(linspace(log(0.9*edges(end-1)),log(min(1.6*zend,sqrt(Tr.tcap))),192)); [lp,~,~,cp] = dfdet_tree('eval',Tr,zp.^2);
    cfi = spline(log(zp),imag(cp)); zcfi = zp(end); k = find(-real(lp)/2 + g02*real(cp) > log(tol),1,'last');      % (the start's part ends the grid earlier)
    if k < numel(zp), zend = min(zend,max(zp(k+1),8)); end
end
edges = above(edges,zend);
np = numel(edges) - 1;
nodes = @(e) reshape((e(1:end-1) + e(2:end))/2 + diff(e)/2.*GX,1,[]);
zz = nodes(edges);
nG = NG*np; ji = find(zz.^2 <= taum); jd = numel(ji)+1:nG;
if taum > 0, kk = 1:ntau; tn = taum*(1 - cos(pi*(kk - 0.5)/ntau))/2; else, tn = zeros(1,0); end
nt = numel(tn);
[La,Ca,Na,ca] = dfdet_tree('eval',Tr,[tn, zz(jd).^2]);
jt = 1:nt; ja = nt+1:nt+numel(jd);
LL = complex(zeros(1,nG)); CC = complex(zeros(r+1,nG)); NN = complex(zeros(r,nG)); CF = LL;
LL(jd) = La(ja); CC(:,jd) = Ca(:,ja); NN(:,jd) = Na(:,ja); CF(jd) = ca(ja);
fz = zeros(1,0); fE = complex(zeros(1,0)); fC = complex(zeros(r+1,0)); fN = complex(zeros(r,0)); fp = zeros(1,0);
if nt > 0
    Lv = unwrapim(La(jt),0); bw = (-1).^kk.*sin(pi*(kk - 0.5)/ntau);
    fp = find(edges(3:np0+1) < 1 & edges(3:np0+1).^2 <= taum) + 1;
    fz = reshape(edges(fp+1)/2 + edges(fp+1)/2.*GX,1,[]); ni = numel(ji); jj = 1:ni; jf = ni+1:ni+numel(fz);
    [l,q,m,f] = tauinterp([zz(ji) fz],tn,bw,Lv,Ca(:,jt),Na(:,jt),ca(jt),r);
    LL(ji) = l(jj); CC(:,ji) = q(:,jj); NN(:,ji) = m(:,jj); CF(ji) = f(jj);
    fE = exp(-l(jf)/2 + g02*f(jf))./fz; fC = q(:,jf); fN = m(:,jf);
end
if taum == 0
    % (without rules on [0, e] the integral next to zero is extrapolated from an octave below ZSF Rt^{1/2}, which magnifies
    % the rounding that differs from node to node some 10^4 times: there the data by a polynomial in t through six values)
    ts = min(1,K.ZSF^2*Rt); ji = find(zz.^2 <= ts); kk = 1:6; tn = ts*(1 - cos(pi*(kk - 0.5)/6))/2; nt = 6;
    [Lv,Cv,Nv,cv] = dfdet_tree('eval',Tr,tn);
    [LL(ji),CC(:,ji),NN(:,ji),CF(ji)] = tauinterp(zz(ji),tn,(-1).^kk.*sin(pi*(kk - 0.5)/6),Lv,Cv,Nv,cv,r);
end
vm = EV;                                             % (the mean of V, the start's part included, as in GRID2)
if fixed, [~,kv] = min(abs(zz(1:NG*np0) - 1e-3*sqrt(Rt))); vm = vm + g02*abs(imag(CF(kv)))/zz(kv)^2; end
if fixed && taum == 0
    fp = fixpanels(K,edges,np0,CF,g02);
    if ~isempty(fp)
        fz = reshape(edges(fp+1)/2 + edges(fp+1)/2.*GX,1,[]); [sz,ix] = sort(fz); nf = numel(fz);
        flD = complex(zeros(1,nf)); fcf = flD; fC = complex(zeros(r+1,nf)); fN = complex(zeros(r,nf));
        [l,fC(:,ix),fN(:,ix),fcf(ix)] = dfdet_tree('eval',Tr,sz.^2); flD(ix) = unwrapim(l,0);
        fE = exp(-flD/2 + g02*fcf)./fz;
    end
end
LL = unwrapim(LL,0);
while true                                           % (the last panel is the first below tol; more of them if none is)
    mx = max(reshape(-real(LL)/2 + g02*real(CF),NG,[]),[],1);
    k = find(exp(mx) < tol & edges(2:end) > 8 & (1:np) > np0,1);
    if isempty(k) && (edges(end) > 1e4 || any(isnan(mx))), k = np; end
    if ~isempty(k), break, end
    lv = real(sum(len.*(sqrt(complex(c.^2,-2*edges(end)^2*o2)) + c)));
    e = above(edges,max(reach(lv + max(2*mx(end) + lt,0) + 1),edges(end)*(1 + 1e-9))); zn = nodes(e(np+1:end)); [lb,cb,nb,fb] = dfdet_tree('eval',Tr,zn.^2);
    lb = unwrapim(lb,imag(LL(end))); edges = e; np = numel(edges) - 1; %#ok<AGROW>
    zz = [zz zn]; LL = [LL lb]; CC = [CC cb]; NN = [NN nb]; CF = [CF fb]; %#ok<AGROW>
end
j = 1:NG*k; edges = edges(1:k+1);
fslot = zeros(1,numel(edges) + 400); fslot(fp) = 1:numel(fp);
LEv = -LL(j)/2 + g02*CF(j);
G = struct('edges',edges,'z',zz(j),'E',exp(LEv)./zz(j),'LE',LEv,'C',CC(:,j),'N',NN(:,j),'r',r,'Rt',Rt,'mumax',mumax,'taum',taum, ...
    'nint',nt,'ndirect',numel(j) - numel(ji),'fslot',fslot,'fz',fz,'fE',fE,'fC',fC,'fN',fN,'mu0',mu1(:),'chk',0,'lphi',0,'vm',vm,'kfin',kfin,'gmax',gmax);
end

function [lD,C,N,cf,ck] = nodedata(Mo,cc,taus,r,fixed,ck)
% the data at t = i tau from the engine: (log D_V, C, N, cf); P(s) = prod_k (1 - mu_k s) = sum_m C(m+1) s^m, and with a
% fixed start E1(s) = s sum_m N(m+1) s^m / P(s) (the r-point transform of P E1 / s on a circle inside the roots, then the
% circles below), and the nodes' checks raise ck = [chk lphi] (expchk; a NaN stays)
K = kc();
n = numel(taus);
lD = complex(zeros(1,n)); C = complex(zeros(r+1,n)); N = complex(zeros(r,n)); cf = complex(zeros(1,n));
for j = 1:n
    if fixed
        [~,ld,mu,fx] = dfdet_mgf(Mo,cc,complex(0,taus(j)));
    else
        [~,ld,mu] = dfdet_mgf(Mo,cc,complex(0,taus(j))); fx = [];
    end
    Cj = complex(zeros(r+1,1)); Cj(1) = 1;
    for k = 1:r
        for m = k+1:-1:2, Cj(m) = Cj(m) - mu(k)*Cj(m-1); end
    end
    lD(j) = ld; C(:,j) = Cj;
    if fixed && r > 0
        cf(j) = fx.cf;
        mm = max([0; abs(mu(:))]); rs = 0.5/max(mm,1e-3);
        s = rs*exp(2i*pi*((0:r-1)' + 0.5)/r);
        Ps = complex(zeros(r,1)); for m = r+1:-1:1, Ps = Ps.*s + Cj(m); end
        vals = Ps.*dfdet_fixe1(fx,s)./s;
        for m = 0:r-1
            ac = sum(vals.*exp(-2i*pi*((0:r-1)' + 0.5)*m/r));
            N(m+1,j) = ac/(r*rs^m);
        end
        % The coefficients of N from more than one circle.  N = P E1/s is a polynomial of degree r - 1, and its values on
        % a circle of any radius R give all its coefficients, the m-th with the absolute error e(R)/R^m, e(R) the error
        % of the values there: on the one circle inside the poles (rs) a coefficient whose term is 1e-14 of the largest
        % there has no digit left, and at |s| = u in the hundreds, where the stretches near u* evaluate N, those are the
        % leading terms.  So also the circles between the moduli of consecutive poles 1/|mu_k| that are a factor 2.25
        % apart, and one outside them all.  Each circle is sampled at M = 2r + 2 points: the Fourier coefficients of the
        % indices r, ..., M - 1 of a polynomial of degree r - 1 vanish, so that what is found there measures e(R) (it is
        % far above the rounding of the values where E1 itself is a difference of large terms, at and near the unit
        % root, where N vanishes with c).  Each coefficient is taken from the circle on which e(R)/R^m is smallest.
        M = 2*r + 2; th = 2*pi*((0:M-1)' + 0.5)/M; best = inf(r,1);
        am = sort(abs(mu(:)),'descend');
        if K.NCIRC, kmax = r; else, kmax = -1; end         % (NCIRC false, a test switch: the one circle)
        for k = 0:kmax
            if k == 0
                R = rs;
            else
                if ~(am(k) > 1e-12), break, end
                if k < r
                    if ~(am(k+1) > 1e-12) || am(k)/am(k+1) < 2.25, continue, end
                    R = 1/sqrt(am(k)*am(k+1));
                else
                    R = 2/am(k);
                end
            end
            s = R*exp(1i*th);
            Ps = complex(ones(M,1)); for q = 1:r, Ps = Ps.*(1 - mu(q)*s); end
            va = Ps.*dfdet_fixe1(fx,s)./s; vm = max(abs(va));
            if ~(vm > 0) || ~isfinite(vm), continue, end
            fc = (exp(-1i*th*(0:M-1)).'*va)/M;           % fc(m+1) = (1/M) sum_j va(j) exp(-i th(j) m)
            eta = max([8.9e-16*vm; abs(fc(r+1:M))]);     % (at least the rounding of the values)
            for m = 0:r-1
                pw = R^m; e = eta/pw;
                if e < best(m+1), best(m+1) = e; N(m+1,j) = fc(m+1)/pw; end
            end
        end
        ck = expchk(fx,Cj,N(:,j),mu,r,ld,cf(j),Mo.g0^2,ck);
    elseif fixed
        cf(j) = fx.cf;
    end
end
end

function [chk,lphi] = blockchk(G,Mo,cc,g02)
% the nodes' checks (EXPCHK) for the data of the merged blocks with a fixed start, at NBCHK nodes spread over the grid where
% the transform is not negligible: the start's exponent and the transform's modulus from the blocks' coefficients, and the
% blocks' E against DFDET_MGF, relative
K = kc(); ck = [0 0]; j = find(real(G.LE) > log(1e-13) & G.z > 1e-3);
if isempty(j), j = 1:numel(G.z); end
for k = j(unique(round(linspace(1,numel(j),K.NBCHK))))
    [~,ld,mu,fx] = dfdet_mgf(Mo,cc,complex(0,G.z(k)^2)); d = exp(2*G.LE(k) + ld - 2*g02*fx.cf);   % (squares: DFDET_MGF leaves log D_V modulo 2 pi i)
    ck(1) = max([ck(1); abs(d - 1)/2*exp(min(real(G.LE(k)),0))],[],'includenan');
    if G.r > 0, ck = expchk(fx,G.C(:,k),G.N(:,k),mu,G.r,-2*(G.LE(k) - g02*fx.cf),fx.cf,g02,ck); end
end
chk = ck(1); lphi = ck(2);
end

function ck = expchk(fx,C,N,mu,r,ld,cf,g02,ck)
% the checks of a node's coefficients with a fixed start (expchk of DFPar.jl), at s = +-i u (the sign alternating), u on a
% geometric grid from below the smallest pole 1/|mu_1| to above the largest (ratio 4, 14 points at most) and far beyond it
% (where the leading coefficients alone are left):
% (1) the exponent s N(s)/P(s) from the stored coefficients (Horner, as the panels evaluate it) against E1(s) from the
%     linear system (DFDET_FIXE1): the largest g0^2 |s N/P - E1| min(1, |phi(s)|), phi the transform there (the error that
%     the difference leaves in the transform; near a pole of E1 on the far side the difference is large and phi is zero);
% (2) the modulus of the transform from the stored coefficients, which is a characteristic function at these arguments: the
%     largest log |phi(s)| (at most zero up to rounding).
% A wrong coefficient of N or of P shows here whatever its cause; the table's own indicator (unres) measures the smoothness
% of Psi and does not see an error that varies smoothly.  The cost is one r x r linear system a point, at the set-up of the
% law and with a fixed start only; nothing is added to the panels' sums.  The two raise ck(1) and ck(2) (a NaN stays)
if g02 == 0, return, end
a = abs(mu(:)); amax = max(a);
if any(isnan(a)) || ~(amax > 0), return, end              % (Julia's maximum: NaN, and no check)
amin = min(a(a > 1e-12*amax));
le = -real(ld)/2 + g02*real(cf);                          % log |E z| of the node
u = 0.25/amax; top = 64/amin; us = zeros(14,1); n = 0;
while true
    n = n + 1; last = u >= top || n >= 14;
    if last, u = max(u,top)*1e3; end
    us(n) = u;
    if last, break, end
    u = u*4;
end
sg = ones(n,1); sg(2:2:n) = -1;
s = complex(0,sg.*us(1:n));
Pv = C(r+1)*ones(n,1); for m = r:-1:1, Pv = Pv.*s + C(m); end
Nv = N(r)*ones(n,1); for m = r-1:-1:1, Nv = Nv.*s + N(m); end
X = s.*Nv./Pv; E1 = dfdet_fixe1(fx,s);
lp = le - log(abs(Pv))/2;
e = g02*abs(X - E1).*exp(min(lp + g02*real(E1),0,'includenan'));
ck(1) = max([ck(1); e],[],'includenan');
ck(2) = max([ck(2); lp + g02*real(X)],[],'includenan');  % log |phi(s)| from the coefficients
end

function [x,prev] = unwrapim(x,prev)
% the imaginary part of x(k) continued from prev
for k = 1:numel(x)
    im = imag(x(k)); im = im + 2*pi*round((prev - im)/(2*pi)); prev = im; x(k) = complex(real(x(k)),im);
end
end

function [lD,C,N,cf] = tauinterp(zs,tn,bw,Lv,Cv,Nv,cfv,r)
% barycentric interpolation in tau at the points zs (Chebyshev points of the first kind tn, weights bw)
x = zs(:).^2; n = numel(x);
W = bw./(x - tn);                                          % n x ntau
[hr,hc] = find(x == tn);
if ~isempty(hr), W(hr,:) = 0; W(sub2ind(size(W),hr,hc)) = 1; end
W = W./sum(W,2);
lD = (W*Lv(:)).'; cf = (W*cfv(:)).';
C = Cv*W.'; N = Nv*W.';
if r == 0, N = complex(zeros(0,n)); end
end

% =====================================================================================================================
% Psi and its derivative
% =====================================================================================================================
function [u,g,du,dg] = umap0(z,a,om)
% u, g = z u'/u, du/dL and dg/dL on the monotone parabola sg w = om u^2 + a u = z^2 (a >= 0; om a scalar or one value a
% column of z)
rt = sqrt(a*a + 4*om.*z.*z); u = 2*z.*z./(a + rt);
g = (a + rt)./rt;
if nargout > 2, du = -om.*u.*u./rt; dg = -2*a*om.*z.*z./(rt.*rt.*rt); end
end

function [u,g] = umapk(kind,z,a,om)
% u, g = z |u'|/u on a stretch where the parabola turns (a = ct = sg c0 > 0): kind 1 (i) u in (0, u_m), sg w = -z^2;
% kind 2 (ii) u in (u_m, u_0), sg w = -z^2; kind 3 (iii) u > u_0 = ct/om, sg w = z^2
if kind == 3
    R = sqrt(a*a + 4*om.*z.*z); u = (a + R)./(2*om);
    g = 2*z.*z./(R.*u); return
end
rt = sqrt(max(a*a - 4*om.*z.*z,0));
if kind == 1
    u = 2*z.*z./(a + rt); g = (a + rt)./rt; return
end
u = (a + rt)./(2*om); g = 2*z.*z./(rt.*u);
end

function v = ucurv(kind,z,a,om)
% the curvature |u''| = 2 a^2/rho^3 of the map u(z) of stretch kind
if kind == 0 || kind == 3, rho = sqrt(a*a + 4*om.*z.*z); else, rho = sqrt(max(a*a - 4*om.*z.*z,1e-300)); end
v = 2*a*a./rho.^3;
end

function d = udiff(kind,z,ct,om)
% u - u* on stretch kind (1, 2, 3), without cancellation for kinds 2 and 3
if kind == 3
    R = sqrt(ct*ct + 4*om.*z.*z); d = 2*z.*z./(R + ct); return
end
rt = sqrt(max(ct*ct - 4*om.*z.*z,0));
if kind == 2, d = -2*z.*z./(ct + rt); return, end
d = 2*z.*z./(ct + rt) - ct./om;
end

function R = radius(Q,om,a)
% the radius about z = 0 within which the integrand is analytic, for om and a = -sg c0 >= 0
R = 0.9*sqrt(Q.Rt);
R = min(R,sqrt(om/Q.mumax^2 + a/Q.mumax));
if a > 0, R = min(R,a/(2*sqrt(om))); end
end


function [V,Pd,iP,Nv,Nd,Rq,Xi] = vcore(Q,U,E,C,N,sig,st,prev0,der)
% the integrand phi along a sequence of nodes (u = U, in column order): E P(s)^{-1/2} [exp(g0^2 s N(s)/P(s))],
% s = i sigma u, P^{-1/2} continued along the nodes of a chain from the value prev0(j) at the start of chain j (st marks
% the first node of each chain; Rq the branch chosen at each node); conjugated where sigma < 0 (the caller conjugates
% its derivative terms); sig a scalar or one value a node.  Xi (a fixed start) the noncentral phase sigma Im(g0^2 s N/P)
% at each node, in the shape of U, for UNALIAS
r = Q.r; sz = size(U); U = U(:).'; n = numel(U);
if isscalar(sig), sig = repmat(sig,1,n); else, sig = sig(:).'; end
s = 1i*sig.*U;
Pv = C(r+1,:); Pd = complex(zeros(1,n));
for m = r:-1:1
    if der, Pd = Pd.*s + Pv; end
    Pv = Pv.*s + C(m,:);
end
iP = 1./Pv;
Rq = sqrt(iP);
% (the branch: Rq(k) -> -Rq(k) where Re(Rq(k) conj(prev)) < 0, prev the value chosen at the node before)
prv = [complex(0), Rq(1:end-1)]; prv(st) = prev0;
dd = real(Rq.*conj(prv));
t = 1; sgn = ones(1,n);
for k = 1:n
    if st(k), dk = dd(k); else, dk = t*dd(k); end
    if dk < 0, t = -1; else, t = 1; end
    sgn(k) = t;
end
Rq = Rq.*sgn;
V = E(:).'.*Rq;
Nv = []; Nd = []; Xi = [];
if Q.fixed
    Nv = N(r,:); Nd = complex(zeros(1,n));
    for m = r-1:-1:1
        if der, Nd = Nd.*s + Nv; end
        Nv = Nv.*s + N(m,:);
    end
    X = Q.g02*s.*Nv.*iP;
    if Q.fast, X1 = complex(min(real(X),700),imag(X)); else, X1 = X; end
    V = V.*exp(X1);                                            % (exp at most e^700, as in the C engine: where it overflows E is zero)
    if nargout > 6, Xi = reshape(sig.*imag(X),sz); end
end
ng = sig < 0;
V(ng) = conj(V(ng));
V = reshape(V,sz);
end

function a = unalias(v1,v2,x1,x2)
% angle(v2./v1), moved by whole turns to the nearest of x2 - x1, the change of the fixed start's noncentral phase
% Im(g0^2 s N/P) (sign as v), which is known without wrapping: between the two middle nodes of a panel it can exceed pi
% (an intercept at c = -80, g0 = 1, c0 = 2 at log|om| = -8.2: 13 radians a unit of z at z = 27, a panel 2.6 wide), and
% the phase rate taken from the wrapped angle then put the panel's Filon rule off (Psi by 1.3e-6).  Where the angle is
% not wrapped it is returned as it is (unalias of DFLimit.jl, src/DFPar.jl)
a = angle(v2./v1);
a = a - 2*pi*round((a - (x2 - x1))/(2*pi));
end

function [E,C,N] = barygather(K,Q,z,p,pk)
% the data at the points z (a row) of the grid panels p (one a point): the degree-15 interpolation from the panel's nodes;
% with pk (about the peak above the unit root on the monotone side, in a panel where its root dominates: PEAKROOTS) the
% coefficients of P through that root, P = (1 - mu_1 s) R(s), with z^2 mu_1 and R's coefficients interpolated in place of
% P's (at a point that is a node of the panel, P's own)
NG = K.NG; edges = Q.edges; r = Q.r;
z = z(:); p = p(:); n = numel(z);
lo = edges(p).'; hi = edges(p+1).';
x = (z - (lo + hi)/2)./((hi - lo)/2);
W = K.BARYG./(x - K.GX.');                                % n x NG
[hr,hc] = find(x == K.GX.');
if ~isempty(hr), W(hr,:) = 0; W(sub2ind(size(W),hr,hc)) = 1; end
W = W./sum(W,2);
J = NG*(p - 1) + (1:NG);                                  % n x NG
le = sum(W.*Q.LE(J),2).';
E = exp(le)./z.';
C = complex(zeros(r+1,n));
for m = 1:r+1, Cm = Q.C(m,:); C(m,:) = sum(W.*Cm(J),2).'; end
if nargin > 4 && pk
    k = true(n,1); k(hr) = false; k = find(k).';
    if ~isempty(k)
        Wk = W(k,:); Jk = J(k,:);
        mu = (sum(Wk.*Q.pkY(Jk),2)./(z(k).*z(k))).';
        Ck = complex(zeros(r+1,numel(k)));
        for m = 1:r, Rm = Q.pkR(m,:); Ck(m,:) = sum(Wk.*Rm(Jk),2).'; end
        Ck(r+1,:) = -mu.*Ck(r,:);
        for m = r:-1:2, Ck(m,:) = Ck(m,:) - mu.*Ck(m-1,:); end
        C(:,k) = Ck;
    end
end
N = complex(zeros(size(Q.N,1),n));
if Q.fixed
    for m = 1:r, Nm = Q.N(m,:); N(m,:) = sum(W.*Nm(J),2).'; end
end
end

function [E,C,N] = interpz(K,Q,z)
% the data at the points z (degree-15 interpolation in their panels); E = 0 beyond the grid
edges = Q.edges; np = numel(edges) - 1; r = Q.r;
z = z(:).'; n = numel(z);
E = complex(zeros(1,n)); C = complex(zeros(r+1,n)); C(1,:) = 1; N = complex(zeros(size(Q.N,1),n));
in = z < edges(end);
if ~any(in), return, end
zi = z(in);
p = sslast(edges,zi); p = min(max(p,1),np);
[E(in),C(:,in),N(:,in)] = barygather(K,Q,zi,p);
end

function p = sslast(e,z)
% the largest index i with e(i) <= z for each z (0 if none; e increasing): searchsortedlast, by bisection on all z at once
n = numel(e); lo = zeros(size(z)); hi = (n + 1)*ones(size(z));
while true
    w = hi - lo > 1; if ~any(w(:)), break, end
    mid = floor((lo + hi)/2); mid(~w) = 1;
    em = reshape(e(mid),size(mid)); m = w & em <= z;
    lo(m) = mid(m); hi(w & ~m) = mid(w & ~m);
end
p = lo;
end

function [Z,E,C,N] = gatherp(K,Q,src,pid,lo,hi)
% the nodes and the data of a list of panels: src 0 the grid panel pid, 1 the first-panel rule of slot pid ([0, e]), 2 a
% sub-panel [lo, hi] of the grid panel pid, its data interpolated from the panel's nodes, 3 the same through the peak's
% root (BARYGATHER)
NG = K.NG; P = numel(src);
Z = zeros(NG,P); E = complex(zeros(NG,P)); C = complex(zeros(Q.r+1,NG*P)); N = complex(zeros(size(Q.N,1),NG*P));
cols = @(k) reshape((k(:).' - 1)*NG + (1:NG)',1,[]);
k = find(src == 0);
if ~isempty(k)
    j = cols(pid(k)); Z(:,k) = reshape(Q.z(j),NG,[]); E(:,k) = reshape(Q.E(j),NG,[]);
    C(:,cols(k)) = Q.C(:,j); if Q.fixed, N(:,cols(k)) = Q.N(:,j); end
end
k = find(src == 1);
if ~isempty(k)
    j = cols(pid(k)); Z(:,k) = reshape(Q.fz(j),NG,[]); E(:,k) = reshape(Q.fE(j),NG,[]);
    C(:,cols(k)) = Q.fC(:,j); if Q.fixed, N(:,cols(k)) = Q.fN(:,j); end
end
for sk = [2 3]                                       % (3: through the peak's root, BARYGATHER)
    k = find(src == sk);
    if ~isempty(k)
        Zs = (lo(k) + hi(k))/2 + (hi(k) - lo(k))/2.*K.GX;
        [Es,Cs,Ns] = barygather(K,Q,Zs(:).',repelem(pid(k),NG),sk == 3);
        Z(:,k) = Zs; E(:,k) = reshape(Es,NG,[]); C(:,cols(k)) = Cs; if Q.fixed, N(:,cols(k)) = Ns; end
    end
end
E = reshape(E,1,[]);
end

function e = splitedges(K,Q,lo,hi,zc,dz,kind,a,om,curv)
% the sub-panels of a grid panel: about the peak zc (geometric, ratio 2, down to dz/PKD, at least 1e-9 of the panel: at
% c0 = 2c the peak sits at the turn, its width there 0, and the closing-in never ended) and where the map's curvature
% leaves a quadratic phase above RESMAX (curv).  The closing-in reaches the panel's width; with a fixed start its far edge,
% so that no sub-panel is wider than its distance from zc (the start's factor exp(g0^2 s N/P) has an essential
% singularity at the zero of P that makes the peak, which a panel at a distance of up to its own width did not see; pkfar
% of DFLimit.jl, src/DFPar.jl)
e = [lo hi];
if zc > 0
    d = max(dz/K.PKD,1e-9*(hi - lo));
    if Q.g02 ~= 0, reach = max(hi - zc,zc - lo); else, reach = hi - lo; end
    while d < reach
        if zc - d > lo && zc - d < hi, e(end+1) = zc - d; end %#ok<AGROW>
        if zc + d > lo && zc + d < hi, e(end+1) = zc + d; end %#ok<AGROW>
        d = d*2;
    end
    e = sort(e);
end
if ~curv, return, end
k = 1;
while k < numel(e)
    a1 = e(k); b1 = e(k+1); hk = (b1 - a1)/2; zk = (a1 + b1)/2;
    res = Q.lam*ucurv(kind,zk,a,om)*hk*hk/2;
    if res > K.RESMAX, m = ceil(sqrt(res/K.RESMAX)); else, m = 1; end
    if m > 1
        e = [e(1:k), a1 + (b1 - a1)*(1:m-1)/m, e(k+1:end)];
    end
    k = k + m;
end
end

function v = accum(id,x,n)
% the sums of x over the groups id = 1..n (complex)
v = complex(accumarray(id(:),real(x(:)),[n 1]),accumarray(id(:),imag(x(:)),[n 1])).';
end

function [psi,dpsi] = psidv(Q,Ls,sg,split)
% Psi and dPsi/dL at om = sg e^L for the values L of Ls at once (the monotone parabola, sg c0 <= 0; on the turning side
% (S, A) by the ray split, RAYV, where split (below the break of the table; one value or one a value of L), else (Psi, 0))
K = kc(); NG = K.NG;
Ls = Ls(:).'; nL = numel(Ls);
a = -sg*Q.c0;
if a < 0
    if nargin < 4, split = false; end
    [psi,dpsi] = rayv(K,Q,Ls,sg,split); return
end
P = cell(1,nL);
for i = 1:nL, P{i} = monoplan(K,Q,Ls(i),a,sg); end
P = [P{:}];
np = arrayfun(@(s) numel(s.lo),P);
lid = repelem(1:nL,np);
src = [P.src]; pid = [P.pid]; lo = [P.lo]; hi = [P.hi]; ir = [P.ir]; xo = [P.xo];
[Z,E,C,N] = gatherp(K,Q,src,pid,lo,hi);
om = exp(Ls(lid));
st = false(NG,numel(lo)); st(1,cumsum(np) - np + 1) = true;
[psv,pdv,tev,tedv] = pansum(K,Q,Z,E,C,N,lo,hi,ir,xo,a,om,sg,st);
eref = [P.eref];
psi = accum(lid,psv,nL) + eref/4.*accum(lid,tev,nL);
dpsi = accum(lid,pdv,nL) + eref/4.*accum(lid,tedv,nL);
[u1,~,du1] = umap0(1,a,exp(Ls));
psi = psi + log(u1); dpsi = dpsi + du1./u1;
end

function pf = firstpan(K,Q,om,a)
% the first panel [0, e] of the monotone parabola at om (MONOPLAN): its index in the grid, 0 where there is none
edges = Q.edges; np = numel(edges) - 1; Rf = radius(Q,om,a); pf = 0;
pp = 2:np; e = edges(pp+1);
k1 = find(~(e < 1 & e <= Q.zm & e <= K.FPF*Rf),1); if isempty(k1), k1 = numel(pp) + 1; end
cand = pp(1:k1-1); cand = cand(Q.fslot(cand) > 0);
if isempty(cand), return, end
ec = edges(cand+1); [um,gm] = umap0(ec/2,a,om);
k2 = find(~(Q.nul*um.*gm./(ec/2).*ec/2 <= 8),1);
if isempty(k2), pf = cand(end); elseif k2 > 1, pf = cand(k2-1); end
end

function [psi,dpsi] = psib(K,Q,L,sg)
% PSIDV on the monotone side without a peak (c <= 0) with panels that the arguments share: the values of L are taken by
% cells of length PSCELL, whose ends decide the first panel (and with c0 the panels that are cut for the curvature of the
% map), so that a value does not depend on the others of the call, and the arguments with the same panels are the columns
% of one array.  A cell without a first panel (L far down) goes to PSIDV, which extrapolates there
n = numel(L); psi = complex(zeros(1,n)); dpsi = psi; a = -sg*Q.c0;
ce = floor((L - K.LG0)/K.PSCELL); [uc,~,ic] = unique(ce); ic = ic(:).';
pf = zeros(1,numel(uc));
for i = 1:numel(uc)
    Lc = K.LG0 + K.PSCELL*(uc(i) + [0 1]);
    pf(i) = min(firstpan(K,Q,exp(Lc(1)),a),firstpan(K,Q,exp(Lc(2)),a));
end
if a > 0, gr = 1:numel(uc); else, [~,~,gr] = unique(pf); gr = gr(:).'; end
for g = 1:max(gr)
    i = find(gr == g,1); ix = find(gr(ic) == g);
    if pf(i) == 0
        nb = max(1,min(64,floor(64*8192/numel(Q.z))));
        for b = 1:nb:numel(ix), jx = ix(b:min(b + nb - 1,end)); [psi(jx),dpsi(jx)] = psidv(Q,L(jx),sg,false); end
        continue
    end
    W = sharedplan(K,Q,pf(i),exp(K.LG0 + K.PSCELL*uc(i)),a,sg);
    nb = max(1,floor(K.PSMAX/numel(W.Z)));
    for b = 1:nb:numel(ix)
        jx = ix(b:min(b + nb - 1,end));
        if a == 0 && ~Q.fixed, [psi(jx),dpsi(jx)] = psib0(K,Q,W,L(jx)); else, [psi(jx),dpsi(jx)] = psib1(K,Q,W,L(jx),a); end
    end
end
end

function W = sharedplan(K,Q,pf,om,a,sg)
% the panels of a cell and their data, node after node: the first panel [0, e], then the grid's, cut where the curvature of
% u(z) at the cell's smallest om asks.  The coefficients of P (and of s N) in u, i sigma taken in, all conjugated where
% sigma < 0: the integrand there is the conjugate
NG = K.NG; edges = Q.edges; np = numel(edges) - 1; ps = pf+1:np; r = Q.r;
lo = edges(ps); hi = edges(ps+1); m = ones(1,numel(ps));
if a > 0
    hh = (hi - lo)/2;
    for i = 1:numel(ps)
        while Q.lam*a*a/sqrt(a*a + 4*om*(lo(i) + hh(i)/m(i))^2)^3*(hh(i)/m(i))^2 > K.RESMAX && m(i) < 1024, m(i) = 2*m(i); end
    end
end
src = zeros(1,numel(ps));
if any(m > 1)
    k = repelem(1:numel(ps),m); q = (1:numel(k)) - cumsum([0 m(1:end-1)])*(k == (1:numel(ps)).') - 1;
    w = (hi - lo)./m; l0 = lo(k); lo = l0 + q.*w(k); hi = l0 + (q + 1).*w(k); ps = ps(k); src = 2*(m(k) > 1);
end
lo = [0 lo]; hi = [edges(pf+1) hi];
[Z,E,C,N] = gatherp(K,Q,[1 src],[Q.fslot(pf) ps],lo,hi);
im = 1i.^(0:r); if sg < 0, E = conj(E); C = conj(C); N = conj(N); end
W = struct('Z',Z(:),'lo',lo,'hi',hi,'mid',(lo + hi)/2,'hh',(hi - lo)/2,'w',reshape(K.GW.*(hi - lo)/2,[],1),'E',E(:),'C',(C.').*im,'N',[]);
if Q.fixed, W.N = (N.').*im(2:r+1); end
W.sub = hi <= 1; W.c0 = sum(W.w(1:NG*nnz(W.sub))./W.Z(1:NG*nnz(W.sub)));
end

function Kf = panelk(K,aa,big)
% exp(i a x_g) on each panel, Filon's factor where big: NG x panels x arguments, as a matrix of the nodes by the arguments
NG = K.NG; H = NG/2; aa = aa(:).';
if any(big(:))
    b = big(:).'; Kf = complex(zeros(NG,numel(aa))); Kf(:,b) = filonK(K,aa(b));
    t = K.GX(H+1:NG)*aa(~b); c = cos(t); s = sin(t); Kf(:,~b) = complex([c(H:-1:1,:); c],[-s(H:-1:1,:); s]);
else
    t = K.GX(H+1:NG)*aa; c = cos(t); s = sin(t); Kf = complex([c(H:-1:1,:); c],[-s(H:-1:1,:); s]);
end
Kf = reshape(Kf,NG*size(big,1),[]);
end

function V = rootbranch(iP)
% P^{-1/2} down the columns, the branch continued from 1 at the top
V = sqrt(iP); X = real(V(2:end,:).*conj(V(1:end-1,:)));
j = find(any(X < 0,1)); if ~isempty(j), V(2:end,j) = V(2:end,j).*cumprod(1 - 2*(X(:,j) < 0),1); end
end

function [psi,dpsi] = psib0(K,Q,W,L)
% c0 = 0 and no fixed start: u = z/sqrt(om), the integrand E P(u)^{-1/2} exp(-i lam u)
NG = K.NG; r = Q.r; lam = Q.lam; n = numel(L); np = numel(W.lo);
si = exp(-L/2); U = W.Z*si; Pd = 0; Pv = W.C(:,r+1);
for m = r:-1:1, Pd = Pd.*U + Pv; Pv = Pv.*U + W.C(:,m); end
iP = 1./Pv;
aa = -lam*W.hh.'*si; big = abs(aa) >= K.AF; big(1,:) = false;
T = rootbranch(iP).*(W.E.*W.w).*panelk(K,aa,big);
D = T.*U.*(Pd.*iP + 2i*lam)/4;
if r == 0, D = T.*U.*(2i*lam/4); end
f = cisx(-lam*W.mid.'*si);
psi = sum(f.*reshape(sum(reshape(T,NG,np,n),1),np,n),1) - W.c0 - L/2;
dpsi = sum(f.*reshape(sum(reshape(D,NG,np,n),1),np,n),1) - 0.5;
end

function [psi,dpsi] = psib1(K,Q,W,L,a)
% with c0 (a = -sigma c0 > 0) or a fixed start (the factor exp(g0^2 s N/P)): the phase of the integrand at each panel's
% midpoint is taken into the factor, as in PANSUM
NG = K.NG; r = Q.r; lam = Q.lam; n = numel(L); np = numel(W.lo); om = exp(L);
[um,gm] = umap0(W.mid.',a,om); [U,Gw,DU,DG] = umap0(W.Z,a,om);
Pd = 0; Pv = W.C(:,r+1);
for m = r:-1:1, Pd = Pd.*U + Pv; Pv = Pv.*U + W.C(:,m); end
iP = 1./Pv; V = rootbranch(iP).*W.E; Pd = Pd.*iP; dl = -0.5*Pd;
th = -lam*um.*gm./W.mid.';
if Q.fixed && r > 0
    Nd = 0; Nv = W.N(:,r);
    for m = r-1:-1:1, Nd = Nd.*U + Nv; Nv = Nv.*U + W.N(:,m); end
    X = Q.g02*U.*Nv.*iP; dl = dl + Q.g02*(Nv + U.*Nd).*iP - X.*Pd; V = V.*exp(complex(min(real(X),700),imag(X)));
    h1 = NG/2:NG:NG*np; h2 = h1 + 1;
    dph = unalias(V(h1,:),V(h2,:),imag(X(h1,:)),imag(X(h2,:)))./(W.Z(h2) - W.Z(h1)); dph(~isfinite(dph)) = 0;
    th = th + dph;
end
aa = th.*W.hh.'; big = abs(aa) >= K.AF; big(1,:) = false;
ip = repelem(1:np,NG).';
V = V.*W.w.*panelk(K,aa,big).*cisx(-lam*U - th(ip,:).*(W.Z - W.mid(ip).'));
j = 1:NG*nnz(W.sub); wz = (W.w(j)./W.Z(j)).';
psi = sum(V.*Gw,1) - sum(wz.'.*Gw(j,:),1);
dpsi = sum(V.*(Gw.*(dl - 1i*lam).*DU + DG),1) - sum(wz.'.*DG(j,:),1);
[u1,~,du1] = umap0(1,a,om); psi = psi + log(u1); dpsi = dpsi + du1./u1;
end

function P = monoplan(K,Q,L,a,sg)
% the panels of the monotone parabola at om = e^L in their order (src, pid, lo, hi as GATHERP takes them): [the first
% panel], then pstart..np, a panel split into sub-panels where the peak above the unit root or the parabola's curvature
% asks (psid of DFPar.jl)
NG = K.NG;
om = exp(L);
edges = Q.edges; np = numel(edges) - 1;
Rf = radius(Q,om,a); gs = Q.gsub;
% the first panel [0, e]: e the largest edge below Rf/4, below 1 and z_m, with the phase of exp(-i lam u) below 8 there
% (the loop of DFPar.jl: it stops at the first edge that fails the first three conditions or, among the edges with a
% first-panel rule, the phase)
% (a fixed start above the unit root: neither the first panel nor the extrapolation near z = 0, the grid's panels summed
% to its first edge: the start's factor carries scales of order g0^2 e^{2c} there, which neither resolves)
pf = 0;
nofp = Q.g02 ~= 0 && Q.cpk > 0;
pp = 2:np; e = edges(pp+1);
k1 = find(~(e < 1 & e <= Q.zm & e <= K.FPF*Rf),1); if isempty(k1), k1 = numel(pp) + 1; end
cand = pp(1:k1-1); cand = cand(Q.fslot(cand) > 0);
if ~isempty(cand) && ~nofp
    ec = edges(cand+1); [um,gm] = umap0(ec/2,a,om);
    k2 = find(~(Q.nul*um.*gm./(ec/2).*ec/2 <= 8),1);
    if isempty(k2), pf = cand(end); elseif k2 > 1, pf = cand(k2-1); end
end
ext = false;
if pf > 0, pstart = pf + 1; else, pstart = 1; end
if pf == 0                                           % (no such edge: the extrapolation from the octave below z_s)
    zs = K.ZSF*Rf; if nofp, zs = 0; end
    % (a fixed start: also within the scale of its noncentral factor, exp(-i kappa g0^2 u) exp(g0^2 s N/P), about
    % exp(i nu u) near u = 0 with nu <= kappa g0^2 + g0^2 |N_1| (lam - 1/2 = kappa g0^2), which the radius (from the roots
    % mu_k) does not see: at |c g0| >= 80 nu is 60 to 250 times mumax, and the fit of the octave was off by up to 2.5e-7,
    % jumping where z_s passed an octave)
    if Q.g02 ~= 0
        nu = (Q.lam - 0.5) + Q.g02*abs(Q.N(1,1));
        if nu > Q.mumax, zs = min(zs,K.ZSF*sqrt(om/nu^2 + a/nu)); end
    end
    pstart = 1;
    while pstart + 2*gs <= min(np,Q.kfin) && edges(pstart+2*gs) <= zs && edges(pstart+2*gs) < 1, pstart = pstart + gs; end
    ext = pstart >= 2;
end
eref = edges(pstart+gs);
% the peak above the unit root: u_c = (c0 - K)/(sg om) > 0, of width 2 t*/|K - c0| in u (K = c, or from the data under
% GLS, PEAKK; with a fixed start narrower by PKSCALE)
zc = -1; dzc = 0;
if Q.cpk > 0
    Kc = peakK(K,Q,om,sg,a);
    uc = (Q.c0 - Kc)/(sg*om);
    if uc > 0
        zc = sqrt(om*uc*uc + a*uc);
        dzc = 2*Q.Rt/abs(Kc - Q.c0)*(2*om*uc + a)/(2*zc)/pkscale(K,Q,zc,uc,sg);
    end
end
ps = pstart:np;
plo = edges(ps); phi = edges(ps+1); hh = (phi - plo)/2;
inref = ext & ps < pstart + gs;
dist = zeros(size(ps)); dist(zc < plo) = plo(zc < plo) - zc; dist(zc > phi) = zc - phi(zc > phi);
rt = sqrt(a*a + om*(plo + phi).^2);
bigres = a > 0 & Q.lam*2*a*a./rt.^3.*hh.*hh/2 > K.RESMAX;
% (in the panels where the peak's root dominates, PEAKROOTS, also a peak up to 1/PKWM panels wide: left to a panel's 16
% points, a peak about one panel wide put Psi off by 3.5e-10 and dPsi/dL by 1e-8 at no deterministic terms, c = 10,
% c0 = 9)
pko = false(size(ps)); if ~isempty(Q.pkok), pko = Q.pkok(ps); end
% (a fixed start: the peak split whatever its width)
peak = zc > 0 & dist < K.PKW(2)*(phi - plo) & (dzc < (phi - plo)/K.PKW(1) | Q.g02 ~= 0 | (pko & dzc < (phi - plo)/K.PKWM));
spl = ~inref & (peak | bigres);
% (the panels by a key: the first panel 0, grid panel p at p, its sub-panels at p + (k - 1)/m)
keep = ~spl;
src = zeros(1,nnz(keep)); pid = ps(keep); lo = plo(keep); hi = phi(keep); ir = inref(keep); xo = (ps(keep) - pstart)*NG; key = ps(keep);
if pf > 0
    src = [1 src]; pid = [Q.fslot(pf) pid]; lo = [0 lo]; hi = [edges(pf+1) hi]; ir = [false ir]; xo = [0 xo]; key = [0 key];
end
for i = find(spl)
    p = ps(i);
    if peak(i), zcp = zc; else, zcp = -1; end
    ee = splitedges(K,Q,edges(p),edges(p+1),zcp,dzc,0,a,om,a > 0);
    m = numel(ee) - 1;
    sk = 2; if peak(i) && pko(i), sk = 3; end         % (about the peak in a panel where its root dominates: through the root)
    src = [src sk*ones(1,m)]; pid = [pid p*ones(1,m)]; lo = [lo ee(1:m)]; hi = [hi ee(2:m+1)]; %#ok<AGROW>
    ir = [ir false(1,m)]; xo = [xo zeros(1,m)]; key = [key p + (0:m-1)/m]; %#ok<AGROW>
end
if any(spl), [~,o] = sort(key); src = src(o); pid = pid(o); lo = lo(o); hi = hi(o); ir = ir(o); xo = xo(o); end
P = struct('src',src,'pid',pid,'lo',lo,'hi',hi,'ir',ir,'xo',xo,'eref',eref*ext);
end

function Kc = peakK(K,Q,om,sg,a)
% the constant K of the peak above the unit root on the monotone side (and stretch (iii) of the turning side, a = -ct),
% u_c = (c0 - K)/(sg om): K = c for least squares detrending, where the peak's root behaves like mu_1 = i c/z^2; with GLS
% detrending it is not c (cbar = -13.5, c = 5: about 3.33) and is read from the data, K = Re(i sg z^2 mu_1(z_c)) at the
% peak itself (PEAKROOTS), by at most six steps of the fixed point from K = c, to 1e-12 (the peak was refined at the wrong
% place: Psi off by 3e-3; peakK of DFLimit.jl, src/DFPar.jl)
Kc = Q.cpk;
if isempty(Q.gls) || isempty(Q.pkok), return, end
edges = Q.edges; np = numel(edges) - 1; NG = K.NG;
for it = 1:6
    uc = (Q.c0 - Kc)/(sg*om); z2 = om*uc*uc + a*uc;
    if ~(uc > 0 && z2 > 0), return, end
    z = sqrt(z2); if ~(z < edges(end)), return, end
    p = min(max(sslast(edges,z),1),np); if ~Q.pkok(p), return, end
    j0 = NG*(p - 1); lo = edges(p); hi = edges(p+1); x = (z - (lo + hi)/2)/((hi - lo)/2);
    hit = find(x == K.GX,1);
    if ~isempty(hit), y = Q.pkY(j0+hit); den = 1;
    else, w = K.BARYG(:).'./(x - K.GX(:).'); den = sum(w); y = sum(w.*Q.pkY(j0+(1:NG)));
    end
    Kn = real(1i*sg*y/den); if ~(Kn > 0), return, end
    if abs(Kn - Kc) <= 1e-12*Kc, Kc = Kn; return, end
    Kc = Kn;
end
end

function f = pkscale(K,Q,z,uc,sg)
% the scale of the peak above the unit root with a fixed start: its noncentral factor exp(g0^2 s N/P) has an essential
% singularity at the zero of P that makes the peak 1 + |g0^2 s N/P| at its centre times narrower than its width from Rt and
% c (no deterministic terms, c = 3, g0 = 5: Psi off by 1e-5 with the peak split down to dzc/16 only); 1 without a fixed
% start; s = i sg u_c (the monotone side and stretch (iii); pkscale of DFLimit.jl, src/DFPar.jl)
f = 1;
if Q.g02 == 0, return, end
[E,C,N] = interpz(K,Q,z); if E == 0, return, end
r = Q.r; s = sg*1i*uc;
Pv = C(r+1); for m = r:-1:1, Pv = Pv*s + C(m); end
Nv = N(r); for m = r-1:-1:1, Nv = Nv*s + N(m); end
f = 1 + abs(Q.g02*s*Nv/Pv);
end

function [psv,pdv,tev,tedv] = pansum(K,Q,Z,E,C,N,lo,hi,inref,xoff,a,om,sg,st)
% the panels (columns of Z, NG nodes each) of the monotone parabola, om one value a panel, st the first node of each
% chain (prevR = 1 there): Psi and dPsi/dL of each panel (and the extrapolation sums of the reference panels); on each
% panel the phase of the whole integrand linearised at the midpoint (exp(-i lam u) and the phase of the rest from its two
% middle nodes), the Filon factor for that linear phase
NG = K.NG; GW = K.GW; lam = Q.lam; g02 = Q.g02; fixed = Q.fixed; h8 = NG/2;
np = size(Z,2);
hh = (hi - lo)/2; mid = (lo + hi)/2;
isq = 1./sqrt(om); lin = a == 0;
if lin
    um = mid.*isq; gm = ones(size(mid));
    U = Z.*isq; Gw = ones(size(Z)); DU = -0.5*Z.*isq; DG = zeros(size(Z));
else
    [um,gm] = umap0(mid,a,om);
    [U,Gw,DU,DG] = umap0(Z,a,om);
end
upm = um.*gm./mid;
sub = hi <= 1;
[V,Pd,iP,Nv,Nd,~,Xi] = vcore(Q,U,E,C,N,sg,st(:).',ones(1,nnz(st)),true);
s = 1i*sg*U(:).';
dl = -0.5*Pd.*iP;
if fixed
    dl = dl + g02*((Nv + s.*Nd).*iP - s.*Nv.*Pd.*iP.*iP);
end
dlu = 1i*sg*dl;
if sg < 0, dlu = conj(dlu); end
dlu = reshape(dlu,NG,np);
F = V.*Gw;
Dd = V.*(Gw.*(-1i*lam + dlu).*DU + DG);
if fixed
    dph = unalias(V(h8,:),V(h8+1,:),Xi(h8,:),Xi(h8+1,:))./(Z(h8+1,:) - Z(h8,:));
else
    dph = zeros(1,np);
end
dph0 = dph; dph0(~isfinite(dph0)) = 0;
th = -lam*upm + dph0;
nores = lin & dph == 0;
aa = th.*hh;
comb = sub & (abs(aa) < K.AF | lo == 0 | inref);
psv = complex(zeros(1,np)); pdv = psv; tev = psv; tedv = psv;
if any(comb)
    ph = cisx(-lam*U(:,comb));
    f1 = ph.*F(:,comb) - Gw(:,comb)./Z(:,comb); d1 = ph.*Dd(:,comb) - DG(:,comb)./Z(:,comb);
    psv(comb) = hh(comb).*sum(GW.*f1,1); pdv(comb) = hh(comb).*sum(GW.*d1,1);
    ic = find(comb); rr = find(inref(ic));
    if ~isempty(rr)
        WX = Q.xw(xoff(ic(rr)) + (1:NG)');
        tev(ic(rr)) = sum(WX.*f1(:,rr),1); tedv(ic(rr)) = sum(WX.*d1(:,rr),1);
    end
end
fl = ~comb;
if any(fl)
    Kf = filonK(K,aa(fl));
    w = GW.*Kf;
    nr = nores(fl);
    ph = ones(NG,nnz(fl));
    if ~all(nr)
        ix = find(fl); ix = ix(~nr);
        ph(:,~nr) = cisx(-lam*(U(:,ix) - um(ix)) - th(ix).*(Z(:,ix) - mid(ix)));
    end
    w = w.*ph;
    t = sum(w.*F(:,fl),1); td = sum(w.*Dd(:,fl),1);
    ph0 = cisx(-lam*um(fl));
    psv(fl) = hh(fl).*ph0.*t; pdv(fl) = hh(fl).*ph0.*td;
    fs = fl & sub;
    if any(fs)
        [ul,~,dul] = umap0(lo(fs),a,om(fs)); [uh,~,duh] = umap0(hi(fs),a,om(fs));
        psv(fs) = psv(fs) - log(uh./ul); pdv(fs) = pdv(fs) - (duh./uh - dul./ul);
    end
end
end

% ------------------------------------------------------------------ the turning side by the ray at the turn ---------
function [S,A] = rayv(K,Q,Ls,sg,split)
% Psi = S + e^{-i lam u*} A on the side where the parabola turns (ct = sg c0 > 0), for the values L of Ls at once (psid_ray
% of DFPar.jl).  Psi is split at the turn u_m = u*/2 and the split closed by the steepest-descent ray of exp(-i lam u) from
% the turn, u = u_m - i s (s >= 0), on which w = -sg (z_m^2 + om s^2) is real, so that the data of the grid apply at
% z(s) = sqrt(z_m^2 + om s^2):
%    S = log u_m + int_0^{u_m} [phi - 1] du/u + E,      e^{-i lam u*} A = int_{u_m}^inf phi du/u - E,
%    E = -i e^{-i lam u_m} int_0^inf e^{-lam s} psi(u_m - i s, z(s)) ds/(u_m - i s);
% neither S nor A has an end point with a non-negligible integrand but u = 0 (S) and the neighbourhood of u* (A), so
% neither carries a chirp and no window is needed.  split(i) false (at and above the break of the table, TURNBREAK): (Psi,
% 0).  The chains of P^{-1/2}: stretch (i), the turn's S half and its A half (from 1, sigma = -sg); stretch (ii) (from
% r0(-sg)); stretch (iii) (from r0(sg), sigma = sg); the ray from the branch at the turn's middle (from its S side)
NG = K.NG; GX = K.GX; nL = numel(Ls); ct = sg*Q.c0; lam = Q.lam;
if isscalar(split), split = repmat(logical(split),1,nL); else, split = logical(split(:).'); end
P = cell(1,nL);
for i = 1:nL, P{i} = rayplan(K,Q,Ls(i),sg); end
PP = [P{:}];
% (a far fixed start takes up to thousands of panels a value near the break: at most 2^15 panels at a time, which are 300 megabytes or so)
np = cellfun(@(s) numel(s.T.t0) + sum(cellfun(@(B) sum(arrayfun(@(b) numel(b.lo),B)),s.B([1 3 4]))),P);
if nL > 1 && sum(np) > 32768
    S = complex(zeros(1,nL)); A = S; ch = cumsum(np); i = 1;
    while i <= nL
        j = max(i,sum(ch <= ch(i) - np(i) + 32768)); [S(i:j),A(i:j)] = rayv(K,Q,Ls(i:j),sg,split(i:j)); i = j + 1;
    end
    return
end
% the groups across L: 1 stretch (i), 2 the turn, 3 stretch (ii), 4 stretch (iii)
G = cell(1,4); kinds = [1 0 2 3];
for g = [1 3 4]
    B = cellfun(@(s) s.B{g},P,'UniformOutput',false); B = [B{:}]; n = arrayfun(@(b) numel(b.lo),B);
    lid = repelem(1:nL,n);
    src = [B.src]; pid = [B.pid]; lo = [B.lo]; hi = [B.hi];
    [Z,E,C,N] = gatherp(K,Q,src,pid,lo,hi);
    om = exp(Ls(lid));
    G{g} = struct('Z',Z,'E',E,'C',C,'N',N,'lo',lo,'hi',hi,'om',om,'lid',lid,'n',n,'ir',[B.ir],'xo',[B.xo]);
    [G{g}.U,G{g}.GB] = umapk(kinds(g),Z,ct,om);
end
% the turn: the data at the nodes (on mirrored panels interpolated once for both halves: the S half's nodes are those of
% the A half in reverse), the nodes in theta
TT = [PP.T]; nT = arrayfun(@(t) numel(t.t0),TT); lidT = repelem(1:nL,nT);
Zd = [PP.Zd]; nd = arrayfun(@(s) size(s.Zd,2),PP); doff = cumsum([0 nd(1:end-1)]);
t0 = [TT.t0]; t1 = [TT.t1]; mT = [TT.mid]; hT = [TT.hh]; toA = [TT.toA]; first = [TT.first]; dirT = [TT.dir];
dcol = [TT.dcol] + repelem(doff,nT); rev = [TT.rev];
[Ed,Cd,Nd] = interpz(K,Q,Zd(:));
idx = (dcol - 1)*NG + (1:NG)';                       % NG x panels
if any(rev), idx(:,rev) = flipud(idx(:,rev)); end
ZT = Zd(idx); ET = reshape(Ed(idx(:)),NG,[]);
if any(~dirT), ET(:,~dirT) = ET(:,~dirT).*ZT(:,~dirT); end      % (the mirrored halves: E z, as `thetasum2` keeps it)
CT = Cd(:,idx(:)); NT = Nd(:,idx(:));
omT = exp(Ls(lidT));
TH = mT + hT.*GX;
UT = ct./(2*omT).*(1 - cos(TH));
G{2} = struct('Z',ZT,'E',reshape(ET,1,[]),'C',CT,'N',NT,'lo',t0,'hi',t1,'om',omT,'lid',lidT,'n',nT,'U',UT,'GB',[], ...
    'TH',TH,'mid',mT,'hh',hT,'toA',toA,'first',first,'dir',dirT);
% the nodes in their order (for each L the stretch (i) and the turn, then (ii), then (iii)), the chains' starts
cnt = cellfun(@(x) x.n,G,'UniformOutput',false); cnt = vertcat(cnt{:});     % 4 x nL panels
off = [zeros(4,1), cumsum(cnt,2)];
ord = zeros(2,0);                                    % (group, panel) in the order of the nodes
st = zeros(1,0); pv = complex(zeros(1,0));           % the first panel of each chain and its prevR
pos = 0; r0 = @(sig,u0) prod(1./sqrt(1 - 1i*sig*u0*Q.mu0));
for i = 1:nL
    u0 = ct/exp(Ls(i));
    for g = [1 2 3 4]
        k = off(g,i) + (1:cnt(g,i));
        if ~isempty(k)
            if g == 1 || (g == 2 && cnt(1,i) == 0), st(end+1) = pos + 1; pv(end+1) = 1; end %#ok<AGROW>
            if g == 3, st(end+1) = pos + 1; pv(end+1) = r0(-sg,u0); end %#ok<AGROW>
            if g == 4, st(end+1) = pos + 1; pv(end+1) = r0(sg,u0); end %#ok<AGROW>
        end
        ord = [ord, [g*ones(1,numel(k)); k]]; %#ok<AGROW>
        pos = pos + numel(k);
    end
end
U = zeros(NG,pos); E = complex(zeros(NG,pos)); C = complex(zeros(Q.r+1,NG*pos)); N = complex(zeros(size(Q.N,1),NG*pos));
sig = zeros(1,pos);
for g = 1:4
    jj = find(ord(1,:) == g); kk = ord(2,jj);
    if isempty(jj), continue, end
    U(:,jj) = G{g}.U(:,kk);
    Eg = reshape(G{g}.E,NG,[]); E(:,jj) = Eg(:,kk);
    cols = reshape((jj - 1)*NG + (1:NG)',1,[]); gcols = reshape((kk - 1)*NG + (1:NG)',1,[]);
    C(:,cols) = G{g}.C(:,gcols);
    if Q.fixed, N(:,cols) = G{g}.N(:,gcols); end
    if g == 4, sig(jj) = sg; else, sig(jj) = -sg; end
end
stn = false(NG,pos); stn(1,st) = true;
[V,~,~,~,~,Rq,Xi] = vcore(Q,U,E,C,N,repelem(sig,NG),stn(:).',pv,false);
Rq = reshape(Rq,NG,pos);
S = [PP.S0]; A = complex(zeros(1,nL)); eref = [PP.eref];
for g = [1 3 4]
    if isempty(G{g}.lo), continue, end
    jj = find(ord(1,:) == g); [~,o] = sort(ord(2,jj)); Vg = V(:,jj(o));
    Xg = []; if Q.fixed, Xg = Xi(:,jj(o)); end
    [pg,te] = sumR(K,Q,kinds(g),G{g},Vg,ct,Xg);
    w = accum(G{g}.lid,pg,nL) + eref/4.*accum(G{g}.lid,te,nL);
    if g == 1, S = S + w; else, A = A + w; end
end
Rh = complex(ones(1,nL));                            % (the branch at the turn's middle, from its S side)
if ~isempty(G{2}.lo)
    jj = find(ord(1,:) == 2); [~,o] = sort(ord(2,jj)); jT = jj(o); Vg = V(:,jT);
    Xg = []; if Q.fixed, Xg = Xi(:,jT); end
    pT = sumTR(K,Q,G{2},Vg,ct,Xg);
    S = S + accum(lidT(~toA),pT(~toA),nL); A = A + accum(lidT(toA),pT(toA),nL);
    toff = cumsum([0 nT(1:end-1)]); rhp = [PP.rhp];
    ih = find(rhp > 0); Rh(ih) = Rq(NG,jT(toff(ih) + rhp(ih)));
end
um = [PP.um]; us = [PP.us];
ir = find(split & [PP.doray]);
Et = complex(zeros(1,nL));
if ~isempty(ir), Et(ir) = rayEv(K,Q,exp(Ls(ir)),ct,-sg,Rh(ir)); end
ns = ~split;
S(ns) = S(ns) + cisx(-lam*us(ns)).*A(ns); A(ns) = 0;
S(split) = S(split) + cisx(-lam*um(split)).*Et(split); A(split) = A(split) - cisx(lam*um(split)).*Et(split);
end

function P = rayplan(K,Q,L,sg)
% the panels of the three stretches and of the turn at om = e^L on the turning side (psid_ray of DFPar.jl): (i) from z = 0
% to z_c and (ii) the same, the turn between them in theta (u = u_m (1 - cos th), z = z_m sin th), (iii) the whole grid;
% the first panel [0, e] on each stretch (the radius of the turning stretches sqrt(ct/mumax)), or from |c g0| = 25 (no
% interpolated stretch) the panels below z_s extrapolated from the octave above; the peak above the unit root (c0 > c > 0
% below u*, on (i), the turn or (ii); c0 < 0 on (iii)) refined
NG = K.NG; GX = K.GX;
om = exp(L); ct = sg*Q.c0; edges = Q.edges; np = numel(edges) - 1; lam = Q.lam;
zm = ct/(2*sqrt(om)); us = ct/om; um = us/2;
pc = sum(edges(2:np+1) <= 0.7*zm);
% the first panel [0, e] on each stretch: e an edge below 1, below FPF times the radius sqrt(ct/mumax) (near z = 0,
% u = z^2/ct on (i) and |u - u*| = z^2/ct on (ii), (iii)), below TFPZ z_m and with lam e^2/ct <= TFPH
Rft = min(0.9*sqrt(Q.Rt),sqrt(ct/Q.mumax));
pf = 0;
if K.TFP
    pp = 2:np; e = edges(pp+1);
    k1 = find(~(e < 1 & e <= K.FPF*Rft & e <= K.TFPZ*zm & Q.nul*e.*e/ct <= K.TFPH),1); if isempty(k1), k1 = numel(pp) + 1; end
    cand = pp(1:k1-1); cand = cand(Q.fslot(cand) > 0);
    if ~isempty(cand), pf = cand(end); end
end
if pf > 0, jf = Q.fslot(pf); ef = edges(pf+1); else, jf = 0; ef = 0; end
zc = 0; if pc > 0, zc = edges(pc+1); end
% without a first panel (no interpolated stretch: a fixed start with |c g0| >= 25) the panels below z_s = ZSF R are not
% summed but their integral extrapolated from the octave above (far inside |z| = z_m, the branch point of the map u(z), with
% a slow phase there, and not above the unit root)
gs = Q.gsub; ext = false; pst = 1;
if pf == 0 && Q.cpk == 0
    zs = K.ZSF*Rft;
    while pst + 2*gs <= min(pc,Q.kfin) && edges(pst+2*gs) <= zs && edges(pst+2*gs) < 1 && edges(pst+2*gs) <= 0.02*zm && ...
            lam*edges(pst+2*gs)^2/ct <= K.TFPH
        pst = pst + gs;
    end
    ext = pst >= 2;
end
eref = edges(pst+gs);
% above the unit root with c0 > c > 0 (sg = 1) the peak at u_c = (c0 - c)/om, of width 2 t*/|c - c0| in u, lies below u*:
% to the grid's stretch (i) or (ii) and to the turn both (its tails reach across z_c)
z1 = -1; dz1 = 0; z2 = -1; dz2 = 0; thp = -1; dthp = 0;
if Q.cpk > 0
    upk = (Q.c0 - Q.cpk)/(sg*om);
    if upk > 0 && upk < us
        dup = 2*Q.Rt/abs(Q.cpk - Q.c0); zpk = sqrt(max(ct*upk - om*upk*upk,0));
        dzp = dup*abs(ct - 2*om*upk)/(2*max(zpk,1e-300));
        if upk < um, z1 = zpk; dz1 = dzp; else, z2 = zpk; dz2 = dzp; end
        thp = acos(min(max(1 - upk/um,-1),1)); dthp = dup/(um*max(sin(thp),1e-300));
    end
end
zcp = -1; dzc = 0;                                   % ((iii): the peak beyond u*, c0 < 0; K as on the monotone side)
if Q.cpk > 0
    Kc = peakK(K,Q,om,sg,-ct);
    uc = (Q.c0 - Kc)/(sg*om);
    if uc > us
        zcp = sqrt(om*uc*uc - ct*uc); R = 2*om*uc - ct;
        dzc = 2*Q.Rt/abs(Kc - Q.c0)*R/(2*zcp)/pkscale(K,Q,zcp,uc,sg);
    end
end
B = cell(1,4);
B{1} = rblocks(K,Q,1,pc,0 < pf && pf <= pc && ~(z1 > 0 && z1 < 2*ef),pf,jf,ef,ct,om,z1,dz1,ext,pst);
B{3} = rblocks(K,Q,2,pc,0 < pf && pf <= pc && ~(z2 > 0 && z2 < 2*ef),pf,jf,ef,ct,om,z2,dz2,ext,pst);
B{4} = rblocks(K,Q,3,np,pf > 0 && ~(zcp > 0 && zcp < 2*ef),pf,jf,ef,ct,om,zcp,dzc,ext,pst);
% the turn: theta from thc to pi - thc; within the grid (z_m <= its end) the halves on mirrored panels (`thetasum2`), the
% ray from the middle; beyond, phi = 0 for z beyond the grid, panels in theta to thz and from pi - thz (`thetasumR`), no ray
thc = asin(min(1,zc/zm));
umt = ct/(2*om);
dsc = 0.05*min(sqrt(ct/Q.mumax),sqrt(Q.Rt));
if Q.gmax >= 6, fz = 0.125; elseif Q.gmax >= 4, fz = 0.5; else, fz = 1; end
Sx = 0; doray = zm <= edges(end); rhp = 0;
if doray
    dc = pi/2 - thc; dp = -1; if thp > 0, dp = abs(thp - pi/2); end
    ed = dpanels(K,Q,zm,umt,dc,dp,dthp,dsc,fz,-sg);
    npn = numel(ed) - 1;
    hk = (ed(2:end) - ed(1:end-1))/2; mk = (ed(1:end-1) + ed(2:end))/2;
    Zd = zm*cos(mk + hk.*GX);                         % (the data's z, NG x npn)
    kS = npn:-1:1; kA = 1:npn;                       % (S: theta = pi/2 - delta from thc up to pi/2; A: pi/2 + delta outward)
    mid = [pi/2 - mk(kS), pi/2 + mk(kA)]; hh = [hk(kS), hk(kA)];
    t0 = mid - hh; t1 = mid + hh;
    toA = [false(1,npn) true(1,npn)];
    T = struct('t0',t0,'t1',t1,'mid',mid,'hh',hh,'toA',toA,'first',~toA & t0 <= 1e-15,'dir',false(1,2*npn), ...
        'dcol',[kS kA],'rev',~toA);
    rhp = npn;
else
    thz = asin(edges(end)/zm);
    TS = thpanels(K,Q,zm,umt,thc,thz,thp,dthp,dsc,fz,-sg); TA = thpanels(K,Q,zm,umt,pi - thz,pi - thc,thp,dthp,dsc,fz,-sg);
    Sx = -2*log(sin(pi/4)/sin(thz/2));
    t0 = [TS(1,:) TA(1,:)]; t1 = [TS(2,:) TA(2,:)];
    hh = (t1 - t0)/2; mid = (t0 + t1)/2;
    toA = [false(1,size(TS,2)) true(1,size(TA,2))];
    Zd = zm*sin(mid + hh.*GX);
    T = struct('t0',t0,'t1',t1,'mid',mid,'hh',hh,'toA',toA,'first',~toA & t0 == 0,'dir',true(size(toA)), ...
        'dcol',1:numel(t0),'rev',false(size(toA)));
end
if isempty(Zd), Zd = zeros(NG,0); end
P = struct('B',{B},'T',T,'Zd',Zd,'S0',log(um) + Sx,'eref',eref*ext,'doray',doray,'rhp',rhp,'um',um,'us',us);
end

function B = rblocks(K,Q,kind,pend,usef,pf,jf,ef,ct,om,zc,dzc,ext,pst)
% the panels of a turning stretch (kind 1, 2, 3) in their order (src, pid, lo, hi as GATHERP takes them; ir, xo the
% reference panels of the extrapolation): [0, ef] by the first-panel rule of slot jf (usef), the octave above z_s
% unsplit (ext), a grid panel split (turnpanelR, pansplitR) where the map's curvature or the peak zc asks
NG = K.NG; edges = Q.edges; gs = Q.gsub;
src = zeros(1,0); pid = src; lo = src; hi = src; key = src; xo = src; ir = false(1,0);
if ext, p1 = pst; else, p1 = 1; end
if usef, src = 1; pid = jf; lo = 0; hi = ef; key = 0; xo = 0; ir = false; p1 = pf + 1; end
ps = p1:pend;
if ~isempty(ps)
    plo = edges(ps); phi = edges(ps+1); hh = (phi - plo)/2;
    inref = ext & ps < pst + gs;
    spl = Q.lam*max(ucurv(kind,plo,ct,om),ucurv(kind,phi,ct,om)).*hh.*hh/2 > K.RESMAX;
    pk = false(size(ps));
    if zc > 0
        dist = zeros(size(ps)); dist(zc < plo) = plo(zc < plo) - zc; dist(zc > phi) = zc - phi(zc > phi);
        % (a fixed start: the peak split whatever its width, as on the monotone side)
        pk = (dzc < (phi - plo)/K.PKW(1) | Q.g02 ~= 0) & dist < K.PKW(2)*(phi - plo);
    end
    spl = ~inref & (spl | pk);
    keep = ~spl;
    src = [src zeros(1,nnz(keep))]; pid = [pid ps(keep)]; lo = [lo plo(keep)]; hi = [hi phi(keep)]; key = [key ps(keep)];
    ir = [ir inref(keep)]; xo = [xo (ps(keep) - pst)*NG];
    for i = find(spl)
        p = ps(i);
        if pk(i), zcp = zc; else, zcp = -1; end
        ee = splitedges(K,Q,edges(p),edges(p+1),zcp,dzc,kind,ct,om,true);
        m = numel(ee) - 1;
        src = [src 2*ones(1,m)]; pid = [pid p*ones(1,m)]; lo = [lo ee(1:m)]; hi = [hi ee(2:m+1)]; key = [key p + (0:m-1)/m]; %#ok<AGROW>
        ir = [ir false(1,m)]; xo = [xo zeros(1,m)]; %#ok<AGROW>
    end
    if any(spl), [~,o] = sort(key); src = src(o); pid = pid(o); lo = lo(o); hi = hi(o); ir = ir(o); xo = xo(o); end
end
B = struct('src',src,'pid',pid,'lo',lo,'hi',hi,'ir',ir,'xo',xo);
end

function ed = dpanels(K,Q,zm,umt,dc,dp,dthp,dsc,fz,sigma)
% the edges in delta = |theta - pi/2| of the turn's mirrored panels (`thetasum2`), outward from delta = 0 to dc: the width
% keeps the quadratic residual lam u_m max|cos th| (h/2)^2/2 below RESMAX and the step in z, z_m max|cos th| h, below TZSTEP
% grid panels (fz of one with a fixed start whose finest octave has 4 panels or more, and a quarter from 6), with max |cos th| <=
% |cos t0| + h on the panel; h <= THMAX; panels close in on the peak above the unit root at dp (width dthp); with a fixed
% start at most TURNCAP at the panel's start and middle on both halves
edges = Q.edges; np = numel(edges) - 1;
b1 = 8*K.RESMAX/(Q.lam*umt); cb = nthroot(b1/2,3);
ed = zeros(1,64); n = 1; d0 = 0;
while d0 < dc - 1e-15
    cs = sin(d0); zz0 = zm*cos(d0);
    pz = min(max(sum(edges <= zz0),1),np); wz = max(edges(pz+1) - edges(pz),dsc);
    b2 = K.TZSTEP*fz*wz/zm; mc = max(cs,1e-300);
    h = min([K.THMAX, sqrt(b1/(2*mc)), cb, b2/(2*mc), sqrt(b2/2)]);
    if dp > 0
        if d0 < dp, h = min(h,max(dthp/K.PKD,(dp - d0)/2)); else, h = min(h,max(dthp/K.PKD,d0 - dp)); end
    end
    if Q.g02 ~= 0
        for dd = [d0, min(d0 + h/2,dc)]
            for th = [pi/2 - dd, pi/2 + dd], h = min(h,max(turncap(K,Q,umt,zm,sigma,th),K.TURNHMIN)); end
        end
    end
    h = max(h,1e-12); d1 = min(dc,d0 + h);
    n = n + 1; if n > numel(ed), ed(2*n) = 0; end
    ed(n) = d1; d0 = d1;
end
ed = ed(1:n);
end

function T = thpanels(K,Q,zm,umt,ta,tb,thp,dthp,dsc,fz,sigma)
% the panels [t0; t1] of the turn, theta in [ta, tb] (`thetasumR`; the rule of DPANELS with |cos t0| at the panel's start,
% panels closing in on the peak at thp; with a fixed start at most TURNCAP at the panel's start and middle)
T = zeros(2,0);
if tb <= ta, return, end
edges = Q.edges; np = numel(edges) - 1;
b1 = 8*K.RESMAX/(Q.lam*umt); cb = nthroot(b1/2,3);
t0 = ta; T = zeros(2,64); n = 0;
while t0 < tb - 1e-15
    cs = abs(cos(t0)); zz0 = zm*sin(t0);
    pz = min(max(sum(edges <= zz0),1),np); wz = max(edges(pz+1) - edges(pz),dsc);
    b2 = K.TZSTEP*fz*wz/zm; mc = max(cs,1e-300);
    h = min([K.THMAX, sqrt(b1/(2*mc)), cb, b2/(2*mc), sqrt(b2/2)]);
    if thp > 0
        if t0 < thp, h = min(h,max(dthp/K.PKD,(thp - t0)/2)); else, h = min(h,max(dthp/K.PKD,t0 - thp)); end
    end
    if Q.g02 ~= 0
        h = min(h,max(turncap(K,Q,umt,zm,sigma,t0),K.TURNHMIN));
        h = min(h,max(turncap(K,Q,umt,zm,sigma,min(t0 + h/2,tb)),K.TURNHMIN));
    end
    h = max(h,1e-12); t1 = min(tb,t0 + h);
    n = n + 1; if n > size(T,2), T(:,2*n) = 0; end
    T(:,n) = [t0; t1];
    t0 = t1;
end
T = T(:,1:n);
end

function h = turncap(K,Q,um,zm,sigma,th)
% a fixed start's cap on the turn's step in theta at th: TURNF |P/P'|/|g0^2 s N/P| (the scale on which exp(g0^2 s N/P)
% changes near a zero of P, as on the ray) in u, over |du/dth| = u_m |sin th|, s = sigma i u, the data at z = z_m sin th
% (an intercept at c = 3, g0 = 5, c0 = 2.75: the turn's panels of up to THMAX left S off by 2.6e-5; turncap of DFLimit.jl,
% src/DFPar.jl)
h = Inf;
u = um*(1 - cos(th)); z = zm*sin(th);
[E,C,N] = interpz(K,Q,z); if E == 0, return, end
r = Q.r; s = sigma*1i*u;
Pv = C(r+1); for m = r:-1:1, Pv = Pv*s + C(m); end
Pd = r*C(r+1); for m = r-1:-1:1, Pd = Pd*s + m*C(m+1); end
Nv = N(r); for m = r-1:-1:1, Nv = Nv*s + N(m); end
d = abs(Pv)/max(abs(Pd),1e-300)/max(abs(Q.g02*s*Nv/Pv),1e-300);
h = K.TURNF*d/max(um*abs(sin(th)),1e-300);
end

function [pv,te] = sumR(K,Q,kind,G,V,ct,Xi)
% the grid panels of a turning stretch (pansumR of DFPar.jl), om one value a panel: all to S (kind 1, with the -1 of the
% regularisation) or all to A (kinds 2, 3, demodulated: the phase -lam (u - u*), no regularisation); te the extrapolation
% sums of the reference panels
NG = K.NG; GW = K.GW; lam = Q.lam; h8 = NG/2;
Z = G.Z; lo = G.lo; hi = G.hi; om = G.om; UB = G.U; GB = G.GB; nb = numel(lo);
hh = (hi - lo)/2; mid = (lo + hi)/2;
[um,gm] = umapk(kind,mid,ct,om);
if kind == 2, upm = -um.*gm./mid; else, upm = um.*gm./mid; end
toS = kind == 1;
if ~toS, D2 = udiff(kind,Z,ct,om); dm = udiff(kind,mid,ct,om); end
F = V.*GB;
if Q.fixed, dph = unalias(V(h8,:),V(h8+1,:),Xi(h8,:),Xi(h8+1,:))./(Z(h8+1,:) - Z(h8,:)); dph(~isfinite(dph)) = 0; else, dph = zeros(1,nb); end
th = -lam*upm + dph;
aa = th.*hh;
comb = abs(aa) < K.AF | lo == 0 | G.ir;
pv = complex(zeros(1,nb)); te = pv;
if any(comb)
    if toS
        f1 = cisx(-lam*UB(:,comb)).*F(:,comb) - GB(:,comb)./Z(:,comb);
    else
        f1 = cisx(-lam*D2(:,comb)).*F(:,comb);
    end
    pv(comb) = hh(comb).*sum(GW.*f1,1);
    ic = find(comb); rr = find(G.ir(ic));
    if ~isempty(rr)
        WX = Q.xw(G.xo(ic(rr)) + (1:NG)');
        te(ic(rr)) = sum(WX.*f1(:,rr),1);
    end
end
fl = ~comb;
if any(fl)
    Kf = filonK(K,aa(fl));
    if toS, res = UB(:,fl) - um(fl); else, res = D2(:,fl) - dm(fl); end
    w = GW.*Kf.*cisx(-lam*res - th(fl).*(Z(:,fl) - mid(fl)));
    t = sum(w.*F(:,fl),1);
    if toS
        pv(fl) = hh(fl).*cisx(-lam*um(fl)).*t;
        ul = umapk(kind,lo(fl),ct,om(fl)); uh = umapk(kind,hi(fl),ct,om(fl));
        pv(fl) = pv(fl) - log(uh./ul);
    else
        pv(fl) = hh(fl).*cisx(-lam*dm(fl)).*t;
    end
end
end

function p = sumTR(K,Q,G,V,ct,Xi)
% the panels of the turn (thetasum2 and thetasumR of DFPar.jl), om one value a panel: theta below pi/2 to S (with the
% regularisation: the first panel at theta = 0 by the Gauss rule, (phi - 1) cot(th/2); else -2 log(sin(t1/2)/sin(t0/2))),
% above to A (demodulated: the phase -lam (u - u*), u - u* = -u* cos^2(th/2)); du/u = cot(th/2) dth
NG = K.NG; GX = K.GX; GW = K.GW; lam = Q.lam; h8 = NG/2;
TH = G.TH; mid = G.mid; hh = G.hh; om = G.om; U = G.U; np = numel(mid);
um = ct./(2*om); us = ct./om;
cth = cot(TH/2);
F = V.*cth;
dr = G.dir; if any(dr), F(:,dr) = V(:,dr).*G.Z(:,dr).*cth(:,dr); end      % (thetasumR: v z cot(th/2); thetasum2: (E z) ... cot)
if Q.fixed, dph = unalias(V(h8,:),V(h8+1,:),Xi(h8,:),Xi(h8+1,:))./(hh*(GX(h8+1) - GX(h8))); dph(~isfinite(dph)) = 0; else, dph = zeros(1,np); end
th_r = -lam*um.*sin(mid) + dph;
aa = th_r.*hh;
umid = um.*(1 - cos(mid)); dmid = -us.*sin((pi - mid)/2).^2;
p = complex(zeros(1,np));
f0 = G.first;
if any(f0)
    p(f0) = hh(f0).*sum(GW.*(cisx(-lam*U(:,f0)).*F(:,f0) - cth(:,f0)),1);
end
ix = find(~f0);
if ~isempty(ix)
    a = G.toA(ix);
    Kf = filonK(K,aa(ix));
    res = U(:,ix) - umid(ix); ph0 = umid(ix);
    if any(a)
        D2 = -us(ix(a)).*sin((pi - TH(:,ix(a)))/2).^2;
        res(:,a) = D2 - dmid(ix(a)); ph0(a) = dmid(ix(a));
    end
    w = GW.*Kf.*cisx(-lam*res - th_r(ix).*hh(ix).*GX);
    t = sum(w.*F(:,ix),1);
    p(ix) = hh(ix).*cisx(-lam*ph0).*t;
    s = ix(~a);
    if ~isempty(s), p(s) = p(s) - 2*log(sin(G.hi(s)/2)./sin(max(G.lo(s),1e-300)/2)); end
end
end

function Et = rayEv(K,Q,om,ct,sigma,R0)
% the ray for the values om (a row) at once (rayE of DFPar.jl): Et with E = e^{-i lam u_m} Et, Et = -i int_0^inf e^{-lam s}
% psi(u_m - i s) ds/(u_m - i s); sigma the sign of w on the ray (-sg), R0 the branch of P^{-1/2} at the turn.  Gauss-Laguerre
% (32 points) where lam u_m >= LAGMIN, no zero of P comes near (the ratio of RAYVALS above RAYTAU), the integrand falls by
% less than RAYFALL a unit of lam s from the first node to the fourth (the rule assumes it smooth on the scale 1/lam: a
% fixed start far below the unit root falls by 1.5e-4 over the first unit), and with a fixed start lam |P/P'|/(1 + |g0^2 s
% N/P|) >= RAYLAGM at the nodes x_k <= 40; else panels of 16 Gauss-Legendre points from width min(u_m/4, 2/lam), doubling
% but at most 3 |P/P'| (three times the distance of the nearest zero of P; with a fixed start divided by 1 + |g0^2 s N/P|,
% and at most RAYHF/lam), to where the integrand is below 1e-17 of its largest (the values of om panel by panel together)
lam = Q.lam; n = numel(om); NG = K.NG; GX = K.GX; GW = K.GW;
um = ct./(2*om); zm2 = ct*ct./(4*om);
Et = complex(zeros(1,n)); pan = true(1,n);
ig = find(lam*um >= K.LAGMIN);
if ~isempty(ig)
    nx = numel(K.LGx); m = numel(ig);
    [v,~,out,rel,dz] = rayvals(K,Q,repmat(K.LGx/lam,1,m),um(ig),zm2(ig),om(ig),sigma,R0(ig));
    av = abs(v); fall = false(nx,m); fall(4,:) = av(4,:) < K.RAYFALL^(K.LGx(4) - K.LGx(1))*av(1,:);
    nr = rel < K.RAYTAU | fall;
    if Q.g02 ~= 0, nr = nr | (K.LGx <= 40 & lam*dz < K.RAYLAGM); end
    for j = 1:m
        k = find(out(:,j) | nr(:,j),1);
        if ~isempty(k) && ~out(k,j), continue, end   % (a zero of P near the ray: the panels)
        if isempty(k), k = nx + 1; end
        acc = complex(0);
        for kk = 1:k-1, acc = acc + K.LGw(kk)*v(kk,j); end
        % (a fixed start turns the integrand and makes it fall like e^{-b s^2}: the rule is taken where the integrand's last
        % Laguerre coefficients say that it converged; else the panels.  Until December 2026 S and A jumped where the tests
        % above changed the rule, by up to 0.1 at no deterministic terms, c = -0.1, g0 = 45, c0 = 2)
        if Q.g02 ~= 0 && k > 1 && max(abs(v(1:k-1,j).'*K.LGt(1:k-1,:))) > K.RAYLTOL*av(1,j), continue, end
        Et(ig(j)) = -1i*acc/lam; pan(ig(j)) = false;
    end
end
ip = find(pan);
if isempty(ip), return, end
m = numel(ip); a = zeros(1,m); h = min(um(ip)/4,2/lam); gmax = zeros(1,m); smax = 40/lam;
hmax = Inf(1,m); if Q.g02 ~= 0, hmax(:) = K.RAYHF/lam; end
acc = complex(zeros(1,m)); prev = R0(ip); act = true(1,m);
while any(act)
    ja = find(act);
    s = a(ja) + h(ja)/2.*(1 + GX);                   % NG x active
    [v,Rq,out,~,dz] = rayvals(K,Q,s,um(ip(ja)),zm2(ip(ja)),om(ip(ja)),sigma,prev(ja));
    t = exp(-lam*s).*v;
    for jj = 1:numel(ja)
        j = ja(jj);
        ko = find(out(:,jj),1); if isempty(ko), kv = NG; else, kv = ko - 1; end
        pn = complex(0); pm = 0; dmin = Inf;
        for g = 1:kv
            pn = pn + GW(g)*t(g,jj); pm = max(pm,abs(t(g,jj))); dmin = min(dmin,dz(g,jj));
        end
        if isnan(pn), acc(j) = NaN; act(j) = false; continue, end      % (MAX drops a NaN: the panels would stay as narrow as they come)
        if Q.g02 ~= 0 && kv > 1 && pm > realmin
            % (the panel again, narrower, where the log of the integrand changes by more than RAYVAR over it; not where it has
            % underflowed, as with a start very far out: the ratios of subnormal numbers are noise and the panels crept along)
            tk = t(1:kv,jj); g = find(tk(2:end) ~= 0 & tk(1:end-1) ~= 0); rate = max([0; abs(log(tk(g+1)./tk(g)))./(s(g+1,jj) - s(g,jj))]);
            if rate*h(j) > K.RAYVAR && isfinite(rate) && pm > max(1e-17*gmax(j),K.RAYMIN) && h(j) > 1e-6/lam
                h(j) = max(min(h(j)/2,0.8*K.RAYVAR/rate),h(j)/16); hmax(j) = h(j); continue
            end
        end
        acc(j) = acc(j) + h(j)/2*pn; gmax(j) = max(gmax(j),pm);
        if ~isempty(ko) || pm < 1e-17*gmax(j), act(j) = false; continue, end
        prev(j) = Rq(NG,jj);
        a(j) = a(j) + h(j); h(j) = min([2*h(j),max(3*dmin,0.05),hmax(j)]);
        if ~(a(j) < smax), act(j) = false; end
    end
end
Et(ip) = -1i*acc;
end

function [v,Rq,out,rel,dz] = rayvals(K,Q,s,um,zm2,om,sigma,R0)
% the integrand of the ray at the depths s (ns x m: column j for the j-th value, its nodes in the order of the chain)
% without the factor exp(-i lam u_m) exp(-lam s) (rayval of DFPar.jl): psi(u_m - i s, z(s))/(u_m - i s), the branch of
% P^{-1/2} continued down each column from R0(j) (Rq: the branch chosen at each node); out where z(s) lies beyond the grid
% (psi = 0 there), rel = |P(sc)|/max(1, |sc|^r |P_r|) (small where a zero of P is near relative to |sc|) and dz = |P/P'|
% (about the distance of the nearest zero from sc); sc = i u, or its conjugate where the data are conjugated (sigma < 0)
r = Q.r; [ns,m] = size(s);
um = reshape(um,1,m); zm2 = reshape(zm2,1,m); om = reshape(om,1,m);
z = sqrt(zm2 + om.*s.*s);
[E,C,N] = interpz(K,Q,z(:));
out = reshape(E == 0,ns,m);
sc = complex(s,repmat(sigma*um,ns,1)); sc = sc(:).';
Pv = C(r+1,:); for k = r:-1:1, Pv = Pv.*sc + C(k,:); end
Pd = r*C(r+1,:); for k = r-1:-1:1, Pd = Pd.*sc + k*C(k+1,:); end
iP = 1./Pv; Rq = sqrt(iP);
st = false(ns,m); st(1,:) = true;
Rq = Rq.*chainsign(Rq,st(:).',reshape(R0,1,m));
vv = E.*z(:).'.*Rq;
rel = reshape(abs(Pv)./max(1,abs(sc).^r.*abs(C(r+1,:))),ns,m);
dz = abs(Pv)./max(abs(Pd),1e-300);
if Q.fixed
    Nv = N(r,:); for k = r-1:-1:1, Nv = Nv.*sc + N(k,:); end
    X = Q.g02*sc.*Nv.*iP;
    if Q.fast, vv = vv.*exp(complex(min(real(X),700),imag(X))); else, vv = vv.*exp(X); end      % (as in VCORE)
    dz = dz./(1 + abs(X));                       % (exp(X) changes on the scale |P/P'|/(1 + |X|) near a zero of P)
end
dz = reshape(dz,ns,m);
if sigma < 0, vv = conj(vv); end
v = reshape(vv,ns,m)./complex(repmat(um,ns,1),-s);
Rq = reshape(Rq,ns,m);
end

function sgn = chainsign(Rq,st,prev0)
% the signs that continue the branch of P^{-1/2} along the nodes of each chain (st marks the first node of a chain, prev0
% the value it continues): Rq(k) -> -Rq(k) where Re(Rq(k) conj(prev)) < 0, prev the value chosen at the node before
n = numel(Rq);
prv = [complex(0), Rq(1:end-1)]; prv(st) = prev0;
dd = real(Rq.*conj(prv));
t = 1; sgn = ones(1,n);
for k = 1:n
    if st(k), dk = dd(k); else, dk = t*dd(k); end
    if dk < 0, t = -1; else, t = 1; end
    sgn(k) = t;
end
end

function lb = turnbreak(K,Q,sg)
% the break L_b of the turning side's table (turnbreak and raynear of DFPar.jl): the ray split below, none above.  At most
% log(lam ct/THB), and BRK_DELTA below the first L, in steps of 0.1 upward from lam u* = 400, at which a zero of P comes
% near the ray (|P(sc)| < BRK_TAU max(1, |sc|^r |P_r|) at a depth where the integrand is above 1e-17); on the grid of the
% map.  (For c0 > 0 a zero of D(iu, iw(u)) lies below the real axis and crosses the ray as om grows: there S and A jump.)
% With a fixed start exp(g0^2 s N/P) has an essential singularity at a zero of P, which revives the integrand far beyond
% where |E z| e^{-lam s} is negligible and as far as the Laguerre rule reaches: the whole reach, s to 120/lam at 181
% points, is scanned without that cut for a zero of P near the ray and for the log of the integrand's modulus, |E z
% P^{-1/2} exp(g0^2 s N/P)| e^{-lam s}, rising more than RAYGROW above its value at s = 0 and above one: only its size costs
% digits (at s = 0 it can be e^-65).  A zero counts where the integrand, with the start's factor at its largest in any
% direction, is above 1e-17 (raynear of DFLimit.jl, src/DFPar.jl)
ct = sg*Q.c0; lc = Q.lam*ct; r = Q.r; lam = Q.lam;
Lhi = log(lc/K.THB); L = log(lc/400); Lb = Lhi;
Lv = zeros(1,0); while L < Lhi, Lv(end+1) = L; L = L + 0.1; end %#ok<AGROW>
if ~isempty(Lv)
    om = exp(Lv); um = ct./(2*om); zm2 = ct*ct./(4*om);
    io = find(sqrt(zm2) <= Q.edges(end)); m = numel(io);
    near = false(size(Lv));
    if m > 0 && Q.g02 ~= 0 && r > 0
        S = repmat(120/lam*(0:180)'/180,1,m);
        z = sqrt(zm2(io) + om(io).*S.*S);
        [E,C,N] = interpz(K,Q,z(:)); E = reshape(E,181,m);
        sc = complex(S,repmat(-sg*um(io),181,1)); sc = sc(:).';
        Pv = C(r+1,:); for k = r:-1:1, Pv = Pv.*sc + C(k,:); end
        Nv = N(r,:); for k = r-1:-1:1, Nv = Nv.*sc + N(k,:); end
        fT = reshape(abs(Pv) < K.BRK_TAU*max(1,abs(sc).^r.*abs(C(r+1,:))),181,m);
        l0 = reshape(log(abs(E(:).'.*z(:).')) - log(abs(Pv))/2,181,m) - lam*S; fx = reshape(Q.g02*sc.*Nv./Pv,181,m); lv = l0 + real(fx);
        fT = fT & l0 + abs(fx) > -39; fG = lv > max(lv(1,:),0) + K.RAYGROW;
        fF = E == 0;
        for j = 1:m
            k = find(fF(:,j) | fT(:,j) | fG(:,j),1);
            near(io(j)) = ~isempty(k) && ~fF(k,j);
        end
    elseif m > 0
        S = repmat(40/lam*(0:60)'/60,1,m);
        z = sqrt(zm2(io) + om(io).*S.*S);
        [E,C] = interpz(K,Q,z(:)); E = reshape(E,61,m);
        sc = complex(S,repmat(-sg*um(io),61,1)); sc = sc(:).';
        Pv = C(r+1,:); for k = r:-1:1, Pv = Pv.*sc + C(k,:); end
        fF = E == 0 | abs(E.*z).*exp(-lam*S) < 1e-17;
        fT = reshape(abs(Pv) < K.BRK_TAU*max(1,abs(sc).^r.*abs(C(r+1,:))),61,m);
        for j = 1:m
            k = find(fF(:,j) | fT(:,j),1);
            near(io(j)) = ~isempty(k) && ~fF(k,j);
        end
    end
    k = find(near,1);
    if ~isempty(k), Lb = Lv(k) - K.BRK_DELTA; end
end
lb = K.LG0 + floor((Lb - K.LG0)/K.WF)*K.WF;
end


function [psi,dpsi,lb] = psid(Q,L,sg,split)
% Psi and dPsi/dL at om = sg e^L for the values L (on the turning side S and A by the ray split below the break lb of the
% table, as psid of DFPar.jl, or where split says; Inf on the monotone side)
[T,Q] = tabof(Q,sg); lb = T.lb;
if nargin < 4 || isempty(split), split = L(:).' < lb; end
[psi,dpsi] = psidv(Q,L(:).',sg,split);
psi = reshape(psi,size(L)); dpsi = reshape(dpsi,size(L));
end

% =====================================================================================================================
% The lazy table in L
% =====================================================================================================================
function T = newtab(K,sg,turn,lb)
% a table (LTab of DFPar.jl): on the turning side V, Dv hold S, S' and VA, DA, VB A, A', B = lam u* A; lb the break
% (TURNBREAK; Inf on the monotone side), at and above which A = 0 and S = Psi, with the asymptotic fit above LTOP0 on
% both sides; yr the rules in y for S made for this table (SRULE2, YCHIRP); unres what is left unresolved, the largest, and ur
% that of each base interval
T = struct('sg',sg,'built',false(1,K.NB),'map',zeros(1,K.NMAP),'lo',zeros(1,0),'w',zeros(1,0),'off',zeros(1,0),'mt',zeros(1,0), ...
    'V',complex(zeros(0,1)),'Dv',complex(zeros(0,1)),'nev',0,'unres',0,'ltop',K.LTOP0,'asy',complex(zeros(0,1)),'turn',turn, ...
    'VA',complex(zeros(0,1)),'DA',complex(zeros(0,1)),'VB',complex(zeros(0,1)),'lb',lb,'settled',true,'yr',[],'P',[],'ur',zeros(1,K.NB));
T.yr = containers.Map('KeyType','char','ValueType','any');
end

function [T,Q] = tabof(Q,sg,lazy)
% the table of the side sg.  With a fixed start the break of the turning side is settled (SETTLE), which builds the base interval that
% holds it, at times from ten thousand panels a value; with lazy = true (YPLAN) that waits until a value reads the interval (UNSETTLED)
K = kc();
if sg > 0, i = 1; else, i = 2; end
if isempty(Q.tabs{i})
    turn = sg*Q.c0 > 0;
    if turn, lb = turnbreak(K,Q,sg); else, lb = Inf; end
    Q.tabs{i} = newtab(K,sg,turn,lb);
    Q.tabs{i}.settled = ~(turn && Q.g02 ~= 0);
end
if ~Q.tabs{i}.settled && (nargin < 3 || ~lazy), Q.tabs{i} = settle(K,Q,Q.tabs{i}); Q.tabs{i}.settled = true; end
T = Q.tabs{i};
end

function tf = unsettled(K,Q,sg,lo)
% is the break of the side sg not settled although the base interval that holds it is built, or is read by a value that reads L from lo on?
if sg > 0, i = 1; else, i = 2; end
T = Q.tabs{i}; tf = ~T.settled; if ~tf, return, end
b = min(max(sum(K.BASES < T.lb),1),K.NB); tf = T.built(b) || lo < K.BASES(b+1);
end

function best = settle(K,Q,T)
% the break of a fixed start's turning side settled: exp(g0^2 s N/P) grows over many orders within a few steps of L where a zero of
% P nears the ray, so the scan of TURNBREAK can stop a little too high, and S and A (each, not their sum) are then no smooth functions
% of L just below the break.  The base interval that holds the break is built at once; while the leaf that ends at the break leaves
% more than BRKTOL, the break goes down to that leaf's lower end, and the table that leaves least in that interval is kept (settle! of
% DFPar.jl)
best = T; ub = Inf; last = Inf; Lmin = log(Q.lam*T.sg*Q.c0/K.BRKLOW);
for it = 1:8
    if ~(K.LG0 < T.lb && T.lb < K.LTOP), return, end
    b = sum(K.BASES < T.lb); if ~T.built(b), T = buildbases(Q,T,b); end
    u = T.ur(b); if it == 1, best = T; end, if u < ub, best = T; ub = u; end
    if u > K.BRKFIRST && u > last/10, return, end    % (far from resolved and not gaining: the break is not what is wrong, and the law is refused)
    last = u; l = T.map(round((T.lb - K.LG0)/K.WF)); lo = T.lo(l);
    if ub <= K.BRKTOL || lo < Lmin || leafleft(K,Q,T,lo,T.w(l)) <= K.BRKTOL, return, end
    T = newtab(K,T.sg,true,lo);
end
end

function u = leafleft(K,Q,T,lo,w)
% what the leaf [lo, lo + w] of the turning side below the break leaves unresolved at 33 points: the last three coefficients of S, A, B/10
L = lo + w*(K.CC33x(:).' + 1)/2; [v,d] = psidb(Q,L,T.sg,true); b = Q.lam*T.sg*Q.c0*exp(-L).*d;
c = abs(K.CC33(31:33,:)*[v; d; b/10].'); u = max(c(:),[],'includenan');
end

function Q = settab(Q,T)
if T.sg > 0, Q.tabs{1} = T; else, Q.tabs{2} = T; end
end

function T = buildbases(Q,T,bs,S)
% fill the bases bs of the table: the leaves level by level (a leaf's 9 Chebyshev points, then 8 and 16 more where the
% Chebyshev tail is not small, then its halves, their edges on the grid of the map); the leaves stored base by base in the
% order of their completion.  On the turning side S and A jump at the break T.lb: the base that holds it is taken in two
% leaves (none straddles it), and a leaf below the break asks for the ray split (also at its upper end, the break itself:
% leafval of DFPar.jl).  With S, the shifted table of a normal component (sbuild! of DFPar.jl: the leaves and tolerances
% of the monotone side, the values from SVALV)
if isempty(bs), return, end
if nargin < 4, S = []; end
K = kc();
if isempty(S) && Q.fast && ~T.turn && Q.cpk == 0 && isempty(Q.pkok), T = buildfast(K,Q,T,bs); return, end
ttd = K.TTOLD; if T.turn, ttd = K.TTOL; end
% (the turning side: B, which only the density uses, to TTOLD like dPsi/dL; it is lam u* A, and where A is the small
% remainder of cancelling oscillatory parts, 1e-13 at lam u* = 3000, its rounding is lifted above TTOL)
% (NaN counts: a leaf with NaN coefficients is not resolved, as in Julia)
okf = @(cv,cd,cb) max(abs(cv(end-2:end)),[],'includenan') <= K.TTOL && max(abs(cd(end-2:end)),[],'includenan') <= ttd && (~T.turn || max(abs(cb(end-2:end)),[],'includenan') <= K.TTOLD);
x33 = K.CC33x; ct = T.sg*Q.c0; sg = T.sg; lb = T.lb;
nbs = numel(bs);
pend = zeros(0,4);
for j = 1:nbs
    lo = K.BASES(bs(j)); hi = K.BASES(bs(j)+1);
    if lo < lb && lb < hi
        pend = [pend; j, lo, lb - lo, 1; j, lb, hi - lb, 1]; %#ok<AGROW>
    else
        pend = [pend; j, lo, hi - lo, 0]; %#ok<AGROW>
    end
end
acc = cell(1,nbs);
lev = {1:4:33, K.CC9, 1:4:33, 9; 3:4:31, K.CC17, 1:2:33, 17; 2:2:32, K.CC33, 1:33, 33};
nev = 0;
while ~isempty(pend)
    n = size(pend,1);
    vs = complex(zeros(33,n)); ds = vs; bbs = vs;
    cvs = cell(1,n); cds = cell(1,n); cbs = cell(1,n); ns = zeros(1,n); good = false(1,n);
    todo = 1:n;
    for l = 1:3
        if isempty(todo), break, end
        ks = lev{l,1}; CM = lev{l,2}; sel = lev{l,3}; nn = lev{l,4};
        [kk,ii] = ndgrid(ks,todo);
        Lv = pend(ii(:),2).' + pend(ii(:),3).'.*(x33(kk(:)).' + 1)/2;
        sp = pend(ii(:),2).' + pend(ii(:),3).' <= lb*(1 + 1e-14) + 1e-12;
        [pv,dv] = psidb(Q,Lv,sg,sp,S);               % (the values of Psi of a level)
        vs(sub2ind(size(vs),kk(:),ii(:))) = pv; ds(sub2ind(size(ds),kk(:),ii(:))) = dv;
        nev = nev + numel(todo)*numel(ks);
        for i = todo
            lo = pend(i,2); w = pend(i,3);
            if T.turn, bbs(ks,i) = Q.lam*ct*exp(-(lo + w*(x33(ks) + 1)/2)).*ds(ks,i); end
            cvs{i} = CM*vs(sel,i); cds{i} = CM*ds(sel,i); cbs{i} = CM*bbs(sel,i); ns(i) = nn;
            good(i) = okf(cvs{i},cds{i},cbs{i});
        end
        todo = todo(~good(todo));
    end
    nxt = zeros(0,4);
    for i = 1:n
        j = pend(i,1); lo = pend(i,2); w = pend(i,3); dep = pend(i,4);
        nw = round(w/K.WF);                          % (halves on the grid of the map: w/2 where w is a power of 2 in WF)
        if ~good(i) && dep < K.DMAX && nw >= 2
            h = floor(nw/2)*K.WF;
            nxt = [nxt; j, lo, h, dep + 1; j, lo + h, w - h, dep + 1]; %#ok<AGROW>
        else
            % (the turning side: above the break Psi turns with lam u*, up to about 470 below L = -4, so by up to 90 over a leaf of the
            % last depth, too much for 33 points; below it only a leaf that is nearly resolved gains by 65)
            if T.turn && ~good(i)
                tl = max([abs(cvs{i}(end-2:end)); abs(cds{i}(end-2:end)); abs(cbs{i}(end-2:end))/10],[],'includenan');
                if lo >= lb || tl < K.NEAR65
                    L = lo + w*(K.CC65x(:).' + 1)/2; v = complex(zeros(1,65)); d = v; v(1:2:65) = vs(:,i); d(1:2:65) = ds(:,i); ns(i) = 65; nev = nev + 32;
                    [v(2:2:64),d(2:2:64)] = psidb(Q,L(2:2:64),sg,lo + w <= lb*(1 + 1e-14) + 1e-12);
                    cvs{i} = K.CC65*v.'; cds{i} = K.CC65*d.'; cbs{i} = K.CC65*(Q.lam*ct*exp(-L).*d).';
                end
            end
            acc{j}{end+1} = {lo, w, ns(i), cvs{i}, cds{i}, cbs{i}};
        end
    end
    pend = nxt;
end
T.nev = T.nev + nev;
for j = 1:nbs
    for q = 1:numel(acc{j})
        [lo,w,n,cv,cd,cb] = acc{j}{q}{:};
        if ~okf(cv,cd,cb)
            um_ = max(abs(cv(end-2:end)),[],'includenan'); ud_ = max(abs(cd(end-2:end)),[],'includenan'); ub_ = 0;
            if T.turn, ub_ = max(abs(cb(end-2:end)))/10; end
            u_ = max([um_, ud_, ub_],[],'includenan'); T.ur(bs(j)) = max(T.ur(bs(j)),u_,'includenan'); T.unres = max(T.unres,u_,'includenan');
        end
        if n == 9, U = K.UM9; elseif n == 17, U = K.UM17; elseif n == 33, U = K.UM33; else, U = K.UM65; end
        T.off(end+1) = numel(T.V); T.mt(end+1) = size(U,1);
        if T.turn
            T.V = [T.V; U*cv]; T.Dv = [T.Dv; U*(chebder(cv)*(2/w))];
            T.VA = [T.VA; U*cd]; T.DA = [T.DA; U*(chebder(cd)*(2/w))]; T.VB = [T.VB; U*cb];
        else
            T.V = [T.V; U*cv]; T.Dv = [T.Dv; U*cd];
        end
        T.lo(end+1) = lo; T.w(end+1) = w;
        lf = numel(T.lo);
        c1 = round((lo - K.LG0)/K.WF) + 1; c2 = round((lo + w - K.LG0)/K.WF);
        T.map(c1:c2) = lf;
    end
    T.built(bs(j)) = true;
end
end

function [pv,dv] = psidb(Q,Lv,sg,sp,S)
% PSIDV at the values Lv (split: sp, one or one a value; with S the values by SVALV) in batches: 64 values together, fewer on a grid of
% more than 8192 nodes, as GLS detrending with a large fixed start has it, up to 2e5 nodes, where 64 at a time took several gigabytes
NBATCH = max(1,min(64,floor(64*8192/numel(Q.z)))); pv = complex(zeros(1,numel(Lv))); dv = pv; if isscalar(sp), sp = repmat(sp,1,numel(Lv)); end
for b0 = 1:NBATCH:numel(Lv)
    bb = b0:min(b0 + NBATCH - 1,numel(Lv));
    if nargin < 5 || isempty(S), [pv(bb),dv(bb)] = psidv(Q,Lv(bb),sg,sp(bb)); else, [pv(bb),dv(bb)] = svalv(S,Lv(bb),sg); end
end
end

function T = buildfast(K,Q,T,bs)
% BUILDBASES on the monotone side without a peak, the values by PSIB: a leaf takes 9, 17, 33 and 65 Chebyshev points in turn
% (nested), and is halved where the last coefficients, which each doubling squares as those of an analytic function, say
% that 65 will not do (a = rho^{-(n-1)}: a^{64/(n-1)} above 100 TTOL)
x = (K.CC65x + 1)/2; nb = numel(bs);
CM = {K.CC9,K.CC17,K.CC33,K.CC65}; UM = {K.UM9,K.UM17,K.UM33,K.UM65}; new = {1:8:65, 5:8:61, 3:4:63, 2:2:64}; nn = [9 17 33 65];
pd = [1:nb; reshape(K.BASES(bs),1,[]); reshape(K.BASES(bs+1) - K.BASES(bs),1,[]); zeros(2,nb)];     % base, lo, width, depth, level
V = complex(zeros(65,nb)); D = V; dn = zeros(5,0); dc = cell(2,0);
while ~isempty(pd)
    m = size(pd,2); pd(5,:) = pd(5,:) + 1; Lc = cell(1,m);
    for i = 1:m, Lc{i} = pd(2,i) + pd(3,i)*x(new{pd(5,i)}).'; end
    Lv = [Lc{:}]; [p,d] = psib(K,Q,Lv,T.sg); T.nev = T.nev + numel(Lv);
    o = 0; keep = false(1,m); half = zeros(4,0);
    for i = 1:m
        l = pd(5,i); k = new{l}; q = o + (1:numel(k)); o = o + numel(k); V(k,i) = p(q); D(k,i) = d(q);
        sel = 1:64/(nn(l) - 1):65; cv = CM{l}*V(sel,i); cd = CM{l}*D(sel,i);
        a = max(abs(cv(end-2:end)),[],'includenan'); b = max(abs(cd(end-2:end)),[],'includenan');
        nw = round(pd(3,i)/K.WF); cut = pd(4,i) < K.DMAX && nw >= 2;
        fin = a <= K.TTOL && b <= K.TTOLD;
        if ~fin && l < 4 && ~(cut && l >= 2 && max(a,b*(K.TTOL/K.TTOLD))^(64/(nn(l) - 1)) > 100*K.TTOL)
            keep(i) = true;
        elseif ~fin && cut
            h = floor(nw/2)*K.WF; half = [half, [pd(1,i) pd(1,i); pd(2,i) pd(2,i)+h; h pd(3,i)-h; pd(4,i)+1 pd(4,i)+1]]; %#ok<AGROW>
        else
            if ~fin, u = max([a b],[],'includenan'); jb = bs(pd(1,i)); T.ur(jb) = max(T.ur(jb),u,'includenan'); T.unres = max(T.unres,u,'includenan'); end
            dn(:,end+1) = pd(:,i); dc(:,end+1) = {cv; cd}; %#ok<AGROW>
        end
    end
    h = size(half,2); pd = [pd(:,keep), [half; zeros(1,h)]]; V = [V(:,keep), complex(zeros(65,h))]; D = [D(:,keep), complex(zeros(65,h))];
end
[~,o] = sortrows(dn(1:2,:).'); A = cell(numel(o),2); lf = numel(T.lo); of = numel(T.V);
for i = 1:numel(o)
    q = o(i); U = UM{dn(5,q)}; A{i,1} = U*dc{1,q}; A{i,2} = U*dc{2,q}; lo = dn(2,q); w = dn(3,q);
    T.off(lf+i) = of; of = of + size(U,1); T.mt(lf+i) = size(U,1); T.lo(lf+i) = lo; T.w(lf+i) = w;
    T.map(round((lo - K.LG0)/K.WF)+1:round((lo + w - K.LG0)/K.WF)) = lf + i;
end
T.V = vertcat(T.V,A{:,1}); T.Dv = vertcat(T.Dv,A{:,2}); T.built(bs) = true;
end

function d = chebder(c)
% the Chebyshev coefficients of the derivative (on [-1, 1])
n = numel(c); d = complex(zeros(n,1));
if n >= 2, d(n-1) = 2*(n - 1)*c(n); end
for k = n-2:-1:1
    if k + 2 <= n, dk2 = d(k+2); else, dk2 = 0; end
    d(k) = dk2 + 2*k*c(k+1);
end
d(1) = d(1)/2;
end

function T = ensure(Q,T,La,Lb)
% make sure that [La, Lb] is tabulated (or, above T.ltop, fitted)
K = kc();
b1 = min(max(sum(K.BASES <= La),1),K.NB); b2 = min(max(sum(K.BASES <= min(Lb,T.ltop - 1e-9)),1),K.NB);
bs = b1:b2; bs = bs(~T.built(bs));
T = buildbases(Q,T,bs);
if Lb >= T.ltop && isempty(T.asy) && T.ltop < K.LTOP, T = fitasy(Q,T); end
if Q.fast && ~T.turn && (isempty(T.P) || T.P.n ~= numel(T.lo)), T = polytab(K,T); end
end

function T = polytab(K,T)
% the table for YTAB: on each of its intervals the coefficients in s of the quintic of INTERP6 (V, D: intervals x 6), and
% for a cell of the map sc and lo, with s and the interval from (L - lo) sc, and of, the interval of its leaf's start; the
% cells above ltop, where YTAB takes the asymptotic fit, have the polynomial zero
persistent M
if isempty(M), M = inv((-2:3)'.^(0:5)); M = M.'; end
nl = numel(T.lo); N = sum(T.mt); V = complex(zeros(N + 1,6)); D = V; o = 0; of = zeros(1,nl);
for i = 1:nl
    m = T.mt(i); k = min(max(1:m,3),m - 3); j = T.off(i) + k(:) + (-2:3); of(i) = o;
    V(o+(1:m),:) = T.V(j)*M; D(o+(1:m),:) = T.Dv(j)*M;
    for q = [1 2 m-2 m-1 m], V(o+q,:) = tshift(V(o+q,:),q - k(q)); D(o+q,:) = tshift(D(o+q,:),q - k(q)); end
    o = o + m;
end
b = T.map > 0; lf = T.map(b); n = K.NMAP + 1; at = ~isempty(T.asy);
P = struct('n',nl,'V',V,'D',D,'sc',zeros(n,1),'lo',zeros(n,1),'of',(N + 1)*ones(n,1),'La',Inf,'at',at);
P.sc(b) = (T.mt(lf) - 1)./T.w(lf); P.lo(b) = T.lo(lf); P.of(b) = of(lf) + 1;
if at
    c = round((T.ltop - K.LG0)/K.WF); P.sc(c+1:n) = 0; P.of(c+1:n) = N + 1;
    g = find(~b(1:c),1,'last'); if isempty(g), g = 0; end
    P.La = K.LG0 + g*K.WF;                           % (the table without a gap from here to ltop)
end
T.P = P;
end

function c = tshift(c,d)
% the coefficients in s of the polynomial c(s + d)
if d == 0, return, end
for k = 1:5, for j = 5:-1:k, c(j) = c(j) + d*c(j+1); end, end
end

function [v,ok] = ytab(K,T,lq,s,der,Y)
% Im(e^{-i s pi/4} J)/pi^{3/2}, J the integral of YRAW with G = Psi or dPsi/dL, for the values lq (a row), from the
% polynomials of POLYTAB: one sum over the rule's nodes with Euler's transformation in the weights; the nodes with L >=
% ltop, where G is a polynomial in y (and -L/2), from the moments of the rule.  ok false where there is no asymptotic fit
% or the rule leaves the table below
n = numel(lq); v = zeros(1,n); P = T.P; ok = ~isempty(P) && P.at && min(lq) - Y.ylog(end) > P.La + 1e-9;
if ~ok, return, end
if der, C = P.D; else, C = P.V; end
C1 = C(:,1); C2 = C(:,2); C3 = C(:,3); C4 = C(:,4); C5 = C(:,5); C6 = C(:,6); ki = s*Y.ki; m = zeros(1,n);
for b0 = 1:K.NYV:n
    b = b0:min(b0 + K.NYV - 1,n);
    L = lq(b) - Y.ylog; m(b) = sum(L >= T.ltop,1); c = min(floor((L - K.LG0)*(1/K.WF)) + 1,K.NMAP + 1);
    x = (L - reshape(P.lo(c),size(c))).*reshape(P.sc(c),size(c)); k = floor(x); x = x - k; o = reshape(P.of(c),size(c)) + k;
    if isscalar(b), G = ((((C6(o).*x + C5(o)).*x + C4(o)).*x + C3(o)).*x + C2(o)).*x + C1(o);
    else, G = C6(o); G = G.*x + C5(o); G = G.*x + C4(o); G = G.*x + C3(o); G = G.*x + C2(o); G = G.*x + C1(o);
    end
    v(b) = sum(Y.kr.*imag(G) + ki.*real(G),1);
end
m = m + 1; x = exp((T.ltop - lq)/2); xp = ones(1,n);
for j = 0:K.NASY-1
    a = T.asy(j+1); if der, a = -j/2*a; end
    v = v + xp.*(imag(a)*Y.mr(m,j+1).' + s*real(a)*Y.mi(m,j+1).'); xp = xp.*x;
end
if der, v = v - s/2*Y.mi(m,1).'; else, v = v - s/2*(lq.*Y.mi(m,1).' - Y.li(m).'); end
% (the first panel [0, eps]: YFIRST)
x = Y.eps*x; j = K.NASY-1; de = -j/2*T.asy(j+1); ps = T.asy(j+1);
for j = K.NASY-2:-1:0, de = de.*x - j/2*T.asy(j+1); ps = ps.*x + T.asy(j+1); end
if der, a = Y.eps*(-0.5 + de/2); else, a = Y.eps*(ps - (lq/2 - log(Y.eps)) - 1 + de); end
Le = lq - 2*log(Y.eps); j = Le < T.ltop;             % (its end below the fit: from the table, as YRAWV)
if any(j)
    d = lookup(K,T,Le(j),true); if der, a(j) = Y.eps*(d/2 - 0.25); else, a(j) = Y.eps*(lookup(K,T,Le(j),false) - 0.5 + d); end
end
v = v + imag((1 - 1i*s)*a)*(sqrt(2)/pi^1.5);
end

function T = fitasy(Q,T)
% above the table: Psi(om) = -L/2 + C + sum_j a_j om^{-j/2}, fitted (NASY terms, least squares) on [ltop - 3, ltop] of
% the last base; where the fit misses Psi or dPsi/dL by more than 1e-12 or 1e-11 the table is extended by a base and the
% fit repeated (up to LTOP, above which the one-term form is used)
K = kc();
while true
    b = min(max(sum(K.BASES <= T.ltop - 1e-9),1),K.NB);
    if ~T.built(b), T = buildbases(Q,T,b); end
    lo = K.BASES(b); hi = K.BASES(b+1);
    Ls = linspace(lo,hi,49).';
    x = exp(-(Ls - hi)/2); xs = max(x);
    A = (x/xs).^(0:K.NASY-1);
    Lc = min(Ls,hi - 1e-12);
    y = lookup(K,T,Lc,false) + Ls/2;
    cf = A\y;
    res = max(abs(A*cf - y));
    dmod = -0.5 - ((x/xs).^(0:K.NASY-1))*((0:K.NASY-1).'/2.*cf);
    dres = max(abs(dmod - lookup(K,T,Lc,true)));
    if (res <= 1e-12 && dres <= 1e-11) || hi >= K.LTOP
        T.ltop = hi;
        T.asy = cf./xs.^(0:K.NASY-1).';
        if hi >= K.LTOP && ~(res <= 1e-12 && dres <= 1e-11), T.asy = complex(zeros(0,1)); end
        return
    end
    T.ltop = K.BASES(b+2);
end
end

function v = lookup(K,T,L,der)
% Psi (der false) or dPsi/dL at L from the table (quintic interpolation); above ltop the fitted asymptote, above LTOP
% the one-term form, below LG0 the bottom values
if der, tb = T.Dv; else, tb = T.V; end
v = complex(zeros(size(L)));
m1 = L >= T.ltop & ~isempty(T.asy);
if any(m1(:))
    x = exp(-(L(m1) - T.ltop)/2); vv = complex(zeros(size(x))); d = vv; xp = ones(size(x));
    for j = 0:K.NASY-1
        vv = vv + T.asy(j+1)*xp; d = d + (j/2)*T.asy(j+1)*xp; xp = xp.*x;
    end
    if der, v(m1) = -0.5 - d; else, v(m1) = vv - L(m1)/2; end
end
m2 = ~m1 & L >= K.LTOP;
if any(m2(:))
    nl = T.map(end); e = T.off(nl) + T.mt(nl);
    vt = T.V(e); dt = T.Dv(e);
    A = -2*(dt + 0.5);
    ex = exp(-(L(m2) - K.LTOP)/2);
    if der, v(m2) = -0.5 + (dt + 0.5)*ex; else, v(m2) = vt - (L(m2) - K.LTOP)/2 + A*(ex - 1); end
end
m3 = ~m1 & ~m2 & L < K.LG0;
if any(m3(:))
    i0 = T.off(T.map(1)) + 1; v0 = T.V(i0); d0 = T.Dv(i0); ex = exp(L(m3) - K.LG0);
    if der, v(m3) = d0*ex; else, v(m3) = v0 + d0*(ex - 1); end
end
m4 = ~m1 & ~m2 & ~m3;
if any(m4(:)), v(m4) = interp6(K,T,tb,L(m4)); end
end

function v = interp6(K,T,tb,L)
% the quintic interpolation of the uniform table tb (one of T's arrays) at L
sz = size(L); L = L(:);
c = floor((L - K.LG0)/K.WF) + 1;
lf = T.map(c); lf = lf(:);
mt = T.mt(lf); mt = mt(:); lo = T.lo(lf); lo = lo(:); w = T.w(lf); w = w(:); of = T.off(lf); of = of(:);
x = (L - lo)./w.*(mt - 1) + 1;
k = min(max(floor(x),3),mt - 3); s = x - k;
o = of + k;
d0 = s + 2; d1 = s + 1; d2 = s; d3 = s - 1; d4 = s - 2; d5 = s - 3;
p01 = d0.*d1; p012 = p01.*d2; p0123 = p012.*d3; p01234 = p0123.*d4;
q45 = d4.*d5; q345 = d3.*q45; q2345 = d2.*q345; q12345 = d1.*q2345;
l0 = q12345/-120; l1 = d0.*q2345/24; l2 = p01.*q345/-12;
l3 = p012.*q45/12; l4 = p0123.*d5/-24; l5 = p01234/120;
v = l0.*tb(o-2) + l1.*tb(o-1) + l2.*tb(o) + l3.*tb(o+1) + l4.*tb(o+2) + l5.*tb(o+3);
v = reshape(v,sz);
end

function v = lookupA(K,T,L,der)
% the turning side's chirp amplitude A (der: A' + i B, the amplitude of the chirp in dPsi/dL) at L; 0 below the table, at
% and above the break T.lb, and in an unbuilt cell of the table (below the range that YPLAN asks for near x*, where A ~
% om^(1 + r/2) is negligible)
v = complex(zeros(size(L)));
in = L >= K.LG0 & L < T.lb;
if isfinite(T.lb)
    lw = in & L < K.LTOP;
    if any(lw(:))
        c = floor((L(lw) - K.LG0)/K.WF) + 1; ub = T.map(c) == 0;
        if any(ub(:)), q = find(lw); in(q(ub)) = false; end
    end
end
hiL = in & L >= K.LTOP;
if any(hiL(:))
    if ~der, nl = T.map(end); v(hiL) = T.VA(T.off(nl) + T.mt(nl)); end
end
mid = in & L < K.LTOP;
if any(mid(:))
    if der, v(mid) = interp6(K,T,T.DA,L(mid)) + 1i*interp6(K,T,T.VB,L(mid)); else, v(mid) = interp6(K,T,T.VA,L(mid)); end
end
end

% =====================================================================================================================
% The rule in y
% =====================================================================================================================
function Y = ynodes(nhalf,ngy,neul,osub,ngf,nfh,ngyf,kmin,kfine)
% panels of ratio 2 below sqrt(pi) (8 points up to 2^-13 sqrt(pi), above ngf points on osub panels an octave), then half
% periods of exp(i y^2) with ngy points (the first nfh with ngyf); kmin = -24, kfine = -13 (or as given), ngs = 8
if nargin < 8, kmin = -24; kfine = -13; end
ngs = 8;
ye = zeros(1,0);
for k = kmin:-1
    if k >= kfine
        for i = 0:osub-1, ye(end+1) = sqrt(pi)*2^(k + i/osub); end %#ok<AGROW>
    else
        ye(end+1) = sqrt(pi)*2^k; %#ok<AGROW>
    end
end
ye = [ye, sqrt((1:nhalf)*pi)];
[gfx,gfw] = gauss(ngf); [gsx,gsw] = gauss(ngs); [gyx,gyw] = gauss(ngy); [gyfx,gyfw] = gauss(ngyf);
np = numel(ye) - 1;
cy = cell(1,np); cw = cell(1,np); yend = zeros(1,np); cnt = 0;
for p = 1:np
    if ye(p+1) <= sqrt(pi)*2^kfine*1.0000001, gx = gsx; gw = gsw;
    elseif ye(p+1) <= sqrt(pi)*1.0000001, gx = gfx; gw = gfw;
    elseif ye(p+1) <= sqrt((nfh + 1)*pi)*1.0000001, gx = gyfx; gw = gyfw;
    else, gx = gyx; gw = gyw;
    end
    hh = (ye(p+1) - ye(p))/2; md = (ye(p+1) + ye(p))/2;
    cy{p} = md + hh*gx; cw{p} = hh*gw; cnt = cnt + numel(gx); yend(p) = cnt;
end
y = vertcat(cy{:});
Y = struct('ylog',2*log(y),'yc',cos(y.*y),'ys',sin(y.*y),'yw',vertcat(cw{:}),'yend',yend,'neul',neul,'eps',ye(1),'edges',ye);
Y = yweights(Y);
end

function Y = yweights(Y)
% (for YTAB: the weights with those of Euler's transformation, each partial sum at the last neul + 1 panel ends counting
% binomial(neul, j)/2^neul, times 2 e^{i y^2} e^{-i pi/4}/pi^{3/2}: kr multiplies Im G and s ki Re G)
neul = Y.neul; np = numel(Y.yend); b = 1; for j = 1:neul, b = conv(b,[0.5 0.5]); end
e = ones(1,np); e(np-neul+1:np) = fliplr(cumsum(b(end:-1:2)));
y = exp(Y.ylog/2); nn = diff([0 Y.yend]); w = Y.yw.*repelem(e(:),nn(:))*(sqrt(2)/pi^1.5);
Y.kr = w.*(Y.yc + Y.ys); Y.ki = w.*(Y.ys - Y.yc);
% (their moments: the sums over the first nodes against y^j, j < NASY, and log y^2)
K = kc(); yp = y.^(0:K.NASY-1); z1 = zeros(1,K.NASY);
Y.mr = [z1; cumsum(Y.kr.*yp)]; Y.mi = [z1; cumsum(Y.ki.*yp)]; Y.li = [0; cumsum(Y.ki.*Y.ylog)];
end

function Y = yrule(Q)
% the rule in y for the law: octaves split in osub = 1 (c >= -20), 2 (to -60), 3 (to -200), 4; Q.nh half periods (NHSTART)
Y = ybase(kc(),yrulek(Q),Q.nh);
end

function Y = ychirp(K,Q,T,q,Y,jk)
% the rule Y in y for Psi (the turning side: S; jk tells its bucket) at a q much nearer zero than the mass of T: the start's
% factor exp(-i (m/q)^2 y^2) turns faster than the kernel, all of it below y = sqrt(pi) in the end, where the base rule has a
% few panels an octave.  The half periods of the factor are merged in, NGC2 points each, up to where it dies out (NHSTART); one
% rule a bucket (m/q)^2 in [2^j, 2^(j+1)), kept in the table.  (Without it F at x = -2 was off by 5e-6 for no deterministic
% terms, c = -10, g0 = 25, and by 4e-5 for an intercept, c = -30, g0 = 30, where F is one; ychirp of DFPar.jl)
r2 = (Q.mt/q)^2;
if ~(Q.nc > K.NCCHIRP && r2 > 2), return, end
j = floor(log2(r2)); key = sprintf('c%d,%d,%d',j,numel(Y.edges),jk);
if isKey(T.yr,key), Y = T.yr(key); return, end
rm = 1 + 2^(j + 1); rl = max(2^j*(Q.mlo/Q.mt)^2,1);
Y = ymerge(Y,sqrt((1:max(min([ceil(Q.nc*rm/rl),floor(rm*(Y.edges(end)^2/pi - 21.5)),4096]),1))*pi/rm),K.NGC2);    % (never into the half periods that Euler's averages need)
if jk == -100, Y = yweights(Y); end
T.yr(key) = Y;
end

function tf = sde(Q)
% S's tail in y by the DE rule (YTAIL)?  It takes S as smooth beyond the break's image; with c0 < 0 the start's factor is part of
% S and turns there until it dies out, so with more than a few half periods of it the rule with Euler, of the length that
% NHSTART sets (no deterministic terms, c = -1, g0 = 50, c0 = -8: F off by 3e-2)
tf = Q.nc <= 8;
end

function Y = yrules(kind,k,nh)
% the rules in y, made at their first use: 'ns' (YNS of DFPar.jl, NHALF half periods), 'base' (YNS{k} with nh half
% periods: ybase of DFPar.jl)
persistent YNS YB
K = kc();
switch kind
    case 'ns'
        if isempty(YNS), YNS = cell(1,4); end
        if isempty(YNS{k})
            switch k
                case 1, YNS{1} = ynodes(K.NHALF,10,20,1,16,0,10);
                case 2, YNS{2} = ynodes(K.NHALF,10,20,2,16,2,16);
                case 3, YNS{3} = ynodes(K.NHALF,10,20,3,16,6,24);
                case 4, YNS{4} = ynodes(K.NHALF,10,20,4,16,10,40);
            end
        end
        Y = YNS{k};
    case 'base'
        if isempty(YB), YB = containers.Map('KeyType','double','ValueType','any'); end
        key = 1e4*k + nh;
        if ~isKey(YB,key), YB(key) = ynodes(nh,10,20,K.YBPAR(k,1),16,K.YBPAR(k,2),K.YBPAR(k,3)); end
        Y = YB(key);
end
end

function k = yrulek(Q)
% the index into YNS of the law's rule in y (YRULE)
cm = Q.cmin;
if cm >= -20, k = 1; elseif cm >= -60, k = 2; elseif cm >= -200, k = 3; else, k = 4; end
end

function Y = ybase(K,k,nh)
% the rule YNS{k} with nh half periods (made at the first use)
if nh == K.NHALF, Y = yrules('ns',k); else, Y = yrules('base',k,nh); end
end

function n = nhfor(K,yb)
% the half periods a rule needs for yb to lie before its Euler part (NHALF at least, a multiple of 32, at most NHMAX:
% beyond, the break's image lies past the rule, where the chirp that S carries below it has the phase theta_b (y/y_b)^2,
% nearly constant over the Euler part, and the rule integrates S = Psi as if there were no break)
n = (yb/0.95)^2/pi + 21;
if n <= K.NHALF || n > K.NHMAX, n = K.NHALF; else, n = 32*ceil(n/32); end
end

function Y = srule2(K,Q,T,k,kap,mu,nh)
% the rule in y for S on the turning side: the base rule, and where |mu| > 2 the half periods of exp(i |mu|_max y^2)
% below y_top = sqrt(theta_b/kappa_lo) merged in with NGC2 points each (S carries the chirp e^{-i lam u*} A below the
% break's image, lam u* <= theta_b = lam ct e^{-L_b}); one rule a bucket kappa in [2^j, 2^{j+1}), kept in the table
if abs(mu) <= 2, Y = ybase(K,k,nh); return, end
j = floor(log2(kap));
key = sprintf('%d,%d',j,nh);
if isKey(T.yr,key), Y = T.yr(key); return, end
klo = 2^j; mmax = 1 + 2*klo; Yb = ybase(K,k,nh);
ytop = min(sqrt(T.sg*Q.c0*Q.lam*exp(-T.lb)/klo),Yb.edges(end - Yb.neul - 1));
ce = sqrt((1:ceil(mmax*ytop^2/pi))*pi/mmax);
if isempty(ce), Y = Yb; else, Y = ymerge(Yb,ce,K.NGC2); end
T.yr(key) = Y;
end

function Y = ymerge(Y0,ce,n)
% the rule Y0 with the extra edges ce (the panels within [ce(1), ce(end)] get n points at least, the others those of Y0)
ye = sort([Y0.edges, ce]);
keep = true(size(ye)); for i = 2:numel(ye), if ye(i) - ye(i-1) < 1e-12*ye(i), keep(i) = false; end, end
ye = ye(keep);
nY = diff([0, Y0.yend]);
np = numel(ye) - 1;
cy = cell(1,np); cw = cell(1,np); yend = zeros(1,np); cnt = 0;
for p = 1:np
    a = ye(p); b = ye(p+1);
    nb = nY(min(max(sum(Y0.edges <= a*(1 + 1e-13)),1),numel(nY)));
    if a >= ce(1)*(1 - 1e-12) && b <= ce(end)*(1 + 1e-12), m = max(n,nb); else, m = nb; end
    [gx,gw] = gauss(m);
    hh = (b - a)/2; md = (b + a)/2;
    cy{p} = md + hh*gx; cw{p} = hh*gw; cnt = cnt + m; yend(p) = cnt;
end
y = vertcat(cy{:});
Y = struct('ylog',2*log(y),'yc',cos(y.*y),'ys',sin(y.*y),'yw',vertcat(cw{:}),'yend',yend,'neul',Y0.neul,'eps',ye(1),'edges',ye);
end

function i = ssfirst(e,x)
% the first index i with e(i) >= x (numel(e) + 1 if none; e increasing): searchsortedfirst
i = find(e >= x,1); if isempty(i), i = numel(e) + 1; end
end

function pb = ypb(Y,yb)
% the panel [edges(pb), edges(pb+1)] of the rule Y that holds yb in its interior (0 if none)
pb = 0;
if Y.eps < yb && yb < Y.edges(end)
    pb = sum(Y.edges <= yb);
    if Y.edges(pb) == yb, pb = 0; end
end
end

function v = ypanel(K,T,lq,s,der,isA,a,b,n)
% the Gauss rule of n points on [a, b] for int exp(i s y^2) G dy, G = Psi or A as in YRAW (a panel taken in two)
[gx,gw] = gauss(n); hh = (b - a)/2; mid = (a + b)/2;
y = mid + hh*gx; L = lq - 2*log(y);
if isA, G = lookupA(K,T,L,der); else, G = lookup(K,T,L,der); end
v = sum(hh*gw.*cisx(s*y.*y).*G);
end

function c = ysplit(K,T,lq,s,der,isA,Y,yb,pb,c)
% the terms c of the rule Y with the panel pb taken in two at yb (G jumps there), and A = 0 below it (isA)
if pb == 1, k0 = 1; else, k0 = Y.yend(pb-1) + 1; end
k1 = Y.yend(pb); n = k1 - k0 + 1;
if isA, c(1:k0-1) = 0; end
c(k0:k1) = 0;
c(k1) = ypanel(K,T,lq,s,der,isA,Y.edges(pb),yb,n) + ypanel(K,T,lq,s,der,isA,yb,Y.edges(pb+1),n);
end

function acc = yfirst(K,T,lq,der,isA,Y)
% the first panel [0, eps] of the rules in y, from G's behaviour at large L: Psi = Psi(L_eps) + log(y/eps) (+ O(y)),
% dPsi/dL = -1/2 + (dPsi(L_eps) + 1/2) y/eps; A by APANEL below LA1
Le = lq - 2*log(Y.eps);
if isA
    if Le >= K.LA1, acc = Y.eps*lookupA(K,T,Le,der); else, acc = apanel(K,T,lq,Le,der); end
else
    de = lookup(K,T,Le,true);
    if der, acc = Y.eps*(-0.5 + (de + 0.5)/2); else, acc = Y.eps*(lookup(K,T,Le,false) - 1 + (de + 0.5)); end
end
end

function J = yraw(K,T,lq,s,der,isA,Y,yb)
% 2 int_0^inf exp(i s y^2) G(L) dy, L = lq - 2 log y, with G = Psi (S on the turning side) or dPsi/dL (isA false) or the
% chirp amplitude A or A' + i B (isA true); the first panel [0, eps] from G's behaviour at large L; Euler's transform of
% the partial sums at the last neul + 1 panel ends.  G may jump at y = yb (the image of the turning table's break): the
% panel that holds yb is then taken in two (Inf: none)
acc = yfirst(K,T,lq,der,isA,Y);
if isA, G = lookupA(K,T,lq - Y.ylog,der); else, G = lookup(K,T,lq - Y.ylog,der); end
c = Y.yw.*complex(Y.yc,s*Y.ys).*G;
pb = ypb(Y,yb);
if pb > 0, c = ysplit(K,T,lq,s,der,isA,Y,yb,pb,c); end
cs = acc + cumsum(c);
np = numel(Y.yend); first = np - Y.neul;
eb = cs(Y.yend(first:np));
for m = Y.neul:-1:1
    eb(1:m) = (eb(1:m) + eb(2:m+1))/2;
end
J = 2*eb(1);
end

function J = yheadtail(K,T,lq,s,der,isA,Y,yb)
% 2 int_0^inf exp(i s y^2) G dy as YRAW, but by the rule Y only up to its first edge Y_h >= max(yb, sqrt(pi)) (G jumps at
% yb, the break's image) and beyond by the DE rule in x = y^2 (YTAIL: G smooth there)
ph = min(max(ssfirst(Y.edges,max(yb*(1 + 1e-12),sqrt(pi)*(1 - 1e-12))) - 1,1),numel(Y.yend));
acc = yfirst(K,T,lq,der,isA,Y);
kh = Y.yend(ph); ix = (1:kh)';
if isA, G = lookupA(K,T,lq - Y.ylog(ix),der); else, G = lookup(K,T,lq - Y.ylog(ix),der); end
c = Y.yw(ix).*complex(Y.yc(ix),s*Y.ys(ix)).*G;
pb = ypb(Y,yb);
if pb > 0 && pb <= ph
    c = ysplit(K,T,lq,s,der,isA,Y,yb,pb,c);
elseif isA && pb > ph
    c(:) = 0;                                        % (A = 0 below the break's image)
end
J = 2*(acc + sum(c)) + ytail(K,T,lq,s,der,isA,Y.edges(ph+1)^2);
end

function v = ytail(K,T,lq,s,der,isA,x0)
% int_{x0}^inf x^{-1/2} e^{i s x} G(lq - log x) dx (G = S or S', or A or A' + i B with isA) by the DE rule (DERULE)
x = x0 + K.DExc; xs = x0 + K.DExs;
if isA
    Gc = lookupA(K,T,lq - log(x),der); Gs = lookupA(K,T,lq - log(xs),der);
else
    Gc = lookup(K,T,lq - log(x),der); Gs = lookup(K,T,lq - log(xs),der);
end
c = sum(K.DEwc./sqrt(x).*Gc); sn = sum(K.DEws./sqrt(xs).*Gs);
v = cisx(s*x0)*(c + 1i*s*sn);
end

function v = apanel(K,T,lq,Le,der)
% int_0^eps A dy (L = lq - 2 log y) when L_eps = Le is below LA1: A taken as constant above LA1, by Gauss in L below (A = 0
% at and above the break)
y1 = exp((lq - K.LA1)/2);
acc = y1*lookupA(K,T,K.LA1,der);
Lu = min(K.LA1,T.lb);
if Lu <= Le, v = acc; return, end
np = ceil(Lu - Le); h = (Lu - Le)/np;
Lm = Le + h*((1:np) - 0.5 + K.GA8x/2);                    % 8 x np
s = sum(sum(K.GA8w.*exp(-Lm/2).*lookupA(K,T,Lm,der)));
v = acc + exp(lq/2)/2*(h/2)*s;
end

function J = yrawA_near2(K,T,lq,mu,der,Y)
% J_A = 2 int_0^inf exp(i mu y^2) A(lq - 2 log y) dy near x* (|mu| < MUS), where A has no chirp and is zero below the
% break's image y_b: the rule Y from y_b to its first edge Y_h >= max(y_b, sqrt pi), then Gauss in L on the table's leaves
% (ALEAVES) down to x = y^2 = X_1 = max(Y_h^2, pi/|mu|) (there mu x < pi: the kernel is slow), then the DE tail in
% x' = |mu| x (dropped for |mu| < 1e-14, where it is below 1e-20)
yb = exp((lq - T.lb)/2);
ph = min(max(ssfirst(Y.edges,max(yb*(1 + 1e-12),sqrt(pi)*(1 - 1e-12))) - 1,1),numel(Y.yend));
pb = ypb(Y,yb);
kh = Y.yend(ph); ix = (1:kh)';
c = Y.yw(ix).*cisx(mu*exp(Y.ylog(ix))).*lookupA(K,T,lq - Y.ylog(ix),der);
if pb > 0 && pb <= ph
    c = ysplit(K,T,lq,mu,der,true,Y,yb,pb,c);
elseif pb > ph
    c(:) = 0;
end
J = 2*sum(c);
Xh = Y.edges(ph+1)^2; amu = abs(mu); X1 = max(Xh,pi/max(amu,1e-14));
Lhi = lq - log(Xh); Llo = lq - log(X1);
% (2 int e^{i mu y^2} A dy = int y e^{i mu y^2} A dL, y = e^{(lq - L)/2})
if Llo < Lhi, J = J + aleaves(K,T,lq,mu,der,Llo,min(Lhi,T.lb)); end
if amu >= 1e-14
    if mu >= 0, sm = 1; else, sm = -1; end
    J = J + ytail(K,T,lq + log(amu),sm,der,true,amu*X1)/sqrt(amu);
end
end

function v = aleaves(K,T,lq,mu,der,La,Lb0)
% int_{La}^{Lb0} y e^{i mu y^2} A(L) dL, y = e^{(lq - L)/2}, by Gauss on the turning table's leaves, A's scale in L at the
% law: the table resolves A, and a leaf's fit of n points is a polynomial of degree n - 1.  Each leaf within [La, Lb0] is
% cut into pieces no wider than 1 (the weight's scale) with (n + 1)/2 + 3 points (8, 12, 20); the unbuilt cells (A = 0)
% are skipped; above the table (L >= LTOP) panels of width <= 1 with 8 points.  (Panels of width 1 with 8 points did not
% resolve A where it rises steeply in L: no deterministic terms at c = -80, c0 = 2, by e^11 a unit of L just below the
% break, F off by 5e-9 and f by 3e-7 near x*; aleaves of DFLimit.jl, src/DFPar.jl)
L0 = max(La,K.LG0); Lb = min(Lb0,K.LTOP); v = complex(0);
if Lb0 > K.LTOP
    Lt = max(La,K.LTOP); npl = ceil(Lb0 - Lt); h = (Lb0 - Lt)/npl;
    Lm = Lt + h*((1:npl) - 0.5 + K.GA8x/2); y2 = exp(lq - Lm);
    v = v + h/2*sum(sum(K.GA8w.*cisx(mu*y2).*sqrt(y2).*lookupA(K,T,Lm,der)));
end
Ln = cell(1,0); Wn = cell(1,0);                      % (the nodes and weights of all leaves, then one look-up)
while L0 < Lb
    c = floor((L0 - K.LG0)/K.WF) + 1;
    lf = T.map(c);
    if lf == 0, L0 = K.LG0 + c*K.WF; continue, end   % (an unbuilt cell: A = 0, see YPLAN)
    L1 = min(T.lo(lf) + T.w(lf),Lb);
    if L1 <= L0, L0 = K.LG0 + c*K.WF; continue, end
    n = (T.mt(lf) - 1)/K.MTF + 1; [gx,gw] = gauss((n + 1)/2 + 3);
    npl = max(1,ceil((L1 - L0) - 1e-12)); h = (L1 - L0)/npl;
    Ln{end+1} = reshape(L0 + h*((1:npl) - 0.5 + gx/2),[],1); Wn{end+1} = repmat(h/2*gw,npl,1); %#ok<AGROW>
    L0 = L1;
end
if ~isempty(Ln)
    Lm = vertcat(Ln{:}); y2 = exp(lq - Lm);
    v = v + sum(vertcat(Wn{:}).*cisx(mu*y2).*sqrt(y2).*lookupA(K,T,Lm,der));
end
end

function [T,lq,mode,Y,YS,mu,lqe,lo,hi,Q] = yplan(Q,q,sg)
% YPLAN1, with the break settled where the value reads the base interval that holds it
[T,lq,mode,Y,YS,mu,lqe,lo,hi,Q] = yplan1(Q,q,sg);
if unsettled(kc(),Q,sg,lo), [~,Q] = tabof(Q,sg); [T,lq,mode,Y,YS,mu,lqe,lo,hi,Q] = yplan1(Q,q,sg); end
end

function [T,lq,mode,Y,YS,mu,lqe,lo,hi,Q] = yplan1(Q,q,sg)
% the table, the rules and the range of L that the value at q needs: mode 0 (the monotone side), 1 (the turning side near
% x*, |mu| < MUS), 2 (the turning side elsewhere).  On the turning side the rules of the monotone side with half periods
% enough for the break's image to lie before their Euler part (NHFOR), S's with the chirp's half periods merged in
% (SRULE2); the range of L to the DE tails' nodes (x = Y_h^2 + 124) and near x* not below lq + log|mu| - 2 log Y_1 (below,
% A ~ om^(1 + r/2) is negligible and an unbuilt cell gives A = 0)
K = kc();
[T,Q] = tabof(Q,sg,true);
lq = 2*log(abs(q)/2);
if T.turn
    ct = sg*Q.c0; kap = 4*Q.lam*ct/q^2; mu = sg - kap; k = yrulek(Q);
    yb = exp((lq - T.lb)/2);
    if abs(mu) < K.MUS
        Y = ybase(K,k,max(Q.nh,nhfor(K,yb))); YS = ychirp(K,Q,T,q,Y,-99); mode = 1; lqe = 0;
        lo = max(K.LG0,min(lq - Y.ylog(end),lq + log(max(abs(mu),1e-12)) - 2*log(Y.edges(end)))) - 1e-9;
        hi = max(lq - 2*log(Y.eps),K.LA1);
        return
    end
    lqe = lq + log(abs(mu));
    Y = ybase(K,k,max(Q.nh,nhfor(K,sqrt(abs(mu))*yb)));
    YS = ychirp(K,Q,T,q,srule2(K,Q,T,k,kap,mu,max(Q.nh,nhfor(K,yb))),floor(log2(kap)));
    ybe = sqrt(abs(mu))*yb;                          % (the head to Y_h, the DE tail's nodes to x = Y_h^2 + 124)
    yhS = YS.edges(min(max(ssfirst(YS.edges,max(yb,sqrt(pi))),1),numel(YS.edges)));
    yhA = Y.edges(min(max(ssfirst(Y.edges,max(ybe,sqrt(pi))),1),numel(Y.edges)));
    if sde(Q) && yb < 0.9*YS.edges(end), loS = lq - log(yhS^2 + 130); else, loS = lq - YS.ylog(end); end
    if ybe < 0.9*Y.edges(end), loA = lqe - log(yhA^2 + 130); else, loA = lqe - Y.ylog(end); end
    mode = 2; lo = min(loS,loA) - 1e-9; hi = max(max(lq,lqe) - 2*log(Y.eps),K.LA1);
    return
end
Y = ychirp(K,Q,T,q,yrule(Q),-100); YS = Y; mode = 0; mu = 0; lqe = 0;
lo = lq - Y.ylog(end) - 1e-9; hi = lq - 2*log(Y.eps);
end

function tf = aosc(K,T,lqe,Y,ybe)
% does A turn along the DE tail of its rule in y (from x0 = Y_h^2, YHEADTAIL) by more than ADEPH a unit of x?  The rule of
% Ooura and Mori for int f e^{i s x} dx assumes f smooth on the scale of the period; with a fixed start far below the unit
% root A keeps a phase of about one radian a unit of x there (no deterministic terms, g0 = 2, c = -60, c0 = 5: F off by up
% to 2.2e-5, the density right), and the rule with Euler's transformation is taken instead.  (A below 1e-14 there: no
% matter.)  (aosc of DFLimit.jl, src/DFPar.jl)
ph = min(max(ssfirst(Y.edges,max(ybe*(1 + 1e-12),sqrt(pi)*(1 - 1e-12))) - 1,1),numel(Y.yend));
x0 = Y.edges(ph+1)^2;
a0 = lookupA(K,T,lqe - log(x0),false); a1 = lookupA(K,T,lqe - log(x0 + 0.5),false);
tf = abs(a0) > 1e-14 && abs(a1) > 0 && abs(angle(a1/a0)) > 0.5*K.ADEPH;
end

function [tf,T] = apanok(K,Q,T,lqe,Y,ybe,hi)
% A's part by panels in y (APANELS) instead of the DE tail or the rule with Euler?  With a fixed start only (A of a zero or
% stationary start falls like a power of y and never dies out), where the break's image lies well inside A's rule and,
% with the table built down to APANF times the rule's end, |A| at 9 points on [3, 4] times the end is below 1e-12 of its
% largest at 16 points geometric from the break's image to the end.  (No deterministic terms, g0 = 5, c = -150 and -300,
% c0 = 7: A turns past its break and then falls like e^{-b y^2}, which the Euler and DE tails do not resolve: F off by up
% to 3e-3, below 0 and not monotone; apanok of DFLimit.jl, src/DFPar.jl)
tf = false;
if ~(Q.g02 ~= 0 && Y.eps < ybe && ybe < 0.9*Y.edges(end)), return, end
ye = Y.edges(end);
T = ensure(Q,T,lqe - 2*log(ye) - 1e-9,hi);
amax = max(abs(lookupA(K,T,lqe - 2*log(ybe*(ye/ybe).^((1:16)/16)),false)));
if ~(amax > K.ANEG), return, end                     % (A negligible from its break on: any rule will do, and the one with Euler reads the table least)
T = ensure(Q,T,lqe - 2*log(K.APANF*ye) - 1e-9,hi);
tf = ~any(abs(lookupA(K,T,lqe - 2*log(ye*(3 + (0:8)/8)),false)) > 1e-12*amax);
end

function [yz,T] = apanok1(K,Q,T,lq,mu,Y,yb,hi)
% near x* (|mu| < MUS): A's part by panels in y with the chirp e^{i mu y^2} where A dies out (APANOK in the variable
% y' = sqrt|mu| y of mode 2): the end of the panels' reach, APANF y_E with y_E = Y_E/sqrt(max(|mu|, 1e-4)), or 0 (not: as
% before, YRAWA_NEAR2)
yz = 0;
if Q.g02 == 0, return, end
ye = Y.edges(end)/sqrt(max(abs(mu),1e-4));
if ~(Y.eps < yb && yb < 0.9*ye), return, end
T = ensure(Q,T,lq - 2*log(K.APANF*ye) - 1e-9,hi);
amax = max(abs(lookupA(K,T,lq - 2*log(yb*(ye/yb).^((1:16)/16)),false)));
if ~(amax > 0), return, end
if any(abs(lookupA(K,T,lq - 2*log(ye*(3 + (0:8)/8)),false)) > 1e-12*amax), return, end
yz = K.APANF*ye;
end

function J = apanels(K,T,lq,s,der,ya,yz)
% 2 int_{ya}^{yz} e^{i s y^2} A(lq - 2 log y) dy (A' + i B with der) by Gauss panels of 16 points, each at most a quarter of
% the chirp's half period (pi/(4 |s| y)) and a quarter of the table's leaf at its start wide; it stops once |A| has stayed
% below 1e-12 of its largest for three panels (beyond, A falls like e^{-b y^2}).  The panels are laid out 64 at a time
% and their nodes looked up together (apanels of DFLimit.jl, src/DFPar.jl)
[gx,gw] = gauss(16);
acc = complex(0); amax = 0; nq = 0; a = ya;
while a < yz
    A0 = zeros(1,64); H = zeros(1,64); m = 0;
    while a < yz && m < 64
        L = lq - 2*log(a); wl = 1;
        if L >= K.LG0 && L < K.LTOP
            c = floor((L - K.LG0)/K.WF) + 1; if T.map(c) ~= 0, wl = T.w(T.map(c)); end
        end
        h = min([pi/(4*abs(s)*max(a,1)), a*wl/4, yz - a]);
        m = m + 1; A0(m) = a; H(m) = h; a = a + h;
    end
    hh = H(1:m)/2; mid = A0(1:m) + hh;
    y = mid + hh.*gx;                                 % 16 x m
    v = reshape(lookupA(K,T,lq - 2*log(y(:)),der),16,m);
    t = sum(gw.*cisx(s*y.*y).*v,1); pm = max(abs(v),[],1);
    for k = 1:m
        acc = acc + hh(k)*t(k); amax = max(amax,pm(k));
        if pm(k) < 1e-12*amax, nq = nq + 1; else, nq = 0; end
        if nq >= 3, J = 2*acc; return, end
    end
end
J = 2*acc;
end

function [lo,hi,Q] = yreach(Q,q)
% YREACH1, again where its further reach came to a break that was not settled
[lo,hi,Q] = yreach1(Q,q); sg = side(q);
if unsettled(kc(),Q,sg,Inf), [~,Q] = tabof(Q,sg); [lo,hi,Q] = yreach1(Q,q); end
end

function [lo,hi,Q] = yreach1(Q,q)
% fills the table where the value at q (not in the gap) reads it and returns that stretch of L, the further reach of the turning
% side's rules (YINT) included (yreach! of DFPar.jl)
K = kc(); [T,lq,mode,Y,YS,mu,lqe,lo,hi,Q] = yplan(Q,q,side(q));
T = ensure(Q,T,lo,hi);
if mode == 1                                         % (the panels near x* read A further down in L)
    [yz,T] = apanok1(K,Q,T,lq,mu,Y,exp((lq - T.lb)/2),hi);
    if yz > 0, lo = min(lo,lq - 2*log(yz)); end
elseif mode == 2 && ~(exp((lq - T.lb)/2) >= YS.edges(end))
    ybe = exp((lqe - T.lb)/2);                       % (the panels, and the rule with Euler, read A further down in L)
    [apn,T] = apanok(K,Q,T,lqe,Y,ybe,hi);
    if apn
        lo = min(lo,lqe - 2*log(K.APANF*Y.edges(end)));
    elseif ~(ybe < 0.9*Y.edges(end) && ~aosc(K,T,lqe,Y,ybe))
        lo = min(lo,lqe - Y.ylog(end) - 1e-9); T = ensure(Q,T,lo,hi);
    end
end
Q = settab(Q,T);
end

function [v,Q] = yint(Q,q,sg,der)
% YINT1, again where the further reach of its rules came to a break that was not settled
[v,Q] = yint1(Q,q,sg,der);
if unsettled(kc(),Q,sg,Inf), [~,Q] = tabof(Q,sg); [v,Q] = yint1(Q,q,sg,der); end
end

function [v,Q] = yint1(Q,q,sg,der)
% the integral over y, as Im(e^{-i sg pi/4} ...)/pi^1.5; on the turning side the chirp term with the kernel exp(i mu y^2),
% mu = sg - 4 lam ct/q^2, by the same rule in y' = sqrt|mu| y, times |mu|^{-1/2}: the head by the rule (the panel that
% holds the break's image taken in two), the tail by the DE rule (where the image lies past the rule, the rule with
% Euler); near x*, YRAWA_NEAR2
K = kc();
[T,lq,mode,Y,YS,mu,lqe,lo,hi,Q] = yplan(Q,q,sg);
T = ensure(Q,T,lo,hi);
Q = settab(Q,T);
switch mode
    case 0
        if Q.fast, [v,ok] = ytab(K,T,lq,sg,der,Y); if ok, return, end, end
        J = yraw(K,T,lq,sg,der,false,Y,Inf);
    case 1
        yb = exp((lq - T.lb)/2);
        [yz1,T] = apanok1(K,Q,T,lq,mu,Y,yb,hi); Q = settab(Q,T);      % (near x*, A dies out: by panels in y as well)
        if sde(Q) && yb < 0.9*YS.edges(end), J = yheadtail(K,T,lq,sg,der,false,YS,yb); else, J = yraw(K,T,lq,sg,der,false,YS,yb); end
        if yz1 > 0, J = J + apanels(K,T,lq,mu,der,yb,yz1); else, J = J + yrawA_near2(K,T,lq,mu,der,Y); end
    otherwise
        yb = exp((lq - T.lb)/2);
        if yb >= YS.edges(end)
            % (S's rule ends before the break's image (NHFOR): it integrates S = Psi as if there were no break, and A, zero
            % up to the break, is left out with it.  A's own rule, sized by its image sqrt|mu| y_b, may reach the break
            % where S's does not (|mu| < 1): then A's part was added without S's jump that cancels it, F off by up to
            % 1.5e-5 at no deterministic terms, c = 0, c0 = 15, x = -34.9)
            J = yraw(K,T,lq,sg,der,false,YS,yb);
        else
            ybe = exp((lqe - T.lb)/2);
            if mu >= 0, se = 1; else, se = -1; end
            % (A's part by panels where it dies out, APANOK; else its tail by the DE rule unless A turns along it, AOSC:
            % then the rule with Euler's transformation, which reads A further down in L)
            [apn,T] = apanok(K,Q,T,lqe,Y,ybe,hi); Q = settab(Q,T);
            ade = ~apn && ybe < 0.9*Y.edges(end) && ~aosc(K,T,lqe,Y,ybe);
            if ~ade && ~apn, T = ensure(Q,T,lqe - Y.ylog(end) - 1e-9,hi); Q = settab(Q,T); end
            if sde(Q) && yb < 0.9*YS.edges(end), JS = yheadtail(K,T,lq,sg,der,false,YS,yb); else, JS = yraw(K,T,lq,sg,der,false,YS,yb); end
            if ade
                JA = yheadtail(K,T,lqe,se,der,true,Y,ybe);
            elseif apn
                JA = apanels(K,T,lqe,se,der,ybe,K.APANF*Y.edges(end));
            else
                JA = yraw(K,T,lqe,se,der,true,Y,ybe);
            end
            J = JS + JA/sqrt(abs(mu));
        end
end
v = imag(cisx(-sg*pi/4)*J)/pi^1.5;
end

% =====================================================================================================================
% The front end
% =====================================================================================================================
function s = side(q)
if q > 0, s = -1; else, s = 1; end
end

function [v,Q] = fcdf(Q,q)
[y,Q] = yint(Q,q,side(q),false); v = 0.5 - y;
end

function [v,Q] = fpdf(Q,q)
[y,Q] = yint(Q,q,side(q),true); v = -2/q*y;
end

function Q = gapfit(Q)
% the Chebyshev series of F and f on [-QG, QG] through the formula's values at NGAP nodes, checked at q = +-0.03, +-0.07
% and refitted with 2 NGAP and 4 NGAP nodes when off by more than 1e-12 in F or 1e-10 max(1, |f|) in f
K = kc();
xc = [-0.07 -0.03 0.03 0.07]; Fc = zeros(1,4); fc = zeros(1,4);
for k = 1:4, [Fc(k),Q] = fcdf(Q,xc(k)); [fc(k),Q] = fpdf(Q,xc(k)); end
for n = [K.NGAP, 2*K.NGAP, 4*K.NGAP]
    kk = 0:n-1;
    x = K.QG*cos(pi*(kk + 0.5)/n);
    F = zeros(n,1); f = zeros(n,1);
    for k = 1:n, [F(k),Q] = fcdf(Q,x(k)); [f(k),Q] = fpdf(Q,x(k)); end
    Cm = (2/n)*cos(pi*(0:n-1)'.*(kk + 0.5)/n); Cm(1,:) = Cm(1,:)/2;
    Q.gap = {Cm*F, Cm*f};
    eF = 0; ef = 0;
    for k = 1:4
        eF = max(eF,abs(clenshaw(Q.gap{1},xc(k)/K.QG) - Fc(k)));
        ef = max(ef,abs(clenshaw(Q.gap{2},xc(k)/K.QG) - fc(k))/max(1,abs(fc(k))));
    end
    if eF <= 1e-12 && ef <= 1e-10, break, end
end
end

function y = clenshaw(c,x)
b1 = 0; b2 = 0;
for j = numel(c):-1:2
    t = 2*x*b1 - b2 + c(j); b2 = b1; b1 = t;
end
y = x*b1 - b2 + c(1);
end

function [tf,Q] = unresolved(Q,q)
% the guard: has the value at q (not in the gap) read a base interval of the table left unresolved beyond UNRESMAX, or, with a
% fixed start, has a node's exponent from the stored coefficients differed from the linear system's by more than
% CHKMAX, or the transform's modulus from them exceeded one by more than PHIMAX (EXPCHK)?  The first measures the
% smoothness of the table and does not see an error of the transform that varies smoothly (a fixed start with two breaks
% or more until 19 December 2026: errors of order one in F at an indicator of zero); the other two look at the transform
% itself, at the set-up of the law.  Only the intervals that q itself reads count (YREACH), so that the answer does not depend on
% the arguments asked for before (until December 2026 the largest of all intervals built decided)
K = kc();
if side(q) > 0, i = 1; else, i = 2; end
tf = true; if ~nodesok(Q), return, end
T = Q.tabs{i}; if isempty(T) || T.unres <= K.UNRESMAX, tf = false; return, end
if isnan(T.unres), return, end                       % (a NaN trips it)
[lo,hi,Q] = yreach(Q,q); T = Q.tabs{i};
b = min(max(sum(K.BASES <= lo),1),K.NB):min(max(sum(K.BASES <= min(hi,T.ltop - 1e-9)),1),K.NB);
tf = any(~(T.ur(b) <= K.UNRESMAX));
end

function [tf,Q] = stuck(Q,q)
% a fixed start: is a base interval of the table that the value at q (not in the gap) reads left unresolved?  They are filled one after
% the other (the monotone side's middle ones together) and the first such one ends it, so that a law is refused in a fraction of the
% time the whole table takes, which, unresolved, is filled to the last depth everywhere (stuck of DFPar.jl)
tf = false; if Q.g02 == 0, return, end
K = kc(); [T,~,~,~,~,~,~,lo,hi,Q] = yplan(Q,q,side(q));
b = min(max(sum(K.BASES <= lo),1),K.NB):min(max(sum(K.BASES <= min(hi,T.ltop - 1e-9)),1),K.NB);
tf = any(T.built(b) & ~(T.ur(b) <= K.UNRESMAX)); if tf || all(T.built(b)), return, end
if Q.fast && ~T.turn, T = buildbases(Q,T,b(~T.built(b) & K.BASES(b) >= -5 & K.BASES(b+1) <= K.LTOP0)); end
for j = b(end:-1:1)
    if ~T.built(j), T = buildbases(Q,T,j); end
    if ~(T.ur(j) <= K.UNRESMAX), tf = true; break, end
end
Q = settab(Q,T);
end

function tf = anyunres(Q)
% has any base interval built so far been left unresolved, or a node's check failed?  (If not, no value need look further.)
K = kc(); tf = ~nodesok(Q); for i = 1:2, T = Q.tabs{i}; tf = tf || (~isempty(T) && ~(T.unres <= K.UNRESMAX)); end
end

function [tf,Q] = gapunres(Q)
% the guard for the series on the gap: the nodes of GAPFIT, on both sides
K = kc(); tf = anyunres(Q); if ~tf, return, end
for x = K.QG*cos(pi*((0:K.NGAP-1) + 0.5)/K.NGAP), [tf,Q] = unresolved(Q,x); if tf, return, end, end
end

function tf = nodesok(Q)
% the nodes' checks within their thresholds (a NaN trips it)
K = kc();
tf = Q.chk <= K.CHKMAX && Q.lphi <= K.PHIMAX;
end

function w = guardwhy(Q)
% which of the guard's checks failed (for the warning)
K = kc(); w = {};
for k = 1:2, T = Q.tabs{k}; if ~isempty(T) && ~(T.unres <= K.UNRESMAX), w{end+1} = 'leaves its table unresolved'; break, end, end %#ok<AGROW>
if Q.chk == Inf, w{end+1} = 'needs exponentials beyond the range of double precision';
elseif ~(Q.chk <= K.CHKMAX), w{end+1} = 'does not reproduce the fixed start''s exponent at its nodes'; end
if ~(Q.lphi <= K.PHIMAX), w{end+1} = 'has a transform of modulus above one'; end
if isempty(w), w = 'does not pass its checks'; else, w = strjoin(w,' and '); end
end

function [v,Q] = handval(Q,q,kind)
Q.neng = Q.neng + 1;
if nosecond(Q)
    % (where the guard trips the old engines are no reference for a fixed start: above the unit root and far from zero they are
    % off by up to 0.06 or fail without a sign; nor under regimes, whose closed form the formula does not use)
    v = NaN; nohandwarn(Q); return
end
% a value the formula does not take (its guard, UNRESOLVED), by the fixed rule: NaN with a fixed start or regimes; else the classical (low-rank) engine for a
% classical design, the general engine's inversion on paths otherwise or where the classical one refuses; the warning
% dfdet:parabola once for each case, naming which of the guard's checks failed; where the inversion on paths has no value
% either (NaN), NaN with a second warning dfdet:parabola, once for each case
cas = '';
if isempty(Q.vol) && isscalar(Q.c)
    S = ltratio_spec(Q.D,struct('start',Q.start,'g0',0,'gls',Q.gls)); cas = S.case;
end
if kind == 1, md = 'cdf'; else, md = 'pdf'; end
if ~isempty(cas)
    try
        v = ltratio_dist(q,cas,Q.c,struct('c0',Q.c0,'engine','classical'),md);
        handwarn(Q,'the classical engine',cas);
        return
    catch ME
        if ~(strncmp(ME.identifier,'ltratio:',8) || strncmp(ME.identifier,'dfdet:',6) || strncmp(ME.identifier,'dfx:',4)), rethrow(ME); end
    end
end
o = struct('c0',Q.c0,'start',Q.start,'gls',Q.gls,'vol',Q.vol);
if kind == 1, v = dfdet_cdf_old(q,Q.D,Q.c,o); else, v = dfdet_pdf_old(q,Q.D,Q.c,o); end
eng = 'the general engine''s inversion on paths';
handwarn(Q,eng,cas);
if isnan(v), handwarn(Q,'the general engine''s inversion on paths',cas,q); end
end

function tf = nosecond(Q)
% whether the law has no second method where the guard trips: a fixed start, or regimes
tf = Q.fixed || Q.invol;
end

function nohandwarn(Q)
% the warning dfdet:parabola where the guard trips and there is no second method: NaN, once for each case
if isempty(Q.vol) || ~Q.invol, w = ''; else, w = ', with regimes'; end
handwarn(Q,w,'',NaN);
end

function handwarn(Q,eng,cas,q)
% the warning dfdet:parabola of the guard, once for each case and engine; with q, the one that the inversion on paths has
% no value at q either (NaN returned), once for each case
persistent seen
if isempty(seen) || isempty(Q), seen = containers.Map('KeyType','char','ValueType','logical'); end
if isempty(Q), return, end
if nargin > 3, key = [Q.key '|nan']; else, key = [Q.key '|' eng]; end
if isKey(seen,key), return, end
seen(key) = true;
nm = 'a design'; if isfield(Q.D,'name') && ~isempty(Q.D.name), nm = char(Q.D.name); end
if nargin > 3 && isnan(q)
    m = sprintf('the t-ratio''s distribution, %s, c = %s',nm,mat2str(Q.c));
    if Q.c0 ~= 0, m = [m sprintf(', c0 = %g',Q.c0)]; end
    if ~strcmp(Q.start,'zero'), m = [m sprintf(', start = ''%s''',Q.start)]; end
    if Q.fixed, m = [m sprintf(', g0 = %g',Q.g0)]; end
    m = [m eng];
    if ~isempty(Q.gls), m = [m sprintf(', gls = %g',Q.gls)]; end
    warning('dfdet:parabola','%s: the formula along parabolas %s here; NaN is returned',m,guardwhy(Q)); return
end
if nargin > 3
    warning('dfdet:parabola','the t-ratio''s distribution, %s, c = %s, x = %.15g: %s returns no value here either; NaN is returned',nm,mat2str(Q.c),q,eng);
    return
end
m = sprintf('the t-ratio''s distribution, %s',nm);
if ~isempty(cas), m = [m sprintf(' (case %s)',cas)]; end
m = [m sprintf(', c = %s',mat2str(Q.c))];
if Q.c0 ~= 0, m = [m sprintf(', c0 = %g',Q.c0)]; end
if ~strcmp(Q.start,'zero'), m = [m sprintf(', start = ''%s''',Q.start)]; end
if strcmp(Q.start,'fixed'), m = [m sprintf(', g0 = %g',Q.g0)]; end
m = [m sprintf(': the formula along parabolas %s here, and values are taken from %s',guardwhy(Q),eng)];
warning('dfdet:parabola','%s',m);
end

function [v,Q] = pcdf(Q,q)
% P(T <= q): the formula; for |q| < QG/2 the Chebyshev series through its values on [-QG, QG]
K = kc();
if isnan(q), v = NaN; return, end
if q == -Inf, v = 0; return, end
if q == Inf, v = 1; return, end
if (isscalar(Q.c) && Q.c > K.CP2MAX) || ~nodesok(Q), [v,Q] = handval(Q,q,1); return, end      % (at once where the nodes' checks fail)
if abs(q) < K.QG/2
    if isempty(Q.gap), Q = gapfit(Q); end
    [bad,Q] = gapunres(Q); if bad, [v,Q] = handval(Q,q,1); return, end
    v = clenshaw(Q.gap{1},q/K.QG); return
end
[bad,Q] = stuck(Q,q); if bad, [v,Q] = handval(Q,q,1); return, end
[v,Q] = fcdf(Q,q);
[bad,Q] = unresolved(Q,q); if bad, [v,Q] = handval(Q,q,1); end
end

function [v,Q] = ppdf(Q,q)
% the density of T at q (as pcdf)
K = kc();
if isnan(q), v = NaN; return, end
if isinf(q), v = 0; return, end
if (isscalar(Q.c) && Q.c > K.CP2MAX) || ~nodesok(Q), [v,Q] = handval(Q,q,2); return, end      % (at once where the nodes' checks fail)
if abs(q) < K.QG/2
    if isempty(Q.gap), Q = gapfit(Q); end
    [bad,Q] = gapunres(Q); if bad, [v,Q] = handval(Q,q,2); return, end
    v = clenshaw(Q.gap{2},q/K.QG); return
end
[bad,Q] = stuck(Q,q); if bad, [v,Q] = handval(Q,q,2); return, end
% (numerator of rank one, c0 > 0: the density is infinite at x* = -2 sqrt(lam c0), where the chirp's frequency vanishes)
if Q.c0 > 0 && Q.r == 1 && abs(q + 2*sqrt(Q.lam*Q.c0)) <= 1e-12*abs(q), v = Inf; return, end
[v,Q] = fpdf(Q,q);
[bad,Q] = unresolved(Q,q); if bad, [v,Q] = handval(Q,q,2); end
end

function [v,Q] = pvals(Q,x,which)
% the values at the points x (which = 1 the distribution function, 2 the density): those of PCDF and PPDF one at a time,
% the points of the formula on the monotone side taken together (the tables they need built first, point by point as the
% calls one at a time build them; then the integrals over y of all of them at once); where a table is left unresolved
% (the guard), the calls one at a time
K = kc();
v = zeros(size(x)); n = numel(x); sound = nodesok(Q);     % (the nodes' checks fail: no value, and no table)
if sound && Q.fast && n > 1 && ~(isscalar(Q.c) && Q.c > K.CP2MAX)
    % (the points on the side where the parabola does not turn: their tables, then all of them by YTAB)
    done = false(size(x));
    for sg = [1 -1]
        if sg*Q.c0 > 0, continue, end
        k = find(isfinite(x) & abs(x) >= K.QG/2 & (x <= 0) == (sg == 1)); if isempty(k), continue, end
        r2 = zeros(size(x(k))); if Q.nc > K.NCCHIRP, r2 = (Q.mt./x(k)).^2; end      % (the points of one rule in y together, YCHIRP)
        jk = -ones(size(r2)); jk(r2 > 2) = floor(log2(r2(r2 > 2)));
        for j = reshape(unique(jk),1,[])
            kj = k(jk == j); [bad,Q] = stuck(Q,x(kj(1))); if bad, continue, end       % (no value there: no need to fill the whole table)
            [T,Q] = tabof(Q,sg); Y = ychirp(K,Q,T,x(kj(1)),yrule(Q),-100); lq = reshape(2*log(abs(x(kj))/2),1,[]);
            T = ensure(Q,T,min(lq) - Y.ylog(end) - 1e-9,max(lq) - 2*log(Y.eps)); Q = settab(Q,T);
            [y,ok] = ytab(K,T,lq,sg,which == 2,Y);
            if ok, done(kj) = true; if which == 1, v(kj) = 0.5 - y; else, v(kj) = -2./reshape(x(kj),1,[]).*y; end, end
        end
    end
    if anyunres(Q), done(:) = false; end
    if which == 2 && Q.c0 > 0 && Q.r == 1, done(abs(x + 2*sqrt(Q.lam*Q.c0)) <= 1e-12*abs(x)) = false; end
    if all(done(:)), return, end
    if any(done(:)), k = find(~done); [w,Q] = pvals(Q,x(k),which); v(k) = w; return, end
end
if n < 4 || ~sound
    for k = 1:n
        if which == 1, [v(k),Q] = pcdf(Q,x(k)); else, [v(k),Q] = ppdf(Q,x(k)); end
    end
    return
end
fo = isfinite(x) & abs(x) >= K.QG/2;
if which == 2 && Q.c0 > 0 && Q.r == 1, fo = fo & ~(abs(x + 2*sqrt(Q.lam*Q.c0)) <= 1e-12*abs(x)); end
mono = false(size(x)); lq = zeros(size(x));
for k = find(fo(:)).'
    % (the table where the value reads it, the turning side's further reach included, before the values, as prefill! of
    % DFLimit.jl does; the points of the monotone side together where their rule in y is the law's, YCHIRP)
    [bad,Q] = stuck(Q,x(k)); if bad, continue, end
    [~,~,Q] = yreach(Q,x(k));
    mono(k) = ~(side(x(k))*Q.c0 > 0) && ~(Q.nc > K.NCCHIRP && (Q.mt/x(k))^2 > 2); lq(k) = 2*log(abs(x(k))/2);
end
if anyunres(Q), mono(:) = false; end
for sg = [1 -1]
    k = find(mono(:) & (sg == 1) == (x(:) <= 0));
    if isempty(k), continue, end
    [T,Q] = tabof(Q,sg); Y = yrule(Q);
    for b0 = 1:200:numel(k)
        kk = k(b0:min(b0 + 199,numel(k)));
        J = yrawv(K,T,reshape(lq(kk),1,[]),sg,which == 2,Y);
        y = imag(cisx(-sg*pi/4)*J)/pi^1.5;
        if which == 1, v(kk) = 0.5 - y; else, v(kk) = -2./reshape(x(kk),1,[]).*y; end
    end
end
for k = find(~mono(:)).'
    if which == 1, [v(k),Q] = pcdf(Q,x(k)); else, [v(k),Q] = ppdf(Q,x(k)); end
end
end

function J = yrawv(K,T,lq,s,der,Y)
% YRAW for the values lq (a row) at once: the columns of the integrand over the y nodes
Le = lq - 2*log(Y.eps);
de = lookup(K,T,Le,true);
if der, acc = Y.eps*(-0.5 + (de + 0.5)/2); else, acc = Y.eps*(lookup(K,T,Le,false) - 1 + (de + 0.5)); end
G = lookup(K,T,lq - Y.ylog,der);                         % ny x n
cs = acc + cumsum(Y.yw.*complex(Y.yc,s*Y.ys).*G,1);
np = numel(Y.yend); first = np - Y.neul;
eb = cs(Y.yend(first:np),:);
for m = Y.neul:-1:1
    eb(1:m,:) = (eb(1:m,:) + eb(2:m+1,:))/2;
end
J = 2*eb(1,:);
end

function [x,Q] = pquantile(Q,p,x0,tol)
% the p-quantile: a bracket by steps that double from x0, then Newton's method on pcdf with ppdf, safeguarded by bisection
if p <= 0, x = -Inf; return, end
if p >= 1, x = Inf; return, end
x = x0; [F,Q] = pcdf(Q,x); F = F - p;
if F == 0, return, end
if F < 0, lo = x; hi = Inf; else, lo = -Inf; hi = x; end
step = 1;
while ~(isfinite(lo) && isfinite(hi))
    if isfinite(lo), xn = lo + step; else, xn = hi - step; end
    step = step*2;
    if abs(xn) > 1e7, x = NaN; return, end
    [Fn,Q] = pcdf(Q,xn); Fn = Fn - p;
    if Fn == 0, x = xn; return, end
    if Fn < 0, lo = xn; else, hi = xn; end
end
x = (lo + hi)/2;
for it = 1:200
    [F,Q] = pcdf(Q,x); F = F - p;
    if F == 0, return, end
    if F < 0, lo = x; else, hi = x; end
    [f,Q] = ppdf(Q,x);
    if f > 0, xn = x - F/f; else, xn = NaN; end
    % (a step below the tolerance is taken before the bracket is asked: rounding can put it just outside, and a bisection
    % would lead away from the root; not where the density is infinite, at x* = -2 (lam c0)^{1/2}, where every step is zero)
    if isfinite(f) && abs(xn - x) < tol*max(1,abs(x)), x = xn; return, end
    if ~(isfinite(xn) && lo < xn && xn < hi), xn = (lo + hi)/2; end
    if abs(xn - x) < tol*max(1,abs(x)) || hi - lo < tol*max(1,abs(x)), x = xn; return, end
    x = xn;
end
end

function v = getf(o,f,d)
if isfield(o,f) && ~isempty(o.(f)), v = o.(f); else, v = d; end
end

% =====================================================================================================================
% A normal component: the shift of the argument (the section of that name of src/DFPar.jl, DFLimit.jl 3703a3f)
% =====================================================================================================================
% T = rho tau_c0 + rb Z (0 < rho < 1, rb = sqrt(1 - rho^2), Z standard normal and independent of (U, V)) is X_T/sqrt(V)
% with X_T = rho (U - c0 V) + rb Z sqrt(V), whose joint characteristic function with V is
%     phi_T(u, w) = M(i rho u, i (w - rho c0 u) - rb^2 u^2/2).
% With u' = rho u its parabolic transform is that of tau_c0 at the shifted argument (om + i rb^2/2)/rho^2, less log rho (a
% real constant, which the imaginary part of the formula does not see; the shift of the argument):
%     P(T <= q) = the formula along parabolas at q/rho with Psi on the line Im om = eta = (1 - rho^2)/(2 rho^2),
%     f_T(q)    = its density at q/rho, divided by rho, with dPsi/dL along that line (L = log|Re om|).
% Psi is analytic in Im om > 0, continuous down to the real axis and grows like log|om|, so that on the line it is the
% Poisson average of the real-axis transform, which the law tabulates already (no new transform evaluation):
%     Psi(x + i eta) = (1/pi) int eta/((x - w)^2 + eta^2) Psi(w) dw.
% The shifted Psi is tabulated in L = log|x| on each side of the line as the real one (monotone tables: on the line the
% chirp of the turning side is a smooth function), its values from the Poisson average (SPOISV) below log(eta) + SLTAY and
% from the expansion in i eta/x (STAYLORV) above; a value of F or f is then the formula's integral in y on that table.  The
% Poisson average at x: on each side of the real axis a fixed rule in L (Gauss panels of 16 nodes on the leaves of the real
% table, refined near log(eta) and where the turning side's chirp e^{-i lam c0/w} turns fast); on the side of x with
% |x| >= SW_X eta the kernel's poles at L = log|x| +- i atan(eta/|x|) by panels graded toward log|x| in a window of the
% fixed panels (SWINDOW1; the derivative there with dPsi/dL, by parts); on the turning side the chirp part on |w| < w_c by
% the double-exponential rule for Fourier integrals in v = 1/|w|.  The MATLAB code evaluates a batch of points at once.
function [F,f,ok] = shift_dist(D,x,c,rho,c0,start,g0,which)
% the values at the finite points x (which 1 F, 2 f, 3 both; the other []); ok false where the law's real tables are not
% resolved (nothing computed: the caller takes the normal average on the old engines, or NaN with a fixed start, with a warning)
if ~strcmp(start,'fixed'), g0 = 0; end
S = slaw_get(D,c,c0,start,g0,rho);
F = []; f = []; ok = S.ok;
if ~ok, return, end
if which ~= 2, [F,S] = svals(S,x,1); end
if which ~= 1, [f,S] = svals(S,x,2); end
dfdet_cache('put','parslaw',S.key,S);
end

function S = slaw_get(D,c,c0,start,g0,rho)
% the law of rho tau_c0 + rb Z on the shift of the argument from the cache of eight ('parslaw'), or built from the law of
% tau_c0 (LAW_GET; par_slaw of DFDet.jl), whose real tables, filled further here, go back to the cache of laws
if ~strcmp(start,'fixed'), g0 = 0; end
key = [law_key(D,c,c0,start,g0,[],[]) sprintf('|rho%.17g',rho)];
S = dfdet_cache('get','parslaw',key);
if ~isempty(S), return, end
Q = law_get(D,c,c0,start,g0,[],[]);
S = sq(Q,rho);
S.key = key;
law_put(S.Q);
dfdet_cache('put','parslaw',key,S);
end

function S = sq(Q,rho)
% the law of T = rho tau_c0 + rb Z (0 < rho < 1) from the law Q of tau_c0: the real tables on both sides from
% max(LG0, log eta - SLLOW) up (below, the value there: its error in the Poisson average is of the order
% e^{1.75 (log eta - SLLOW)}/eta, 2e-14 eta^0.75), the Poisson rules, the shifted tables and the rules in y: the law's, and
% for small |q|/rho (where the first panel [0, eps] of the law's rule would take Psi at its large-L form below L = 24) one
% from y = sqrt(pi) 2^-48 with 16 points on half octaves throughout (sq of DFPar.jl)
K = kc();
eta = (1 - rho^2)/(2*rho^2);
for sg = [1 -1]
    [T,Q] = tabof(Q,sg); T = ensure(Q,T,max(K.LG0,log(eta) - K.SLLOW),K.LTOP); Q = settab(Q,T);
end
ok = ~anyunres(Q);
k = yrulek(Q);
YD = ynodes(Q.nh,10,20,max(2,K.YBPAR(k,1)),16,K.YBPAR(k,2),K.YBPAR(k,3),-48,-48);
t1 = newtab(K,1,false,Inf); t1.ltop = K.LTOP; t2 = newtab(K,-1,false,Inf); t2.ltop = K.LTOP;   % (built to LTOP, the one-term form above)
S = struct('Q',Q,'rho',rho,'eta',eta,'R',{{prule(K,Q,1,eta),prule(K,Q,-1,eta)}},'tabs',{{t1,t2}},'Y',yrule(Q),'YD',YD,'ok',ok,'key','');
end

function R = prule(K,Q,sg,eta)
% the Poisson rule of side sg for the line Im om = eta: the leaves of the real table (a leaf of 33 points in two panels,
% of 65 in four),
% at most 0.5 wide on [log eta - 4, log eta + 2], 2 elsewhere, 4 below log eta - 6, from log eta - 36 to 60; on the
% turning side the chirp's phase at most SPHMAX a panel on [log w_c, L_b), and below w_c = min(eta/2, lam ct/30, e^{L_b}/2)
% its part by the DE rule in v = 1/|w| (from v_0 = 1/w_c); w the nodes sg e^L, a the weights times e^L Psi(w)/pi, pid the
% panel of each node; wk, ck the chirp part's nodes and weights times A/v^2/pi (prule of DFPar.jl)
T = tabof(Q,sg); turn = T.turn;
lc = Q.lam*sg*Q.c0; le = log(eta); Lmin = le - 36; Lmax = 60;
big = T.mt > 200; bi4 = T.mt > 400;
E = [T.lo, T.lo + T.w, T.lo(big) + T.w(big)/2, T.lo(bi4) + T.w(bi4)/4, T.lo(bi4) + 3*T.w(bi4)/4];
if turn, wc = min([0.5*eta, lc/30, 0.5*exp(T.lb)]); lwc = log(wc); else, wc = 0; lwc = -Inf; end
if turn && isfinite(T.lb), E(end+1) = T.lb; end
if turn, E(end+1) = lwc; end
E = [E, Lmin, Lmax, K.LG0, K.LTOP, le - 6, le - 4, le + 2];
E = unique(E(Lmin <= E & E <= Lmax));
    function h = hch(L)
        if le - 4 <= L && L <= le + 2, h = 0.5; elseif L < le - 6, h = 4; else, h = 2; end
        if turn && lwc <= L && L < T.lb, h = min(h,K.SPHMAX*exp(L)/lc); end
    end
pe = E(1);
for i = 1:numel(E) - 1
    a = E(i); b = E(i+1);
    while b - a > hch(a)*(1 + 1e-12), a = a + hch(a); pe(end+1) = a; end %#ok<AGROW>
    if b > pe(end), pe(end+1) = b; end %#ok<AGROW>
end
np = numel(pe) - 1;
lo = pe(1:end-1); hi = pe(2:end); hh = (hi - lo)/2; md = (lo + hi)/2;
L = md + hh.*K.GX;                                   % (NG x np: node g of panel p at NG (p - 1) + g)
Llow = max(K.LG0,le - K.SLLOW); Lv = max(L,Llow);     % (below Llow, Psi(0) + O(|w|^{3/4}): the value at Llow)
val = complex(zeros(size(L)));
lw = turn & L < lwc;                                 % (below w_c the chirp part is the DE rule's: S alone)
if any(lw(:)), val(lw) = lookup(K,T,Lv(lw),false); end
if any(~lw(:)), [pv,~] = psi2v(K,Q,T,sg,reshape(Lv(~lw),1,[])); val(~lw) = pv; end
w = sg*exp(L(:)).'; a = reshape(hh.*K.GW.*exp(L).*val/pi,1,[]);
wk = zeros(1,0); ck = complex(zeros(1,0));
if turn
    v0 = 1/wc; pre = cisx(-lc*v0)/lc/pi;
    for set = 1:2
        if set == 1, xx = K.DExc; ww = K.DEwc; fs = 1; else, xx = K.DExs; ww = K.DEws; fs = -1i; end
        v = v0 + xx(:).'/lc;
        A = lookupA_s(K,T,-log(v));
        kk = A ~= 0;
        wk = [wk, sg./v(kk)]; ck = [ck, pre*fs*ww(kk).'.*A(kk)./v(kk).^2]; %#ok<AGROW>
    end
end
R = struct('sg',sg,'pe',pe,'w',w,'a',a,'pid',repelem(1:np,K.NG),'wk',wk,'ck',ck);
end

function v = lookupA_s(K,T,L)
% the chirp amplitude A at L, 0 where the table has no leaf (LOOKUPA, the unbuilt cells also where the break is infinite)
v = complex(zeros(size(L)));
ok = ~(L >= K.LG0 & L < K.LTOP);
in = L >= K.LG0 & L < K.LTOP;
if any(in(:)), c = floor((L(in) - K.LG0)/K.WF) + 1; q = find(in); ok(q(T.map(c) ~= 0)) = true; end
if any(ok(:)), v(ok) = lookupA(K,T,L(ok),false); end
end

function [v,d] = psi2v(K,Q,T,sg,L)
% (Psi, dPsi/dL) at sg e^L from the real table T of side sg (on the turning side S + e^{-i lam u*} A and
% S' + e^{-i lam u*} (A' + i B), u* = c0/om) (psi2 of DFPar.jl)
v = lookup(K,T,L,false); d = lookup(K,T,L,true);
if T.turn
    ch = cisx(-Q.lam*Q.c0*sg*exp(-L));
    v = v + ch.*lookupA(K,T,L,false); d = d + ch.*lookupA(K,T,L,true);
end
end

function [v,d] = svalv(S,L,sg)
% the shifted (Psi, dPsi/dL) at sg e^L + i eta for the row L (sval of DFPar.jl)
K = kc();
v = complex(zeros(size(L))); d = v;
ta = L >= log(S.eta) + K.SLTAY;
if any(ta), [v(ta),d(ta)] = staylorv(K,S,sg,L(ta)); end
if any(~ta), [v(~ta),d(~ta)] = spoisv(K,S,sg*exp(L(~ta))); end
end

function [v,d] = spoisv(K,S,x)
% (Psi, x dPsi/dx) at x + i eta (the row x) by the Poisson average (spois of DFPar.jl): the fixed rules of both sides
% without the window's panels, the chirp parts, and the window (SWINDOW1) of the points on their side from |x| = SW_X eta
eta = S.eta; e2 = eta^2; n = numel(x);
v = complex(zeros(1,n)); dd = v;
for r = 1:2
    R = S.R{r}; np = numel(R.pe) - 1;
    win = R.sg*x > 0 & abs(x) >= K.SW_X*eta;
    p1 = zeros(1,n); p2 = -ones(1,n);
    if any(win)
        lx = log(abs(x(win)));
        p1(win) = min(max(sum(R.pe(:) <= lx - K.SW_R,1),1),np);               % (searchsortedlast)
        p2(win) = min(max(sum(R.pe(:) < lx + K.SW_R,1),p1(win)),np);           % (searchsortedfirst - 1)
    end
    a = x(:) - R.w; dk = a.^2 + e2;
    msk = ~(R.pid >= p1(:) & R.pid <= p2(:));
    v = v + ((eta./dk.*msk)*R.a(:)).'; dd = dd + ((-2*eta*a./dk.^2.*msk)*R.a(:)).';
    if ~isempty(R.wk)
        a = x(:) - R.wk; dk = a.^2 + e2;
        v = v + ((eta./dk)*R.ck(:)).'; dd = dd + ((-2*eta*a./dk.^2)*R.ck(:)).';
    end
    for i = find(win)
        [vv,dv] = swindow1(K,S,R,x(i),R.pe(p1(i)),R.pe(p2(i)+1));
        v(i) = v(i) + vv; dd(i) = dd(i) + dv;
    end
end
d = x.*dd;
end

function [v,d] = swindow1(K,S,R,x,Wa,Wb)
% the window [Wa, Wb] about log|x| on its side: panels graded toward log|x| (edges 0, +-delta, +-3 delta, ...; delta =
% atan(eta/|x|), the poles' distance from the axis; 12 Gauss nodes), cut at the fixed edges inside it, the real table
% looked up; in tau = L - log|x|, with x - w = -x expm1(tau); the derivative with dPsi/dL and the boundary terms -[K Psi]
% (by parts) (swindow of DFPar.jl)
Q = S.Q; eta = S.eta; sg = R.sg;
if sg > 0, T = Q.tabs{1}; else, T = Q.tabs{2}; end
lx = log(abs(x)); del = atan(eta/abs(x)); ta = Wa - lx; tb = Wb - lx;
ed = [0 ta tb];
r = del; while r < tb, ed(end+1) = r; r = r*3; end %#ok<AGROW>
r = del; while -r > ta, ed(end+1) = -r; r = r*3; end %#ok<AGROW>
pe = R.pe; ed = [ed, pe(Wa < pe & pe < Wb) - lx];
ed = unique(ed(ta <= ed & ed <= tb));
[gx,gw] = gauss(12);
a = ed(1:end-1); b = ed(2:end); hh = (b - a)/2; md = (a + b)/2;
t = md + hh.*gx; L = lx + t; dx = -x*expm1(t);
fw = hh.*gw.*eta./(dx.^2 + eta^2)/pi;
[pv,pd] = psi2v(K,Q,T,sg,reshape(L,1,[]));
v = sum(reshape(fw.*exp(L),1,[]).*pv); d = sum(reshape(fw*sg,1,[]).*pd);
wa = sg*exp(Wa); wb = sg*exp(Wb);
Ka = eta/((x - wa)^2 + eta^2)/pi; Kb = eta/((x - wb)^2 + eta^2)/pi;
pa = psi2v(K,Q,T,sg,Wa); pb = psi2v(K,Q,T,sg,Wb);
d = d - sg*(Kb*pb - Ka*pa);
end

function [v,d] = staylorv(K,S,sg,L)
% (Psi, dPsi/dL) at sg e^L + i eta by the expansion in e = i eta/x: Psi + e D1 + e^2 (D2 - D1)/2 + e^3 (D3 - 3 D2 + 2 D1)/6,
% dPsi/dL = D1 + e (D2 - D1) + e^2 (D3 - 3 D2 + 2 D1)/2 (D2, D3 by central differences of the real table's dPsi/dL with
% steps 1e-3 and 1e-2; |e| <= e^-SLTAY) (staylor of DFPar.jl)
Q = S.Q; if sg > 0, T = Q.tabs{1}; else, T = Q.tabs{2}; end
[v,d1] = psi2v(K,Q,T,sg,L);
[~,dp] = psi2v(K,Q,T,sg,L + 1e-3); [~,dm] = psi2v(K,Q,T,sg,L - 1e-3);
[~,dp2] = psi2v(K,Q,T,sg,L + 1e-2); [~,dm2] = psi2v(K,Q,T,sg,L - 1e-2);
d2 = (dp - dm)/2e-3; d3 = (dp2 - 2*d1 + dm2)/1e-4;
e = 1i*S.eta./(sg*exp(L)); t3 = d3 - 3*d2 + 2*d1;
v = v + e.*d1 + e.^2/2.*(d2 - d1) + e.^3/6.*t3;
d = d1 + e.*(d2 - d1) + e.^2/2.*t3;
end

function T = sensure(S,T,La,Lb)
% make sure that [La, Lb] of the shifted table T is tabulated (sensure! of DFPar.jl)
K = kc();
b1 = min(max(sum(K.BASES <= La),1),K.NB); b2 = min(max(sum(K.BASES <= min(Lb,K.LTOP - 1e-9)),1),K.NB);
bs = b1:b2; bs = bs(~T.built(bs));
T = buildbases(S.Q,T,bs,S);
end

function [i,sg,lq,yd,lo,hi] = splan(S,qp)
% the table (i: 1 x > 0, q < 0; 2 x < 0, q > 0), the rule in y (yd: the one for small |q|/rho) and the range of L that the
% value at q' = q/rho needs (splan of DFPar.jl)
if qp > 0, sg = -1; i = 2; else, sg = 1; i = 1; end
lq = 2*log(abs(qp)/2);
yd = lq - 2*log(S.Y.eps) < 24;
if yd, Y = S.YD; else, Y = S.Y; end
lo = lq - Y.ylog(end) - 1e-9; hi = lq - 2*log(Y.eps);
end

function [y,S] = syintv(S,qp,der)
% the formula's integrals in y at the points q' = q/rho (an array, nonzero and finite) on the shifted tables: the tables
% they need filled first, point by point, then the integrals of the points of one table and rule at once (syint of DFPar.jl)
K = kc(); n = numel(qp);
ti = zeros(1,n); tsg = ti; tlq = ti; tyd = false(1,n);
for k = 1:n
    [i,sg,lq,yd,lo,hi] = splan(S,qp(k));
    S.tabs{i} = sensure(S,S.tabs{i},lo,hi);
    ti(k) = i; tsg(k) = sg; tlq(k) = lq; tyd(k) = yd;
end
y = zeros(size(qp));
for i = 1:2
    for yd = [false true]
        kk = find(ti == i & tyd == yd);
        if isempty(kk), continue, end
        if yd, Y = S.YD; else, Y = S.Y; end
        sg = tsg(kk(1));
        for b0 = 1:200:numel(kk)
            kb = kk(b0:min(b0 + 199,numel(kk)));
            J = yrawv(K,S.tabs{i},tlq(kb),sg,der,Y);
            y(kb) = imag(cisx(-sg*pi/4)*J)/pi^1.5;
        end
    end
end
end

function [v,S] = svals(S,x,which)
% F (which 1) or f (2) of T = rho tau_c0 + rb Z at the points x (scdf, spdf of DFPar.jl): at q = 0, where the formula's
% argument vanishes but F and f are smooth, Richardson on the means of the values at q = +-d and +-2d, d = 1e-3 rho
% min(1, rb/rho) (s0)
v = zeros(size(x)); rho = S.rho;
v(isnan(x)) = NaN; if which == 1, v(x == Inf) = 1; end
nz = isfinite(x) & x ~= 0; z = x == 0;
d = 1e-3*rho*min(1,sqrt(1 - rho^2)/rho);
q = [reshape(x(nz),1,[]), d, -d, 2*d, -2*d]; if ~any(z(:)), q = q(1:end-4); end
[y,S] = syintv(S,q/rho,which == 2);
if which == 1, w = 0.5 - y; else, w = -2./(q/rho).*y/rho; end
m = nnz(nz);
v(nz) = w(1:m);
if any(z(:)), v(z) = (4*(w(m+1) + w(m+2))/2 - (w(m+3) + w(m+4))/2)/3; end
end
