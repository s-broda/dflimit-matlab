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
%   S + exp(-i lam c0/om) A with S and A smooth.  A law (a design with its c,
%   c0, start, detrending and variance path) is set up once: the transform
%   (DFDET_MGF) on a grid in z = sqrt(-i t) (interpolated in z^2 near zero),
%   and Psi tabulated lazily in L = log|om| on Chebyshev leaves (the tables
%   built where an argument needs them, an asymptotic fit above); a value is
%   then one integral over y by a fixed rule.  Every rule and constant is that
%   of src/DFPar.jl of DFLimit.jl (the branch parabola-src, 1 December 2026),
%   which documents them; the MATLAB code evaluates the nodes of a whole
%   stretch of a parabola at once instead of one at a time.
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
%   DFDET_PAR('check',fn,c,opts,quantile,errid): the checks of the options and
%   of c (par_check and par_args of DFDet.jl): the options method and engine
%   were removed (an error that names them), c <= 12, c >= -550 (and, in the
%   law's arguments, c <= 3 with a fixed start g0 ~= 0).
%   Q = DFDET_PAR('law',D,c,opts): the law (cached; DFDET_CACHE('clear')
%   empties the cache of eight laws).
%   [psi,dpsi] = DFDET_PAR('psi',Q,L,sg): Psi and dPsi/dL at om = sg e^L of
%   the law Q (on the side where the parabola turns: S and A), for checks.
%
%   The values: |q| < 0.1 by the Chebyshev series of F and f through the
%   formula on [-0.2, 0.2] (gapfit); elsewhere the formula.  Where the table
%   of q's side is left unresolved beyond 5e-9 (a fixed start with a large
%   |c g0|), the value is taken from the old engines by the fixed rule of
%   DFPar.jl (handval): the classical engine (LTRATIO_DIST with engine
%   'classical') for a classical case, the general engine's inversion on
%   paths (DFDET_CDF_OLD, DFDET_PDF_OLD) otherwise or where the classical
%   one refuses, with the warning dfdet:parabola once for each case.
%   verified = true computes every value a second time by the old checked
%   evaluation (the classical engine with verified = true for a classical
%   case without vol, the general engine's checked inversion otherwise),
%   warns (dfdet:verified) where the two differ by more than vtol (1e-9;
%   the density relative to max(1, f)) and returns the formula's values;
%   where the old engines refuse the case, an error.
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
    case 'law'
        [D,c,opts] = varargin{1:3};
        [c,c0,start,g0,gls,vol] = law_args('dfdet_par',D,c,opts);
        varargout = {law_get(D,c,c0,start,g0,gls,vol)};
    case 'psi'
        Q = varargin{1}; L = varargin{2}; sg = varargin{3};
        [p,d] = psidv(Q,L(:).',sg);
        varargout = {reshape(p,size(L)),reshape(d,size(L))};
    case 'consts', varargout = {kc()};
    case 'warnreset', handwarn([],'',''); varargout = {};     % (the warnings dfdet:parabola given again, for the tests)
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
ok = {'c0','g0','start','gls','vol','rho','verified','vtol'};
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
% (a fixed start, g0 ~= 0, above c = 3: the table is not resolved for g0 of order one and the old engines are not
% reliable there; PAR_CMAX_FIXED of DFPar.jl)
if strcmp(start,'fixed') && g0 ~= 0 && max(c(:)) > 3
    error(errid,['%s: c = %s with a fixed start (g0 = %g): with a fixed start the distribution is computed for c <= 3 ' ...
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
    if ~strcmp(start,'zero'), error(errid,'%s: %s.',fn,dfdet_msg('gls_start')); end
end
if strcmp(D.detrend,'first') && ~strcmp(start,'zero'), error(errid,'%s: %s.',fn,dfdet_msg('first_start')); end
if isempty(vol)
    % (the range of the model: with deterministic terms and a fixed start c <= 10, DFDET_CMAX; startmodel of DFDet.jl; no
    % longer reached, as c <= 12, and c <= 3 with a fixed start, are checked before)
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
if strcmp(start,'fixed'), gk = g0; else, gk = 0; end
if isempty(gls), gs = 'NaN'; else, gs = sprintf('%.17g',gls); end
if isempty(vol), vs = 'novol'; else, vs = [sprintf('%.17g,',vol.lam) '|' sprintf('%.17g,',vol.om)]; end
k = sprintf('%s|c%s|c0%.17g|%s|g%.17g|%s|%s',dfdet_key(D),sprintf('%.17g,',c),c0,start,gk,gs,vs);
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
    v = zeros(size(x)); w = {'cdf','pdf'};
    h0 = ltratio_mex('det','handed',d{:},c(1),ov);
    if ~isempty(x)
        try, v = reshape(ltratio_mex('det',w{which},d{:},x(:),c(1),ov,vp),size(x)); catch ME, mexerr(ME,fn,errid); end
    end
    info = struct('method','parabola','engine','C','nhanded',max(ltratio_mex('det','handed',d{:},c(1),ov),0) - max(h0,0),'time',toc(t0));
    return
end
Q = law_get(D,c,c0,start,g0,gls,vol);
n0 = Q.neng;
[v,Q] = pvals(Q,x,which);
law_put(Q);
if verified, par_verify(fn,which,v(:),D,x(:),c,c0,start,g0,gls,vol,vtol,opts,errid); end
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
    [d,ov,vp] = mexargs(fn,D,c,c0,start,g0,gls,vol,opts,errid);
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
Q = law_get(D,c,c0,start,g0,gls,vol);
n0 = Q.neng;
q = zeros(size(p)); Fq = q;
for k = 1:numel(p)
    [q(k),Q] = pquantile(Q,double(p(k)),double(x0),double(tol));
end
if nargout > 1, for k = 1:numel(p), [Fq(k),Q] = pcdf(Q,q(k)); end, end
law_put(Q);
if verified
    for k = 1:numel(p), par_verify(fn,1,double(p(k)),D,q(k),c,c0,start,g0,gls,vol,vtol,opts,errid); end
end
info = struct('method','parabola','engine','MATLAB','F',Fq,'conv',abs(Fq - p) < 1e-6,'nhanded',Q.neng - n0,'time',toc(t0));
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

function par_verify(fn,which,v,D,xs,c,c0,start,g0,gls,vol,vtol,opts,errid)
% verified = true: the values a second time by the old checked evaluation, a warning beyond vtol, an error where the old
% engines refuse the case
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
w = w(:); v = v(:);
if which == 2, d = abs(v - w)./max(1,abs(w)); else, d = abs(v - w); end
[dm,k] = max(d);
if dm > vtol
    warning('dfdet:verified',['%s, verified = true: the formula along parabolas and %s differ by %.3g at x = %.17g (%.17g and %.17g), ' ...
        'more than vtol = %g; the formula''s value is returned'],fn,eng,dm,xs(k),v(k),w(k),vtol);
end
end

% =====================================================================================================================
% Constants of the rules
% =====================================================================================================================
function K = kc()
persistent KK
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
K.PKW = [1 6]; K.PKD = 16; K.RESMAX = 0.5; K.ZSF = 5e-3; K.FPF = 0.25; K.KG = 40; K.NTAU = 20;
K.CP2MAX = 12;
K.CHIR1 = 0.6; K.CHIR2 = 1.5; K.CHIS = 0.03; K.CHZ = 10; K.CHW = 1.2;
K.TFP = true; K.TFPZ = 0.5; K.TFPH = 1;
K.LG0 = -45; K.LTOP = 54; K.WB = 1;
K.BASES = [-45 -21 -12 -8 -5 -2 1 4 7 12 18 27 36 45 54];
K.NB = numel(K.BASES) - 1; K.DMAX = 5; K.MTF = 10;
[K.CC9x,K.CC9] = ccdata(9); [K.CC17x,K.CC17] = ccdata(17); [K.CC33x,K.CC33] = ccdata(33);
K.UM9 = umat(9,K.MTF*8 + 1); K.UM17 = umat(17,K.MTF*16 + 1); K.UM33 = umat(33,K.MTF*32 + 1);
K.LTOP0 = 12; K.NASY = 10; K.WF = K.WB/2^K.DMAX;
K.NMAP = round((K.LTOP - K.LG0)/K.WB)*2^K.DMAX;
K.TTOL = 2e-12; K.TTOLD = 3e-11;
K.NHALF = 64; K.MUS = 0.05; K.MCH = 3; K.NGC = 12; K.LUD = 8/K.CHIS; K.LA1 = 24;
[K.GA8x,K.GA8w] = gauss(8);
K.QG = 0.2; K.NGAP = 16; K.UNRESMAX = 5e-9;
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
    [VM,c1] = dfdet_vol('args','dfdet_par',D,c,struct('vol',vol),start,g0,gls);
    if isempty(VM), c = c1; end
end
if isempty(VM)
    Mo = dfdet_startmodel(D,c,start,g0,gls); cc = double(c);
else
    Mo = VM; cc = 0;
end
fixed = isempty(VM) && strcmp(Mo.start,'fixed');
if fixed, g02 = Mo.g0^2; lam = 0.5 + Mo.kappa*g02; else, g02 = 0; lam = 0.5; end
% (a fixed start: finer panels from |c g0| = 25 and from |c g0| = 80, the transforms at every node from 25; DFPar.jl)
if fixed, cg = abs(min(c)*Mo.g0); else, cg = 0; end
lvl = (cg >= 25) + (cg >= 80);
if ~fixed, gsub = 1; else, gs3 = [2 4 6]; gsub = gs3(lvl+1); end
ru3 = [1.5 1.2 1.1]; ph3 = [4 2 1];
ratio_up = ru3(lvl+1); phmax = ph3(lvl+1); interp = lvl == 0;
G = grid2(K,Mo,cc,fixed,g02,1e-13,2.0,ratio_up,phmax,K.NTAU,interp,gsub);
Q = G;
Q.g02 = g02; Q.lam = lam; Q.c0 = double(c0);
Q.tabs = {[],[]}; Q.gap = [];
Q.D = D; Q.c = c; Q.start = start; Q.g0 = g0; Q.gls = gls; Q.vol = vol;
if gsub == 1, Q.xw = K.XW; elseif gsub == 2, Q.xw = K.XW2; else, Q.xw = extweights(K,gsub,K.DEXT); end
Q.gsub = gsub;
if isempty(VM), Q.cpk = max(double(c),0); else, Q.cpk = 0; end
Q.zm = sqrt(G.taum);
Q.neng = 0;
Q.cmin = min(c(:))*max(1,g02);
Q.fixed = fixed;
Q.key = '';
end

function G = grid2(K,Mo,cc,fixed,g02,tol,zg,ratio_up,phmax,ntau,interp,gsub)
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
ks = gsub*(K.KG + round(log2(zgp))):-1:0;
edges = [0, zgp*2.^(-ks/gsub)];
np0 = numel(edges) - 1;
zs = (edges(1:np0) + edges(2:np0+1))/2 + (edges(2:np0+1) - edges(1:np0))/2.*GX;     % NG x np0
zs = zs(:).';
nG = numel(zs);
lD = complex(zeros(1,nG)); Cz = complex(zeros(r+1,nG)); Nz = complex(zeros(r,nG)); cfz = complex(zeros(1,nG));
ji = find(zs.^2 <= taum); jd = find(zs.^2 > taum);
nint = 0;
fz = zeros(1,0); fE = complex(zeros(1,0)); fC = complex(zeros(r+1,0)); fN = complex(zeros(r,0)); fp = zeros(1,0);
if taum > 0
    kk = 1:ntau;
    tn = taum*(1 - cos(pi*(kk - 0.5)/ntau))/2;              % increasing
    tz = sqrt(tn);
    [Lv,Cv,Nv,cfv] = nodedata(Mo,cc,tz.^2,r,fixed);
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
fslot = zeros(1,numel(edges) + 400);
fslot(fp) = 1:numel(fp);
[lD(jd),Cz(:,jd),Nz(:,jd),cfz(jd)] = nodedata(Mo,cc,zs(jd).^2,r,fixed);
ndirect = numel(jd);
[lD,prev] = unwrapim(lD,0);
% the panels above z_g, one at a time: ratio <= ratio_up, the phase of D_V^{-1/2} below phmax a panel
zz = zs; LL = lD; CF = cfz; CC = Cz; NN = Nz;
zlo = edges(end);
while true
    n = numel(zz);
    rate = abs(imag(LL(n)) - imag(LL(n-1)))/(2*(zz(n) - zz(n-1))) + 0.05;
    h = min(zlo*(ratio_up - 1),phmax/rate);
    zhi = zlo + h;
    zn = (zlo + zhi)/2 + h/2*GX.';
    [lb,cb,nb,fb] = nodedata(Mo,cc,zn.^2,r,fixed);
    ndirect = ndirect + NG;
    [lb,prev] = unwrapim(lb,prev);
    zz = [zz zn]; LL = [LL lb]; CF = [CF fb]; CC = [CC cb]; NN = [NN nb]; %#ok<AGROW>
    edges(end+1) = zhi; zlo = zhi; %#ok<AGROW>
    mx = max(abs(exp(-real(lb)/2 + g02*real(fb))));
    if mx < tol && zhi > 8, break, end
    if zhi > 1e4, break, end
end
LEv = -LL/2 + g02*CF;
G = struct('edges',edges,'z',zz,'E',exp(LEv)./zz,'LE',LEv,'C',CC,'N',NN,'r',r,'Rt',Rt,'mumax',mumax,'taum',taum, ...
    'nint',nint,'ndirect',ndirect,'fslot',fslot,'fz',fz,'fE',fE,'fC',fC,'fN',fN,'mu0',mu1(:));
end

function [lD,C,N,cf] = nodedata(Mo,cc,taus,r,fixed)
% the data at t = i tau from the engine: (log D_V, C, N, cf); P(s) = prod_k (1 - mu_k s) = sum_m C(m+1) s^m, and with a
% fixed start E1(s) = s sum_m N(m+1) s^m / P(s) (the r-point transform of P E1 / s on a circle inside the roots)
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
    elseif fixed
        cf(j) = fx.cf;
    end
end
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

function [c,oc] = chi2(K,rho)
% (chi, 1 - chi) at rho = u/u*, without cancellation
a = (rho - K.CHIR1)/K.CHIS; b = (rho - K.CHIR2)/K.CHIS;
c = zeros(size(rho)); oc = ones(size(rho));
done = a < -6 | b > 6;
m = ~done & (a > 6 & b < -6); c(m) = 1; oc(m) = 0; done = done | m;
m = ~done & a < 0; cc = 0.5*(erfc(-a(m)) - erfc(-b(m))); c(m) = cc; oc(m) = 1 - cc; done = done | m;
m = ~done & b > 0; cc = 0.5*(erfc(b(m)) - erfc(a(m))); c(m) = cc; oc(m) = 1 - cc; done = done | m;
m = ~done; o2 = 0.5*erfc(a(m)) + 0.5*erfc(-b(m)); c(m) = 1 - o2; oc(m) = o2;
end

function R = radius(Q,om,a)
% the radius about z = 0 within which the integrand is analytic, for om and a = -sg c0 >= 0
R = 0.9*sqrt(Q.Rt);
R = min(R,sqrt(om/Q.mumax^2 + a/Q.mumax));
if a > 0, R = min(R,a/(2*sqrt(om))); end
end


function [V,Pd,iP,Nv,Nd] = vcore(Q,U,E,C,N,sig,st,prev0,der)
% the integrand phi along a sequence of nodes (u = U, in column order): E P(s)^{-1/2} [exp(g0^2 s N(s)/P(s))],
% s = i sigma u, P^{-1/2} continued along the nodes of a chain from the value prev0(j) at the start of chain j (st marks
% the first node of each chain); conjugated where sigma < 0 (the caller conjugates its derivative terms); sig a scalar
% or one value a node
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
Nv = []; Nd = [];
if Q.fixed
    Nv = N(r,:); Nd = complex(zeros(1,n));
    for m = r-1:-1:1
        if der, Nd = Nd.*s + Nv; end
        Nv = Nv.*s + N(m,:);
    end
    V = V.*exp(Q.g02*s.*Nv.*iP);
end
ng = sig < 0;
V(ng) = conj(V(ng));
V = reshape(V,sz);
end

function [E,C,N] = barygather(K,Q,z,p)
% the data at the points z (a row) of the grid panels p (one a point): the degree-15 interpolation from the panel's nodes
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
% sub-panel [lo, hi] of the grid panel pid, its data interpolated from the panel's nodes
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
k = find(src == 2);
if ~isempty(k)
    Zs = (lo(k) + hi(k))/2 + (hi(k) - lo(k))/2.*K.GX;
    [Es,Cs,Ns] = barygather(K,Q,Zs(:).',repelem(pid(k),NG));
    Z(:,k) = Zs; E(:,k) = reshape(Es,NG,[]); C(:,cols(k)) = Cs; if Q.fixed, N(:,cols(k)) = Ns; end
end
E = reshape(E,1,[]);
end

function e = splitedges(K,Q,lo,hi,zc,dz,kind,a,om,curv)
% the sub-panels of a grid panel: about the peak zc (geometric, ratio 2, down to dz/PKD), where the map's curvature leaves
% a quadratic phase above RESMAX (curv), and on stretch (iii) of the turning side where chi falls
e = [lo hi];
if zc > 0
    d = dz/K.PKD;
    while d < hi - lo
        if zc - d > lo && zc - d < hi, e(end+1) = zc - d; end %#ok<AGROW>
        if zc + d > lo && zc + d < hi, e(end+1) = zc + d; end %#ok<AGROW>
        d = d*2;
    end
    e = sort(e);
end
if ~curv, return, end
us = a/om;
k = 1;
while k < numel(e)
    a1 = e(k); b1 = e(k+1); hk = (b1 - a1)/2; zk = (a1 + b1)/2;
    res = Q.lam*ucurv(kind,zk,a,om)*hk*hk/2;
    if res > K.RESMAX, m = ceil(sqrt(res/K.RESMAX)); else, m = 1; end
    if kind == 3                                     % chi's fall, rho in CHIR2 +- 10 sigma: width <= 1.2 sigma_z
        zt1 = sqrt((K.CHIR2 - K.CHZ*K.CHIS)*(K.CHIR2 - K.CHZ*K.CHIS - 1)*us*a);
        zt2 = sqrt((K.CHIR2 + K.CHZ*K.CHIS)*(K.CHIR2 + K.CHZ*K.CHIS - 1)*us*a);
        if b1 > zt1 && a1 < zt2
            zt = sqrt(K.CHIR2*(K.CHIR2 - 1)*us*a); sz = K.CHIS*us*a*(2*K.CHIR2 - 1)/(2*zt);
            m = max(m,ceil((min(b1,zt2) - max(a1,zt1))/(K.CHW*sz)) + 2);
        end
    end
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

function [psi,dpsi] = psidv(Q,Ls,sg)
% Psi and dPsi/dL at om = sg e^L for the values L of Ls at once (the monotone parabola, sg c0 <= 0; on the turning side
% (S, A), splitv)
K = kc(); NG = K.NG;
Ls = Ls(:).'; nL = numel(Ls);
a = -sg*Q.c0;
if a < 0, [psi,dpsi] = splitv(K,Q,Ls,sg); return, end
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
pf = 0;
pp = 2:np; e = edges(pp+1);
k1 = find(~(e < 1 & e <= Q.zm & e <= K.FPF*Rf),1); if isempty(k1), k1 = numel(pp) + 1; end
cand = pp(1:k1-1); cand = cand(Q.fslot(cand) > 0);
if ~isempty(cand)
    ec = edges(cand+1); [um,gm] = umap0(ec/2,a,om);
    k2 = find(~(Q.lam*um.*gm./(ec/2).*ec/2 <= 8),1);
    if isempty(k2), pf = cand(end); elseif k2 > 1, pf = cand(k2-1); end
end
ext = false;
if pf > 0, pstart = pf + 1; else, pstart = 1; end
if pf == 0                                           % (no such edge: the extrapolation from the octave below z_s)
    zs = K.ZSF*Rf;
    pstart = 1;
    while pstart + 2*gs <= np && edges(pstart+2*gs) <= zs && edges(pstart+2*gs) < 1, pstart = pstart + gs; end
    ext = pstart >= 2;
end
eref = edges(pstart+gs);
% the peak above the unit root: u_c = (c0 - c)/(sg om) > 0, of width 2 t*/|c - c0| in u
zc = -1; dzc = 0;
if Q.cpk > 0
    uc = (Q.c0 - Q.cpk)/(sg*om);
    if uc > 0
        zc = sqrt(om*uc*uc + a*uc);
        dzc = 2*Q.Rt/abs(Q.cpk - Q.c0)*(2*om*uc + a)/(2*zc);
    end
end
ps = pstart:np;
plo = edges(ps); phi = edges(ps+1); hh = (phi - plo)/2;
inref = ext & ps < pstart + gs;
dist = zeros(size(ps)); dist(zc < plo) = plo(zc < plo) - zc; dist(zc > phi) = zc - phi(zc > phi);
rt = sqrt(a*a + om*(plo + phi).^2);
bigres = a > 0 & Q.lam*2*a*a./rt.^3.*hh.*hh/2 > K.RESMAX;
peak = zc > 0 & dzc < (phi - plo)/K.PKW(1) & dist < K.PKW(2)*(phi - plo);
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
    src = [src 2*ones(1,m)]; pid = [pid p*ones(1,m)]; lo = [lo ee(1:m)]; hi = [hi ee(2:m+1)]; %#ok<AGROW>
    ir = [ir false(1,m)]; xo = [xo zeros(1,m)]; key = [key p + (0:m-1)/m]; %#ok<AGROW>
end
if any(spl), [~,o] = sort(key); src = src(o); pid = pid(o); lo = lo(o); hi = hi(o); ir = ir(o); xo = xo(o); end
P = struct('src',src,'pid',pid,'lo',lo,'hi',hi,'ir',ir,'xo',xo,'eref',eref*ext);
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
[V,Pd,iP,Nv,Nd] = vcore(Q,U,E,C,N,sg,st(:).',ones(1,nnz(st)),true);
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
    dph = angle(V(h8+1,:)./V(h8,:))./(Z(h8+1,:) - Z(h8,:));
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

% ------------------------------------------------------------------ the turning side split -------------------------
function [S,A] = splitv(K,Q,Ls,sg)
% Psi = S + e^{-i lam u*} A on the side where the parabola turns (ct = sg c0 > 0), for the values L of Ls at once: S the
% rest with the regularisation, A the part under the window chi(u/u*), demodulated (psid_split of DFPar.jl).  The panels
% of each L: (i) from z = 0 to z_c and the turn (one branch of P^{-1/2} from 1, sigma = -sg), (ii) from z = 0 to z_c
% (from r0(-sg)), (iii) the whole grid (from r0(sg), sigma = sg)
NG = K.NG; GX = K.GX; nL = numel(Ls); ct = sg*Q.c0;
P = cell(1,nL);
for i = 1:nL, P{i} = splitplan(K,Q,Ls(i),sg); end
% the groups across L: 1 stretch (i), 2 the turn, 3 stretch (ii), 4 stretch (iii)
G = cell(1,4); kinds = [1 0 2 3];
for g = [1 3 4]
    B = cellfun(@(s) s.B{g},P,'UniformOutput',false); B = [B{:}]; n = arrayfun(@(b) numel(b.lo),B);
    lid = repelem(1:nL,n);
    src = [B.src]; pid = [B.pid]; lo = [B.lo]; hi = [B.hi];
    [Z,E,C,N] = gatherp(K,Q,src,pid,lo,hi);
    om = exp(Ls(lid));
    G{g} = struct('Z',Z,'E',E,'C',C,'N',N,'lo',lo,'hi',hi,'om',om,'lid',lid,'n',n);
    [G{g}.U,G{g}.GB] = umapk(kinds(g),Z,ct,om);
end
T = cellfun(@(s) s.T,P,'UniformOutput',false);
n = cellfun(@(t) size(t,2),T); lid = repelem(1:nL,n); T = [T{:}];
if isempty(T), T = zeros(2,0); end
om = exp(Ls(lid));
t0 = T(1,:); t1 = T(2,:); hT = (t1 - t0)/2; mT = (t0 + t1)/2;
TH = mT + hT.*GX;
UT = ct./(2*om).*(1 - cos(TH)); ZT = ct./(2*sqrt(om)).*sin(TH);
[ET,CT,NT] = interpz(K,Q,ZT(:));
G{2} = struct('Z',ZT,'E',ET,'C',CT,'N',NT,'lo',t0,'hi',t1,'om',om,'lid',lid,'n',n,'U',UT,'GB',[],'TH',TH);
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
V = vcore(Q,U,E,C,N,repelem(sig,NG),stn(:).',pv,false);
S = complex(zeros(1,nL)); A = S;
for i = 1:nL, S(i) = P{i}.S0; end
for g = [1 3 4]
    if isempty(G{g}.lo), continue, end
    jj = find(ord(1,:) == g); [~,o] = sort(ord(2,jj)); Vg = V(:,jj(o));
    [pS,pA] = sumT(K,Q,kinds(g),G{g},Vg,ct);
    S = S + accum(G{g}.lid,pS,nL); A = A + accum(G{g}.lid,pA,nL);
end
if ~isempty(G{2}.lo)
    jj = find(ord(1,:) == 2); [~,o] = sort(ord(2,jj)); Vg = V(:,jj(o));
    [pS,pA] = sumTh(K,Q,G{2},Vg,ct);
    S = S + accum(G{2}.lid,pS,nL); A = A + accum(G{2}.lid,pA,nL);
end
end

function P = splitplan(K,Q,L,sg)
% the panels of the three stretches and of the turn at om = e^L on the turning side (psid_split of DFPar.jl)
NG = K.NG;
om = exp(L); ct = sg*Q.c0; edges = Q.edges; np = numel(edges) - 1;
zm = ct/(2*sqrt(om)); u0 = ct/om;
pc = 0;
while pc < np && edges(pc+2) <= 0.7*zm, pc = pc + 1; end
% the first panel [0, e] on each stretch (e an edge below 1, below FPF times the radius of analyticity, below TFPZ z_m
% and with lam e^2/ct <= TFPH)
pf = 0;
if K.TFP
    Rft = min(0.9*sqrt(Q.Rt),sqrt(om)/Q.mumax);
    pp = 2:np; e = edges(pp+1);
    k1 = find(~(e < 1 & e <= K.FPF*Rft & e <= K.TFPZ*zm & Q.lam*e.*e/ct <= K.TFPH),1); if isempty(k1), k1 = numel(pp) + 1; end
    cand = pp(1:k1-1); cand = cand(Q.fslot(cand) > 0);
    if ~isempty(cand), pf = cand(end); end
end
if pf > 0, jf = Q.fslot(pf); ef = edges(pf+1); else, jf = 0; ef = 0; end
B = cell(1,4);
B{1} = tblocks(K,Q,1,pc,pf,jf,ef,ct,om,-1,0);
zc = 0; if pc > 0, zc = edges(pc+1); end
thc = asin(min(1,zc/zm));
if zm <= edges(end)
    T = thetapanels(K,Q,om,ct,thc,pi - thc); Sx = 0;
else
    thz = asin(edges(end)/zm);
    T = [thetapanels(K,Q,om,ct,thc,thz), thetapanels(K,Q,om,ct,pi - thz,pi - thc)];
    Sx = -2*log(sin((pi - thz)/2)/sin(thz/2));
end
B{3} = tblocks(K,Q,2,pc,pf,jf,ef,ct,om,-1,0);
zcp = -1; dzc = 0;
if Q.cpk > 0
    uc = (Q.c0 - Q.cpk)/(sg*om);
    if uc > u0
        zcp = sqrt(om*uc*uc - ct*uc); R = 2*om*uc - ct;
        dzc = 2*Q.Rt/abs(Q.cpk - Q.c0)*R/(2*zcp);
    end
end
pf3 = pf; if pf > 0 && zcp > 0 && zcp < 2*ef, pf3 = 0; end
B{4} = tblocks(K,Q,3,np,pf3,jf,ef,ct,om,zcp,dzc);
P = struct('B',{B},'T',T,'S0',log(u0) + Sx);
end

function B = tblocks(K,Q,kind,pend,pf,jf,ef,ct,om,zc,dzc)
% the panels of a turning stretch (kind 1, 2, 3) in their order (src, pid, lo, hi as GATHERP takes them), [0, ef] by
% the first-panel rule of slot jf when 0 < pf <= pend, a grid panel split (turnpanelT) where the map's curvature, chi's
% fall (kind 3) or the peak (kind 3) asks
edges = Q.edges; us = ct/om;
src = zeros(1,0); pid = src; lo = src; hi = src; key = src;
p1 = 1;
if pf > 0 && pf <= pend
    src = 1; pid = jf; lo = 0; hi = ef; key = 0; p1 = pf + 1;
end
ps = p1:pend;
if ~isempty(ps)
    plo = edges(ps); phi = edges(ps+1); hh = (phi - plo)/2;
    spl = Q.lam*max(ucurv(kind,plo,ct,om),ucurv(kind,phi,ct,om)).*hh.*hh/2 > K.RESMAX;
    pk = false(size(ps));
    if kind == 3
        rl = 1 + udiff(3,plo,ct,om)/us; rh = 1 + udiff(3,phi,ct,om)/us;
        spl = spl | (rh > K.CHIR2 - K.CHZ*K.CHIS & rl < K.CHIR2 + K.CHZ*K.CHIS);
        if zc > 0
            dist = zeros(size(ps)); dist(zc < plo) = plo(zc < plo) - zc; dist(zc > phi) = zc - phi(zc > phi);
            pk = dzc < (phi - plo)/K.PKW(1) & dist < K.PKW(2)*(phi - plo);
        end
    end
    spl = spl | pk;
    keep = ~spl;
    src = [src zeros(1,nnz(keep))]; pid = [pid ps(keep)]; lo = [lo plo(keep)]; hi = [hi phi(keep)]; key = [key ps(keep)];
    for i = find(spl)
        p = ps(i);
        if pk(i), zcp = zc; else, zcp = -1; end
        ee = splitedges(K,Q,edges(p),edges(p+1),zcp,dzc,kind,ct,om,true);
        m = numel(ee) - 1;
        src = [src 2*ones(1,m)]; pid = [pid p*ones(1,m)]; lo = [lo ee(1:m)]; hi = [hi ee(2:m+1)]; key = [key p + (0:m-1)/m]; %#ok<AGROW>
    end
    if any(spl), [~,o] = sort(key); src = src(o); pid = pid(o); lo = lo(o); hi = hi(o); end
end
B = struct('src',src,'pid',pid,'lo',lo,'hi',hi);
end

function T = thetapanels(K,Q,om,ct,ta,tb)
% the panels of the turn, theta in [ta, tb] (u = u_m (1 - cos th), z = z_m sin th): the width keeps the quadratic residual
% of the phase below RESMAX, the step in z below half the local panel of the grid, h <= 0.3, and <= 1.2 sigma_theta where
% chi rises
T = zeros(2,0);
if tb <= ta, return, end
zm = ct/(2*sqrt(om)); um = ct/(2*om); lam = Q.lam;
edges = Q.edges; np = numel(edges) - 1;
dsc = 0.05*min(sqrt(ct/Q.mumax),sqrt(Q.Rt));
thx = 2*asin(sqrt(K.CHIR1)); sth = K.CHIS/(sin(thx)/2);
t0 = ta; T = zeros(2,64); n = 0;
while t0 < tb - 1e-15
    cs = abs(cos(t0)); zz0 = zm*sin(t0);
    pz = sum(edges <= zz0); pz = min(max(pz,1),np);
    wz = max(edges(pz+1) - edges(pz),dsc);
    h = min([0.3, 2*sqrt(2*K.RESMAX/(lam*um*max(cs,1e-12))), 0.5*wz/max(zm*cs,1e-300)]);
    if abs(t0 - thx) < K.CHZ*sth, h = min(h,K.CHW*sth); end
    if t0 < thx - K.CHZ*sth && t0 + h > thx - K.CHZ*sth, h = thx - K.CHZ*sth - t0; end
    h = max(h,1e-12); t1 = min(tb,t0 + h);
    n = n + 1; if n > size(T,2), T(:,2*n) = 0; end
    T(:,n) = [t0; t1];
    t0 = t1;
end
T = T(:,1:n);
end


function [pS,pA] = sumT(K,Q,kind,G,V,ct)
% the (S part, A part) of the grid panels of stretch kind (pansumT of DFPar.jl), om one value a panel
NG = K.NG; GW = K.GW; lam = Q.lam; h8 = NG/2;
Z = G.Z; lo = G.lo; hi = G.hi; om = G.om; UB = G.U; GB = G.GB; nb = numel(lo);
us = ct./om;
hh = (hi - lo)/2; mid = (lo + hi)/2;
[um,gm] = umapk(kind,mid,ct,om); dm = udiff(kind,mid,ct,om);
if kind == 2, upm = -um.*gm./mid; else, upm = um.*gm./mid; end
sub = kind <= 2;
D2 = udiff(kind,Z,ct,om);
if kind == 1, CH = zeros(size(Z)); OC = ones(size(Z)); else, [CH,OC] = chi2(K,1 + D2./us); end
F = V.*GB;
if Q.fixed, dph = angle(V(h8+1,:)./V(h8,:))./(Z(h8+1,:) - Z(h8,:)); dph(~isfinite(dph)) = 0; else, dph = zeros(1,nb); end
th = -lam*upm + dph;
aa = th.*hh;
comb = sub & (abs(aa) < K.AF | lo == 0);
pS = complex(zeros(1,nb)); pA = pS;
if any(comb)
    tS = sum(GW.*(cisx(-lam*UB(:,comb)).*OC(:,comb).*F(:,comb) - GB(:,comb)./Z(:,comb)),1);
    pS(comb) = hh(comb).*tS;
    if kind ~= 1, pA(comb) = hh(comb).*sum(GW.*cisx(-lam*D2(:,comb)).*CH(:,comb).*F(:,comb),1); end
end
fl = ~comb;
if any(fl)
    Kf = filonK(K,aa(fl));
    if kind == 1, res = UB(:,fl) - um(fl); else, res = D2(:,fl) - dm(fl); end
    w = GW.*Kf.*cisx(-lam*res - th(fl).*(Z(:,fl) - mid(fl)));
    tS = sum(w.*OC(:,fl).*F(:,fl),1); tA = sum(w.*CH(:,fl).*F(:,fl),1);
    pS(fl) = hh(fl).*cisx(-lam*um(fl)).*tS;
    if kind ~= 1, pA(fl) = hh(fl).*cisx(-lam*dm(fl)).*tA; end
    if sub
        ul = umapk(kind,lo(fl),ct,om(fl)); uh = umapk(kind,hi(fl),ct,om(fl));
        if kind == 2, pS(fl) = pS(fl) - log(ul./uh); else, pS(fl) = pS(fl) - log(uh./ul); end
    end
end
end

function [pS,pA] = sumTh(K,Q,G,V,ct)
% the (S part, A part) of the panels of the turn, theta in [t0, t1] (thetasumT of DFPar.jl), om one value a panel
NG = K.NG; GX = K.GX; GW = K.GW; lam = Q.lam; h8 = NG/2;
t0 = G.lo; t1 = G.hi; om = G.om; TH = G.TH; UT = G.U; ZT = G.Z; nt = numel(t0);
hT = (t1 - t0)/2; mT = (t0 + t1)/2;
us = ct./om; umx = ct./(2*om);
DT = -us.*sin((pi - TH)/2).^2;
[CH,OC] = chi2(K,sin(TH/2).^2);
cth = cot(TH/2);
F = V.*ZT.*cth;
if Q.fixed, dph = angle(V(h8+1,:)./V(h8,:))./(hT*(GX(h8+1) - GX(h8))); dph(~isfinite(dph)) = 0; else, dph = zeros(1,nt); end
th_r = -lam*umx.*sin(mT) + dph;
aa = th_r.*hT;
umid = umx.*(1 - cos(mT)); dmid = -us.*sin((pi - mT)/2).^2;
pS = complex(zeros(1,nt)); pA = pS;
f0 = t0 == 0;
if any(f0)                                           % (the first panel: (phi - 1) cot(th/2) by the Gauss rule; chi = 0 there)
    pS(f0) = hT(f0).*sum(GW.*(cisx(-lam*UT(:,f0)).*F(:,f0) - cth(:,f0)),1);
end
fl = ~f0;
if any(fl)
    Kf = filonK(K,aa(fl));
    w = GW.*Kf.*cisx(-lam*(DT(:,fl) - dmid(fl)) - th_r(fl).*hT(fl).*GX);
    tS = sum(w.*OC(:,fl).*F(:,fl),1); tA = sum(w.*CH(:,fl).*F(:,fl),1);
    pS(fl) = hT(fl).*cisx(-lam*umid(fl)).*tS - 2*log(sin(t1(fl)/2)./sin(t0(fl)/2));
    pA(fl) = hT(fl).*cisx(-lam*dmid(fl)).*tA;
end
end


function [psi,dpsi] = psid(Q,L,sg)
% Psi and dPsi/dL at om = sg e^L (on the turning side S and A): psidv for one L
[psi,dpsi] = psidv(Q,L,sg);
end

% =====================================================================================================================
% The lazy table in L
% =====================================================================================================================
function T = newtab(K,sg,turn)
if turn, lt = K.LTOP; else, lt = K.LTOP0; end
T = struct('sg',sg,'built',false(1,K.NB),'map',zeros(1,K.NMAP),'lo',zeros(1,0),'w',zeros(1,0),'off',zeros(1,0),'mt',zeros(1,0), ...
    'V',complex(zeros(0,1)),'Dv',complex(zeros(0,1)),'nev',0,'unres',0,'ltop',lt,'asy',complex(zeros(0,1)),'turn',turn, ...
    'VA',complex(zeros(0,1)),'DA',complex(zeros(0,1)),'VB',complex(zeros(0,1)));
end

function [T,Q] = tabof(Q,sg)
K = kc();
if sg > 0, i = 1; else, i = 2; end
if isempty(Q.tabs{i}), Q.tabs{i} = newtab(K,sg,sg*Q.c0 > 0); end
T = Q.tabs{i};
end

function Q = settab(Q,T)
if T.sg > 0, Q.tabs{1} = T; else, Q.tabs{2} = T; end
end

function T = buildbases(Q,T,bs)
% fill the bases bs of the table: the leaves level by level (a leaf's 9 Chebyshev points, then 8 and 16 more where the
% Chebyshev tail is not small, then its halves); the leaves stored base by base in the order of their completion
if isempty(bs), return, end
K = kc();
ttd = K.TTOLD; if T.turn, ttd = K.TTOL; end
okf = @(cv,cd,cb) max(abs(cv(end-2:end))) <= K.TTOL && max(abs(cd(end-2:end))) <= ttd && (~T.turn || max(abs(cb(end-2:end))) <= K.TTOL);
x33 = K.CC33x; ct = T.sg*Q.c0; sg = T.sg;
nbs = numel(bs);
pend = [(1:nbs)', K.BASES(bs)', (K.BASES(bs+1) - K.BASES(bs))', zeros(nbs,1)];
acc = cell(1,nbs);
lev = {1:4:33, K.CC9, 1:4:33, 9; 3:4:31, K.CC17, 1:2:33, 17; 2:2:32, K.CC33, 1:33, 33};
NBATCH = 64;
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
        pv = complex(zeros(1,numel(Lv))); dv = pv;
        for b0 = 1:NBATCH:numel(Lv)                  % (the values of Psi of a level in batches, DFDET_PAR evaluates them together)
            bb = b0:min(b0 + NBATCH - 1,numel(Lv));
            [pv(bb),dv(bb)] = psidv(Q,Lv(bb),sg);
        end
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
        if ~good(i) && dep < K.DMAX
            nxt = [nxt; j, lo, w/2, dep + 1; j, lo + w/2, w/2, dep + 1]; %#ok<AGROW>
        else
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
            um_ = max(abs(cv(end-2:end))); ud_ = max(abs(cd(end-2:end))); ub_ = 0;
            if T.turn, ub_ = max(abs(cb(end-2:end))); end
            T.unres = max([T.unres, um_, ud_, ub_]);
        end
        if n == 9, U = K.UM9; elseif n == 17, U = K.UM17; else, U = K.UM33; end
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
% the turning side's chirp amplitude A (der: A' + i B, the amplitude of the chirp in dPsi/dL) at L; 0 below the table
v = complex(zeros(size(L)));
hiL = L >= K.LTOP;
if any(hiL(:))
    if ~der, nl = T.map(end); v(hiL) = T.VA(T.off(nl) + T.mt(nl)); end
end
mid = L >= K.LG0 & ~hiL;
if any(mid(:))
    if der, v(mid) = interp6(K,T,T.DA,L(mid)) + 1i*interp6(K,T,T.VB,L(mid)); else, v(mid) = interp6(K,T,T.VA,L(mid)); end
end
end

% =====================================================================================================================
% The rule in y
% =====================================================================================================================
function Y = ynodes(nhalf,ngy,neul,osub,ngf,nfh,ngyf)
% panels of ratio 2 below sqrt(pi) (8 points up to 2^-13 sqrt(pi), above ngf points on osub panels an octave), then half
% periods of exp(i y^2) with ngy points (the first nfh with ngyf); kmin = -24, kfine = -13, ngs = 8
kmin = -24; kfine = -13; ngs = 8;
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
end

function Y = yrule(Q)
% the rule in y for the law: octaves split in osub = 1 (c >= -20), 2 (to -60), 3 (to -200), 4
cm = Q.cmin;
if cm >= -20, Y = yrules('ns',1); elseif cm >= -60, Y = yrules('ns',2); elseif cm >= -200, Y = yrules('ns',3); else, Y = yrules('ns',4); end
end

function Y = yrules(kind,k)
% the rules in y, made at their first use: 'ns' (YNS of DFPar.jl), 'yt' (YT, the turning side), 'chirp' (ychirp(k)),
% 'long' (ylong(k))
persistent YNS YT YCH YLG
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
    case 'yt'
        if isempty(YT), YT = ynodes(ceil(1.1*8/K.CHIS/pi) + 20,20,20,8,32,20,40); end
        Y = YT;
    case 'chirp'
        if isempty(YCH), YCH = containers.Map('KeyType','double','ValueType','any'); end
        if ~isKey(YCH,k), YCH(k) = ychirp(K,k); end
        Y = YCH(k);
    case 'long'
        if isempty(YLG), YLG = containers.Map('KeyType','double','ValueType','any'); end
        if ~isKey(YLG,k), YLG(k) = ynodes(ceil(K.LUD/(2^-(k + 1)*pi)) + 20,12,20,8,32,20,40); end
        Y = YLG(k);
end
end

function Y = ychirp(K,k)
% the rule in y for S where m = 4 lam ct/q^2 >= MCH: S's chirps, of frequency up to 1 + CHIR2 m in y^2 and alive to
% y_d = sqrt(LUD/m), take NGC points on each of their half periods; the edges of YT merged in (one rule a bucket
% [m_lo, 2 m_lo), m_lo = MCH 2^k)
YT = yrules('yt',0);
mlo = K.MCH*2^k; w = 1 + K.CHIR2*2*mlo; yd = sqrt(K.LUD/mlo);
KK = ceil(w*yd^2/pi);
ce = sqrt((1:KK)*pi/w);
ye = sort([YT.edges, ce]);
keep = true(size(ye)); for i = 2:numel(ye), if ye(i) - ye(i-1) < 1e-12*ye(i), keep(i) = false; end, end
ye = ye(keep);
nYT = diff([0, YT.yend]);
np = numel(ye) - 1;
cy = cell(1,np); cw = cell(1,np); yend = zeros(1,np); cnt = 0;
for p = 1:np
    a = ye(p); b = ye(p+1);
    if a >= ce(1)*(1 - 1e-12) && b <= ce(end)*(1 + 1e-12)
        n = K.NGC;
    else
        n = nYT(min(sum(YT.edges <= a*(1 + 1e-13)),numel(nYT)));
    end
    [gx,gw] = gauss(n);
    hh = (b - a)/2; md = (b + a)/2;
    cy{p} = md + hh*gx; cw{p} = hh*gw; cnt = cnt + n; yend(p) = cnt;
end
y = vertcat(cy{:});
Y = struct('ylog',2*log(y),'yc',cos(y.*y),'ys',sin(y.*y),'yw',vertcat(cw{:}),'yend',yend,'neul',YT.neul,'eps',ye(1),'edges',ye);
end

function Y = srule(K,m)
% the rule in y for S on the turning side, by m = 4 lam ct/q^2
if m >= 1 && m < K.MCH, Y = yrules('yt',0); return, end
if m < 1
    k = min(floor(log2(1/m)),2);
    Y = yrules('long',k); return
end
k = floor(log2(m/K.MCH)); Y = yrules('chirp',k);
end

function J = yraw(K,T,lq,s,der,isA,Y)
% 2 int_0^inf exp(i s y^2) G(L) dy, L = lq - 2 log y, with G = Psi (S on the turning side) or dPsi/dL (isA false) or the
% chirp amplitude A or A' + i B (isA true); the first panel [0, eps] from G's behaviour at large L; Euler's transform of
% the partial sums at the last neul + 1 panel ends
Le = lq - 2*log(Y.eps);
if isA
    if Le >= K.LA1, acc = Y.eps*lookupA(K,T,Le,der); else, acc = apanel(K,T,lq,Le,der); end
    G = lookupA(K,T,lq - Y.ylog,der);
else
    de = lookup(K,T,Le,true);
    if der, acc = Y.eps*(-0.5 + (de + 0.5)/2); else, acc = Y.eps*(lookup(K,T,Le,false) - 1 + (de + 0.5)); end
    G = lookup(K,T,lq - Y.ylog,der);
end
cs = acc + cumsum(Y.yw.*complex(Y.yc,s*Y.ys).*G);
np = numel(Y.yend); first = np - Y.neul;
eb = cs(Y.yend(first:np));
for m = Y.neul:-1:1
    eb(1:m) = (eb(1:m) + eb(2:m+1))/2;
end
J = 2*eb(1);
end

function v = apanel(K,T,lq,Le,der)
% int_0^eps A dy (L = lq - 2 log y) when L_eps = Le is below LA1: A taken as constant above LA1, by Gauss in L below
y1 = exp((lq - K.LA1)/2);
acc = y1*lookupA(K,T,K.LA1,der);
np = ceil(K.LA1 - Le); h = (K.LA1 - Le)/np;
Lm = Le + h*((1:np) - 0.5 + K.GA8x/2);                    % 8 x np
s = sum(sum(K.GA8w.*exp(-Lm/2).*lookupA(K,T,Lm,der)));
v = acc + exp(lq/2)/2*(h/2)*s;
end

function J = yrawA_near(K,T,lq,mu,der,Y)
% J_A = 2 int_0^inf exp(i mu y^2) A(lq - 2 log y) dy for |mu| < MUS: the rule Y in y itself up to its last edge Y1,
% beyond in y' = sqrt|mu| y, by Gauss in L up to the first edge of the rule above sqrt|mu| Y1 and then by the rule
Le = lq - 2*log(Y.eps);
if Le >= K.LA1, acc = Y.eps*lookupA(K,T,Le,der); else, acc = apanel(K,T,lq,Le,der); end
acc = acc + sum(Y.yw.*cisx(mu*exp(Y.ylog)).*lookupA(K,T,lq - Y.ylog,der));
Y1 = Y.edges(end); L1 = lq - 2*log(Y1);
amu = max(abs(mu),1e-300); if mu >= 0, smu = 1; else, smu = -1; end
lqe = lq + log(amu);
np = numel(Y.yend); first = np - Y.neul;
j = find(Y.edges >= sqrt(amu)*Y1,1); if isempty(j), j = numel(Y.edges) + 1; end
j = min(j,first);
Llo = max(lqe - 2*log(Y.edges(j)),K.LG0);
if Llo < L1                                          % y in [Y1, edges(j)/sqrt|mu|]: dy = -(y/2) dL
    npl = ceil(L1 - Llo); h = (L1 - Llo)/npl;
    Lm = Llo + h*((1:npl) - 0.5 + K.GA8x/2);
    s = sum(sum(K.GA8w.*cisx(mu*exp(lq - Lm)).*exp((lq - Lm)/2).*lookupA(K,T,Lm,der)));
    acc = acc + h/4*s;
end
if j == 1, k0 = 1; else, k0 = Y.yend(j-1) + 1; end
idx = k0:Y.yend(end);
cs = cumsum(Y.yw(idx).*complex(Y.yc(idx),smu*Y.ys(idx)).*lookupA(K,T,lqe - Y.ylog(idx),der));
eb = cs(Y.yend(first:np) - k0 + 1);
for m = Y.neul:-1:1
    eb(1:m) = (eb(1:m) + eb(2:m+1))/2;
end
J = 2*acc + 2*eb(1)/sqrt(amu);
end

function [T,lq,mode,Y,YS,mu,lqe,lo,hi,Q] = yplan(Q,q,sg)
% the table, the rules and the range of L that the value at q needs: mode 0 (the monotone side), 1 (the turning side near
% x*, |mu| < MUS), 2 (the turning side elsewhere)
K = kc();
[T,Q] = tabof(Q,sg);
lq = 2*log(abs(q)/2);
if T.turn
    Y = yrules('yt',0);
    ct = sg*Q.c0; mu = sg - 4*Q.lam*ct/q^2;
    if abs(mu) < K.MUS
        mode = 1; YS = Y; lqe = 0; lo = K.LG0; hi = max(lq - 2*log(Y.eps),K.LA1); return
    end
    lqe = lq + log(abs(mu));
    YS = srule(K,4*Q.lam*ct/q^2);
    mode = 2; lo = min(lq - YS.ylog(end),lqe - Y.ylog(end)) - 1e-9; hi = max(max(lq,lqe) - 2*log(Y.eps),K.LA1);
    return
end
Y = yrule(Q); YS = Y; mode = 0; mu = 0; lqe = 0;
lo = lq - Y.ylog(end) - 1e-9; hi = lq - 2*log(Y.eps);
end

function [v,Q] = yint(Q,q,sg,der)
% the integral over y, as Im(e^{-i sg pi/4} ...)/pi^1.5; on the turning side the chirp term with the kernel exp(i mu y^2),
% mu = sg - 4 lam ct/q^2, by the same rule in y' = sqrt|mu| y, times |mu|^{-1/2}
K = kc();
[T,lq,mode,Y,YS,mu,lqe,lo,hi,Q] = yplan(Q,q,sg);
T = ensure(Q,T,lo,hi);
Q = settab(Q,T);
switch mode
    case 0, J = yraw(K,T,lq,sg,der,false,Y);
    case 1, J = yraw(K,T,lq,sg,der,false,Y) + yrawA_near(K,T,lq,mu,der,Y);
    otherwise
        if mu >= 0, smu = 1; else, smu = -1; end
        J = yraw(K,T,lq,sg,der,false,YS) + yraw(K,T,lqe,smu,der,true,Y)/sqrt(abs(mu));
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

function tf = unresolved(Q,q)
% has the table of q's side left Psi unresolved beyond UNRESMAX?
K = kc();
if side(q) > 0, T = Q.tabs{1}; else, T = Q.tabs{2}; end
tf = ~isempty(T) && T.unres > K.UNRESMAX;
end

function [v,Q] = handval(Q,q,kind)
% a value the formula does not take (its guard: a table left unresolved beyond UNRESMAX), by the fixed rule: the classical
% (low-rank) engine for a classical design, the general engine's inversion on paths otherwise or where the classical one
% refuses; the warning dfdet:parabola once for each case
Q.neng = Q.neng + 1;
cas = '';
if isempty(Q.vol) && isscalar(Q.c)
    S = ltratio_spec(Q.D,struct('start',Q.start,'g0',Q.g0,'gls',Q.gls)); cas = S.case;
end
if strcmp(Q.start,'fixed'), g0 = Q.g0; else, g0 = 0; end
if kind == 1, md = 'cdf'; else, md = 'pdf'; end
if ~isempty(cas)
    try
        v = ltratio_dist(q,cas,Q.c,struct('c0',Q.c0,'g0',g0,'engine','classical'),md);
        handwarn(Q,'the classical engine',cas);
        return
    catch ME
        if ~(strncmp(ME.identifier,'ltratio:',8) || strncmp(ME.identifier,'dfdet:',6) || strncmp(ME.identifier,'dfx:',4)), rethrow(ME); end
    end
end
o = struct('c0',Q.c0,'start',Q.start,'g0',g0,'gls',Q.gls,'vol',Q.vol);
if kind == 1, v = dfdet_cdf_old(q,Q.D,Q.c,o); else, v = dfdet_pdf_old(q,Q.D,Q.c,o); end
eng = 'the general engine''s inversion on paths';
if strcmp(Q.start,'fixed') && isscalar(Q.c) && Q.c > 0, eng = [eng ' (documented to 3.2e-6 only for a fixed start above the unit root)']; end
handwarn(Q,eng,cas);
end

function handwarn(Q,eng,cas)
persistent seen
if isempty(seen) || isempty(Q), seen = containers.Map('KeyType','char','ValueType','logical'); end
if isempty(Q), return, end
key = [Q.key '|' eng];
if isKey(seen,key), return, end
seen(key) = true;
nm = 'a design'; if isfield(Q.D,'name') && ~isempty(Q.D.name), nm = char(Q.D.name); end
m = sprintf('the t-ratio''s distribution, %s',nm);
if ~isempty(cas), m = [m sprintf(' (case %s)',cas)]; end
m = [m sprintf(', c = %s',mat2str(Q.c))];
if Q.c0 ~= 0, m = [m sprintf(', c0 = %g',Q.c0)]; end
if ~strcmp(Q.start,'zero'), m = [m sprintf(', start = ''%s''',Q.start)]; end
if strcmp(Q.start,'fixed'), m = [m sprintf(', g0 = %g',Q.g0)]; end
m = [m sprintf(': the formula along parabolas leaves its table unresolved here, and values are taken from %s',eng)];
warning('dfdet:parabola','%s',m);
end

function [v,Q] = pcdf(Q,q)
% P(T <= q): the formula; for |q| < QG/2 the Chebyshev series through its values on [-QG, QG]
K = kc();
if isnan(q), v = NaN; return, end
if q == -Inf, v = 0; return, end
if q == Inf, v = 1; return, end
if isscalar(Q.c) && Q.c > K.CP2MAX, [v,Q] = handval(Q,q,1); return, end
if abs(q) < K.QG/2
    if isempty(Q.gap), Q = gapfit(Q); end
    if unresolved(Q,-1) || unresolved(Q,1), [v,Q] = handval(Q,q,1); return, end
    v = clenshaw(Q.gap{1},q/K.QG); return
end
[v,Q] = fcdf(Q,q);
if unresolved(Q,q), [v,Q] = handval(Q,q,1); end
end

function [v,Q] = ppdf(Q,q)
% the density of T at q (as pcdf)
K = kc();
if isnan(q), v = NaN; return, end
if isinf(q), v = 0; return, end
if isscalar(Q.c) && Q.c > K.CP2MAX, [v,Q] = handval(Q,q,2); return, end
if abs(q) < K.QG/2
    if isempty(Q.gap), Q = gapfit(Q); end
    if unresolved(Q,-1) || unresolved(Q,1), [v,Q] = handval(Q,q,2); return, end
    v = clenshaw(Q.gap{2},q/K.QG); return
end
% (numerator of rank one, c0 > 0: the density is infinite at x* = -2 sqrt(lam c0), where the chirp's frequency vanishes)
if Q.c0 > 0 && Q.r == 1 && abs(q + 2*sqrt(Q.lam*Q.c0)) <= 1e-12*abs(q), v = Inf; return, end
[v,Q] = fpdf(Q,q);
if unresolved(Q,q), [v,Q] = handval(Q,q,2); end
end

function [v,Q] = pvals(Q,x,which)
% the values at the points x (which = 1 the distribution function, 2 the density): those of PCDF and PPDF one at a time,
% the points of the formula on the monotone side taken together (the tables they need built first, point by point as the
% calls one at a time build them; then the integrals over y of all of them at once); where a table is left unresolved
% (the guard), the calls one at a time
K = kc();
v = zeros(size(x)); n = numel(x);
if n < 4
    for k = 1:n
        if which == 1, [v(k),Q] = pcdf(Q,x(k)); else, [v(k),Q] = ppdf(Q,x(k)); end
    end
    return
end
fo = isfinite(x) & abs(x) >= K.QG/2;
if which == 2 && Q.c0 > 0 && Q.r == 1, fo = fo & ~(abs(x + 2*sqrt(Q.lam*Q.c0)) <= 1e-12*abs(x)); end
mono = false(size(x)); lq = zeros(size(x));
for k = find(fo(:)).'
    sg = side(x(k));
    [T,lqk,mode,~,~,~,~,lo,hi,Q] = yplan(Q,x(k),sg);
    T = ensure(Q,T,lo,hi); Q = settab(Q,T);
    mono(k) = mode == 0; lq(k) = lqk;
end
if unresolved(Q,-1) || unresolved(Q,1), mono(:) = false; end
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
    if ~(isfinite(xn) && lo < xn && xn < hi), xn = (lo + hi)/2; end
    if abs(xn - x) < tol*max(1,abs(x)) || hi - lo < tol*max(1,abs(x)), x = xn; return, end
    x = xn;
end
end

function v = getf(o,f,d)
if isfield(o,f) && ~isempty(o.(f)), v = o.(f); else, v = d; end
end
