function [P,err] = power_envelope(c,cas,opts)
%POWER_ENVELOPE  The asymptotic power envelope of Elliott, Rothenberg and Stock (1996).
%
%   P = POWER_ENVELOPE(c,cas,opts) is the power at c (an array) of the point-optimal level-alpha test against c
%   itself (opts.alpha, default 0.05), the envelope of all tests of the unit root, zero start, no drift: case 'DK'
%   (no deterministic terms; also the constant case, case 'DU', where the point-optimal test uses the GLS-demeaned
%   data and the envelope is the same curve) and case 'DG' (the trend case, the point-optimal test against c with the
%   data GLS-detrended at c).  The test against cbar rejects for small U - aV (LTRATIO_LINCDF), a = cbar/2 in case
%   'DK' and a = cbar^2/(2 (cbar - 1)) in case 'DG' (where the limit of the invariant statistic of Elliott,
%   Rothenberg and Stock is cbar^2 V + (1 - cbar) J(1)^2, J(1)^2 = 2U + 1): its critical value is the
%   alpha-quantile at c = 0 (bisection on [-50, 50] to 1e-9) and the envelope its power at cbar = c; alpha for
%   c >= 0.  To about 1e-10; about 0.09 s per value in case DK, 0.14 s in case DG (one thread, November 2026; the
%   default in case DK, the single inversion of Bao and Kan, 0.02 s).  Near c = 0, where a is small and the
%   inversion of Gil-Pelaez is not trusted (TR_GILPELAEZ), the critical value and the power come from the
%   conditional integral (TR_LINEXACT), the critical value by bisection in x = b + 1/2 to 1e-12 of the scale
%   s = E(U + 1/2) + |a| E V of U + 1/2 - aV (in case DG detrended at cbar = c the law of U + 1/2 shrinks like c^4,
%   so that a tolerance in b of 1e-9 does not resolve it).  As power_envelope of
%   julia/DFExact.jl (the data of the companion paper's figures of local power and of the weighted-average-power test).
%
%   In case DK (and DU) the default (opts.method 'auto' with opts.engine 'auto') for c <= -1e-4 computes both by the
%   single inversion of the joint characteristic function along the ray of the half-plane, the method of Yong Bao and
%   Raymond Kan, "Exact Finite-Sample Distribution and Moments of the Least Squares Estimator in First-Order
%   Autoregressions: O(1) Algorithms" (KAN_CORE), the critical value by regula falsi to 1e-12; opts.tol (1e-12) is the
%   tolerance of each inversion, [P,err] = POWER_ENVELOPE(...) returns the sum of the two estimates, and the warning
%   ltratio:inversion names the points at which that exceeds the tolerance.  opts.method = 'inversion' forces it,
%   opts.method = 'engine' (and case DG, opts.engine 'classical' or 'general', the options N, umax) is the computation
%   above (err NaN); opts.verified = true recomputes by it the values whose estimate exceeds the tolerance.
%
%   POWER_ENVELOPE(c,dfdet_weight_first(D),struct('start','stationary')) is the envelope under a stationary start
%   (PT_ENVELOPE; Elliott, 1999).
%
%   Example: power_envelope(-7,'DK')    % 0.4994: at cbar = -7 the envelope has power one half
%
%   See also LTRATIO_LINCDF, LTRATIO_CDF, COEF_CDF.
if nargin < 2 || isempty(cas), cas = 'DK'; end
if nargin < 3 || isempty(opts), opts = struct; end
if isstruct(cas) && isfield(cas,'detrend') && strcmp(cas.detrend,'weighted')
    % (the point-optimal test with the first observation weighted, which takes the start: PT_ENVELOPE)
    if isfield(opts,'engine') && strcmpi(char(opts.engine),'classical'), error('ltratio:args','power_envelope: engine = ''classical'': the envelope of the classical programs has the cases DK (DU) and DG only.'); end
    if isfield(opts,'engine'), opts = rmfield(opts,'engine'); end
    P = pt_envelope(c,cas,opts); err = NaN(size(c)); return
end
ltratio_route('case',cas,opts); ltratio_route('nostart','power_envelope',cas,opts);
if ~(ischar(cas) || isstring(cas))
    % (the envelope is that of the zero start, with its own detrending: a start, g0 or gls was dropped without notice)
    if (isfield(opts,'g0') && ~isempty(opts.g0) && opts.g0 ~= 0) || (isfield(opts,'start') && ~isempty(opts.start) && ~strcmpi(char(opts.start),'zero')) || (isfield(opts,'gls') && ~isempty(opts.gls))
        error('ltratio:args','power_envelope: the envelope is that of the zero start with its own detrending (no opts.start, opts.g0, opts.gls).');
    end
end
if ltratio_croute('use',cas,opts,{'alpha','tol'},true), [P,err] = ltratio_croute('envelope',c,cas,opts); return, end   % (the C router)
m = kan_route('method',opts,'power_envelope',false);
[engine,oc] = ltratio_route('engine',opts);
err = NaN(size(c));
if strcmp(m,'inversion') && strcmp(engine,'general'), error('ltratio:args','power_envelope: opts.method = ''inversion'' (the single inversion of Bao and Kan) does not apply with engine = ''general''.'); end
oi = oc; oc = rmf(rmf(oc,'method'),'tol');
alpha = 0.05; if isfield(opts,'alpha') && ~isempty(opts.alpha), alpha = opts.alpha; end
if ~(ischar(cas) || isstring(cas))
    % a design: dfdet_trend(-1) and dfdet_trend(0) the case DK, dfdet_trend(1) the case DG, any other the envelope of the
    % general construction (PT_ENVELOPE)
    D = cas; cs = '';
    for p = -1:1
        T = dfdet_trend(p);
        if isequal(D.br,T.br) && numel(D.C) == 1 && isequal(size(D.C{1}),size(T.C{1})) && isequal(D.C{1},T.C{1}) && ~D.loc && strcmp(D.detrend,'onestep')
            if p < 1, cs = 'DK'; else, cs = 'DG'; end
        end
    end
    if ~isempty(cs), oi.engine = engine; [P,err] = power_envelope(c,cs,oi); return, end
    if strcmp(engine,'classical'), error('ltratio:args','power_envelope: engine = ''classical'': the envelope of the classical programs has the cases DK (DU) and DG only.'); end
    if strcmp(m,'inversion'), error('ltratio:args','power_envelope: opts.method = ''inversion'' applies to case DK (DU); the envelope of another design is PT_ENVELOPE (by default by the single inversion too).'); end
    P = pt_envelope(c,D,struct('alpha',alpha)); return
end
cas = upper(char(cas)); if strcmp(cas,'DU'), cas = 'DK'; end
if strcmp(m,'inversion') && strcmp(cas,'DG'), error('ltratio:args','power_envelope: opts.method = ''inversion'' applies to case DK (DU), not to case DG.'); end
if strcmp(cas,'DK') && kan_route('take','power_envelope',m,engine,'DK',0,kan_route('plain',oi,{'alpha'}))
    % the single inversion of Bao and Kan for c <= -1e-4 (all c with opts.method = 'inversion'), the engines at the others
    if ~(isnumeric(alpha) && isscalar(alpha) && alpha > 0 && alpha < 1), error('ltratio:args','power_envelope: the level opts.alpha must lie in (0, 1).'); end
    tol = kan_route('tol',opts,1e-12);
    ok = false(size(c)); for k = 1:numel(c), ok(k) = strcmp(m,'inversion') || kan_core('envelope_ok',c(k)); end
    P = zeros(size(c));
    for k = find(ok(:))', [P(k),err(k)] = kan_core('envelope1',c(k),alpha,tol); end
    if any(~ok(:)), P(~ok) = power_envelope(c(~ok),'DK',struct('alpha',alpha,'method','engine')); end
    if isfield(opts,'verified') && ~isempty(opts.verified) && logical(opts.verified)
        bad = ok & ~(err <= tol);
        if any(bad(:)), P(bad) = power_envelope(c(bad),'DK',struct('alpha',alpha,'method','engine')); end
    else
        kan_route('warn','power_envelope',err(ok),tol);
    end
    return
end
if any(strcmp(cas,{'DK','DG'})) && ~strcmp(engine,'classical') && (strcmp(engine,'general') || isempty(setdiff(fieldnames(oc),{'alpha'})))
    if strcmp(cas,'DK'), S = struct('D',dfdet_trend(-1),'start','zero','g0',0,'gls',[],'case','DK');
    else, S = struct('D',dfdet_trend(1),'start','zero','g0',0,'gls',[],'case','DG'); end
    gen = false(size(c));
    for k = 1:numel(c), gen(k) = strcmp(engine,'general') || ltratio_engine('envelope',S,c(k),0,0); end
    if any(gen(:))
        P = zeros(size(c));
        P(gen) = dfdet_power_envelope(c(gen),S.D,struct('alpha',alpha));
        if any(~gen(:)), P(~gen) = power_envelope(c(~gen),cas,setfield(oc,'engine','classical')); end %#ok<SFLD>
        return
    end
end
opts = oc; if isfield(opts,'engine'), opts = rmfield(opts,'engine'); end
if isfield(opts,'verified'), opts = rmfield(opts,'verified'); end
if ~any(strcmp(cas,{'DK','DG'})), error('ltratio:args','power_envelope: the case must be DK (or DU) or DG.'); end
alpha = 0.05; if isfield(opts,'alpha') && ~isempty(opts.alpha), alpha = opts.alpha; end
if ~(isnumeric(alpha) && isscalar(alpha) && alpha > 0 && alpha < 1), error('ltratio:args','power_envelope: the level opts.alpha must lie in (0, 1).'); end
P = zeros(size(c));
for k = 1:numel(c)
    if isnan(c(k)), P(k) = NaN; continue, end          % (NaN at NaN, as the C engine)
    if ~(c(k) < 0), P(k) = alpha; continue, end
    if c(k) == -Inf, P(k) = 1; continue, end           % (the limit; the bisection found no sign change)
    if strcmp(cas,'DK'), a = c(k)/2; else, a = c(k)^2/(2*(c(k) - 1)); end   % the point-optimal weight
    o = opts; o.cbar = c(k);
    [~,phi0] = tr_gilpelaez(0,a,cas,0,o);
    if isempty(phi0), tail = gptail(a,cas,o); else, tail = max(abs(phi0(end-100:end))); end
    if ~(tail <= 5e-9)
        % near c = 0: the conditional integral
        if isempty(phi0)                               % (the C engine, through the drop-in TR_GILPELAEZ of c/mex)
            P(k) = ltratio_mex('envelope',c(k),1 + 3*strcmp(cas,'DG'),alpha,[getf(o,'N',NaN) getf(o,'umax',NaN)]);
        else
            P(k) = tr_linexact(lin_quantile_x(alpha,a,cas,o),a,cas,c(k),o,true);
        end
        continue
    end
    b = ltratio_bisect(@(b) tr_gilpelaez(b,a,cas,0,o,phi0) - alpha,-50,50,1e-9);
    P(k) = tr_gilpelaez(b,a,cas,c(k),o);
end
end

function x = lin_quantile_x(p,a,cas,o)
% x = b + 1/2 with P(U - aV <= b) = p at c = 0 by the conditional integral (lin_quantile_x of julia/DFExact.jl)
if strcmp(cas,'DK'), kap = 1; ev = 0.5; else, [~,L] = tr_lincond([],a,'DG',0,o.cbar); kap = L.kap; ev = L.ev; end
s = 1/(2*kap) + abs(a)*ev;
F = @(x) tr_linexact(x,a,cas,0,o,true) - p;
lo = -s; if a < 0, lo = 0; end
hi = s;
for it = 1:200, if F(hi) >= 0, break, end, hi = hi*2; end
for it = 1:200, if a < 0 || F(lo) <= 0, break, end, lo = lo*2; end
x = ltratio_bisect(F,lo,hi,1e-12*s);
end

function m = gptail(a,cas,o)
% max |phi| of U - aV at c = 0 on the last 101 points of the grid of TR_GILPELAEZ (the test of its trust)
N = getf(o,'N',60000); umax = getf(o,'umax',4000); h = asinh(umax)/N; u = sinh((N-100:N)'*h);
if strcmp(cas,'DK')
    S = 1i*u; T = -a*1i*u; mu = sqrt(-2*T);
    q = -expm1(-2*mu)./mu; sm = abs(mu) < 1e-6; q(sm) = 2 - 2*mu(sm);
    br = (1 + exp(-2*mu)) - S.*q;
    m = max(exp(-(real(mu) - log(2) + log(abs(br)))/2));
else
    s = 1i*u; [lch,D,s1] = gls_parts(-a*s,0,o.cbar);
    m = max(abs(exp(lch).*D).^(-0.5).*abs(1 - s./s1).^(-0.5));
end
end
function v = getf(o,f,d), if isfield(o,f) && ~isempty(o.(f)), v = double(o.(f)); else, v = d; end, end
function o = rmf(o,f), if isfield(o,f), o = rmfield(o,f); end, end
