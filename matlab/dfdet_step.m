function varargout = dfdet_step(op,varargin)
%DFDET_STEP  Volatility and persistence regimes at a cost linear in their number: the transform by two sweeps.
%
%   The volatility model of DFDET_VOL carries the value of the path at every
%   regime date as a functional, and one evaluation of its transform costs the
%   cube of the number of regimes.  The model here (StepModel of
%   src/DFDet_step.jl of DFLimit.jl, the same as c/dfl_det_step.c) has the
%   design's own functionals only, ell = (J(1), J at the jumps of the trend
%   functions, z = int g J, and J(0) with a normal start), and the law of the
%   path enters through the linear system of the lead paper (the differential
%   equation of its section on the joint moment generating function):
%   u' = [c omega^2; -2t -c] u in u = (psi, chi) exp(int c), with constant
%   coefficients on every regime, so that a step of length x is the transfer
%   matrix cosh(theta x) I + sinh(theta x)/theta [c omega^2; -2t -c],
%   theta^2 = c^2 - 2 t omega^2.  Psi, the first component of the solution
%   from (1, b_1) at r = 1 (backward), and F, that of the solution from
%   (v0, 1) at r = 0 (forward), have the constant Wronskian W, and the
%   covariance kernel of the reference law is the Green's function
%   F(r) Psi(u)/W (r <= u); with the running integrals H_j = int_0^a g_j F and
%   T_j = int_a^1 g_j Psi the covariances of ell are F(a) Psi(b)/W,
%   {Psi(a) H_j(a) + F(a) T_j(a)}/W and (1/W) int (g_i H_j + g_j H_i) Psi, and
%   D(s,t) = e^{int c} W det{I - 2 (s A + t B - b_1/2 E_11) Sigma}.  One
%   evaluation is a backward and a forward sweep over the regimes (cut at the
%   breaks of the design, and into sub-steps with |theta| h <= 1 far out on
%   the contour), both solutions carried with a logarithmic scale, with
%   Gauss-Legendre rules of 8 nodes on a sub-step and, nested, for the
%   integrals inside it: the recursions are loops over the sub-steps, the
%   quadratures are evaluated at all the nodes of all the sub-steps at once.
%   The outer contour, the inner integrals, the rules and the checked
%   computation are those of the engine (DFDET_CPATH, DFDET_CONTOUR, as for
%   the volatility model).
%
%   n = DFDET_STEP('min'): the number of regimes from which DFDET_VOL 'args'
%   (and so DFDET_CDF, DFDET_PDF, DFDET_ICDF and LTRATIO_CDF, LTRATIO_PDF,
%   LTRATIO_ICDF with opts.vol) takes this model (6, STEP_MIN of DFLimit.jl);
%   DFDET_STEP('min',n) sets it (Inf turns the route off, 2 takes it for
%   every path; the seasonal statistics keep the model of DFDET_VOL).
%   VM = DFDET_STEP('model',D,V,cr,start,gls): the model of the design D (with
%   DFDET_DETREND_FIRST the statistic that detrends first) for the volatility
%   path V (VOLPATH) at the c of its regimes cr, start 'zero' or 'stationary'
%   (a normal start with the stationary variance of the first regime,
%   om_1^2/(-2 c_1)), gls = cbar for GLS detrending ([]: least squares), cached:
%   the fields of a volatility model that the outer contour reads (vm, start,
%   r, rp, rm, a, key, Mi) and the steps (L, om2, c, the piece pc of the
%   design, the left end r0, the number jidx of the jump date there), the
%   matrices A, B, Lx, Dv and the integral C1 of c.
%   [S,lw,b1] = DFDET_STEP('sweeps',VM,t,lit): the two sweeps at t: Sigma,
%   the logarithm of the Wronskian (psi normalized to one at r = 1) and the
%   terminal value b_1 (lit = true: b_1 = 0, the statement of the paper; D does
%   not depend on it).  DFDET_MGF takes the model and gives log D_V(t) and the
%   reciprocal roots from them.
%   d = DFDET_STEP('dval',VM,s,t,lit): D(s,t).
%   [ts,mult] = DFDET_STEP('tstar',VM): t_*, the first zero of D_V(t), by a
%   scan from zero (steps of 0.05, then of 2% of t) that stops at the first
%   value that is not positive (bisection) or that exceeds the one before (the
%   golden section over the last two steps, then bisection, or a double zero).
%
%   Measured against the model of DFDET_VOL (November 2026, the cases of
%   ext_test): the distribution function within 1e-11 and the 5% point within
%   1e-8 at 18 regimes.
%
%   See also DFDET_VOL, VOLPATH, VARIANCE_PROFILE, DFDET_MGF.
switch op
    case 'min', varargout = {step_min(varargin{:})};
    case 'model', varargout = {step_model(varargin{:})};
    case 'sweeps', [a,b,c] = step_sweeps(varargin{:}); varargout = {a,b,c};
    case 'dval', varargout = {step_dval(varargin{:})};
    case 'tstar', [a,b] = step_tstar(varargin{:}); varargout = {a,b};
    otherwise, error('dfdet:args','dfdet_step: unknown operation %s.',op);
end
end

function n = step_min(v)
% (STEP_MIN of DFDet_step.jl: the smallest number of regimes at which a first value was faster by two sweeps in each of six
% cases there, 1.4 to 2 times at 6 regimes, 15 to 22 times at 16 and 100 to 160 times at 32)
persistent N
if isempty(N), N = 6; end
if nargin > 0
    if ~(isnumeric(v) && isscalar(v) && isreal(v) && v >= 2 && (v == round(v) || isinf(v))), error('dfdet:args','dfdet_step: the threshold must be an integer of at least 2, or Inf (the transform by two sweeps off).'); end
    N = double(v);
end
n = N;
end

function VM = step_model(D,V,cr,start,gls)
if nargin < 4 || isempty(start), start = 'zero'; end
if nargin < 5, gls = []; end
start = lower(char(start));
if ~any(strcmp(start,{'zero','stationary'})), error('dfdet:args','dfdet_step: the start must be ''zero'' or ''stationary''.'); end
cr = double(cr(:).');
if isempty(gls), gk = 'NaN'; else, gls = double(gls); gk = sprintf('%.17g',gls); end
key = sprintf('%s|step%s|%s|%s|%s|%s',dfdet_key(D),sprintf('%.17g,',V.lam),sprintf('%.17g,',V.om),sprintf('%.17g,',cr),start,gk);
VM = dfdet_cache('get','volmodel',key);
if ~isempty(VM), return, end
% the engine's model of the design as given with the start (DFDET_STARTMODEL refuses a start with GLS detrending or with the
% statistic that detrends first; the model of the stationary start does not depend on c)
Mi = dfdet_startmodel(D,-1,start,0,gls);
P = Mi.P;
% the steps: the regime boundaries and the breaks of the prepared design (a break within 1e-12 of a boundary is that boundary)
bd = V.lam;
for x = P.br, if ~any(abs(bd - x) < 1e-12), bd(end+1) = x; end, end %#ok<AGROW>
bd = sort(bd); n = numel(bd) - 1;
L = diff(bd); om2 = zeros(1,n); c = zeros(1,n); pc = zeros(1,n); jidx = zeros(1,n);
for i = 1:n
    mid = (bd(i) + bd(i+1))/2;
    j = 1; while j < numel(P.br) - 1 && mid > P.br(j+1), j = j + 1; end
    rg = 1; while rg < numel(V.om) && mid > V.lam(rg+1), rg = rg + 1; end
    om2(i) = V.om(rg)^2; c(i) = cr(rg); pc(i) = j;
    q = find(abs(P.jl - bd(i)) < 1e-12,1); if ~isempty(q), jidx(i) = q; end
end
C1 = sum(c.*L);
N = P.N; A = P.A; B = P.B; Lx = P.L; Dv = P.Dv(:); r = P.r; rp = P.rp; rm = P.rm; v0 = 0;
if strcmp(Mi.start,'stationary')
    % a normal start: J(0) the last functional, the matrices of the engine's stationary start (DFDET_MODEL)
    v0 = om2(1)/(-2*c(1));
    if ~(isfinite(v0) && v0 > 0), error('dfdet:args','dfdet_step: the stationary start of the first regime needs c < 0 there'); end
    N = P.N + 1;
    Ax = zeros(N); Bx = zeros(N);
    Ax(1:P.N,1:P.N) = P.A; Bx(1:P.N,1:P.N) = P.B;
    Ax(1:P.N,N) = P.b/2; Ax(N,1:P.N) = P.b'/2; Ax(N,N) = -0.5;
    [U,E] = eig((Ax + Ax')/2); [ev,ix] = sort(diag(E)); U = U(:,ix);
    keep = abs(ev) > 1e-10*max(abs(ev));
    Dv = ev(keep); Lx = U(:,keep); A = Ax; B = Bx;
    if ~(numel(Dv) == Mi.r && nnz(Dv > 0) == Mi.rp && nnz(Dv < 0) == Mi.rm)
        error('dfdet:internal','dfdet_step: internal error: the inertia of the numerator with the start differs from that of the engine''s model');
    end
    r = Mi.r; rp = Mi.rp; rm = Mi.rm;
end
VM = struct('vm',true,'step',true,'P',P,'Mi',Mi,'lam',V.lam,'om',V.om,'cr',cr,'np',n,'L',L,'om2',om2,'c',c,'pc',pc,'r0',bd(1:n), ...
    'jidx',jidx,'Ne',P.N,'N',N,'A',A,'B',B,'Lx',Lx,'Dv',Dv,'r',r,'rp',rp,'rm',rm,'start',Mi.start,'g0',0,'v0',v0,'a',Mi.a,'C1',C1,'key',key);
dfdet_cache('put','volmodel',key,VM);
end

function [S,lw,b1] = step_sweeps(VM,t,lit)
% the two sweeps at t (step_parts! of DFDet_step.jl)
if nargin < 3, lit = false; end
P = VM.P; p = P.p; iz0 = 1 + P.nj; N = VM.N;
[z,w] = glrule(8); z = z(:); w = w(:); nq = numel(z);
% the sub-steps: the steps cut so that |theta| h <= 1
th = sqrt(complex(VM.c.^2 - 2*real(t)*VM.om2,-(2*imag(t)*VM.om2)));
ns = max(1,ceil(abs(th).*VM.L/1.0)); h = VM.L./ns;
K = sum(ns); first = cumsum([1 ns(1:end-1)]);
cs = repelem(VM.c,ns); ws = repelem(VM.om2,ns); hs = repelem(h,ns); ths = repelem(th,ns); pcs = repelem(VM.pc,ns);
m0 = (1:K) - repelem(first,ns);                         % (the sub-step within its step, from 0)
rs = repelem(VM.r0,ns) + m0.*hs;
js = zeros(1,K); js(first) = VM.jidx;
small = abs(ths) < 1e-8; ith = 1./ths; ith(small) = 0;
% (the terminal value: complex, of the size of the reference process's at the average variance one; not the last regime's
% own -(c + theta)/omega^2, which a last regime of negligible variance would send to infinity)
cn = VM.c(end);
if lit, b1 = 0; else, b1 = -(1 + 0.5i)*(cn + sqrt(complex(cn^2 - 2*real(t),-2*imag(t)))); end
% the transfer step of every sub-step
[chh,shh] = cs_(ths,ith,small,hs);
% backward: Psi at the left end of every sub-step, with its scale; pR, fR its two terms at the right end
pb = complex(zeros(1,K)); xb = pb; pR = pb; fR = pb; Lb = zeros(1,K); scb = zeros(1,K);
pp = complex(1); x = complex(b1); Lc = 0; t2 = -2*t;
for k = K:-1:1
    ck = cs(k); fb = ck*pp + ws(k)*x;
    pR(k) = pp; fR(k) = fb;
    pn = chh(k)*pp - shh(k)*fb; xn = chh(k)*x - shh(k)*(t2*pp - ck*x);
    sc = max(abs(pn),abs(xn)); pp = pn/sc; x = xn/sc; Lc = Lc + log(sc);
    pb(k) = pp; xb(k) = x; Lb(k) = Lc; scb(k) = sc;
end
L0 = Lb(1); Wr = pb(1) - VM.v0*xb(1);                  % the Wronskian is e^{L0} Wr
% forward: F at the left end of every sub-step, with its scale
pfL = complex(zeros(1,K)); ffL = pfL; aL = zeros(1,K); scf = zeros(1,K);
pf = complex(VM.v0); xf = complex(1); a = 0;
for k = 1:K
    ck = cs(k); ff = ck*pf + ws(k)*xf;
    pfL(k) = pf; ffL(k) = ff; aL(k) = a;
    pn = chh(k)*pf + shh(k)*ff; xn = chh(k)*xf + shh(k)*(t2*pf - ck*xf);
    sc = max(abs(pn),abs(xn)); pf = pn/sc; xf = xn/sc; a = a + log(sc); scf(k) = sc;
end
S = complex(zeros(N));
Tb = complex(zeros(max(p,1),K)); Hk = Tb; Hend = complex(zeros(max(p,1),1));
if p > 0
    % the tails T_j: the integrals of g Psi over each sub-step (all nodes at once), then the recursion with the scale
    Y = z*hs;                                            % nq x K: the distances from the right end
    [CH,SHC] = cs_(repmat(ths,nq,1),repmat(ith,nq,1),repmat(small,nq,1),Y);
    Vb = (w*hs).*(CH.*pR - SHC.*fR);
    Gb = gbasis(P,pcs,(rs + hs) - Y);                    % p x nq x K
    dT = reshape(sum(Gb.*reshape(Vb,1,nq,K),2),p,K);
    T = complex(zeros(p,1));
    for k = K:-1:1, T = (T + dT(:,k))/scb(k); Tb(:,k) = T; end
    % the running integrals H_j: int_0^xq g F at xq = h z_q and xq = h (the nested rule), then the recursion with the scale
    XQ = [z*hs; hs];                                     % (nq + 1) x K
    XM = reshape(z,nq,1,1).*reshape(XQ,1,nq + 1,K);      % nq x (nq + 1) x K
    TH = repmat(reshape(ths,1,1,K),nq,nq + 1); ITH = repmat(reshape(ith,1,1,K),nq,nq + 1); SM = repmat(reshape(small,1,1,K),nq,nq + 1);
    [CM,SM2] = cs_(TH,ITH,SM,XM);
    V1 = reshape(w,nq,1,1).*reshape(XQ,1,nq + 1,K).*(CM.*reshape(pfL,1,1,K) + SM2.*reshape(ffL,1,1,K));
    G1 = gbasis(P,pcs,reshape(rs,1,1,K) + XM);           % p x (nq (nq + 1)) x K
    I1 = reshape(sum(reshape(G1,p,nq,nq + 1,K).*reshape(V1,1,nq,nq + 1,K),2),p,nq + 1,K);
    H = complex(zeros(p,1));
    for k = 1:K, Hk(:,k) = H; H = (H + I1(:,nq + 1,k))/scf(k); end
    Hend = H;
    % Cov{z_i, z_j} = (1/W) int (g_i H_j + g_j H_i) Psi at the nodes of every sub-step
    fac = exp(aL + Lb - L0)/Wr;
    fbk = cs.*pb + ws.*xb;
    XN = z*hs;
    [CQ,SQ] = cs_(repmat(ths,nq,1),repmat(ith,nq,1),repmat(small,nq,1),XN);
    WT = (w*hs).*fac.*(CQ.*pb + SQ.*fbk);                % nq x K
    GQ = reshape(gbasis(P,pcs,rs + XN),p,nq*K);
    HI = reshape(reshape(Hk,p,1,K) + I1(:,1:nq,:),p,nq*K);
    Az = (GQ.*reshape(WT,1,nq*K))*HI.';
    S(iz0+1:iz0+p,iz0+1:iz0+p) = Az + Az.';
end
% the point functionals met by the forward sweep (J(0) with a normal start, J at the jump dates): their covariances with the
% earlier points, with themselves and with z (step_point!)
pts = zeros(0,1); if strcmp(VM.start,'stationary'), pts = 1; end
pts = [pts; find(js > 0).'];
pa = zeros(numel(pts),1); pfv = complex(pa); pidx = pa;
for m = 1:numel(pts)
    k = pts(m);
    if m == 1 && strcmp(VM.start,'stationary'), idx = N; else, idx = 1 + js(k); end
    pa(m) = aL(k); pfv(m) = pfL(k); pidx(m) = idx;
    for q = 1:m, S(pidx(q),idx) = exp(pa(q) + Lb(k) - L0)*pfv(q)*pb(k)/Wr; end
    if p > 0, S(idx,iz0+1:iz0+p) = (exp(aL(k) + Lb(k) - L0)/Wr)*(pb(k)*Hk(:,k) + pfL(k)*Tb(:,k)).'; end
end
% the point r = 1: Psi(1) = 1, T(1) = 0
e1 = exp(a - L0)/Wr;
for m = 1:numel(pts), S(pidx(m),1) = exp(pa(m) - L0)*pfv(m)/Wr; end
S(1,1) = e1*pf;
if p > 0, S(1,iz0+1:iz0+p) = e1*Hend.'; end
% (each pair was written on one side of the diagonal)
U = triu(S); Lo = triu(S.'); nz = U ~= 0; U(~nz) = Lo(~nz);
S = U + triu(U,1).';
lw = L0 + log(Wr);
end

function [ch,shc] = cs_(th,ith,small,x)
% cosh(theta x) and sinh(theta x)/theta (x itself for |theta| < 1e-8), elementwise
ch = cosh(th.*x); shc = sinh(th.*x).*ith;
shc(small) = x(small);
end

function G = gbasis(P,pcs,R)
% the basis functions g_1..g_p of the prepared design at the points R (s x ... x K, the last dimension the sub-steps, on the
% pieces pcs): p x s x K
sz = size(R); K = sz(end); s = numel(R)/K; p = P.p;
R = reshape(R,s,K); G = zeros(p,s,K);
for j = unique(pcs)
    sel = pcs == j; Rj = R(:,sel);
    V = dfdet_peval(P.g{j},Rj(:) - P.off(j));            % (s nsel) x p
    G(:,:,sel) = reshape(V.',p,s,nnz(sel));
end
end

function d = step_dval(VM,s,t,lit)
if nargin < 4, lit = false; end
[S,lw,b1] = step_sweeps(VM,complex(t),lit);
Q = s*VM.A + t*VM.B; Q(1,1) = Q(1,1) - b1/2;
d = exp(lw + VM.C1)*det(eye(VM.N) - 2*(Q*S));
end

function [ts,mult] = step_tstar(VM)
% (tstar of a StepModel: D_V(t) = prod_k (1 - 2 t lambda_k), lambda_k >= 0, falls from one to zero on [0, t_*])
f = @(t) real(exp(ldv(VM,t)));
tpp = 0; tprev = 0; fprev = 1; t = 0.05;
while t < 1e7
    ft = f(t);
    if ft <= 0, ts = bisect(f,tprev,t); mult = 1; return, end
    if ft > fprev
        tm = golden(f,tpp,t);
        if f(tm) < 0, ts = bisect(f,tpp,tm); mult = 1; else, ts = tm; mult = 2; end
        return
    end
    tpp = tprev; tprev = t; fprev = ft; t = t + max(0.05,0.02*t);
end
error('dfdet:tstar','tstar: no zero of D_V of the model by two sweeps below 1e7');
end
function l = ldv(VM,t)
[~,l] = dfdet_mgf(VM,0,complex(t),true);
end
function m = bisect(f,a,b)
for it = 1:100
    mid = (a + b)/2;
    if f(mid) > 0, a = mid; else, b = mid; end
    if b - a < 1e-13*b, break, end
end
m = (a + b)/2;
end
function m = golden(f,a,b)
g = (sqrt(5) - 1)/2;
x1 = b - g*(b - a); x2 = a + g*(b - a); f1 = f(x1); f2 = f(x2);
for it = 1:80
    if f1 < f2
        b = x2; x2 = x1; f2 = f1; x1 = b - g*(b - a); f1 = f(x1);
    else
        a = x1; x1 = x2; f1 = f2; x2 = a + g*(b - a); f2 = f(x2);
    end
end
m = (a + b)/2;
end
