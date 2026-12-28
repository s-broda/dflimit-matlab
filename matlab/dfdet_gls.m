function varargout = dfdet_gls(op,varargin)
%DFDET_GLS  GLS detrending: the directions and matrices, the trend functions at the origin, and the starts that are not zero.
%
%   With delta = Z' d the trend functions whose coefficients are estimated at
%   the rate that matters, psi = delta' - cbar delta, the functionals ell of
%   the path J (DFDET_PREP) and eta = int psi (dJ - cbar J dr) = H ell, the
%   GLS-detrended path is J_g = J - delta' Psi^{-1} eta (Elliott, Rothenberg
%   and Stock); the matrices of U_g + 1/2 and V_g - int J^2 in ell follow.
%
%   q = DFDET_GLS('parts',D,cbar): the directions and matrices: k directions
%   (0: none is estimated), the basis g of span{delta, delta''} on the
%   pieces, the dates jl at which delta' jumps, H, Psi, Phid, Gd, delta1 =
%   delta(1), delta0 = delta(0), Cd1 the coefficients of delta'.  With the
%   first observation weighted by (1 - abar^2)^{1/2} (DFDET_WEIGHT_FIRST;
%   Elliott, 1999) that observation is of the order of the others together, so
%   that the directions are not restricted to d(0)' b = 0, Psi = int psi psi'
%   - 2 cbar delta(0) delta(0)', and eta gains the column hx = -(delta'(0) +
%   cbar delta(0)) of J(0).
%   [A,B] = DFDET_GLS('ab',q,H,a0): A = (a1 a1' - a0 a0')/2, a1 = e_1 - H'
%   Psi^{-1} delta(1), and B, for eta = H ell (a0 = []: without a0).
%   [how,F] = DFDET_GLS('origin',D): how the trend functions meet a start:
%   'absorbed', a continuous function delta_0 of the span is one at the origin
%   (an intercept is the main instance; F its coefficients on the pieces, one
%   column); 'none', all of them vanish at the origin; 'underived', some do
%   not, but every continuous function of the span vanishes there (a level
%   that is present only before a break).
%   M = DFDET_GLS('stationary',P), M = DFDET_GLS('fixed',P): the matrices of
%   the model of the prepared design P with that start (DFDET_MODEL), [] where
%   the matrices of least squares detrending with b = 0 hold.  Where delta_0
%   absorbs the start the limit is that of the zero start at the path J -
%   J(0) delta_0; for trend functions that vanish at the origin the path is
%   J itself and J_g(0) = J(0); in the third case an error.  M has the fields
%   P (with delta_0 in the span of its basis), A, B and, for a fixed start,
%   yb, bq, cq: with zeta = ell + J(0) yb the denominator is int J^2 + ell' B
%   ell + J(0) bq' zeta + J(0)^2 cq.  With the first observation weighted the
%   stationary start has the matrices of 'ab' with H and a0 for (ell, J(0)),
%   for any design, and a fixed start is refused.
%
%   See also DFDET_PREP, DFDET_MODEL, DFDET_WEIGHT_FIRST.
switch op
    case 'parts', varargout = {parts(varargin{:})};
    case 'ab', [a,b] = gls_ab(varargin{:}); varargout = {a,b};
    case 'origin', [a,b] = origin(varargin{:}); varargout = {a,b};
    case 'stationary', varargout = {stat_model(varargin{:})};
    case 'fixed', varargout = {fixed_model(varargin{:})};
    otherwise, error('dfdet:args','dfdet_gls: unknown operation %s.',op);
end
end

function q = parts(D,cbar)
% (gls_parts of DFDet.jl)
if ~(isnumeric(cbar) && isscalar(cbar) && isreal(cbar) && cbar < 0 && isfinite(cbar)), error('dfdet:args','GLS detrending needs cbar < 0 (a finite number).'); end
if strcmp(D.detrend,'first'), error('dfdet:args','%s',dfdet_msg('first_gls')); end
weighted = strcmp(D.detrend,'weighted');
np = numel(D.br) - 1; br = D.br; off = offs(D);
[~,Dl] = dfdet_jumps(D);
if weighted, Z = nullsp(Dl,size(D.C{1},2)); else, Z = nullsp([dval(D,0).'; Dl],size(D.C{1},2)); end
k = size(Z,2);
if k == 0, q = struct('weighted',weighted,'k',0); return, end
Cd = cell(1,np); Cd1 = Cd; Cd2 = Cd; Cps = Cd;
for j = 1:np, Cd{j} = D.C{j}*Z; Cd1{j} = dcoef(Cd{j}); Cd2{j} = dcoef(Cd1{j}); Cps{j} = Cd1{j} - cbar*Cd{j}; end
ev = @(Cs,j,r) dfdet_peval(Cs{j},r - off(j)).';
Psi = dfdet_gram(Cps,br,D.loc);
Gd = dfdet_gram(Cd,br,D.loc);
psi1 = ev(Cd1,np,1) - cbar*ev(Cd,np,1); delta1 = ev(Cd,np,1); delta0 = ev(Cd,1,0);
if weighted, Psi = Psi - 2*cbar*(delta0*delta0'); end
% the jumps of delta' (slope breaks); delta itself is continuous
jl = zeros(1,0); vs = zeros(k,0);
for j = 1:np-1
    lam = br(j+1);
    dd = ev(Cd,j + 1,lam) - ev(Cd,j,lam);
    if ~(max(abs(dd)) < 1e-5*max(1,max(abs(ev(Cd,j,lam))))), error('dfdet:prep','dfdet_prep: delta not continuous at %g.',lam); end
    s1 = ev(Cd1,j + 1,lam) - ev(Cd1,j,lam);
    if max(abs(s1)) > 1e-12, jl(end+1) = lam; vs(:,end+1) = s1; end %#ok<AGROW>
end
nj = numel(jl);
% orthonormal basis of span{delta, delta''}
F = cell(1,np); for j = 1:np, F{j} = [Cd{j}, Cd2{j}]; end
[U,E] = eig(dfdet_gram(F,br,D.loc)); [lv,ix] = sort(diag(E)); U = U(:,ix);
keep = lv > 1e-11*max(lv);
U = U(:,keep); lv = lv(keep); p = numel(lv);
g = cell(1,np); for j = 1:np, g{j} = F{j}*U*diag(1./sqrt(lv)); end
Phi = U*diag(sqrt(lv)); Phid = Phi(1:k,:); Phi2 = Phi(k+1:2*k,:);
if ~(max(max(abs(Phid*Phid' - Gd))) < 1e-10*max(abs(Gd(:)))), error('dfdet:prep','dfdet_prep: basis does not reproduce G_d.'); end
N = 1 + nj + p;
H = zeros(k,N); H(:,1) = psi1;
for i = 1:nj, H(:,1+i) = -vs(:,i); end
H(:,(2 + nj):N) = -(Phi2 - cbar^2*Phid);
q = struct('weighted',weighted,'k',k,'p',p,'nj',nj,'N',N,'g',{g},'jl',jl,'H',H,'hx',-(ev(Cd1,1,0) + cbar*delta0),'Psi',Psi, ...
    'Cd1',{Cd1},'Phid',Phid,'Gd',Gd,'delta1',delta1,'delta0',delta0,'deg',size(F{1},1) - 1);
end

function [A,B] = gls_ab(q,H,a0)
% (gls_AB of DFDet.jl)
N = size(H,2); iz = (2 + q.nj):q.N;
PiH = q.Psi\H;
av = zeros(N,1); av(1) = 1; av = av - H'*(q.Psi\q.delta1);
A = av*av'/2; if ~isempty(a0), A = A - a0*a0'/2; end
S = zeros(q.p,N); S(:,iz) = eye(q.p);
B = -(H'*(q.Psi\(q.Phid*S)) + (S'*q.Phid')*PiH) + PiH'*q.Gd*PiH;
B = (B + B')/2;
end

function [how,F] = origin(D)
% (gls_origin of DFDet.jl)
np = numel(D.br) - 1; F = {};
d0 = dval(D,0); [~,Dl] = dfdet_jumps(D);
tol = 1e-10*max([1; abs(d0(:)); abs(Dl(:))]);
if norm(d0) <= tol, how = 'none'; return, end
if dfdet_span_has_constant(D,1e-9)
    F = cell(1,np); for j = 1:np, F{j} = zeros(size(D.C{j},1),1); F{j}(1) = 1; end
    how = 'absorbed'; return
end
Zc = eye(numel(d0)); if ~isempty(Dl), Zc = nullsp(Dl,numel(d0),tol); end
v = Zc'*d0;
if norm(v) <= tol, how = 'underived'; return, end
b = Zc*v/(v'*v); how = 'absorbed';
F = cell(1,np); for j = 1:np, F{j} = D.C{j}*b; end
end

function M = stat_model(P0)
% (model_gls_stat and model_gls_weighted of DFDet.jl)
if strcmp(P0.D.detrend,'weighted')
    q = parts(P0.D,P0.cbar); M = [];
    if q.k == 0, return, end                               % (no direction is estimated: the path is J itself)
    Hx = [q.H, q.hx]; N = q.N + 1;
    a0 = zeros(N,1); a0(N) = 1; a0 = a0 - Hx'*(q.Psi\q.delta0);
    [A,B] = gls_ab(q,Hx,a0);
    M = struct('P',P0,'A',A,'B',B); return
end
[P,sg,l1,s] = shift(P0); M = [];
if isempty(P), return, end
n = P.N; N = n + 1; T = [eye(n), -l1];
A = T'*P.A*T; B = T'*P.B*T;
B(1:n,N) = B(1:n,N) - s; B(N,1:n) = B(N,1:n) - s'; B(N,N) = B(N,N) + sg'*sg;
M = struct('P',P,'A',(A + A')/2,'B',(B + B')/2);
end

function M = fixed_model(P0)
% (model_gls_fixed of DFDet.jl)
if strcmp(P0.D.detrend,'weighted'), error('dfdet:args','%s',dfdet_msg('weight_fixed')); end
[P,sg,l1,s] = shift(P0); M = [];
if isempty(P), return, end
Bl = P.B*l1;
M = struct('P',P,'A',P.A,'B',P.B,'yb',-l1,'bq',-2*(Bl + s),'cq',-(l1'*Bl + sg'*sg));
end

function [P,sg,l1,s] = shift(P0)
% the zero start's design with delta_0 in the span of its functions g, sg = int g delta_0, the functionals l1 of delta_0 and
% s = (0, sg), s' ell = int delta_0 J (gls_shift, with_function); P = [] for trend functions that vanish at the origin
P = []; sg = []; l1 = []; s = [];
[how,F] = origin(P0.D);
if strcmp(how,'underived'), error('dfdet:args','%s %s is such a design',dfdet_msg('gls_origin'),P0.D.name); end
if strcmp(how,'none'), return, end
P = P0; np = numel(P.br) - 1; X = cell(1,np);
for j = 1:np, X{j} = [padr(F{j},size(P.g{j},1)), P.g{j}]; end
G = dfdet_gram(X,P.br,P.D.loc);
sg = G(1,2:end)';
R = cell(1,np); for j = 1:np, R{j} = X{j}(:,1) - P.g{j}*sg; end
nr = sqrt(dfdet_gram(R,P.br,P.D.loc));
if nr > 1e-9*sqrt(G(1,1))
    for j = 1:np, P.g{j} = [P.g{j}, R{j}/nr]; end
    n = P.N; P.p = P.p + 1; P.N = n + 1;
    P.A(n+1,n+1) = 0; P.B(n+1,n+1) = 0; P.L(n+1,:) = 0; P.b(n+1,1) = 0;
    sg = [sg; nr];
end
at = @(j,r) dfdet_peval(F{j},r - P.off(j));
l1 = at(np,1);
for x = P.jl, l1(end+1,1) = at(find(P.br == x,1) - 1,x); end
l1 = [l1; sg]; s = [zeros(1 + P.nj,1); sg];
end

% ---------------------------------------------------------------------------------------------------------------------
function Z = nullsp(M,K,tol)
% an orthonormal basis of the vectors b with M b = 0 (the singular value decomposition, 1e-10 max(1, max |M|))
if K == 0, Z = zeros(0,0); return, end
if isempty(M), Z = eye(K); return, end
if nargin < 3, tol = 1e-10*max(1,max(abs(M(:)))); end
[~,~,V] = svd(M); Z = V(:,nnz(svd(M) > tol)+1:end);
end

function C = padr(C,n)
if size(C,1) < n, C(n,end) = 0; end
end

function off = offs(D)
np = numel(D.br) - 1;
if D.loc, off = D.br(1:np); else, off = zeros(1,np); end
end

function v = dval(D,r)
% the regressors at r (a column)
np = numel(D.br) - 1; j = 1;
while j < np && r > D.br(j+1), j = j + 1; end
off = 0; if D.loc, off = D.br(j); end
v = dfdet_peval(D.C{j},r - off).';
end

function Dm = dcoef(C)
% the derivative of a coefficient matrix (rows: powers), same size, last row zero
Dm = zeros(size(C)); n = size(C,1);
if n > 1, Dm(1:n-1,:) = (1:n-1)'.*C(2:n,:); end
end
