function varargout = dfdet_span(op,varargin)
%DFDET_SPAN  The span of the trend functions of a design, from the singular values of their coefficients.
%
%   The law of a statistic depends on the span of the trend functions alone.
%   What is computed from a design in an ill-conditioned basis loses the
%   digits of its condition (monomials: 4e3 at degree 5, 1e9 at degree 12),
%   and the eigenvalues of a Gram matrix are the squares of the singular
%   values: a rank decided by them loses a trend function of DFDET_TREND(8).
%
%   S = DFDET_SPAN('nodal',F,br,loc): the matrix S with S'*S = int F'F
%   (DFDET_GRAM): the values of the columns of F{j} ((deg + 1) x K
%   coefficients on the piece j) at deg + 1 Gauss-Legendre nodes on every
%   piece times the root of the weight, which are the coefficients of the
%   columns in an orthonormal polynomial basis on the piece up to a rotation.
%   A fifth argument true: the sums of the absolute values of the terms.
%   [g,Phi,p] = DFDET_SPAN('basis',Fs,br,loc): an orthonormal basis g
%   (coefficients on the pieces, p columns) of the span of the functions in
%   the blocks Fs{b} (d and d', say), and the coefficients Phi{b} of each
%   block, F_b = Phi{b} g.
%   R = DFDET_SPAN('resolved',D): the design D where its trend functions are
%   well conditioned; else a design with the same span whose trend functions
%   are orthonormal, in local coefficients on pieces short enough that their
%   terms do not cancel.  A direction is dropped when its singular value is
%   zero to rounding, a linear dependence.  When the smallest one kept is not
%   far above that, the span is not resolved in double precision, with the
%   warning dfdet:span (once a design).
%
%   See also DFDET_PREP, DFDET_GLS, DFDET_GRAM, DFDET_TREND, DFDET_LTREND.
switch op
    case 'nodal', varargout = {nodal(varargin{:})};
    case 'basis', [a,b,c] = basis(varargin{:}); varargout = {a,b,c};
    case 'resolved', varargout = {resolved(varargin{:})};
    otherwise, error('dfdet:args','dfdet_span: unknown operation %s.',op);
end
end

function S = nodal(F,br,loc,av)
% (nodal of DFDet.jl)
m = size(F{1},1); [z,w] = glrule(m); z = z(:); w = w(:); S = zeros(m*numel(F),size(F{1},2));
for j = 1:numel(F)
    L = br(j+1) - br(j); r = L*z; if ~loc, r = r + br(j); end
    C = F{j}; if nargin > 3 && av, C = abs(C); end
    S((j-1)*m + (1:m),:) = sqrt(L*w).*dfdet_peval(C,r);
end
end

function [g,Phi,p] = basis(Fs,br,loc)
% (spanbasis of DFDet.jl: every block scaled to size one; a component of the derivatives below 1e-10 of their size is left out, and
% the law moves by about as much)
nb = numel(Fs); K = size(Fs{1}{1},2); np = numel(Fs{1}); sc = ones(1,nb); S = cell(1,nb);
for b = 1:nb
    S{b} = nodal(Fs{b},br,loc); x = sqrt(max([0, sum(S{b}.^2,1)])); if x > 0, sc(b) = x; end
    S{b} = S{b}/sc(b);
end
[~,E,V] = svd([S{:}],'econ'); lv = diag(E); keep = lv > 1e-10*max(lv); lv = lv(keep); V = V(:,keep); p = numel(lv);
g = cell(1,np); Phi = cell(1,nb);
for j = 1:np
    X = cell(1,nb); for b = 1:nb, X{b} = Fs{b}{j}/sc(b); end
    g{j} = ([X{:}]*V)./lv.';
end
for b = 1:nb, Phi{b} = sc(b)*(V((b-1)*K + (1:K),:).*lv.'); end
end

function R = resolved(D)
% (resolved of DFDet.jl)
COND = 1e3; AMP = 1e4; WARN = 1e4;       % the condition (each function scaled to norm one) from which the basis changes, the
% largest sum of the absolute values of a function's terms on a piece, relative to its size, before the piece is cut, and how near the
% rounding a singular value is warned of
R = D; K = size(D.C{1},2); if K == 0, return, end
np = numel(D.br) - 1; m = size(D.C{1},1);
S = nodal(D.C,D.br,D.loc); nr = sqrt(sum(S.^2,1)); ok = find(nr > 0);
A = nodal(D.C,D.br,D.loc,true); am = max([0, sqrt(sum(A(:,ok).^2,1))./nr(ok)]);
S = S(:,ok)./nr(ok); [U,E,V] = svd(S,'econ'); if isempty(S), s = zeros(0,1); else, s = diag(E); end
% the rounding of the functions' values: of the sums of their terms, and for coefficients made from values (DFDET_FDESIGN) by
% how the pieces meet
nu = eps*max([size(S), am]);
if D.loc && np > 1 && ~isempty(ok)
    lo = inf(1,K); hi = -lo;
    for j = 1:np, v = dfdet_peval(D.C{j},[0; D.br(j+1) - D.br(j)]); lo = min(lo,min(v,[],1)); hi = max(hi,max(v,[],1)); end
    jt = max(1e-12*max(1,max(abs(lo),abs(hi))),1e-6*(hi - lo));      % (the rule of DFDET_JUMPS)
    for j = 1:np-1
        x = abs(dfdet_peval(D.C{j},D.br(j+1) - D.br(j)) - D.C{j+1}(1,:)); k = ok(x(ok) <= jt(ok));
        nu = max([nu, min(x(k)./nr(k),1e-9)]);
    end
end
tol = 8*nu*max([0; s]); r = nnz(s > tol);
if r == K && s(r)*COND > s(1) && (D.loc || am <= AMP)
    if max(nr) > COND*min(nr)                            % (a trend function 1e3 times as large as another: in units of their norms)
        for j = 1:np, R.C{j} = D.C{j}./nr; end
    end
    return
end
if r > 0 && s(r) < WARN*tol, spanwarn(D,s(r)/s(1),tol/s(1)); end
R.loc = true; V = V(:,1:r)./s(1:r).'; U = U(:,1:r);
if D.loc                                                 % (local coefficients already, on pieces that are short enough)
    for j = 1:np, R.C{j} = (D.C{j}(:,ok)./nr(ok))*V; end
    return
end
% the orthonormal functions: values at the nodes -> Legendre coefficients on the piece -> monomials on its parts
[z,w] = glrule(m); z = z(:); w = w(:); Lz = leg(m,2*z - 1).';
T = zeros(m);                                            % sqrt(2l + 1) P_l(2r - 1) = sum_k (-1)^(l+k) C(l,k) C(l+k,k) r^k
for l = 0:m-1
    t = (-1)^l; for k = 0:l, T(k+1,l+1) = sqrt(2*l + 1)*t; t = -t*(l - k)*(l + k + 1)/(k + 1)^2; end
end
br = zeros(1,0); C = cell(1,0);
for j = 1:np
    a = D.br(j); L = D.br(j+1) - a; c = Lz*(sqrt(w).*U((j-1)*m + (1:m),:))/sqrt(L);
    for n = 1:m
        part = cell(1,n); amp = 0;
        for q = 0:n-1
            % the function's values at the part's nodes, its Legendre coefficients there and the powers of (r - left end)/h
            Vq = leg(m,2*(q + z)/n - 1)*c; M = Lz*(w.*Vq); M(abs(M) < 4*eps*max([0; abs(M(:))])) = 0; M = T*M;
            amp = max([amp, sum(abs(M),1)./max(max(max(abs(Vq),[],1),1e-3*sqrt(sum(c.^2,1))),1e-300)]);
            part{q+1} = M./(L/n).^((0:m-1)');
        end
        if amp <= AMP || n == m, break, end
    end
    br = [br, a + L*(0:n-1)/n]; C = [C, part]; %#ok<AGROW>
end
R.br = [br 1]; R.C = C;
end

function P = leg(m,x)
% sqrt(2k + 1) P_k(x), k < m, orthonormal on [0, 1] with x = 2r - 1 (a row a point)
x = x(:); P = ones(numel(x),m); if m > 1, P(:,2) = x; end
for k = 1:m-2, P(:,k+2) = ((2*k + 1)*x.*P(:,k+1) - k*P(:,k))/(k + 1); end
P = P.*sqrt(2*(0:m-1) + 1);
end

function spanwarn(D,s,t)
persistent SEEN
key = dfdet_key(D); if any(strcmp(key,SEEN)), return, end
SEEN = [{key} SEEN(1:min(end,49))];
warning('dfdet:span',['the trend functions of the design (%s) are nearly linearly dependent as they are written (smallest singular value %.2g of the largest, ' ...
    'rounding %.2g): their span, on which alone the distribution depends, is not resolved in double precision, and the values can be of another span. ' ...
    'Write the same span in an orthogonal basis: dfdet_ltrend(p) for a polynomial trend of order p, orthogonal polynomials in dfdet_fdesign otherwise'],D.name,s,t);
end
