function tf = dfdet_span_has_constant(D,tol)
%DFDET_SPAN_HAS_CONSTANT  Whether the constant function lies in the span of the regressors of a design.
%   tf = DFDET_SPAN_HAS_CONSTANT(D,tol), tol 1e-6 by default (span_has_constant of DFDet.jl; DFDET_LMPATH, DFDET_GLS,
%   DFDET_PREP).
%
%   See also DFDET_DETERM, DFDET_GLS.
if nargin < 2, tol = 1e-6; end
% decided on values:
% the regressors at 2 (deg + 1) Chebyshev points of the first kind inside each piece (each with its own piece's
% coefficients, so that no break is evaluated), the least squares fit of the constant 1 by them (QR with column pivoting)
% and its largest residual, against tol.  For polynomial trends, breaks and dummies the residual is zero to rounding; for
% a function design and a design from a matrix the check is made on their interpolants, so that a span that contains the
% constant through a combination (sin^2 and cos^2, say) gives a residual at their level.  (The coefficients themselves are
% not compared: the high-order local Taylor coefficients of a function design carry rounding of up to 1e-2, the intercept
% with a sine and a cosine 1.3e-2, that cancels in the values.)  No regressors: no.
K = size(D.C{1},2);
if K == 0, tf = false; return; end
np = numel(D.br) - 1; m = 2*size(D.C{1},1);
X = zeros(np*m,K);
for j = 1:np
    a = D.br(j); b = D.br(j+1); off = 0; if D.loc, off = a; end
    u = (a + b)/2 + (b - a)/2*cos(pi*((1:m)' - 0.5)/m) - off;
    for i = 1:K, X((j-1)*m+(1:m),i) = polyval(flipud(D.C{j}(:,i)),u); end
end
[Q,R,p] = qr(X,0);
d = abs(diag(R)); rk = sum(d > min(size(X))*eps*d(1));
beta = zeros(K,1); beta(p(1:rk)) = R(1:rk,1:rk) \ (Q(:,1:rk)'*ones(np*m,1));
tf = max(abs(X*beta - 1)) <= tol;
end
