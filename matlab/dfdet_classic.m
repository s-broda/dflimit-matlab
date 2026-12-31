function v = dfdet_classic(op,varargin)
%DFDET_CLASSIC  The three limits of the t-ratio without a parameter, from fixed polynomials.
%
%   k = DFDET_CLASSIC('law',D,c,c0,start,gls,vol): -1, 0 or 1 where the law is
%   one of the three without a parameter (no deterministic terms, an
%   intercept, a linear trend, with c = c0 = 0, a zero start, no GLS
%   detrending and a constant variance; a path of one regime counts as none),
%   [] otherwise.
%   v = DFDET_CLASSIC('cdf',k,q), DFDET_CLASSIC('pdf',k,q): the distribution
%   function and the density at the array q.
%   q = DFDET_CLASSIC('icdf',k,p): the quantiles of the array p in (0, 1), by
%   Newton's method on F in the centre and on the logarithm in the tails.
%
%   log F in the lower tail, F in the centre and log(1 - F) in the upper tail
%   are polynomials of degree 15 on panels of one width, with coefficients
%   from an extended-precision evaluation of the inversion formula
%   (DFDET_CLASSIC_COEFS): F to 1e-15, in the lower tail to 2e-14 relative.
%   Beyond the outermost panels, where F or 1 - F is below 1e-20, the logarithm goes
%   on as the parabola with the value, slope and curvature there.  The t-ratio's functions
%   (DFDET_PAR) take these laws from here unless opts.shortcuts = false or
%   LTRATIO_SWITCH('shortcuts',false): then from the formula along parabolas,
%   as every other law.
%
%   See also DFDET_PAR, DFDET_CDF, LTRATIO_SWITCH.
switch op
    case 'law', v = law_(varargin{:});
    case {'cdf','pdf'}, v = dist_(tab_(varargin{1}),varargin{2},strcmp(op,'pdf'));
    case 'icdf', v = quant_(tab_(varargin{1}),varargin{2});
    otherwise, error('dfdet:args','dfdet_classic: unknown operation %s.',op);
end
end

function k = law_(D,c,c0,start,gls,vol)
k = [];
if ~(isscalar(c) && c == 0 && c0 == 0 && strcmp(start,'zero') && isempty(gls) && (isempty(vol) || isscalar(vol.om))), return, end
persistent E
if isempty(E), E = {dfdet_trend(-1),dfdet_trend(0),dfdet_trend(1)}; end
for j = 1:3
    if isequal(D.C,E{j}.C) && isequal(D.br,E{j}.br) && isequal(D.detrend,E{j}.detrend) && isequal(D.loc,E{j}.loc), k = j - 2; return, end
end
end

function T = tab_(k)
% the law's regions, the ends (q, value, slope, half the curvature) and F on a grid of step 1/4 (the start of the quantiles)
persistent S
if isempty(S), S = cell(1,3); end
if isempty(S{k+2})
    R = dfdet_classic_coefs(k); lo = R{1}; up = R{3}; T.R = R; T.a = lo.q0; T.b = up.q0 + up.w*size(up.a,1);
    j = 1:15; d1 = @(a,s) (a(2:16).*j)*(s.^(0:14)).'; d2 = @(a,s) (a(3:16).*j(2:15).*j(1:14))*(s.^(0:13)).';
    T.el = [lo.q0, lo.a(1,:)*((-1).^(0:15)).', d1(lo.a(1,:),-1)*2/lo.w, d2(lo.a(1,:),-1)*2/lo.w^2];
    T.eu = [T.b, sum(up.a(end,:)), d1(up.a(end,:),1)*2/up.w, d2(up.a(end,:),1)*2/up.w^2];
    T.g = T.a:0.25:T.b; T.F = dist_(T,T.g,false); S{k+2} = T;
end
T = S{k+2};
end

function [v,d] = val_(T,m,q)
% region m (1 log F, 2 F, 3 log(1 - F)) at q (as a column), and its derivative: the polynomial of the panel, or beyond the ends the parabola
q = q(:); R = T.R{m}; n = size(R.a,1); z = (q - R.q0)/R.w; i = min(max(floor(z),0),n-1); s = 2*(z - i) - 1; a = R.a(i+1,:);
v = a(:,16); d = zeros(size(v));
for j = 15:-1:1, d = d.*s + v; v = v.*s + a(:,j); end
d = d*2/R.w; e = []; if m == 1, e = T.el; b = q < e(1); elseif m == 3, e = T.eu; b = q >= e(1); end
if ~isempty(e) && any(b), t = q(b) - e(1); v(b) = e(2) + t.*(e(3) + t*e(4)); d(b) = e(3) + 2*e(4)*t; end
end

function v = dist_(T,q,dens)
v = nan(size(q)); q = double(q); m0 = T.R{2}.q0; m1 = T.R{3}.q0;
k = q >= m0 & q < m1; if any(k(:)), [a,b] = val_(T,2,q(k)); if dens, v(k) = b; else, v(k) = a; end, end
k = q < m0 & q > -Inf; if any(k(:)), [a,b] = val_(T,1,q(k)); if dens, v(k) = exp(a).*b; else, v(k) = exp(a); end, end
k = q >= m1 & q < Inf; if any(k(:)), [a,b] = val_(T,3,q(k)); if dens, v(k) = -exp(a).*b; else, v(k) = 1 - exp(a); end, end
if dens, v(isinf(q)) = 0; else, v(q == -Inf) = 0; v(q == Inf) = 1; end
v(~isfinite(v) & ~isnan(q)) = 0;                       % (the density beyond |q| of 1e154: 0 times infinity)
end

function q = quant_(T,p)
sz = size(p); p = double(p(:)); n = numel(T.g); m0 = T.R{2}.q0; m1 = T.R{3}.q0;
k = sum(T.F <= p,2); a = -inf(size(p)); b = inf(size(p)); j = k >= 1; a(j) = T.g(k(j)); j = k < n; b(j) = T.g(k(j)+1);
m = 2*ones(size(p)); m(a >= m1) = 3; m(p < T.F(1 + round(4*(m0 - T.a)))) = 1;
y = p; y(m == 1) = log(p(m == 1)); y(m == 3) = log(1 - p(m == 3));
q = (a + b)/2; j = isinf(b); q(j) = a(j); j = isinf(a); q(j) = b(j); on = true(size(p));
for it = 1:60
    for r = 1:3
        j = find(on & m == r); if isempty(j), continue, end
        x = q(j); if r == 2, x = min(x,m1 - eps(m1)); end
        [v,d] = val_(T,r,x); s = (y(j) - v)./d; x = min(max(q(j) + s,a(j)),b(j)); q(j) = x;
        on(j) = ~(abs(s) <= 1e-9*max(1,abs(x)));       % (the step after this one would be of the order of its square)
    end
    if ~any(on), break, end
end
q = reshape(q,sz);
end
