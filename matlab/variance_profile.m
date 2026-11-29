function V = variance_profile(y,D,lags,residuals)
%VARIANCE_PROFILE  The variance profile of a series estimated with one regime per observation, as a volatility path.
%
%   V = VARIANCE_PROFILE(y,D,lags,residuals): the variance path of the series
%   y = (y_1, ..., y_n) estimated with one regime per observation for the
%   design D (DFDET_TREND, DFDET_PERRON, ..., with DFDET_DETREND_FIRST the
%   statistic that detrends first): the volatility path (VOLPATH: the fields
%   lam, om, breaks, omega) at which DFDET_CDF, DFDET_PDF, DFDET_ICDF and
%   LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF compute the limit of the t-ratio
%   with opts.vol = V when the innovation variance changes over the sample in
%   an unknown way (the estimator of the proposition "An estimated variance
%   path" of the lead paper, "Exact Limiting Distributions of Unit Root
%   t-Ratios"; with the null hypothesis imposed it is the estimator of
%   Cavaliere and Taylor, 2007, Remark 4.1, for trend functions that may
%   break).  variance_profile of DFLimit.jl, the same rule.  lags (0) is the
%   number of lagged differences of the regression of the statistic.
%
%   residuals = 'null' (the default), the unit root imposed, in two steps:
%     1. the differences Delta y_t, t = 2..n, are regressed on the differenced
%        trend functions d(t/n) - d((t-1)/n), columns that vanish dropped and
%        the jumps of d left in (a break in the level is an impulse, which
%        fits its observation); residuals u_t;
%     2. u_t is regressed on its own lags lags, without other regressors,
%        t = lags + 2..n; residuals e_t;
%     3. the squared residual of an observation that follows a jump of d is
%        replaced by that of the next observation, and those of the first
%        lags + 1 observations, for which step 2 has none, by the mean of the
%        first lags + 1 it has;
%     4. the path has the standard deviation |e_t| on the t-th of n intervals
%        of equal length (VOLPATH scales it).
%   residuals = 'level': the residuals of the one-step regression instead,
%   Delta y_t on the trend functions d(t/n), an impulse for each observation
%   that follows a jump of d, the lagged level y_{t-1} and lags lagged
%   differences, t = lags + 2..n, with step 3 as above.  It estimates the same
%   profile, but the test then rejects too often in samples of the usual size
%   (in the paper's simulation 7.2% at the nominal 5% where 'null' gives
%   5.5%); it is there so that the comparison can be reproduced.
%
%   The regressions are least squares with the columns that depend on the
%   others dropped (pivoted QR).  Refused: a residual that is zero to rounding
%   (below 1e-12 of the size of the differences), negative lags, a series that
%   is not finite, and fewer than 2 lags + K + 6 observations for K trend
%   functions.  The limit at the estimated profile is computed like that at a
%   known one: with one regime per observation the regime calls take the
%   transform by two sweeps (DFDET_STEP), and with several hundred
%   observations a first value takes a second or two on these programs, a
%   fraction of a second on the C engine.  With the folder of the MEX file of
%   the C engine ahead of these programs on the path (LTRATIO_CROUTE 'on') the
%   profile itself is computed by the C engine (dfl_variance_profile), to
%   rounding the same.
%
%   Example
%      D = dfdet_perron('C',0.5);
%      V = variance_profile(y,D,4);
%      dfdet_cdf(tau,D,0,struct('vol',V))      % the p-value of the t-ratio tau
%      ltratio_cdf(tau,D,0,struct('vol',V))    % the same through the router
%
%   See also VOLPATH, DFDET_CDF, LTRATIO_CDF, DFDET_STEP.
if nargin < 3 || isempty(lags), lags = 0; end
if nargin < 4 || isempty(residuals), residuals = 'null'; end
if ~((ischar(residuals) || isstring(residuals)) && any(strcmpi(char(residuals),{'null','level'})))
    error('dfdet:args','variance_profile: residuals must be ''null'' (the unit root imposed) or ''level'' (the regression with the lagged level)');
end
res = lower(char(residuals));
if ~(isnumeric(lags) && isscalar(lags) && isreal(lags) && lags == round(lags)), error('dfdet:args','variance_profile: lags must be an integer'); end
k = double(lags);
if k < 0, error('dfdet:args','variance_profile: lags must not be negative'); end
if ~(isstruct(D) && isfield(D,'br') && isfield(D,'C') && isfield(D,'detrend')), error('dfdet:args','variance_profile: the design must be a structure built by dfdet_determ, dfdet_trend, dfdet_perron, ...'); end
if ~(isnumeric(y) || islogical(y)) || ~isreal(y), error('dfdet:args','variance_profile: the series must be real'); end
y = double(y(:)); n = numel(y);
if ~all(isfinite(y)), error('dfdet:args','variance_profile: the series must be finite'); end
X = regmat(D,n); K = size(X,2);
if n < 2*k + K + 6, error('dfdet:args','variance_profile: the series has %d observations, too few for %d lags and the %d trend functions of the design',n,k,K); end
if ltratio_croute('on')
    d = ltratio_croute('design',D);
    [b,om] = ltratio_mex('det','profile',d{:},y,k,double(strcmp(res,'level')));
    V = volpath(b,om);
    return
end
% the observations that follow a jump of d: the first t with t/n beyond the jump date
Mo = dfdet_startmodel(D,-1,'zero',0,[]);
jo = zeros(1,0);
for lam = Mo.P.jl
    t = floor(lam*n + 1e-9) + 1;
    if t >= 2 && t <= n, jo(end+1) = t; end %#ok<AGROW>
end
e2 = zeros(n,1);
if strcmp(res,'null')
    dX = X(2:n,:) - X(1:n-1,:);
    sc = max([1; abs(X(:))]);
    dX = dX(:,max(abs(dX),[],1) > 1e-12*sc);
    u = presid(diff(y),dX);                              % u(i) belongs to t = i + 1
    if k == 0
        e2(2:n) = u.^2;
    else
        Z = zeros(n - 1 - k,k);
        for j = 1:k, Z(:,j) = u(k+1-j:n-1-j); end
        e2(k+2:n) = presid(u(k+1:n-1),Z).^2;
    end
else
    rows = (k+2:n)';
    Z = [X(rows,:), double(rows == jo), y(rows - 1), zeros(numel(rows),k)];
    for j = 1:k, Z(:,K + numel(jo) + 1 + j) = y(rows - j) - y(rows - j - 1); end
    e2(rows) = presid(y(rows) - y(rows - 1),Z).^2;
end
for t = sort(jo,'descend')                               % (from the last, so that a jump right after another takes a valid value)
    if t < k + 2, continue, end
    if t < n, e2(t) = e2(t+1); else, e2(t) = e2(t-1); end
end
e2(1:k+1) = sum(e2(k+2:2*k+2))/(k + 1);
tol = 1e-24*sum(diff(y).^2)/(n - 1);                     % (a residual below 1e-12 of the size of the differences is zero)
i0 = find(~(e2 > tol),1);
if ~isempty(i0), error('dfdet:args','variance_profile: the residual of observation %d is zero; the variance profile needs positive residuals',i0); end
V = volpath((1:n-1)/n,sqrt(e2));
end

function r = presid(v,Z)
% the residual of v on the columns of Z by least squares, with the columns that depend on the others dropped (pivoted QR:
% the columns whose diagonal entry of R exceeds 1e-10 times the largest; profile_resid of DFDet_step.jl)
if size(Z,2) == 0, r = v; return, end
[Q,R,~] = qr(Z,0);
d = abs(diag(R)); rk = nnz(d > 1e-10*d(1));
Q = Q(:,1:rk);
r = v - Q*(Q.'*v);
end

function X = regmat(D,n)
% d(t/n), t = 1..n, the n x K matrix of the trend functions (regmat of DFDet.jl)
np = numel(D.br) - 1; K = size(D.C{1},2); X = zeros(n,K);
r = (1:n)'/n;
for i = 1:n
    j = 1; while j < np && r(i) > D.br(j+1), j = j + 1; end
    off = 0; if D.loc, off = D.br(j); end
    X(i,:) = dfdet_peval(D.C{j},r(i) - off);
end
end
