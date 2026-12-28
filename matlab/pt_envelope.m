function P = pt_envelope(c,D,opts)
%PT_ENVELOPE  The Gaussian power envelope for any design: the point-optimal test against cbar = c at c.
%
%   P = PT_ENVELOPE(c,D,opts): at each c < 0 (an array) the power at c of the
%   point-optimal level-alpha test (opts.alpha, 0.05) against cbar = c (PT_POWER);
%   alpha for c >= 0.  For no deterministic terms, an intercept and a linear
%   trend it is DFDET_POWER_ENVELOPE (to 1e-8).  By default by the single
%   inversion of Bao and Kan (PT_POWER; opts.method, opts.tol as in PT_CDF).
%
%   PT_ENVELOPE(c,dfdet_weight_first(D),struct('start','stationary')) is the
%   envelope under a stationary start (Elliott, 1999), for every design with an
%   intercept; with DFDET_WEIGHT_FIRST that start has to be named, since under
%   another one the test is not the most powerful.
%
%   Example: pt_envelope(-10, dfdet_perron('C', 0.5))   % 0.1789
%
%   See also PT_POWER, DFDET_POWER_ENVELOPE, POWER_ENVELOPE.
if nargin < 3 || isempty(opts), opts = struct; end
if isstruct(D) && isfield(D,'detrend') && strcmp(D.detrend,'weighted') && ~(isfield(opts,'start') && ~isempty(opts.start) && strcmpi(char(opts.start),'stationary'))
    error('dfdet:args','pt_envelope: %s.',dfdet_msg('pt_env'));
end
[~,~,~] = dfdet_ptmethod(opts,-1,'pt_envelope',D);
alpha = 0.05; if isfield(opts,'alpha') && ~isempty(opts.alpha), alpha = opts.alpha; end
if ~(isnumeric(alpha) && isscalar(alpha) && alpha > 0 && alpha < 1), error('dfdet:args','pt_envelope: the level opts.alpha must lie in (0, 1).'); end
P = zeros(size(c));
for k = 1:numel(c)
    if c(k) == -Inf, P(k) = 1;                                                      % (the limit)
    elseif c(k) < 0, [~,P(k)] = pt_power(c(k),D,c(k),opts); elseif isnan(c(k)), P(k) = NaN; else, P(k) = alpha; end   % (NaN at NaN, as POWER_ENVELOPE)
end
end
