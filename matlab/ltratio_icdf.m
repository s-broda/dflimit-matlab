function [q,info] = ltratio_icdf(p,cas,c,opts)
%LTRATIO_ICDF  Quantiles of the limiting Dickey-Fuller t-ratio.
%
%   q = LTRATIO_ICDF(p,cas,c,opts): the limit of the p-quantile of the
%   t-ratio, p in (0,1) (an array), by the formula along parabolas
%   (DFDET_PAR, as DFDET_ICDF computes it for the case's design): a bracket by
%   steps that double from opts.x0 (-1.5), then Newton's method safeguarded
%   by bisection, to |dx| < opts.tol (1e-11).  verified = true checks
%   F(q) = p by the classical programs' checked evaluation (NaN with the
%   warning dfdet:verified where they differ by more than opts.vtol).  The other
%   arguments and options as in LTRATIO_CDF (the options method and engine
%   were removed; the old search: LTRATIO_ICDF_OLD).  info.F holds the
%   distribution function at q, info.conv |F - p| < 1e-6.
%
%   Example: ltratio_icdf([0.01 0.05 0.10], 'DU')   % the asymptotic critical values of tau_mu
%
%   See also LTRATIO_CDF, LTRATIO_PDF, LTRATIO_MOM, DFDET_ICDF.
if nargin < 3 || isempty(c), c = 0; end
if nargin < 4 || isempty(opts), opts = struct; end
if isstruct(opts) && isfield(opts,'rho') && ~isempty(opts.rho) && ~isequal(opts.rho,1)
    if isfield(opts,'shortcuts'), opts = rmfield(opts,'shortcuts'); end      % (none with a normal component)
    [q,info] = ltratio_icdf_old(p,cas,c,opts); return           % (a normal component: the general engine, as before)
end
[D,o] = dfdet_par('spec','ltratio_icdf',cas,opts);
[q,info] = dfdet_par('quantile','ltratio_icdf',D,p,c,o,'ltratio:args');
end
