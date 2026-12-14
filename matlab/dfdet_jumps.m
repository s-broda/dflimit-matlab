function [lam,Dl] = dfdet_jumps(D)
%DFDET_JUMPS  The breaks at which a design jumps.
%
%   lam = DFDET_JUMPS(D): the break points of the design D (DFDET_DETERM and
%   its constructors) at which the regressors are discontinuous, a row of
%   fractions in (0, 1), increasing, empty if there are none: the breaks
%   whose J(lambda) enters the law of the statistic (the functionals of
%   DFDET_PREP).  The other breaks are kinks (Perron's model B) or the
%   computational breaks of DFDET_FDESIGN, DFDET_LTREND and
%   DFDET_DESIGN_FROM_MATRIX.  The rule is the engine's own (DFDET_PREP calls
%   this function): a break jumps where the polynomials of the two pieces
%   differ at it by more than 1e-12 in absolute value for some regressor
%   (the largest absolute difference over the regressors, not scaled by
%   their size).  The statistic (D.detrend) does not matter.
%   [lam,Dl] = DFDET_JUMPS(D) also returns the jumps d(lambda_i+) -
%   d(lambda_i), one row per break (numel(lam) x K).
%
%   The same rule as dfl_design_jumps of the C engine (LTRATIO('jumps',D)
%   with the MEX file) and the prepared designs of DFLimit.jl.
%
%   Example: a break in level and slope at 0.3 jumps there, a break in the
%   slope alone does not
%      dfdet_jumps(dfdet_perron('C', 0.3))       % 0.3
%      dfdet_jumps(dfdet_perron('B', 0.3))       % empty
%
%   See also DFDET_PERRON, DFDET_FDESIGN, DFDET_DETERM, DFDET_PREP.
if ~isstruct(D) || ~isfield(D,'br') || ~isfield(D,'C') || ~isfield(D,'loc'), error('dfdet:args','dfdet_jumps: D must be a design (DFDET_DETERM).'); end
np = numel(D.br) - 1; K = size(D.C{1},2);
if D.loc, off = D.br(1:np); else, off = zeros(1,np); end
lam = zeros(1,0); Dl = zeros(0,K);
for j = 1:np-1
    l = D.br(j+1);
    dl = dfdet_peval(D.C{j+1},l - off(j+1)) - dfdet_peval(D.C{j},l - off(j));
    if ~isempty(dl) && max(abs(dl)) > 1e-12, lam(end+1) = l; Dl(end+1,:) = dl; end %#ok<AGROW>
end
end
