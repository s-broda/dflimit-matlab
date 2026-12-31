function v = ltratio_switch(name,v)
%LTRATIO_SWITCH  The switches of the quantile searches of the t-ratio.
%
%   v = LTRATIO_SWITCH(name): the value of the switch name (true by default):
%     'mom_start'  LTRATIO_ICDF (the classical Newton search, and the general
%                  engine's search where the rule gives it the quantiles)
%                  starts at the normal approximation with the first two
%                  moments from jets (the device of Yong Bao and Raymond Kan,
%                  KAN_CORE), where they hold, in place of the engines'
%                  circles; false: the start of before November 2026;
%     'dist2'      the classical Newton search takes F and f from one pass of
%                  the general engine's paths where the rule (LTRATIO_ENGINE)
%                  gives a Newton step's point to it, the values of LTRATIO_CDF
%                  and LTRATIO_PDF bit for bit (the quantiles are unchanged bit
%                  for bit); false: the two evaluations of before.
%     'mex'        with the folder of the MEX file of the C engine ahead on
%                  the path (LTRATIO_CROUTE('on')), LTRATIO_CDF, LTRATIO_PDF,
%                  LTRATIO_ICDF, DFDET_CDF, DFDET_PDF, DFDET_ICDF (and
%                  DFDET_LOCAL_POWER through them) hand their calls to the C
%                  engine's formula along parabolas (DFDET_PAR); false: they
%                  compute in MATLAB, for comparison.
%     'fast'       the formula along parabolas in MATLAB (DFDET_PAR) takes the
%                  transform at all nodes of its grid at once from blocks of
%                  regimes merged beforehand (DFDET_TREE), and fills its table
%                  by arrays of arguments on shared panels; false: one
%                  evaluation of the transform a node and one plan of panels an
%                  argument, as before December 2026, for comparison (the values
%                  agree to rounding).
%     'shortcuts'  true: the shortcuts of the t-ratio's functions, of these
%                  programs and of the MEX file (one setting for both:
%                  LTRATIO('shortcuts',on) of its folder is the same one).
%                  In MATLAB: the three laws without a parameter (no
%                  deterministic terms, an intercept, a linear trend; c = c0 =
%                  0, a zero start, a constant variance) come from fixed
%                  polynomials (DFDET_CLASSIC).  With the MEX file: the same,
%                  and in calls with 100 arguments or 40 quantiles or more
%                  polynomials fitted to the formula's own values.  false:
%                  every value from the formula along parabolas.  The
%                  option shortcuts of a call goes before the switch.
%   old = LTRATIO_SWITCH(name,v) sets it and returns the value before.  The
%   switches are for checking (MOM_START and DIST2 of DFLimit.jl, DFL_MOM_START
%   and DFL_DIST2 of the C engine); with the folder of the MEX file of the C
%   engine ahead on the path (LTRATIO_CROUTE('on')) the C engine's switch is set
%   as well.
%
%   See also LTRATIO_ICDF.
persistent S P
if isempty(P), P = false; end                          % (a setting of 'shortcuts' that the C engine has not got yet)
if isempty(S), S = struct('mom_start',true,'dist2',true,'mex',true,'fast',true,'shortcuts',true); end
name = lower(char(name));
if ~isfield(S,name), error('ltratio:args','ltratio_switch: the switches are ''mom_start'', ''dist2'', ''mex'', ''fast'' and ''shortcuts''.'); end
if strcmp(name,'shortcuts')
    % (one setting for these programs and the MEX file, which keeps it while its folder is on the path)
    on = ltratio_croute('on');
    if on && P, ltratio_mex('shortcuts',double(S.shortcuts)); P = false; elseif on, S.shortcuts = ltratio_mex('shortcuts') ~= 0; end
    if nargin > 1, if on, ltratio_mex('shortcuts',double(logical(v))); else, P = true; end
    elseif ~on && ~S.shortcuts, P = true;            % (the MEX file may be unloaded meanwhile, and start again with true)
    end
end
old = S.(name);
if nargin > 1
    S.(name) = logical(v);
    if ~any(strcmp(name,{'mex','fast','shortcuts'})) && ltratio_croute('on'), ltratio_mex('switch',name,double(logical(v))); end
end
v = old;
end
