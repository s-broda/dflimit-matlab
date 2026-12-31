% DET_CHECK  checks of the general engine (any deterministic terms) through the MEX file: designs, the general engine's
% functions, the router over the two engines, against the reference values of c/test/det_ref.txt and the classical
% engine; the breaks at which a design jumps; the route operation's ADFmax, linear form, envelope and regions; with
% matlab/ on the path behind this folder, the user-level routines of the MATLAB programs on the C router
% (ltratio_croute).  The t-ratio's distribution of these
% checks is that of the old functions ('cdf_old', 'pdf_old', 'icdf_old' of LTRATIO, LTRATIO_CDF_OLD and the others of the
% MATLAB programs), whose engines, representations and router they check; the formula along parabolas ('cdf', 'pdf',
% 'icdf') is checked by PAR_MEX_CHECK.  Run with the folder of the MEX file on the path (from a folder other than
% matlab/); about 10 seconds.
nf = 0; nc = 0;
sc = ltratio_mex('shortcuts', 0); back = onCleanup(@() ltratio_mex('shortcuts', sc));   % (the method: the shortcuts off, as they were at the end)
function [nf, nc] = chk(nf, nc, got, want, tol, what)
    nc = nc + 1; d = max(abs(got(:) - want(:)));
    if ~(d <= tol), nf = nf + 1; fprintf('FAIL %s: %s vs %s (%.2e)\n', what, mat2str(got, 12), mat2str(want, 12), d);
    else, fprintf('ok   %s (%.1e)\n', what, d); end
end
DT = ltratio('design', 'trend', 1);
PC = ltratio('design', 'perron', 'C', 0.3);
PB = ltratio('design', 'perron', 'B', 0.3); PBf = ltratio('design', 'first', PB);
xs = [-4 -3 -2.2 -1.5 -0.5 0.8];
% reference values of c/test/det_ref.txt (Julia): DT at c = 0, perron C 0.3 at c = 0
[nf, nc] = chk(nf, nc, ltratio('det', 'cdf_old', DT, xs, 0), [0.0087334270022758325 0.13223088506362687 0.48909981798479413 0.82997874129168081 0.98365126236633393 0.99979130205429756], 1e-9, 'DT cdf c = 0');
F1 = ltratio('cdf_old', xs, DT, 0);                                 % the router (auto: a classical case)
F2 = ltratio('cdf_old', xs, 'DT', 0, struct('engine', 'classical')); % the classical engine
[nf, nc] = chk(nf, nc, F1, F2, 1e-9, 'router auto against the classical engine, DT');
F3 = ltratio('cdf_old', xs, DT, 0, struct('engine', 'general'));
[nf, nc] = chk(nf, nc, F3, F2, 1e-9, 'router general against the classical engine, DT');
F4 = ltratio('cdf_old', xs, 'DT', 0, struct('engine', 'general'));
[nf, nc] = chk(nf, nc, F4, F2, 1e-9, 'case string with engine general');
q = ltratio('icdf_old', [0.05 0.5], PC, -5);
Fq = ltratio('det', 'cdf_old', PC, q, -5);
[nf, nc] = chk(nf, nc, Fq, [0.05 0.5], 1e-9, 'quantiles of Perron C (router: general)');
m = ltratio('mom', 4, DT, -5); m2 = ltratio('mom', 4, 'DT', -5);
[nf, nc] = chk(nf, nc, m, m2, 1e-8 * max(abs(m2)), 'moments DT through the router');
% the starts, GLS, c0, the statistic that detrends first
Ffix = ltratio('cdf_old', [-3 -1.5], DT, -5, struct('g0', 2, 'engine', 'general')); Ffc = ltratio('cdf_old', [-3 -1.5], 'DT', -5, struct('g0', 2));
[nf, nc] = chk(nf, nc, Ffix, Ffc, 1e-9, 'fixed start DT g0 = 2');
Fst = ltratio('det', 'cdf_old', ltratio('design', 'trend', 0), [-3 -1.5], -5, struct('start', 'stationary')); Fsc = ltratio('cdf_old', [-3 -1.5], 'SU', -5);
[nf, nc] = chk(nf, nc, Fst, Fsc, 1e-9, 'stationary start DU');
Fg = ltratio('det', 'cdf_old', DT, [-3 -2 -1], -5, struct('gls', -13.5)); Fgc = ltratio('cdf_old', [-3 -2 -1], 'DG', -5);
[nf, nc] = chk(nf, nc, Fg, Fgc, 1e-9, 'GLS detrending DT at -13.5 against case DG');
Ff = ltratio('det', 'cdf_old', PBf, [-4.5 -3.8 -3 -2], 0);
[nf, nc] = chk(nf, nc, Ff, [0.0053667464914887832 0.045349287493156108 0.25097442724109131 0.74622199188979299], 1e-9, 'detrended first, Perron B 0.3');
% companions
P = ltratio('det', 'lincdf', ltratio('design', 'trend', -1), -0.2639, -3.5, 0);
[nf, nc] = chk(nf, nc, P, ltratio('lincdf', -0.2639, -3.5, 'DK', 0), 1e-9, 'linear form DK');
Q = ltratio('det', 'pticdf', DT, 0.05, -13.5);
[nf, nc] = chk(nf, nc, ltratio('det', 'ptcdf', DT, Q, -13.5, 0), 0.05, 1e-9, 'point-optimal quantile');
qlm = ltratio('det', 'lmicdf', DT, 0.05, 0);
[nf, nc] = chk(nf, nc, ltratio('det', 'lmcdf', DT, qlm, 0), 0.05, 1e-9, 'LM quantile');
% a design from a function and from a matrix
Df = ltratio('design', 'fun', @(r) [1; r; double(r > 0.4); max(r - 0.4, 0)], 4, 0.4);
[nf, nc] = chk(nf, nc, ltratio('det', 'cdf_old', Df, [-3.5 -2.5], -5), ltratio('det', 'cdf_old', ltratio('design', 'perron', 'C', 0.4), [-3.5 -2.5], -5), 1e-10, 'fdesign against perron C 0.4');
t = (1:500)'/500; X = [ones(500,1) t (t > 0.3) max(t - 0.3, 0)];
Dm = ltratio('design', 'matrix', X);
[nf, nc] = chk(nf, nc, ltratio('det', 'cdf_old', Dm, [-3.5 -2.5], 0), ltratio('det', 'cdf_old', PC, [-3.5 -2.5], 0), 1e-10, 'design from a matrix against perron C 0.3');
% the breaks at which a design jumps (ltratio('jumps', D), dfl_design_jumps: the same answers as DFDET_JUMPS of the MATLAB
% programs and the R and Python packages give for these designs)
JD = {DT, ltratio('design', 'trend', -1), ltratio('design', 'perron', 'A', 0.3), PB, PC, ...
      ltratio('design', 'fun', @(r) [1; r; double(r > 0.3); max(r - 0.7, 0)], 4, [0.3 0.7]), ...
      ltratio('design', 'fun', @(r) [1; sin(2*pi*r); cos(2*pi*r)], 3), ltratio('design', 'first', PC), PBf, ...
      ltratio('design', 'perron', 'A', [0.25 0.5 0.75])};
e0 = zeros(1, 0); JW = {e0, e0, 0.3, e0, 0.3, 0.3, e0, 0.3, e0, [0.25 0.5 0.75]};
JN = {'trend(1)', 'trend(-1)', 'Perron A at 0.3', 'Perron B at 0.3', 'Perron C at 0.3', '(1, r, 1{r > 0.3}, (r - 0.7)+) by fun', ...
      '(1, sin 2 pi r, cos 2 pi r) by fun (computational breaks)', 'first(Perron C at 0.3)', 'first(Perron B at 0.3)', 'Perron A at 0.25, 0.5, 0.75'};
for k = 1:numel(JD)
    [nf, nc] = chk(nf, nc, double(~isequal(ltratio('jumps', JD{k}), JW{k})), 0, 0, ['the breaks at which the design jumps: ' JN{k}]);
end
[nf, nc] = chk(nf, nc, double(numel(JD{7}.br) < 3), 0, 0, 'the function design has computational breaks');
id = ''; try, ltratio('jumps', 3); catch e, id = e.identifier; end
[nf, nc] = chk(nf, nc, double(strcmp(id, 'ltratio:args')), 1, 0, 'ltratio(''jumps'', ...) refuses what is not a design');
% the route operation's ADFmax, linear form, envelope and regions, and the warning of a brittle regime
x3 = [-3 -2.4 -1.5]; D0 = ltratio('design', 'trend', 0);
[nf, nc] = chk(nf, nc, ltratio_mex('route', 'adfcdf', 0, [2 1 1.5], x3, -5), ltratio('det', 'adfcdf', D0, x3, -5, struct('g0', 1.5)), 1e-12, 'ADFmax DU with a fixed start: the general engine');
[nf, nc] = chk(nf, nc, ltratio_mex('route', 'adfcdf', 0, [2 0 0], x3, 0), ltratio_mex('adfmax', 2, x3, 2, 0, 0), 1e-9, 'ADFmax DU, zero start (router auto)');
[nf, nc] = chk(nf, nc, ltratio_mex('route', 'lincdf', 0, [1 0 0], [-0.6 -0.2639], 0, -3.5, NaN), ltratio('lincdf', [-0.6 -0.2639], -3.5, 'DK', 0), 1e-9, 'the linear form through the router');
[nf, nc] = chk(nf, nc, ltratio_mex('route', 'envelope', 0, [1 0 0], [-5 -10], 0.05), ltratio('envelope', [-5 -10], 'DK'), 1e-8, 'the envelope through the router');
[nf, nc] = chk(nf, nc, ltratio_mex('route', 'region', 0, [1 0 0], 1, -5, -3.5, -0.2639), ltratio_mex('lincdf', -0.2639, -3.5, 1, -5), 1e-9, 'the region below a line through the router');
[nf, nc] = chk(nf, nc, ltratio_mex('route', 'region', 0, [1 1 1.5], 2, -5, -2, 0), ltratio('det', 'cdf_old', ltratio('design', 'trend', -1), -2, -5, struct('g0', 1.5)), 1e-10, 'the region of case DK with a fixed start: the general engine');
lastwarn('');
ws = warning('off', 'ltratio:brittle'); ltratio_mex('route', 'cdf_old', 0, [2 1 0.5], -5, -20, 2); warning(ws);
[~, wid] = lastwarn; [nf, nc] = chk(nf, nc, double(strcmp(wid, 'ltratio:brittle')), 1, 0, 'the warning ltratio:brittle of the router (DU, fixed start, c0 > 0 at c = -20)');
% the general engine's method: the line integral with the explicit kernel ('line') and the inversion on paths ('paths')
T2 = ltratio('design', 'trend', 2); xt = [-4 -3.2 -2.5 -1.8];
Fl = ltratio('det', 'cdf_old', T2, xt, -5, struct('method', 'line')); Fp = ltratio('det', 'cdf_old', T2, xt, -5, struct('method', 'paths'));
[nf, nc] = chk(nf, nc, Fl, Fp, 1e-10, 'quadratic trend: the line integral against the paths');
[nf, nc] = chk(nf, nc, ltratio('det', 'cdf_old', T2, xt, -5), Fl, 0, 'quadratic trend at c0 = 0: auto is the line integral');
[nf, nc] = chk(nf, nc, ltratio('det', 'cdf_old', T2, xt, -50), ltratio('det', 'cdf_old', T2, xt, -50, struct('method', 'paths')), 0, 'quadratic trend at c = -50: auto is the paths');
[nf, nc] = chk(nf, nc, ltratio('cdf_old', xt, T2, -5, struct('method', 'paths')), Fp, 0, 'the router with a design and opts.method paths');
[nf, nc] = chk(nf, nc, ltratio('cdf_old', xs, DT, -5, struct('method', 'line')), ltratio('cdf_old', xs, 'DT', -5, struct('method', 'single')), 0, 'a classical design with line: the classical line integral');
[nf, nc] = chk(nf, nc, ltratio('icdf_old', 0.05, T2, -5, struct('method', 'line')), ltratio('icdf_old', 0.05, T2, -5, struct('method', 'paths')), 1e-9, 'quantile of the quadratic trend by both methods');
msg = ''; try, ltratio('det', 'cdf_old', T2, xt, -5, struct('method', 'line', 'gls', -13.5)); catch e, msg = e.message; end
[nf, nc] = chk(nf, nc, double(contains(msg, 'GLS detrending is not covered')), 1, 0, 'method line refuses GLS detrending');
% with this folder ahead of matlab/ on the path: the user-level routines on the C router (the old functions of the
% t-ratio: LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF compute by the formula along parabolas in MATLAB, DFDET_PAR)
if exist('ltratio_croute', 'file') == 2 && ltratio_croute('on')
    [nf, nc] = chk(nf, nc, ltratio_cdf_old(xs, 'DT', -5), ltratio('cdf_old', xs, 'DT', -5), 1e-9, 'ltratio_cdf_old on the C router');
    [nf, nc] = chk(nf, nc, ltratio_cdf_old([-3.5 -2.5], dfdet_perron('C', 0.3), -5), ltratio('det', 'cdf_old', PC, [-3.5 -2.5], -5), 1e-12, 'ltratio_cdf_old with a design on the C router');
    [nf, nc] = chk(nf, nc, adfmax_cdf(x3, 'DU', -5, struct('g0', 1.5)), ltratio('det', 'adfcdf', D0, x3, -5, struct('g0', 1.5)), 1e-12, 'adfmax_cdf with a fixed start on the C router');
    % (the default for a design of a classical case with a fixed start is the single inversion of Bao and Kan, within 1e-11
    % of the general engine; opts.method = 'engine' gives the general engine's value)
    Pg = ltratio('det', 'lincdf', ltratio('design', 'trend', -1), -0.2639, -3.5, -5, struct('g0', 1.5));
    [nf, nc] = chk(nf, nc, ltratio_lincdf(-0.2639, -3.5, dfdet_trend(-1), -5, struct('g0', 1.5, 'method', 'engine')), Pg, 1e-12, 'ltratio_lincdf of a design with a fixed start on the C router (method engine)');
    [nf, nc] = chk(nf, nc, ltratio_lincdf(-0.2639, -3.5, dfdet_trend(-1), -5, struct('g0', 1.5)), Pg, 1e-10, 'ltratio_lincdf of a design with a fixed start on the C router');
    [nf, nc] = chk(nf, nc, power_envelope([-5 -10], 'DG'), ltratio('envelope', [-5 -10], 'DG'), 1e-8, 'power_envelope on the C router');
    [nf, nc] = chk(nf, nc, ltratio_cdf_old(xt, dfdet_trend(2), -5, struct('method', 'line')), Fl, 0, 'ltratio_cdf_old with a design and method line on the C router');
    [nf, nc] = chk(nf, nc, ltratio_icdf_old(0.05, dfdet_trend(2), -5, struct('method', 'paths')), ltratio('icdf_old', 0.05, T2, -5, struct('method', 'paths')), 0, 'ltratio_icdf_old with a design and method paths on the C router');
    id = ''; try, ltratio_cdf_old(-20, 'DU', -551); catch e, id = e.identifier; end
    [nf, nc] = chk(nf, nc, double(strcmp(id, 'ltratio:args')), 1, 0, 'the checks of the MATLAB routines before the C router');
end
fprintf('%d checks, %d failed\n', nc, nf);
if nf, exit(1); end
clear back
