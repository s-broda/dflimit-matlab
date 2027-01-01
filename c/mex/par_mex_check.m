function nfail = par_mex_check(ref)
%PAR_MEX_CHECK  The t-ratio's distribution by the formula along parabolas through the MEX file: LTRATIO('cdf'),
%   LTRATIO('pdf') and LTRATIO('icdf') against the reference values of DFLimit.jl in c/test/par_ref.txt (written by
%   c/test/par_ref.jl), and the interface of LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF of the MATLAB programs.
%
%   nfail = PAR_MEX_CHECK checks, for every case of the file (designs and case strings, the starts, GLS detrending, the
%   statistic that detrends first, c0 on both sides, volatility paths with a scalar or a vector c, c up to 12): F within
%   1e-10 of the reference set into [0, 1] (as the C engine sets F since 14 December 2026; DFLimit.jl gives up to
%   1 + 1.1e-10 in case 252), f within 1e-10 max(1, |f|) (1e-9 inside |x| < 0.1 for a fixed start with |c g0| >= 25, where both programs
%   return noise of order 1e-8 for a density of 1e-40), quantiles within 1e-9 max(1, |q|) or |dq| f(q) <= 1e-10; the refusals of the file; the
%   guard's count of the values handed to the old engines, law by law (LTRATIO('handed'), with the shortcuts off; all other
%   checks at the setting of LTRATIO('shortcuts') as it is); then the options (method and
%   engine removed, rule only with verified, unknown options, c > 12, a fixed start above c = 4, a case string with
%   opts.start), verified (agreement, NaN with the warning dfdet:verified beyond vtol, the error where the old engines refuse), the
%   warning dfdet:parabola of the guard, the info outputs, opts.rho ~= 1 as the old functions, the old functions under
%   'cdf_old', 'pdf_old', 'icdf_old'; the turning side (c0 x < 0) against the classical engine in five classical cases,
%   among them c0 > c > 0 with no value handed on; and, with the MATLAB programs on the path behind this folder, their functions
%   (LTRATIO_CDF, ..., DFDET_ICDF) on the C engine (info.engine 'C') against their own route in MATLAB
%   (LTRATIO_SWITCH('mex', false), DFDET_PAR) on every case of the file (F, f within 1e-10, quantiles 1e-9 relative).  The reference file is
%   par_ref.txt beside this file (the zip of the MEX file) or c/test/par_ref.txt of the repository; PAR_MEX_CHECK(ref)
%   takes another.  An error at the end where a check failed.  Run with this folder on the path; about half a minute
%   alone, a few minutes with the MATLAB programs.
here = fileparts(mfilename('fullpath'));
if nargin < 1 || isempty(ref)
    ref = fullfile(here, 'par_ref.txt');                  % (beside it in the zip of the MEX file, c/test in the repository)
    if exist(ref, 'file') ~= 2, ref = fullfile(here, '..', 'test', 'par_ref.txt'); end
end
t00 = tic; nfail = 0; nchk = 0; worst = [0 0 0];
function ok(cond, what)
    nchk = nchk + 1;
    if ~cond, nfail = nfail + 1; fprintf('FAIL %s\n', what); end
end
% ---- the reference file
L = splitlines(fileread(ref)); cases = containers.Map('KeyType','char','ValueType','any');
vals = containers.Map('KeyType','char','ValueType','any'); refus = {}; neng = containers.Map('KeyType','char','ValueType','double');
for k = 1:numel(L)
    s = strsplit(strtrim(L{k}));
    if isempty(s{1}) || s{1}(1) == '#', continue, end
    switch s{1}
        case {'C','K'}, cases(s{2}) = s;
        case {'F','f','Q'}
            key = [s{2} ':' s{1}]; v = [str2double(s{3}) str2double(s{4})];
            if isKey(vals,key), vals(key) = [vals(key); v]; else, vals(key) = v; end
        case 'R', refus{end+1} = s; %#ok<AGROW>
        case 'N', neng(s{2}) = str2double(s{3});
        case 'X', cases(s{2}) = [];                % (a law beyond the users' limit, through the C engine's law itself only)
    end
end
ids = keys(cases); ids = ids(~cellfun(@isempty, values(cases, ids))); [~,o] = sort(cellfun(@str2double, ids)); ids = ids(o);
ws = warning('off', 'dfdet:parabola');
nv = 0; nqf = 0;
for k = 1:numel(ids)
    id = ids{k}; [target, c, opts, gap] = refcase(cases(id));
    for kind = 'FfQ'
        key = [id ':' kind]; if ~isKey(vals,key), continue, end
        V = vals(key); x = V(:,1).'; r = V(:,2).';
        fn = struct('F','cdf','f','pdf','Q','icdf'); fn = fn.(kind);
        try
            v = ltratio(fn, x, target, c, opts);
        catch e
            ok(false, sprintf('case %s %s: %s', id, kind, e.message)); continue
        end
        switch kind
            case 'F', d = abs(v - min(max(r, 0), 1)); tol = 1e-10 + 0*d;   % (the reference in [0, 1], as the C engine returns F)
            case 'f', d = abs(v - r)./max(1, abs(r)); d(isinf(r) & v == r) = 0; tol = 1e-10 + 0*d; if gap, tol(abs(x) < 0.1) = 1e-9; end
            case 'Q', d = abs(v - r)./max(1, abs(r)); tol = 1e-9 + 0*d;
        end
        j = find('FfQ' == kind); nv = nv + numel(x);
        % (an error in a quantile is the error in F divided by the density, so in the far tails, where the density is tiny, rounding
        % in F alone moves q by more than 1e-9: such a quantile passes if |dq| f(q) is within F's tolerance)
        if kind == 'Q' && ~all(d <= tol)
            m = find(~(d <= tol)); dF = abs(v(m) - r(m)).*ltratio('pdf', r(m), target, c, opts); m = m(dF <= 1e-10);
            for i = reshape(m, 1, []), fprintf('quantile by the error in F: case %s at p = %.17g: difference %.3g in q\n', id, x(i), v(i) - r(i)); end
            nqf = nqf + numel(m); d(m) = 0;
        end
        worst(j) = max([worst(j) d(tol == min(tol))]);   % (the largest difference outside the listed exception)
        bad = ~(d <= tol);
        ok(~any(bad), sprintf('case %s %s at x = %s: differences %s', id, kind, mat2str(x(bad),6), mat2str(d(bad),3)));
    end
    if isKey(neng, id)
        % (a count of the method: with the shortcuts a law taken from fixed coefficients has no table to count in, so they are off here)
        sc = ltratio('shortcuts', 0); back = onCleanup(@() ltratio('shortcuts', sc)); ltratio('clear');   % (from an empty cache, in Julia's order: F, f, quantiles)
        for kind = 'FfQ'
            key = [id ':' kind]; if ~isKey(vals,key), continue, end
            V = vals(key); fn = struct('F','cdf','f','pdf','Q','icdf'); ltratio(fn.(kind), V(:,1).', target, c, opts);
        end
        n = ltratio('handed', target, c, opts); clear back
        ok(n == neng(id), sprintf('case %s: the guard handed on %d values, Julia %d', id, n, neng(id)));
    end
end
warning(ws);
fprintf('reference values: %d cases, %d values; largest differences F %.3g, f %.3g (relative to max(1, f)), quantiles %.3g (relative to max(1, |q|)); the guard''s count in %d laws\n', ...
    numel(ids), nv, worst(1), worst(2), worst(3), numel(keys(neng)));
% ---- the refusals of the file
for k = 1:numel(refus)
    s = refus{k}; [target, c, opts] = refcase(cases(s{3}));
    fn = s{2}; if strcmp(fn, 'quantile'), fn = 'icdf'; end
    msg = ''; try, ltratio(fn, str2double(s{4}), target, c, opts); catch e, msg = e.message; end
    ok(~isempty(msg), sprintf('refusal of case %s (%s) not raised', s{3}, strjoin(s(5:end), ' ')));
end
fprintf('refusals: %d; quantiles beyond 1e-9 in q passed by the error in F, |dq| f(q) <= 1e-10: %d\n', numel(refus), nqf);
% ---- the interface (that of LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF of the MATLAB programs)
xs = [-3.5 -2.86 -2 -1 0.3]; DU = ltratio('design', 'trend', 0); PC = ltratio('design', 'perron', 'C', 0.5);
F = ltratio('cdf', xs, 'DU', -5);
ok(isequal(F, ltratio('cdf', xs, DU, -5)), 'a case string computes as its design (bit for bit)');
ok(isequal(ltratio('cdf', xs, 'SU', -5), ltratio('cdf', xs, DU, -5, struct('start', 'stationary'))), 'case SU as the design with the stationary start');
ok(isequal(ltratio('cdf', xs, 'DG', -5), ltratio('cdf', xs, ltratio('design', 'trend', 1), -5, struct('gls', -13.5))), 'case DG as the trend design detrended at -13.5');
ok(isequal(ltratio('cdf', xs, 'DT', -5, struct('g0', 1.5)), ltratio('cdf', xs, ltratio('design', 'trend', 1), -5, struct('g0', 1.5))), 'a fixed start, case DT and its design');
ok(isequal(size(ltratio('cdf', [xs; xs], 'DU', -5)), [2 5]), 'the values in the shape of x');
for f = {'method', 'engine'}
    for w = {'cdf', 'pdf', 'icdf'}
        x = -2; if strcmp(w{1}, 'icdf'), x = 0.05; end
        msg = ''; try, ltratio(w{1}, x, 'DU', -5, struct(f{1}, 'auto')); catch e, msg = e.message; end
        ok(contains(msg, ['the option ' f{1} ' was removed']) && contains(msg, [w{1} '_old']), sprintf('%s with opts.%s: %s', w{1}, f{1}, msg));
    end
end
o = struct('rho', 0.6, 'method', 'lines');
ok(isequal(ltratio('cdf', xs, 'DU', -5, o), ltratio('cdf_old', xs, 'DU', -5, o)), 'opts.rho ~= 1 with method: the old functions');
ok(isequal(ltratio('icdf', 0.05, PC, -5, struct('rho', 0.6)), ltratio('icdf_old', 0.05, PC, -5, struct('rho', 0.6))), 'opts.rho ~= 1, a design: the old quantile');
msg = ''; try, ltratio('cdf', -2, 'DU', -5, struct('rule', 'present')); catch e, msg = e.message; end
ok(contains(msg, 'unknown option rule') && contains(msg, 'verified = true only'), ['rule without verified: ' msg]);
ok(isequal(ltratio('cdf', xs, PC, -5, struct('verified', true, 'rule', 'present', 'hfac', 1)), ltratio('cdf', xs, PC, -5)), 'rule and hfac with verified: the formula''s values');
msg = ''; try, ltratio('cdf', -2, 'DU', -5, struct('tol', 1e-9)); catch e, msg = e.message; end
ok(contains(msg, 'unknown option tol'), ['tol for cdf: ' msg]);
msg = ''; try, ltratio('cdf', -2, 'DU', 13); catch e, msg = e.message; end
ok(contains(msg, 'computed for c <= 12'), ['c = 13: ' msg]);
msg = ''; try, ltratio('icdf', 0.05, PC, [0 13], struct('vol', struct('breaks', 0.5, 'omega', [1 2]))); catch e, msg = e.message; end
ok(contains(msg, 'computed for c <= 12'), ['c = [0 13] with vol: ' msg]);
ok(isfinite(ltratio('cdf', 0.5, 'DK', 12, struct('c0', 12))), 'c = 12 computed');
msg = ''; try, ltratio('cdf', -2, 'DU', -551); catch e, msg = e.message; end
ok(contains(msg, 'at least -550'), ['c = -551: ' msg]);
msg = ''; try, ltratio('cdf', -2, 'DU', -5, struct('start', 'stationary')); catch e, msg = e.message; end
ok(contains(msg, 'apply to a design'), ['a case string with opts.start: ' msg]);
msg = ''; try, ltratio('cdf', -2, 'SU', -5, struct('g0', 1)); catch e, msg = e.message; end
ok(contains(msg, 'cases DK, DU, DT only'), ['case SU with g0: ' msg]);
msg = ''; try, ltratio('cdf', -2, DU, -5, struct('start', 'zero', 'g0', 1)); catch e, msg = e.message; end
ok(contains(msg, 'exclude each other'), ['a design with start zero and g0: ' msg]);
msg = ''; try, ltratio('det', 'cdf', DU, -2, -5, struct('method', 'paths')); catch e, msg = e.message; end
ok(contains(msg, 'method was removed'), ['ltratio(''det'', ''cdf'') with a method: ' msg]);
% a fixed start (g0 ~= 0) above c = 4 is refused (PAR_CMAX_FIXED; 3 before December 2026); c = 3 and 4, and g0 = 0 above
% it, are computed; the old functions keep their range
M3 = 'with a fixed start the distribution is computed for c <= 4';
R3 = {@() ltratio('cdf', -2, DU, 4.5, struct('g0', 0.5)), @() ltratio('pdf', 0, ltratio('design', 'trend', 1), 9, struct('g0', -1)), ...
      @() ltratio('icdf', 0.5, ltratio('design', 'trend', -1), 5, struct('g0', 2)), @() ltratio('cdf', 0, 'DK', 6, struct('g0', 1)), ...
      @() ltratio('pdf', 0, PC, 7, struct('g0', 0.3)), @() ltratio('icdf', 0.05, 'DT', 4.01, struct('g0', 1.5)), ...
      @() ltratio('cdf', -2, DU, [-2 5], struct('g0', 1, 'vol', struct('breaks', 0.5, 'omega', [1 2]))), ...
      @() ltratio('det', 'cdf', DU, -2, 4.5, struct('g0', 0.5))};
for k = 1:numel(R3)
    msg = ''; try, R3{k}(); catch e, msg = e.message; end
    ok(contains(msg, M3), sprintf('a fixed start above c = 4, call %d: %s', k, msg));
end
ok(isfinite(ltratio('cdf', 0.5, 'DU', 3, struct('g0', 1.5))), 'case DU, c = 3, g0 = 1.5: computed');
ok(isfinite(ltratio('cdf', 30, DU, 4, struct('g0', 2))), 'an intercept at c = 4, g0 = 2 (the limit): computed');
ok(isequal(ltratio('cdf', xs, DU, 9, struct('start', 'fixed', 'g0', 0)), ltratio('cdf', xs, DU, 9)), 'start fixed with g0 = 0 at c = 9: the zero start');
ok(isfinite(ltratio('det', 'cdf_old', DU, -2, 5, struct('g0', 1))), 'the old function at c = 5, g0 = 1: computed');
% the quantiles: the defaults x0 = -1.5, tol = 1e-11, the options, info
[q, info] = ltratio('icdf', [0.01 0.05 0.5], 'DU', -5);
ok(isequal(q, ltratio('icdf', [0.01 0.05 0.5], 'DU', -5, struct('x0', -1.5, 'tol', 1e-11))), 'icdf: the defaults x0 = -1.5, tol = 1e-11');
ok(max(abs(q - ltratio('icdf', [0.01 0.05 0.5], 'DU', -5, struct('x0', -4, 'tol', 1e-13)))) < 1e-9, 'icdf from x0 = -4 to tol = 1e-13');
ok(max(abs(info.F - [0.01 0.05 0.5])) < 1e-12 && all(info.conv) && strcmp(info.method, 'parabola') && info.nhanded == 0, 'icdf: info.F, info.conv, info.method, info.nhanded');
[~, info] = ltratio('cdf', xs, PC, -5);
ok(strcmp(info.method, 'parabola') && info.nhanded == 0 && isfield(info, 'time'), 'cdf: info');
% verified: agreement without a warning, the warning beyond vtol, the error where the old engines refuse
lastwarn('');
Fv = ltratio('cdf', xs, 'DU', -5, struct('verified', true)); [~, wid] = lastwarn;
ok(isequal(Fv, F) && isempty(wid), 'verified: the formula''s values, no warning (case DU)');
lastwarn(''); ws = warning('on', 'dfdet:verified');
% (the two evaluations are so close that they may agree to the last bit somewhere: a value is then returned, rightly, and must be the
% formula's own; at least one of 21 arguments, and of 9 quantiles, must be NaN, and the warning must count the NaN)
xv = -4:0.2:0; Fp = ltratio('cdf', xv, PC, -5);
Fw = ltratio('cdf', [xv NaN], PC, -5, struct('verified', true, 'vtol', 1e-30)); [msg, wid] = lastwarn; warning(ws);
nn = isnan(Fw(1:21)); if sum(nn) == 1, pl = ''; else, pl = 's'; end
ok(strcmp(wid, 'dfdet:verified') && any(nn) && isnan(Fw(22)) && isequal(Fw(~nn), Fp(~nn)) ...
    && contains(msg, sprintf('NaN is returned at the %d argument%s', sum(nn), pl)), ...
    ['verified with vtol = 1e-30: NaN with the warning dfdet:verified (' wid ': ' msg ')']);
lastwarn(''); ws = warning('on', 'dfdet:verified'); pv = 0.05:0.1:0.85; qp = ltratio('icdf', pv, 'DT', -5);
qw = ltratio('icdf', pv, 'DT', -5, struct('verified', true, 'vtol', 1e-30)); [~, wid] = lastwarn; warning(ws); nn = isnan(qw);
ok(strcmp(wid, 'dfdet:verified') && any(nn) && isequal(qw(~nn), qp(~nn)), ['icdf, verified with vtol = 1e-30: NaN with the warning dfdet:verified (' wid ')']);
msg = ''; try, ltratio('cdf', -2, 'DK', 0, struct('g0', 2.5, 'verified', true)); catch e, msg = e.message; end
ok(contains(msg, 'no second evaluation'), ['verified where the old engines refuse: ' msg]);
% the guard: with a fixed start NaN with the warning dfdet:parabola where the exponentials leave double precision (case DK, c = 2.26, g0 = 34.9);
% case DK at c = -60, g0 = 6 at three points against values in extended precision, case DT at c = -100, g0 = 3, c0 = 5 and case
% DK at c = 10, c0 = 9: nothing refused
ltratio('clear'); lastwarn(''); ws = warning('on', 'dfdet:parabola');   % (a warning turned off does not reach lastwarn)
[Fg, info] = ltratio('cdf', [26 27], 'DK', 2.26, struct('g0', 34.9)); [msg, wid] = lastwarn; warning(ws);
ok(strcmp(wid, 'dfdet:parabola') && contains(msg, 'NaN is returned') && info.nhanded == 2 && all(isnan(Fg)), sprintf('the guard at DK c = 2.26, g0 = 34.9: warning %s, %d values refused', wid, info.nhanded));
[Fg, info] = ltratio('cdf', [-34.3 -33.3 -32.3], 'DK', -60, struct('g0', 6));
ok(max(abs(Fg - [0.026773420370113 0.516283313458735 0.980875937963955])) < 1e-10 && info.nhanded == 0, 'DK c = -60, g0 = 6: F, nothing refused');
ltratio('clear'); [~, info] = ltratio('cdf', [-23.9 -22.7 -21.6], 'DT', -100, struct('c0', 5, 'g0', 3));
ok(info.nhanded == 0, sprintf('DT c = -100, g0 = 3, c0 = 5: %d values handed on', info.nhanded));
ltratio('clear'); x6 = [-3 -1 0.5 1 2 3e3];
[F6, info] = ltratio('cdf', x6, 'DK', 10, struct('c0', 9)); f6 = ltratio('pdf', x6, 'DK', 10, struct('c0', 9));
ok(info.nhanded == 0 && ltratio('handed', 'DK', 10, struct('c0', 9)) == 0 && all(isfinite([F6 f6])), sprintf('DK c = 10, c0 = 9: %d values handed on', info.nhanded));
% near x* far below the unit root (A in L on the table's leaves): DK c = -80, c0 = 2 against the classical engine's double
% integral (F was 1 + 5e-9 there before), the density about 1e-12
xs8 = -2 * (1 + [-1e-2 -1e-5 1e-5 1e-2]);
Fx = ltratio('cdf', xs8, 'DK', -80, struct('c0', 2)); fx = ltratio('pdf', xs8, 'DK', -80, struct('c0', 2));
Fxc = ltratio('cdf_old', xs8, 'DK', -80, struct('c0', 2, 'engine', 'classical', 'method', 'double'));
ok(max(abs(Fx - Fxc)) < 1e-11 && max(abs(fx)) < 1e-10, sprintf('near x*, DK c = -80, c0 = 2: F within %.3g of the classical engine, f %.3g', max(abs(Fx - Fxc)), max(abs(fx))));
% the old functions under their names
x3 = [-3 -2.2 -1.5];
ok(isequal(ltratio('cdf_old', x3, 'DU', -5), ltratio_mex('route', 'cdf_old', 0, [2 0 0], x3, -5, 0)), 'cdf_old: the router''s old function');
ok(isequal(ltratio('cdf_old', x3, 'DU', -5, struct('method', 'double')), ltratio_mex('dist', 2, x3, 2, -5, 0, 0, 0, 2, 0)), 'cdf_old with a method: the classical engine');
ok(max(abs(ltratio('cdf_old', x3, 'DU', -5) - ltratio('cdf', x3, 'DU', -5))) < 1e-9, 'cdf_old and cdf within 1e-9');
% the turning side (c0 x < 0: the side on which the parabola turns) by the split at the turn closed by the ray (as in
% DFLimit.jl), against the classical engine (the old functions with opts.engine 'classical'): below the unit root
% on both sides of x* = -2 sqrt(c0/2), the upper side (c0 < 0), and above the unit root with c0 > c > 0, where 0.6.0 handed
% every value to the classical engine (now none is handed on)
TC = {{'DU', -7, 2, [-4 -3 -2.5 -2*(1-1e-3) -2*(1+1e-3) -1.6 -1]}, {'DK', 0, 2, [-3.5 -2.02 -1.98 -1.2 -0.4]}, ...
      {'DT', -2, -15, [0.4 1.5 2.5 4 6]}, {'DU', -7, -7, [0.3 1 2 3.5]}, {'DK', 7, 8, [-15 -8 -4.2 -3.8 -2 -0.5]}};
for k = 1:numel(TC)
    [cas, c, c0, x] = TC{k}{:}; o = struct('c0', c0);
    ltratio('clear'); [Fn, info] = ltratio('cdf', x, cas, c, o); fn = ltratio('pdf', x, cas, c, o);
    oc = struct('c0', c0, 'engine', 'classical');
    dF = max(abs(Fn - ltratio('cdf_old', x, cas, c, oc))); fc = ltratio('pdf_old', x, cas, c, oc); df = max(abs(fn - fc)./max(1, abs(fc)));
    nh = ltratio('handed', cas, c, o);
    ok(dF < 1e-10 && df < 1e-9 && info.nhanded == 0 && nh == 0, sprintf('the turning side, case %s, c = %g, c0 = %g: F %.3g, f %.3g from the classical engine, %d values handed on', cas, c, c0, dF, df, nh));
    fprintf('the turning side, case %s, c = %g, c0 = %g: F within %.3g, f within %.3g (relative to max(1, f)) of the classical engine; %d values handed on\n', cas, c, c0, dF, df, nh);
end
% ---- the MATLAB programs, where they are on the path behind this folder: their functions hand the calls to the C engine
% (info.engine 'C'); with LTRATIO_SWITCH('mex', false) they compute in MATLAB (DFDET_PAR); the two routes on every case
% of the reference file
if exist('dfdet_par', 'file') == 2 && ltratio_croute('on')
    [Fc, ic] = ltratio_cdf(xs, 'DU', -5);
    ok(strcmp(ic.engine, 'C') && isequal(Fc, F), 'LTRATIO_CDF of the MATLAB programs on the C engine (info.engine ''C''), the values of LTRATIO(''cdf'')');
    sw = ltratio_switch('mex', false); [Fm, im] = ltratio_cdf(xs, 'DU', -5); ltratio_switch('mex', sw);
    ok(strcmp(im.engine, 'MATLAB') && max(abs(Fm - F)) < 1e-12, 'LTRATIO_SWITCH(''mex'', false): LTRATIO_CDF in MATLAB (info.engine ''MATLAB'')');
    dm = [0 0 0]; wm = {'', '', ''}; nm = 0; nqm = 0; nfm = 0; t1 = tic; ws = warning('off', 'dfdet:parabola');
    for k = 1:numel(ids)
        id = ids{k}; s = cases(id); if strncmp(s{3}, 'poly:', 5), continue, end   % (a design token of this file only)
        [fnm, args] = matcase(s);
        for kind = 'FfQ'
            key = [id ':' kind]; if ~isKey(vals, key), continue, end
            V = vals(key); x = V(:,1).';
            fn = fnm.(kind);
            try
                vc = fn(x, args{:});
                sw = ltratio_switch('mex', false); vm = fn(x, args{:}); ltratio_switch('mex', sw);
            catch e
                ltratio_switch('mex', true); ok(false, sprintf('case %s %s through the MATLAB programs: %s', id, kind, e.message)); continue
            end
            j = find('FfQ' == kind); nm = nm + numel(x);
            if kind == 'F', d = abs(vc - vm); else, d = abs(vc - vm)./max(1, abs(vm)); d(isinf(vm) & vc == vm) = 0; end
            if max(d) > dm(j), dm(j) = max(d); wm{j} = sprintf('case %s at x = %.6g', id, x(find(d == max(d), 1))); end
            if kind == 'Q' && ~all(d <= 1e-9)              % (or the error in F, |dq| f(q) <= 1e-10, as above)
                m = find(~(d <= 1e-9)); fd = fnm.f; dF = abs(vc(m) - vm(m)).*fd(vm(m), args{:}); m = m(dF <= 1e-10);
                for i = reshape(m, 1, []), fprintf('quantile by the error in F, against MATLAB: case %s at p = %.17g: difference %.3g in q\n', id, x(i), vc(i) - vm(i)); end
                nqm = nqm + numel(m); d(m) = 0;
            end
            if kind == 'f' && ~all(d <= 1e-10)             % (next to zero, where both values are rounding noise about a density of zero: c = -80)
                m = find(~(d <= 1e-10) & d <= 5e-10 & abs(x) < 0.1 & max(abs(vc), abs(vm)) < 1e-9); nfm = nfm + numel(m); d(m) = 0;
            end
            tl = 1e-10; if kind == 'Q', tl = 1e-9; end    % (the quantiles: both searches stop at |dx| < 1e-11 max(1, |x|))
            ok(all(d <= tl), sprintf('case %s %s: the C engine and the MATLAB route differ by %.3g', id, kind, max(d)));
        end
    end
    warning(ws);
    % one setting of the shortcuts for both sides, and OPTS.shortcuts for one call; the law without terms, whose value from
    % fixed coefficients differs from the formula's in the last digits
    D = dfdet_trend(-1); s0 = ltratio_switch('shortcuts'); bs = onCleanup(@() ltratio_switch('shortcuts', s0));
    off = struct('shortcuts', false); on = struct('shortcuts', true); x3 = [-3 -2 -1 0.5];
    a1 = ltratio('cdf', x3, 'DK', 0, off); a2 = ltratio('cdf', x3, 'DK', 0, on);
    ok(max(abs(a1 - a2)) < 1e-12 && ~isequal(a1, a2), 'the shortcuts: another evaluation, the same values');
    ok(isequal(dfdet_cdf(x3, D, 0, off), a1) && isequal(dfdet_cdf(x3, D, 0, on), a2), 'opts.shortcuts of DFDET_CDF on the C engine');
    ltratio_switch('shortcuts', false);
    ok(ltratio('shortcuts') == 0 && isequal(dfdet_cdf(x3, D), a1) && isequal(ltratio_cdf(x3, 'DK'), a1) && isequal(dfdet_cdf(x3, D, 0, on), a2) && ~ltratio_switch('shortcuts'), 'LTRATIO_SWITCH(''shortcuts'', false) holds for the MEX file, and a call may differ');
    ltratio('shortcuts', 1);
    ok(ltratio_switch('shortcuts') && isequal(dfdet_cdf(x3, D), a2), 'LTRATIO(''shortcuts'', 1) holds for the MATLAB programs');
    % (set while the folder of the MEX file is off the path, then with it)
    pth = path; bp = onCleanup(@() path(pth)); rmpath(here); r1 = ltratio_switch('shortcuts', false); r2 = ltratio_croute('on'); path(pth);
    ok(r1 && ~r2 && ~ltratio_switch('shortcuts') && ltratio('shortcuts') == 0, 'a setting made without the MEX file holds with it');
    ltratio_switch('shortcuts', true);
    % many laws in one call: DFDET_CDF_EACH, DFDET_ICDF_EACH hand them together to the MEX file; the values of one law at a
    % time bit for bit, whatever the setting
    V = {volpath(0.5, [1 2]), volpath([0.3 0.7], [1 2 0.5]), volpath([], 1)}; cs = -11:0; P = dfdet_perron('C', 0.3); T = dfdet_trend(1);
    for so = {on, off}
        o = so{1}; w = arrayfun(@(c) dfdet_cdf(-3.41, T, c, o), cs); [F, ie] = dfdet_cdf_each(-3.41, T, cs, o);
        ok(strcmp(ie.engine, 'C') && ie.laws == 12 && isequal(F, w), 'DFDET_CDF_EACH: a power curve');
        o.vol = V; w = cellfun(@(v) dfdet_cdf([-4 -3], P, 0, struct('vol', v, 'shortcuts', o.shortcuts)), V, 'UniformOutput', false);
        [F, ie] = dfdet_cdf_each({[-4 -3]}, P, 0, o); ok(isequal(F, w) && ie.nhanded == 0, 'DFDET_CDF_EACH: variance paths, two arguments a law');
        w = cellfun(@(v) dfdet_icdf(0.05, P, 0, struct('vol', v, 'shortcuts', o.shortcuts)), V); ok(isequal(dfdet_icdf_each(0.05, P, 0, o), w), 'DFDET_ICDF_EACH: variance paths');
        o = so{1}; w = [dfdet_cdf(-2, D, -3, setfield(o, 'c0', -3)), dfdet_cdf(-2, T, -3, setfield(o, 'gls', -13.5)), dfdet_cdf(-2, dfdet_detrend_first(P), -3, o)]; %#ok<SFLD>
        o.c0 = [-3 0 0]; o.gls = [NaN -13.5 NaN]; ok(isequal(dfdet_cdf_each(-2, {D, T, dfdet_detrend_first(P)}, -3, o), w), 'DFDET_CDF_EACH: designs, a local null value, GLS detrending');
        o = so{1}; o.vol = V{2}; w = [dfdet_cdf(-3, T, [0 -5 -10], o), dfdet_cdf(-3, T, [-10 0 0], o)]; ok(isequal(dfdet_cdf_each(-3, T, {[0 -5 -10], [-10 0 0]}, o), w), 'DFDET_CDF_EACH: a c for each regime');
        o = so{1}; o.x0 = -2; w = [dfdet_icdf(0.05, T, 0, o), dfdet_icdf(0.05, P, 0, o)]; ok(isequal(dfdet_icdf_each(0.05, {T, P}, 0, o), w), 'DFDET_ICDF_EACH: a start of the search');
    end
    F = dfdet_cdf_each([-Inf Inf NaN], T); ok(isequaln(F, [0 1 NaN]), 'DFDET_CDF_EACH: the ends and NaN');
    ltratio('clear'); w = dfdet_cdf([26 27], dfdet_trend(-1), 2.26, struct('g0', 34.9)); lastwarn(''); [F, ie] = dfdet_cdf_each({[26 27], -3}, dfdet_trend(-1), [2.26 0], struct('g0', [34.9 0])); [~, wid] = lastwarn;
    ok(isequaln(F{1}, w) && ie.nhanded == 2 && strcmp(wid, 'dfdet:parabola'), sprintf('DFDET_CDF_EACH: the guard''s warning and count (%d)', ie.nhanded));
    F = dfdet_cdf_each(-3.41, T, cs); ltratio_switch('mex', false); G = dfdet_cdf_each(-3.41, T, cs); ltratio_switch('mex', true); ok(max(abs(F - G)) < 1e-11, sprintf('DFDET_CDF_EACH: the C engine against MATLAB: %.3g', max(abs(F - G))));
    clear bp bs
    fprintf('the MATLAB programs: the C engine against their own route (DFDET_PAR) on %d values of the reference file: F %.3g (%s), f %.3g (%s), quantiles %.3g (%s), %d of them beyond 1e-9 passed by the error in F, %d densities below 1e-9 next to zero that differ by 1e-10 to 5e-10 (%.0f s)\n', ...
        nm, dm(1), wm{1}, dm(2), wm{2}, dm(3), wm{3}, nqm, nfm, toc(t1));
end
fprintf('par_mex_check: %d checks, %d failed (%.0f s)\n', nchk, nfail, toc(t00));
if nfail > 0, error('par_mex_check:fail', 'par_mex_check: %d checks failed', nfail); end
end

function [target, c, opts, gap] = refcase(s)
% the case of a C line (a design) or a K line (a case string) of the reference file
if s{1} == 'K'
    target = s{3}; c = str2double(s{4}); opts = struct('c0', str2double(s{5}), 'g0', str2double(s{6}));
    gap = opts.g0 ~= 0 && abs(c*opts.g0) >= 25;
    return
end
target = mkdesign(s{3}); c = str2double(s{4});
st = {'zero', 'fixed', 'stationary'};
opts = struct('c0', str2double(s{5}), 'start', st{str2double(s{6}) + 1}, 'g0', str2double(s{7}));
if ~strcmp(s{8}, 'NaN'), opts.gls = str2double(s{8}); end
nreg = str2double(s{9});
if nreg > 0
    v = str2double(s(10:end));
    opts.vol = struct('breaks', v(1:nreg-1), 'omega', v(nreg:2*nreg-1));
    if v(2*nreg) == 1, c = v(2*nreg+1:3*nreg); end
end
gap = strcmp(opts.start, 'fixed') && abs(c(1)*opts.g0) >= 25;
end

function D = mkdesign(tok)
if strncmp(tok, 'first:', 6), D = ltratio('design', 'first', mkdesign(tok(7:end))); return, end
if strncmp(tok, 'poly:', 5)                            % poly:K:deg:coefficients (one polynomial piece on [0, 1])
    p = str2double(strsplit(tok(6:end), ':'));
    D = struct('br', [0 1], 'C', reshape(p(3:end), p(2) + 1, p(1)), 'loc', 0, 'first', 0); return
end
if strncmp(tok, 'trend:', 6), D = ltratio('design', 'trend', str2double(tok(7:end))); return, end
p = strsplit(tok, ':');                                % perronX:k:lam1:...
D = ltratio('design', 'perron', p{1}(7), str2double(p(3:end)));
end

function [fn, args] = matcase(s)
% the case of a line of the reference file for the functions of the MATLAB programs: LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF
% for a case string, DFDET_CDF, DFDET_PDF, DFDET_ICDF for a design (DFDET_TREND, DFDET_PERRON, DFDET_DETREND_FIRST, VOLPATH)
if s{1} == 'K'
    fn = struct('F', @ltratio_cdf, 'f', @ltratio_pdf, 'Q', @ltratio_icdf);
    args = {s{3}, str2double(s{4}), struct('c0', str2double(s{5}), 'g0', str2double(s{6}))};
    return
end
fn = struct('F', @dfdet_cdf, 'f', @dfdet_pdf, 'Q', @dfdet_icdf);
c = str2double(s{4}); st = {'zero', 'fixed', 'stationary'};
opts = struct('c0', str2double(s{5}), 'start', st{str2double(s{6}) + 1}, 'g0', str2double(s{7}));
if ~strcmp(s{8}, 'NaN'), opts.gls = str2double(s{8}); end
nreg = str2double(s{9});
if nreg > 0
    v = str2double(s(10:end));
    opts.vol = volpath(v(1:nreg-1), v(nreg:2*nreg-1));
    if v(2*nreg) == 1, c = v(2*nreg+1:3*nreg); end
end
args = {matdesign(s{3}), c, opts};
end

function D = matdesign(tok)
if strncmp(tok, 'first:', 6), D = dfdet_detrend_first(matdesign(tok(7:end))); return, end
if strncmp(tok, 'trend:', 6), D = dfdet_trend(str2double(tok(7:end))); return, end
p = strsplit(tok, ':');                                % perronX:k:lam1:...
D = dfdet_perron(p{1}(7), str2double(p(3:end)));
end
