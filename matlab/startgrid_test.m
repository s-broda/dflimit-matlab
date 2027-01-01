function nfail = startgrid_test(strict)
%STARTGRID_TEST  A fixed start: laws refused until January 2027, far starts above the unit root, and laws without a value.
%
%   nfail = STARTGRID_TEST makes the checks of test/startgrid.jl of the Julia
%   engine DFLimit.jl (and of c/dfl_test_startgrid.c) and returns the number
%   of failures: laws that were refused although the formula computes them
%   (the break of the side on which the parabola turns, and the leaves of its
%   table above it), and far starts above the unit root, where the grid follows
%   the joint transform of U and V; then laws whose integrals need exponentials
%   beyond the range of double precision: NaN at every argument, at once, with
%   a warning.  The laws, the values and what each value is:
%   validation/startgrid_ref.txt, a copy of c/test/startgrid_ref.txt (see
%   c/test/startgrid.jl).  With the folder c/mex ahead on the path the C engine
%   computes the values of the public functions.
%   STARTGRID_TEST(true) raises an error at the end when a check has failed.
%
%   See also FARSTART_TEST, START_TEST, NODES_TEST, DFDET_PAR.
if nargin < 1 || isempty(strict), strict = false; end
here = fileparts(mfilename('fullpath')); NC = 0; NF = 0; WORST = 0; t00 = tic;
s1 = ltratio_switch('shortcuts',false); s2 = ltratio_switch('fast',true); ws = warning; warning('on','dfdet:parabola');
cl = onCleanup(@() restore_(s1,s2,ws));
    function chk(d_,tol_,what_)
        NC = NC + 1; d_ = max(d_(:),[],'includenan'); if ~(d_ <= WORST), WORST = d_; end
        if ~(d_ <= tol_), NF = NF + 1; fprintf('FAIL %s: %.3g, tolerance %.1g\n',what_,d_,tol_); end
    end
    function ok(c_,what_)
        NC = NC + 1; if ~c_, NF = NF + 1; fprintf('FAIL %s\n',what_); end
    end
L = strsplit(strtrim(fileread(fullfile(here,'validation','startgrid_ref.txt'))),newline); L = L(~startsWith(L,'#')); nr = 0;
for i = 1:numel(L)
    s = strsplit(strtrim(L{i})); d = s{2}; a = str2double(s(3:end)); c = a(1); n = a(7); x = a(8:7+n); F = a(8+n:7+2*n); what = strjoin(s(1:7),' ');
    if d(1) == 't', D = dfdet_trend(str2double(d(2:end))); else, D = dfdet_perron(d(1),str2double(d(3:end))); end
    o = struct('g0',a(3),'c0',a(2)); if a(4) ~= 0, o.gls = a(4); end, if a(5), o.vol = volpath(0.35,[3 1]); c = [c 2*c]; end %#ok<AGROW>
    dfdet_cache('clear'); dfdet_par('warnreset'); lastwarn('');
    switch s{1}
        case 'R'
            % (at once, whatever the argument, in vectors too)
            nr = nr + 1; [F,info] = dfdet_cdf([-1 0 2],D,c,o); w = lastwarn; y = linspace(-3,3,100);
            ok(all(isnan(F)) && info.nhanded == 3,[what ': NaN']); ok(contains(w,'range of double precision') && contains(w,'NaN is returned'),[what ': the warning: ' w]);
            ok(all(isnan([dfdet_cdf(y,D,c,o), dfdet_pdf(y,D,c,o)])),[what ': NaN of a vector']); ok(isnan(dfdet_icdf(0.5,D,c,o)),[what ': NaN of a quantile']);
        case 'I'
            % (the public functions take a fixed start up to c = 4: the law itself, by the MATLAB programs)
            chk(abs(dfdet_par('value',D,c,o,x) - F),a(6),what);
        otherwise
            [G,info] = dfdet_cdf(x,D,c,o); w = lastwarn; chk(abs(G - F),a(6),what); ok(isempty(w) && info.nhanded == 0,[what ': ' w]);
            if s{1} == 'M', G = dfdet_cdf(linspace(-8,8,161),D,c,o); chk(max(cummax(G) - G),1e-9,[what ': F falls']); end
    end
end
ok(numel(L) >= 24 && nr >= 4,'the number of laws');
fprintf('startgrid_test: %d laws, %d checks, %d failed, largest %.2e (%.0f s)\n',numel(L),NC,NF,WORST,toc(t00));
nfail = NF; if strict && NF > 0, error('startgrid_test:failed','%d checks failed.',NF); end
end

function restore_(s1,s2,ws)
ltratio_switch('shortcuts',s1); ltratio_switch('fast',s2); warning(ws);
end
