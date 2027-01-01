function nfail = spans_test(quick,strict)
%SPANS_TEST  The law depends on the span of the trend functions alone: polynomial trends of high order above all.
%
%   nfail = SPANS_TEST makes the checks of test/spans.jl of the Julia engine
%   DFLimit.jl (and of c/dfl_test_spans.c) and returns the number of failures:
%   polynomial trends of orders 3 to 12 in powers and in Legendre polynomials
%   against stored values of the same polynomials cut into eight pieces with
%   coefficients made in 256 bits (validation/spans_ref.txt, a copy of
%   c/test/spans_ref.txt), with regimes, GLS detrending and a fixed start;
%   then dependent, zero and nearly dependent trend functions, with the
%   warning dfdet:span where the span is not resolved.  The programs of MATLAB
%   only: the MEX file is switched off meanwhile.
%   SPANS_TEST(true) takes every fifth stored value; SPANS_TEST(quick,true)
%   raises an error at the end when a check has failed.
%
%   See also DFDET_SPAN, DFDET_TREND, DFDET_LTREND, FARSTART_TEST, NODES_TEST.
if nargin < 1 || isempty(quick), quick = false; end
if nargin < 2 || isempty(strict), strict = false; end
here = fileparts(mfilename('fullpath')); NC = 0; NF = 0; WORST = 0; t00 = tic; last = ''; n0 = 0; f0 = 0;
s1 = ltratio_switch('mex',false); s2 = ltratio_switch('shortcuts',false); ws = warning; warning('on','dfdet:span'); warning('on','dfdet:parabola');
cl = onCleanup(@() restore_(s1,s2,ws));
    function chk(d_,tol_,what_)
        NC = NC + 1; d_ = max(d_(:),[],'includenan'); if ~(d_ <= WORST), WORST = d_; end
        if ~(d_ < tol_), NF = NF + 1; fprintf('FAIL %s: %.3g, tolerance %.1g\n',what_,d_,tol_); end
    end
    function ok(c_,what_)
        NC = NC + 1; if ~c_, NF = NF + 1; fprintf('FAIL %s\n',what_); end
    end
    function sec(s_)
        if ~isempty(last), fprintf('%-90s %4d checks, %d failed, largest %.2e\n',last,NC - n0,NF - f0,WORST); end
        last = s_; n0 = NC; f0 = NF; WORST = 0;
    end
V2 = volpath(0.4,[1 2.5]); T = @dfdet_trend; L = @dfdet_ltrend;

sec('polynomial trends in powers and in Legendre polynomials, orders 3 to 12');
S = strsplit(strtrim(fileread(fullfile(here,'validation','spans_ref.txt'))),newline); S = S(~startsWith(S,'#')); if quick, S = S(1:5:end); end
R = cellfun(@(l) strsplit(strtrim(l)),S,'UniformOutput',false); key = cellfun(@(r) strjoin(r(1:6),' '),R,'UniformOutput',false);
[ks,~,ik] = unique(key,'stable');
for j = 1:numel(ks)
    r = R(ik == j); w = r{1}{1}; a = str2double(r{1}(2:6)); x = cellfun(@(s) str2double(s{7}),r); v = cellfun(@(s) str2double(s{8}),r);
    o = struct('g0',a(5)); if a(3), o.vol = V2; end, if a(4) ~= 0, o.gls = a(4); end
    for l = 1:2
        if strcmp(w,'first') && l == 2, continue, end
        if l == 1, D = T(a(1)); else, D = L(a(1)); end
        if strcmp(w,'first'), D = dfdet_detrend_first(D); end
        lastwarn('');
        if strcmp(w,'f'), chk(abs(dfdet_pdf(x,D,a(2),o) - v),1e-8,ks{j}); else, chk(abs(dfdet_cdf(x,D,a(2),o) - v),1e-10,ks{j}); end
        ok(isempty(lastwarn),ks{j});
    end
end

sec('the value that was wrong until version 0.6.0, and the other statistics');
D = T(8); E = L(8);
chk(abs(dfdet_cdf(-4,D) - 0.7051),5e-5,'dfdet_trend(8), c = 0, x = -4');
chk(abs(pt_cdf([10 20],D,-20) - pt_cdf([10 20],E,-20)),1e-6,'pt_cdf');
chk(abs(lm_cdf([-5 -4.5],D) - lm_cdf([-5 -4.5],E)),1e-6,'lm_cdf');
chk(abs(msb_cdf(0.1,D,0,struct('gls',-20)) - msb_cdf(0.1,E,0,struct('gls',-20))),1e-6,'msb_cdf');

sec('dependent and zero trend functions');
M = @(C,s) dfdet_determ([0 1],{C},s);
W = {M([1 0 1 2; 0 1 0 3],'dependent'), T(1); M([1 0 0; 0 1 0],'a zero function'), T(1); M([1e-9 0; 0 1e9],'sizes'), T(1); M([0 1; 0 0],'zero and one'), T(0)
     dfdet_fdesign(@(r) [1 sin(8*pi*r)^2 cos(8*pi*r)^2]), dfdet_fdesign(@(r) [1 cos(16*pi*r)])};
V = {struct, struct('vol',V2), struct('gls',-10)};
for i = 1:size(W,1), for m = 1:3, chk(abs(dfdet_cdf([-3 -2],W{i,1},-5,V{m}) - dfdet_cdf([-3 -2],W{i,2},-5,V{m})),1e-11,sprintf('design %d, variant %d',i,m)); end, end

sec('nearly dependent trend functions, with a warning; low orders left as they are');
D = dfdet_fdesign(@(r) [1 r exp(3*r) exp(3.0000001*r)]); E = dfdet_fdesign(@(r) [1 r exp(3*r) r*exp(3*r)]);
clear dfdet_span; dfdet_cache('clear'); lastwarn(''); v = dfdet_cdf([-3 -2],D,-5); [w,id] = lastwarn;
ok(strcmp(id,'dfdet:span') && contains(w,'nearly linearly dependent'),'the warning (exp(3r) and exp(3.0000001r))'); chk(abs(v - dfdet_cdf([-3 -2],E,-5)),1e-7,'exp(3r) and exp(3.0000001r)');
clear dfdet_span; dfdet_cache('clear'); lastwarn(''); v = dfdet_cdf([-6 -5],T(15)); [w,id] = lastwarn;
ok(strcmp(id,'dfdet:span') && contains(w,'dfdet_ltrend'),'the warning (dfdet_trend(15))'); chk(abs(v - dfdet_cdf([-6 -5],L(15))),1e-9,'dfdet_trend(15)');
ok(isequal(dfdet_span('resolved',T(4)),T(4)),'dfdet_trend(4) as it is');
warning('off','dfdet:span'); R = dfdet_span('resolved',T(20)); ok(size(R.C{1},2) >= 20,'the rank of dfdet_trend(20)');
sec('');
nfail = NF; fprintf('%d checks, %d failed (%.0f s)\n',NC,NF,toc(t00));
if strict && nfail > 0, error('spans_test: %d checks failed.',nfail); end
end

function restore_(s1,s2,ws)
ltratio_switch('mex',s1); ltratio_switch('shortcuts',s2); warning(ws); dfdet_cache('clear');
end
