function nfail = fast_test(quick,strict)
%FAST_TEST  The fast route of the formula along parabolas (DFDET_PAR, DFDET_TREE) against the route before it.
%
%   nfail = FAST_TEST compares the two routes of the MATLAB programs,
%   LTRATIO_SWITCH('fast',true) (the default: the transform at all nodes of
%   the grid from blocks of regimes merged beforehand, the table filled by
%   arrays of arguments on shared panels, a value from the table's local
%   polynomials) and LTRATIO_SWITCH('fast',false) (one evaluation of DFDET_MGF
%   a node, one plan of panels an argument), and tests DFDET_CDF_EACH and
%   DFDET_ICDF_EACH; it prints each comparison with its tolerance and a
%   PASS/FAIL mark and returns the number of failures.  The groups:
%    1. the blocks themselves against DFDET_MGF node by node: log D_V, the
%       polynomials P and N and the start's constant, |t| from 1e-6 to the
%       end of the grid (1e-10 relative; the roots of P are found by an
%       eigenvalue routine there);
%    2. distribution functions, densities and quantiles by the two routes:
%       designs, starts, GLS detrending, c from -480 to 2, c0 of both signs,
%       a few regimes and many, a vector c (1e-11 for the distribution
%       function, 1e-9 relative to max(1, f) for the density, 1e-8 for the
%       quantiles);
%    3. fixed starts with a large |c g0|, under GLS detrending too, where the
%       exponent of the start's factor is up to 1e5 and carries the
%       rounding of its coefficients (1e-7, the density 1e-6: next to x = 0,
%       where it is zero, the route before returns 2e-7 at 1 + r, g0 = 2.5,
%       the fast one 2e-8);
%    4. an estimated variance path with one regime an observation;
%    5. an array of arguments against calls one at a time (exact);
%    6. DFDET_CDF_EACH, DFDET_ICDF_EACH against DFDET_CDF, DFDET_ICDF, the
%       shapes of their results, equal laws, the cache, the refusals;
%    7. a fixed start far out (max |c| |g0| > 100) takes the route before, the
%       nodes' checks run on the blocks, and the quantile search ends at the root;
%    8. the bits of a value whatever was asked before;
%    9. the three laws without a parameter from fixed polynomials
%       (DFDET_CLASSIC) against values in extended precision (F 1e-15, 2e-14
%       relative in the lower tail) and against the formula, which groups 1 to
%       8 take for these laws too (LTRATIO_SWITCH('shortcuts',false)).
%   FAST_TEST(true) takes every third law of groups 2, 3 and 8;
%   FAST_TEST(quick,true) raises an error at the end when a check has failed.
%   The programs of MATLAB only: the MEX file is switched off meanwhile.
%
%   See also DFDET_TREE, DFDET_PAR, DFDET_CDF_EACH, LTRATIO_SWITCH, PAR_TEST.
if nargin < 1 || isempty(quick), quick = false; end
if nargin < 2 || isempty(strict), strict = false; end
nfail = 0; ntest = 0; t00 = tic;
s1 = ltratio_switch('mex',false); s2 = ltratio_switch('fast',true); s3 = ltratio_switch('shortcuts',false); wsv = warning;
cl = onCleanup(@() restore_(s1,s2,s3,wsv)); warning('off','dfdet:parabola'); warning('off','dfdet:brittle');
T = @dfdet_trend; P = @dfdet_perron; rng(20261230);
V3 = volpath([0.3 0.7],[1 2 0.5]); V8 = volpath((1:7)/8,[1 2 0.3 4 1 0.2 0.7 3]); V40 = volpath((1:39)/40,exp(randn(1,40)/2));
B1 = dfdet_determ([0 1],{[1; 1]},'1 + r'); Bf = dfdet_detrend_first(P('B',0.4));

fprintf('=== 1. the blocks against the transform node by node ===\n');
Q = {T(-1),0,struct; T(1),0,struct; T(3),-4,struct; P('C',0.3),-13.5,struct('gls',-13.5); P('A',[0.1 0.5 0.8]),-1,struct; Bf,0,struct
    P('C',0.4871),-8,struct('start','stationary'); T(1),-200,struct; T(0),-480,struct; T(1),0,struct('vol',V3); P('C',0.3),[-3 0 -10],struct('vol',V3)
    P('C',0.5),[-3 0 -10 -3 0 -10 -3 0],struct('vol',V8); T(1),-5,struct('vol',V40,'start','stationary')
    T(-1),-3,struct('g0',2); P('C',0.3),-10,struct('g0',0.7); P('C',0.3),-4,struct('g0',1,'vol',V3)};
for i = 1:size(Q,1)
    [D,c,o] = Q{i,:}; q = dfdet_par('law',D,c,o); g0 = 0; if isfield(o,'g0'), g0 = o.g0; end
    st = q.start; gls = q.gls; cc = c;
    if isfield(o,'vol'), M = dfdet_vol('args','fast_test',D,c,o,st,g0,gls,false,true); cc = 0; else, M = dfdet_startmodel(D,c,st,g0,gls); end
    Tr = dfdet_tree('model',D,c,M,gls,1e-13); z = [1e-3 0.3*1.5.^(0:20)]; z = z(z < q.edges(end)); e = zeros(1,3);
    [l,C,N,cf] = dfdet_tree('eval',Tr,z.^2);
    for k = 1:numel(z)
        if g0 ~= 0, [~,ld,mu,fx] = dfdet_mgf(M,cc,complex(0,z(k)^2)); else, [~,ld,mu] = dfdet_mgf(M,cc,complex(0,z(k)^2)); end
        p = poly(mu).'; if isempty(p), p = 1; end
        e(1) = max(e(1),abs(exp(l(k) - ld) - 1)); e(2) = max(e(2),max(abs(C(:,k) - p)./max(abs(p),1e-3*max([1; abs(mu(:))]).^((0:numel(mu)).'))));
        if g0 ~= 0
            s = 1i*[-0.7 0.3 2]; E1 = reshape(dfdet_fixe1(fx,s),1,[]); X = s.*polyval(flipud(N(:,k)),s)./polyval(flipud(C(:,k)),s);
            e(3) = max([e(3), abs(cf(k) - fx.cf)/max(1,abs(fx.cf)), abs(X - E1)./max(abs(E1),0.01)]);
        end
    end
    check(sprintf('%s: D %.1e, P %.1e, N and cf %.1e',name_(D,c,o),e),max(e),1e-10);
end

fprintf('=== 2. the two routes ===\n');
Q = {T(-1),0,struct; T(0),0,struct; T(1),0,struct; T(3),0,struct; T(1),-10,struct; T(1),-60,struct; T(1),-200,struct; T(0),-480,struct
    P('A',0.3),0,struct; P('B',0.5),-5,struct; P('C',0.3),0,struct; P('C',0.3),-20,struct; P('A',[0.1 0.5 0.8]),0,struct; P('C',[0.2 0.4 0.7]),-3,struct
    Bf,0,struct; Bf,-10,struct; dfdet_ltrend(8),0,struct; dfdet_fdesign(@(r) [1, sin(2*pi*r), cos(2*pi*r)]),0,struct
    T(0),0,struct('gls',-7); T(1),0,struct('gls',-13.5); T(1),-13.5,struct('gls',-13.5); P('B',0.5),0,struct('gls',-17); P('C',0.3),-5,struct('gls',-13.5)
    T(1),-10,struct('start','stationary'); T(-1),-1e-3,struct('start','stationary'); P('C',0.4871),-8,struct('start','stationary'); T(1),-5,struct('start','stationary','gls',-13.5)
    T(1),-5,struct('g0',1.5); T(-1),-3,struct('g0',2); P('C',0.3),-10,struct('g0',0.7); T(1),1,struct('g0',1)
    T(1),-10,struct('c0',-10); T(1),-10,struct('c0',2); T(-1),-5,struct('c0',-5); P('C',0.3),-5,struct('c0',-5); T(1),0,struct('c0',5); T(0),-20,struct('c0',3)
    T(1),-5,struct('c0',-5,'g0',1); T(-1),2,struct; T(1),1,struct('c0',1)
    T(1),0,struct('vol',V3); P('C',0.3),0,struct('vol',V3); T(1),[-3 0 -10],struct('vol',V3); T(1),-10,struct('vol',V3,'start','stationary'); T(0),-5,struct('vol',V3,'g0',1)
    T(0),0,struct('vol',V3,'gls',-7); T(1),0,struct('vol',V8); P('C',0.5),[-3 0 -10 -3 0 -10 -3 0],struct('vol',V8); T(-1),-5,struct('vol',V8,'c0',-5)
    P('C',0.5),0,struct('vol',V40); Bf,-10,struct('vol',V40); T(1),0,struct('vol',V40,'gls',-13.5); T(1),-5,struct('vol',V40,'start','stationary')};
st = 1; if quick, st = 3; end
for i = 1:st:size(Q,1), routes_(Q{i,:},1e-11,1e-9,1e-8); end

fprintf('=== 3. fixed starts with a large |c g0| ===\n');
Q = {B1,-5,struct('g0',2.36,'gls',-13.5); B1,-5,struct('g0',2.43,'gls',-13.5); B1,-5,struct('g0',2.5,'gls',-13.5); T(1),-5,struct('g0',4,'gls',-13.5)
    P('C',0.3),-4,struct('g0',5); T(1),-30,struct('g0',2); T(0),-20,struct('g0',5); T(-1),-60,struct('g0',1); T(1),-10,struct('g0',3,'c0',-10)};
for i = 1:st:size(Q,1), routes_(Q{i,:},1e-7,1e-6,1e-6); end

fprintf('=== 4. an estimated variance path ===\n');
n = 250; y = cumsum(randn(n,1).*(1 + ((1:n)' > n/2))); vp = {};
for D = {T(1), P('C',0.5)}
    V = variance_profile(y,D{1}); vp{end+1} = V; %#ok<AGROW>
    routes_(D{1},0,struct('vol',V),1e-11,1e-9,1e-8);
end

fprintf('=== 5. an array of arguments against one at a time ===\n');
Q = {T(1),0,struct; P('C',0.3),-5,struct('c0',-5); T(1),-5,struct('g0',1.5); T(1),0,struct('c0',3); P('C',0.5),0,struct('vol',V40)};
x = [-6 -4.2 -3 -2.2 -1.1 -0.2 -0.05 0 0.07 0.3 1.7 4];
for i = 1:size(Q,1)
    [D,c,o] = Q{i,:}; dfdet_cache('clear'); F = dfdet_cdf(x,D,c,o); f = dfdet_pdf(x,D,c,o); dfdet_cache('clear');
    G = arrayfun(@(v) dfdet_cdf(v,D,c,o),x); g = arrayfun(@(v) dfdet_pdf(v,D,c,o),x);
    check(name_(D,c,o),max(abs([F - G, f - g])),0);
end

fprintf('=== 6. many laws in one call ===\n');
D = T(1); w = arrayfun(@(c) dfdet_cdf(-3.41,D,c),-12:0); dfdet_cache('clear');
F = dfdet_cdf_each(-3.41,D,-12:0); check('the power curve, thirteen values of c',max(abs(F - w)),0);
check('more than eight laws do not enter the cache',dfdet_cache('count','parlaw'),0);
Vs = {V3, V8, V40}; w = cellfun(@(V) dfdet_cdf(-3,D,0,struct('vol',V)),Vs);
F = dfdet_cdf_each(-3,D,0,struct('vol',{Vs})); check('three variance paths in a cell array',max(abs(F - w)),0);
o = struct; o.vol = [Vs{:}].'; F = dfdet_cdf_each(-3,D,0,o); check('three variance paths in an array of structures, the shape of the list',max(abs(F - w.')) + ~isequal(size(F),[3 1]),0);
[F,info] = dfdet_cdf_each([-2 -3 -3.5],{T(0),D,D}); w = [dfdet_cdf(-2,T(0)), dfdet_cdf(-3,D), dfdet_cdf(-3.5,D)];
check('designs and arguments together; equal laws once',max(abs(F - w)) + abs(info.laws - 2),0);
F = dfdet_cdf_each({[-3 -2]},D,[-5 0]); check('an array of arguments for every law',max(abs([F{:}] - [dfdet_cdf([-3 -2],D,-5), dfdet_cdf([-3 -2],D,0)])),0);
F = dfdet_cdf_each({[-3; -2], -1},D); check('arguments of different shapes',double(~(iscell(F) && isequal(size(F{1}),[2 1]) && isscalar(F{2}))),0);
F = dfdet_cdf_each(-3,D,{[0 -5 -10], [-10 0 0]},struct('vol',V3)); w = [dfdet_cdf(-3,D,[0 -5 -10],struct('vol',V3)), dfdet_cdf(-3,D,[-10 0 0],struct('vol',V3))];
check('a c for each regime, in a cell array',max(abs(F - w)),0);
F = dfdet_cdf_each(-2.9,D,-5,struct('gls',[NaN -13.5],'c0',0)); check('gls NaN: least squares detrending',max(abs(F - [dfdet_cdf(-2.9,D,-5), dfdet_cdf(-2.9,D,-5,struct('gls',-13.5))])),0);
F = dfdet_cdf_each(-2,D,-3,struct('g0',[0 1 2],'c0',[-3 0 0])); w = [dfdet_cdf(-2,D,-3,struct('c0',-3)), dfdet_cdf(-2,D,-3,struct('g0',1)), dfdet_cdf(-2,D,-3,struct('g0',2))];
check('starts and local null values',max(abs(F - w)),0);
F = dfdet_cdf_each([-Inf Inf NaN -40],D); check('F in [0, 1], NaN kept',double(~(F(1) == 0 && F(2) == 1 && isnan(F(3)) && F(4) >= 0)),0);
q = dfdet_icdf_each(0.05,D,0,struct('vol',{Vs})); w = cellfun(@(V) dfdet_icdf(0.05,D,0,struct('vol',V)),Vs); check('quantiles for three variance paths',max(abs(q - w)),1e-12);
q = dfdet_icdf_each({[0.01 0.05]},{T(0),D}); check('two quantiles for every law',max(abs([q{:}] - [dfdet_icdf([0.01 0.05],T(0)), dfdet_icdf([0.01 0.05],D)])),1e-12);
ltratio_switch('fast',false); G = dfdet_cdf_each(-3.41,D,[-12 0]); ltratio_switch('fast',true); F = dfdet_cdf_each(-3.41,D,[-12 0]); check('the switch holds for them',max(abs(F - G)),1e-12);
R = {@() dfdet_cdf_each(-3,D,0), 'no list'; @() dfdet_cdf_each([-3 -2],D,[0 -1 -2]), 'lists of different lengths'; @() dfdet_icdf_each(1.5,D,[0 -1]), 'p outside (0, 1)'
    @() dfdet_cdf_each(-3,D,[0 13]), 'c above 12'; @() dfdet_cdf_each(-3,D,[0 -1],struct('rho',0.5)), 'a normal component'; @() dfdet_cdf_each(-3,D,0,struct('vol',Vs)), 'a cell array that made an array of options'
    @() dfdet_cdf_each('a',D,[0 -1]), 'x not a number'; @() dfdet_icdf_each(0.05,D,[0 -1],struct('tol',0)), 'tol = 0'; @() dfdet_icdf_each(0.05,D,[0 -1],struct('x0',NaN)), 'x0 = NaN'};
for i = 1:size(R,1), id = ''; try, R{i,1}(); catch ME, id = ME.identifier; end, check(['refused: ' R{i,2}],double(~strcmp(id,'dfdet:args')),0); end

fprintf('=== 7. the guards of the fast route; the last step of the quantile search ===\n');
% (max |c| |g0| > 100: the route before as a whole, whose guard hands these values to the inversion on paths, with a warning;
% the fast route alone is off by 2e-7, 1.5e-6 and 1.1e-5.  The references: an independent computation in extended precision)
W = {-60, [-34.3 -33.3 -32.3], [0.026773420370113 0.516283313458735 0.980875937963955]
    -80, [-39.5 -38.5 -37.5], [0.021446321643389 0.479291867337692 0.975735914573741]
    -100, [-44.05 -43.01 -42.0], [0.020371433455648 0.503616161459371 0.979966507749432]};
for i = 1:3
    warning('on','dfdet:parabola'); dfdet_par('warnreset'); lastwarn(''); [F,info] = dfdet_cdf(W{i,2},T(-1),W{i,1},struct('g0',6)); [~,id] = lastwarn; warning('off','dfdet:parabola');
    check(sprintf('no deterministic terms, c = %g, g0 = 6: handed on (%d of 3) with the warning',W{i,1},info.nhanded),max(abs(F - W{i,3})) + ~strcmp(id,'dfdet:parabola') + (info.nhanded ~= 3),1e-10);
end
L = @(c,g,varargin) dfdet_par('law',T(1),c,struct('g0',g,varargin{:})); V = volpath(0.5,[1 2]);      % (s/omega_1 = 2.5^{1/2})
check('|c g0| s/omega_1 = 100 and 95 on the fast route, 100.5 and 103 on the route before', ...
    double(~(L(-50,2).fast && ~L(-50,2.01).fast && L(-60,1,'vol',V).fast && ~L(-65,1,'vol',V).fast)),0);
Q1 = dfdet_par('law',P('C',0.3),-5,struct('g0',1.5)); check('the nodes'' checks run on the blocks: their largest difference, not zero',max([Q1.chk, Q1.lphi, double(~(Q1.chk > 0))]),1e-11);
o = dfdet_par('dev','CHKMAX',1e-30); dfdet_cache('clear'); [~,info] = dfdet_cdf(-3,P('C',0.3),-5,struct('g0',1.5)); dfdet_par('dev','CHKMAX',o); dfdet_cache('clear');
check('a failed check of the nodes hands the value on',double(info.nhanded ~= 1),0);
p = (1:100)/401; q = dfdet_icdf(p,T(0),-20); f = dfdet_pdf(q,T(0),-20); check('the quantiles stop at the root, not a bisection step beside it',max(abs(dfdet_cdf(q,T(0),-20) - p)./f),1e-12);
x = dfdet_icdf(0.3,T(-1),-2,struct('c0',8,'x0',-4.5)); check('a quantile whose bracket meets the infinite density at x* = -4 (c0 = 8)',abs(dfdet_cdf(x,T(-1),-2,struct('c0',8)) - 0.3),1e-10);

fprintf('=== 8. a value does not depend on what was asked before, nor on the others of its call ===\n');
Q = {T(-1),0,struct; T(1),-13.5,struct('gls',-13.5); P('C',0.5),-20,struct('c0',-3); T(1),-10,struct('c0',2); T(0),-5,struct('g0',1.5); T(1),-5,struct('start','stationary')
    P('C',0.5),0,struct('vol',V40); T(0),-5,struct('vol',V8,'c0',-5); T(1),-30,struct('g0',2,'c0',-2); T(0),1,struct; P('A',[0.2 0.6]),-100,struct};
x = [-7.3 -4.1 -2.9 -1.2 -0.31 -0.04 0 0.06 0.4 1.9 5.2]; y = linspace(-9,6,200);
for i = 1:st:size(Q,1)
    [D,c,o] = Q{i,:}; ok = true;
    for r = 1:5
        % from cleared caches; after another first argument; after many values in shuffled order; after densities; one by one
        dfdet_cache('clear');
        switch r
            case 2, dfdet_cdf(-0.31,D,c,o);
            case 3, dfdet_cdf(y(randperm(200)),D,c,o); dfdet_pdf(y(randperm(200)),D,c,o);
            case 4, for v = [6 -11 0.9 -0.2], dfdet_pdf(v,D,c,o); end
        end
        if r < 5, A = [dfdet_cdf(x,D,c,o), dfdet_pdf(x,D,c,o)];
        else, A = [arrayfun(@(v) dfdet_cdf(v,D,c,o),x), arrayfun(@(v) dfdet_pdf(v,D,c,o),x)]; end
        A = [A, dfdet_icdf(0.05,D,c,o)]; if r == 1, A1 = A; end, ok = ok && isequal(A,A1); %#ok<AGROW>
    end
    check(['F, f and a quantile, five histories: ' name_(D,c,o)],double(~ok),0);
end
check('one regime against no variance path',double(~isequal(dfdet_cdf(x,T(1),-5,struct('vol',volpath([],3))),dfdet_cdf(x,T(1),-5))),0);

fprintf('=== 9. the laws without a parameter from fixed polynomials ===\n');
fid = fopen(fullfile(fileparts(mfilename('fullpath')),'validation','classical_ref.txt')); R = textscan(fid,'%s %f %f','CommentStyle','%'); fclose(fid);
nm = {'DK','DU','DT'}; on = struct('shortcuts',true); p = [1e-10 1e-8 1e-5 0.001 0.01 0.05 0.1 0.5 0.9 0.99 0.9999 1-1e-7 1-1e-10];
for k = 1:3
    D = T(k-2); j = strcmp(R{1},nm{k}); q = R{2}(j).'; v = R{3}(j).'; neg = q < 0; dfdet_cache('clear'); F = dfdet_cdf(q,D,0,on);
    check([nm{k} ': F against the extended precision'],max([abs(F(neg) - v(neg)), abs(1 - F(~neg) - v(~neg))]),1e-15);
    check([nm{k} ': F in the lower tail, relative'],max(abs(F(neg)./v(neg) - 1)),2e-14);
    x = sort([q, 3*randn(1,300) - 1.5]); f = dfdet_pdf(x,D,0,on); g = dfdet_pdf(x,D);
    check([nm{k} ': F against the formula'],max(abs(F - dfdet_cdf(q,D))),1e-13); check([nm{k} ': f against the formula'],max(abs(f - g)),2e-11);
    z = dfdet_icdf(p,D,0,on); check([nm{k} ': the quantiles, F(q) = p'],max(abs(dfdet_cdf(z,D,0,on) - p) - 1e-10*dfdet_pdf(z,D,0,on)),4e-16);
    dq = abs(z(3:11) - dfdet_icdf(p(3:11),D)); dq(dq.*dfdet_pdf(z(3:11),D) <= 1e-12) = 0; check([nm{k} ': the quantiles against the formula'],max(dq),1e-9);
    ok = issorted(dfdet_cdf(-45:0.01:45,D,0,on)) && all(f >= 0) && isequaln(dfdet_cdf([-Inf Inf -1e300 1e300 NaN],D,0,on),[0 1 0 1 NaN]) && isequal(dfdet_pdf([-Inf Inf 1e200],D,0,on),[0 0 0]);
    ok = ok && isequal(F,arrayfun(@(y) dfdet_cdf(y,D,0,on),q)) && isequal(z,arrayfun(@(y) dfdet_icdf(y,D,0,on),p)) && isequal(z,dfdet_icdf_each(p,D,0,on)) && isequal(F,dfdet_cdf_each(q,D,0,on));
    ok = ok && isequal(ltratio_cdf(q,nm{k},0,on),F) && isequal(ltratio_icdf(p,nm{k},0,on),z) && isequal(dfdet_cdf(q,D,0,struct('shortcuts',true,'vol',volpath([],3))),F);
    ltratio_switch('shortcuts',true); a = dfdet_cdf(q,D); ltratio_switch('shortcuts',false); check([nm{k} ': order, ends, arrays, the lists, the case, the switch'],double(~(ok && isequal(a,F))),0);
    dfdet_cache('clear'); dfdet_cdf(-3,D,0,on); n = dfdet_cache('count','parlaw');              % (no table is built)
    for o = {struct('c0',1e-9), struct('g0',1e-9), struct('gls',-7), struct('vol',volpath(0.5,[1 1]))}
        r = o{1}; r.shortcuts = true; dfdet_cache('clear'); dfdet_cdf(-3,D,0,r); n = n + (dfdet_cache('count','parlaw') ~= 1);
    end
    check([nm{k} ': no table built; any parameter leads to the formula'],n,0);
end

fprintf('\nFAST_TEST: %d of %d checks failed (%.0f s)\n',nfail,ntest,toc(t00));
if strict && nfail > 0, error('fast_test:failed','fast_test: %d checks failed.',nfail); end

    function check(name,err,tol)
        ntest = ntest + 1; ok = err <= tol; nfail = nfail + ~ok; m = 'PASS'; if ~ok, m = 'FAIL'; end
        fprintf('  %s  %-100s err %.2e (tol %.0e)\n',m,name,err,tol);
    end
    function routes_(D,c,o,tF,tf,tq)
        p = [0.01 0.1 0.5 0.9]; dfdet_cache('clear'); q = dfdet_icdf(p,D,c,o); d = q(4) - q(1); x = [linspace(q(1) - 0.7*d,q(4) + 0.5*d,40) 0 1e-3];
        F = dfdet_cdf(x,D,c,o); f = dfdet_pdf(x,D,c,o);
        ltratio_switch('fast',false); G = dfdet_cdf(x,D,c,o); g = dfdet_pdf(x,D,c,o); r = dfdet_icdf(p,D,c,o); ltratio_switch('fast',true);
        eF = max(abs(F - G)); ef = max(abs(f - g)./max(1,abs(g))); eq = max(abs(q - r)./max(1,abs(r)));
        check(sprintf('%s: F %.1e, f %.1e, q %.1e',name_(D,c,o),eF,ef,eq),max([eF/tF ef/tf eq/tq])*tF,tF);
    end
end

function restore_(s1,s2,s3,w)
ltratio_switch('mex',s1); ltratio_switch('fast',s2); ltratio_switch('shortcuts',s3); warning(w);
end

function s = name_(D,c,o)
s = 'a design'; if isfield(D,'name') && ~isempty(D.name), s = char(D.name); end
s = sprintf('%s, c = %s',s,mat2str(c));
for f = fieldnames(o)'
    v = o.(f{1}); if isstruct(v), s = sprintf('%s, %d regimes',s,numel(v.om)); elseif ischar(v), s = [s ', ' v]; else, s = sprintf('%s, %s = %g',s,f{1},v); end %#ok<AGROW>
end
end
