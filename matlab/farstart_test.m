function nfail = farstart_test(strict)
%FARSTART_TEST  A fixed start near zero and far from it, and the transform under regimes by merged blocks throughout.
%
%   nfail = FARSTART_TEST makes the checks of test/farstart.jl and
%   test/regimeblocks.jl of the Julia engine DFLimit.jl (and of
%   c/dfl_test_farstart.c) and returns the number of failures.  The reference
%   values (validation/farstart_ref.txt, a copy of c/test/farstart_ref.txt)
%   are P(U <= b(V)) from the joint transform of U and V in 32 digits, with no
%   code of the engines: the distribution function to 1e-9, without a warning
%   and with nothing refused; the density against the difference quotient; the
%   quantiles.  Then the rules a fixed start asks for, NaN with a warning where
%   the guard trips, and regimes: the blocks against the closed form of the
%   transform (another code; LTRATIO_SWITCH('fast',false)), and GLS detrending
%   with a fixed start against the joint transform.  With the folder c/mex
%   ahead on the path the C engine computes the values of the public functions
%   (the groups that look into a law are the MATLAB programs' own).
%   FARSTART_TEST(true) raises an error at the end when a check has failed.
%
%   See also START_TEST, PAR_TEST, FAST_TEST, DFDET_PAR.
if nargin < 1 || isempty(strict), strict = false; end
here = fileparts(mfilename('fullpath')); NC = 0; NF = 0; WORST = 0; t00 = tic; last = ''; n0 = 0; f0 = 0;
s1 = ltratio_switch('shortcuts',false); s2 = ltratio_switch('fast',true); s3 = ltratio_switch('mex',true); ws = warning; warning('on','dfdet:parabola'); warning('on','ltratio:det');
cl = onCleanup(@() restore_(s1,s2,s3,ws));
    function chk(d_,tol_,what_)
        NC = NC + 1; d_ = max(d_(:),[],'includenan'); if ~(d_ <= WORST), WORST = d_; end
        if ~(d_ < tol_), NF = NF + 1; fprintf('FAIL %s: %.3g, tolerance %.1g\n',what_,d_,tol_); end
    end
    function ok(c_,what_)
        NC = NC + 1; if ~c_, NF = NF + 1; fprintf('FAIL %s\n',what_); end
    end
    function sec(s_)
        if ~isempty(last), fprintf('%-84s %5d checks, %d failed, largest %.2e\n',last,NC - n0,NF - f0,WORST); end
        last = s_; n0 = NC; f0 = NF; WORST = 0;
    end
V2 = volpath(0.4,[1 2.5]); V3 = volpath([0.3 0.7],[1 2 0.5]); V5 = volpath([0.1 0.35 0.5 0.8],[1 3 0.7 1.6 0.4]); V31 = volpath(0.1,[3 1]); % V31: the variance falls

sec('a fixed start against the joint transform of U and V');
L = strsplit(strtrim(fileread(fullfile(here,'validation','farstart_ref.txt'))),newline); L = L(~startsWith(L,'#'));
R = cellfun(@(l) strsplit(strtrim(l)),L,'UniformOutput',false); key = cellfun(@(r) strjoin(r(1:6),' '),R,'UniformOutput',false);
[ks,~,ik] = unique(key,'stable');
for j = 1:numel(ks)
    r = R(ik == j); a = str2double(r{1}(2:6)); D = design(r{1}{1}); x = cellfun(@(s) str2double(s{7}),r); F = cellfun(@(s) str2double(s{8}),r);
    o = struct('g0',a(2),'c0',a(3)); if a(4), o.vol = V3; end, if a(5) ~= 0, o.gls = a(5); end
    dfdet_par('warnreset'); lastwarn(''); [G,info] = dfdet_cdf(x,D,a(1),o); q = dfdet_icdf(F(2),D,a(1),o); w = lastwarn;
    chk(abs(G - F),1e-9,ks{j}); chk(abs(q - x(2))/max(1,abs(x(2))),1e-7,[ks{j} ', the quantile']);
    ok(isempty(w) && info.nhanded == 0,[ks{j} ': ' w]);
    % (at x* the density has a peak too narrow for the quotient)
    lam = 0.5; if a(5) == 0, S = dfdet_startmodel(D,-1,'fixed',a(2)); lam = S.a; end
    xs = 0; if a(3) ~= 0, xs = -2*sqrt(lam*abs(a(3)))*sign(a(3)); end
    y = x(2); if abs(y - xs) <= 0.1, y = x(1); end
    h = 1e-3; G = dfdet_cdf(y + h*[1 -1 2 -2],D,a(1),o); f = (8*(G(1) - G(2)) - (G(3) - G(4)))/(12*h); chk(abs(dfdet_pdf(y,D,a(1),o)/f - 1),1e-6,[ks{j} ', the density']);
end
ok(numel(ks) >= 40,'the number of laws');

sec('three laws in 400 bits');
% (no deterministic terms, g0 = 6: the integral over J(1) of the inverted transform of V, no engine code; until December 2026
% the formula was off here by 2e-7 to 1e-5, and the old engine's values were returned)
W = {-60, [-34.3 -33.3 -32.3], [0.02677342037011264 0.51628331345873472 0.98087593796395487]
     -80, [-39.5 -38.5 -37.5], [0.021446321643389113 0.47929186733769198 0.97573591457374051]
     -100, [-44.05 -43.01 -42.0], [0.020371433455648488 0.50361616145937053 0.97996650774943216]};
for i = 1:3, chk(abs(dfdet_cdf(W{i,2},dfdet_trend(-1),W{i,1},struct('g0',6)) - W{i,3}),1e-10,'g0 = 6'); end

sec('the rules of a fixed start');
% near zero the rule in y keeps its 64 half periods and the grid its panels; further out both grow with the start; without one
% nothing changes
Q1 = dfdet_par('law',dfdet_trend(-1),-5,struct('g0',1)); Q2 = dfdet_par('law',dfdet_trend(-1),-10,struct('g0',50)); Q3 = dfdet_par('law',dfdet_trend(0),-400,struct);
ok(Q1.nh == 64 && Q1.gmax == Q1.gsub,'a start near zero'); ok(Q2.nh > Q1.nh && Q2.gmax > Q2.gsub,'a start far out'); ok(Q3.nh == 64 && Q3.gmax == 1,'a zero start');

sec('a fixed start where the guard trips: no value, and a warning');
refused(dfdet_trend(-1),2.26,struct('g0',34.9,'c0',2.26),26,'range of double precision');
% (at c = 0.5 and g0 = 40 the start's factor overflowed, and no longer does; the value from a grid five times as fine)
dfdet_cache('clear'); dfdet_par('warnreset'); lastwarn(''); [F,info] = dfdet_cdf(26,dfdet_trend(-1),0.5,struct('g0',40));
ok(isempty(lastwarn) && info.nhanded == 0,'g0 = 40'); chk(abs(F - 0.43734164136),1e-10,'g0 = 40');
refused(dfdet_perron('A',0.3),3.55,struct('g0',25.37,'c0',3.1),9,'25.37');
sm = ltratio_switch('mex',false); old = dfdet_par('dev','UNRESMAX',-1);      % (the threshold of the MATLAB programs' guard)
refused(dfdet_trend(0),-5,struct('g0',1,'vol',V3),-2,'with regimes'); dfdet_par('dev','UNRESMAX',old); dfdet_cache('clear'); ltratio_switch('mex',sm);
    function refused(D_,c_,o_,x_,frag_)
        dfdet_cache('clear'); dfdet_par('warnreset'); lastwarn(''); [F_,in_] = dfdet_cdf(x_,D_,c_,o_); w_ = lastwarn;
        ok(isnan(F_) && isnan(dfdet_pdf(x_,D_,c_,o_)),'NaN'); ok(contains(w_,frag_) && contains(w_,'NaN is returned'),['the warning: ' w_]); ok(in_.nhanded == 1,'the guard''s count');
    end

sec('regimes: the merged blocks against the closed form of the transform');
sm = ltratio_switch('mex',false); st = {'zero','stationary','fixed'};
W = {'L9',-10,0,1,0,[],V2; 'L12',-5,-5,1,0,[],V3; 'L9',-10,0,2,0,[],V3; 'L9',-8,0,3,2,[],V5; 'mu',-20,0,3,8,[],V3
     'trend',-10,-10,3,20,[],V2; 'mu',-10,0,3,2,-7,V2; 'trend',-5,-5,3,1,-13.5,V3; 'C5',-20,0,3,5,-20,V3; 'A3',0,0,3,3,-15,V5};
for i = 1:size(W,1)
    D = design(W{i,1}); o = struct('c0',W{i,3},'start',st{W{i,4}},'g0',W{i,5},'gls',W{i,6},'vol',W{i,7}); w = sprintf('%s, c = %g, start %s',W{i,1},W{i,2},o.start);
    M = dfdet_vol('args','farstart_test',D,W{i,2},o,o.start,o.g0,o.gls,false,true); ok(~isempty(dfdet_tree('model',D,W{i,2},M,o.gls,1e-13)),[w ': blocks']);
    q = zeros(1,3); p = [0.01 0.4 0.97]; oq = o; oq.tol = 1e-3; q(:) = dfdet_icdf(p,D,W{i,2},oq); [F,info] = dfdet_cdf(q,D,W{i,2},o); f = dfdet_pdf(q,D,W{i,2},o); ok(info.nhanded == 0,w);
    ltratio_switch('fast',false); G = dfdet_cdf(q,D,W{i,2},o); g = dfdet_pdf(q,D,W{i,2},o); ltratio_switch('fast',true);
    chk(abs(F - G),1e-10,w); chk(abs(f - g),1e-9,[w ', the density']);
end
ltratio_switch('mex',sm);

sec('GLS detrending, a fixed start and regimes against the joint transform');
W = {
    'mu', -7.0, -20.0, 2.0, -10.0, V31, [18.653458327228368 19.30976813636428 20.07118741823212 20.85298987846648 21.55930024196235], [0.000981836614874604 0.049926420253273575 0.4999387305567471 0.9499749487702986 0.9989979246298692]
    'mu', -7.0, -10.0, 2.0, 0.0, V2, [0.09217979535809925 0.38569009370168894 0.8096610524668749 1.3254501139030392 1.8516558443927238], [0.0010000464025526755 0.050000000266641545 0.49999999944888734 0.9499999999070914 0.9989999824002294]
    'mu', -7.0, -10.0, 3.0, -5.0, V3, [13.83713686286167 14.514084105700055 15.305655669261688 16.118096143964845 16.847891138654102], [0.001000013964199267 0.05000236612758129 0.4999999407082231 0.9499923220138257 0.9989999529544173]
    'mu', -7.0, -20.0, 5.0, 0.0, V3, [2.305178933927866 2.3924864401629375 2.494279154870602 2.5987286260854776 2.6927701474409362], [0.0010000668383878138 0.0500128829150765 0.49999999969300213 0.9499816475976226 0.998999886987525]
    'mu', -7.0, -10.0, 4.0, 0.0, V5, [1.8161080774444107 1.9144139496519779 2.0311351734873453 2.1532015660589603 2.2650188903186317], [0.001000022531491364 0.05000465358054274 0.49999454350204986 0.9499950387272644 0.9989999634559382]
    'trend', -13.5, -10.0, 2.0, 0.0, V2, [-0.7538439723912166 -0.582436410981046 -0.2834020990784781 0.14358512797210832 0.6107719348911776], [0.001000019144036542 0.050001435658656834 0.49999999998791744 0.949999995176641 0.9989999986357894]
    'trend', -13.5, -10.0, 3.0, -5.0, V3, [4.367274937068363 4.970246048474582 5.6735055804407715 6.396904756309858 7.049164801626754], [0.0010000008790995868 0.05000120356026642 0.49999999448592386 0.949999484413759 0.9989999523193196]
    'trend', -13.5, -20.0, 5.0, 0.0, V3, [0.49270552862348105 0.580114107298492 0.6840453713455726 0.7924510670852728 0.8911581141649038], [0.0010000018488550682 0.05000209303783243 0.49999999999822575 0.9499999728042084 0.9989991591479117]
    'trend', -13.5, -10.0, 4.0, 0.0, V5, [0.17272765099255305 0.2986997803995922 0.4451296980310634 0.5966018872615418 0.734902714154566], [0.0010000003801404187 0.050000008816895807 0.49999999993583943 0.9499974586894587 0.9989999823919334]
    'C5', -20.0, -10.0, 2.0, 0.0, V2, [-1.643254432179949 -1.341421317155473 -1.0778248150696486 -0.8284078008635247 -0.5002627418942401], [0.0010000021444247372 0.050000000265554255 0.5000000003775824 0.9499999981683719 0.9989999999700657]
    'C5', -20.0, -10.0, 3.0, -5.0, V3, [1.1198793053463767 1.7710177467309614 2.4723723873090715 3.153957110880641 3.7477448065281393], [0.001000007840280737 0.05000000364910687 0.5000000000119535 0.9499999984131279 0.9989999995512201]
    'C5', -20.0, -20.0, 5.0, 0.0, V3, [-0.336354542957783 -0.31287642688334344 -0.2824675821196579 -0.24699722742279534 -0.21118174669717296], [0.0010010826426922737 0.0500008473556006 0.4999983084432264 0.9499851811491902 0.9989961023392381]};
for i = 1:size(W,1)
    chk(abs(dfdet_cdf(W{i,7},design(W{i,1}),W{i,3},struct('g0',W{i,4},'c0',W{i,5},'gls',W{i,2},'vol',W{i,6})) - W{i,8}),1e-9,sprintf('%s, c = %g, g0 = %g, c0 = %g',W{i,1:1},W{i,3:5}));
end
sec('');
nfail = NF; fprintf('%d laws, %d checks, %d failed (%.0f s)\n',numel(ks),NC,NF,toc(t00));
if strict && nfail > 0, error('farstart_test: %d checks failed.',nfail); end
end

function D = design(s)
% the designs by the names of the reference file: none, mu, trend, quad, A5 (Perron's model A, break 0.5), first... (detrends
% first); L9 is the trend of order 9 in the Legendre basis
if startsWith(s,'first'), D = dfdet_detrend_first(design(s(6:end))); return, end
if s(1) == 'L', D = dfdet_ltrend(str2double(s(2:end))); return, end
if any(s(1) == 'ABC'), D = dfdet_perron(s(1),str2double(s(2:end))/10); return, end
D = dfdet_trend(find(strcmp(s,{'none','mu','trend','quad'})) - 2);
end

function restore_(s1,s2,s3,ws)
ltratio_switch('shortcuts',s1); ltratio_switch('fast',s2); ltratio_switch('mex',s3); warning(ws); dfdet_cache('clear');
end
