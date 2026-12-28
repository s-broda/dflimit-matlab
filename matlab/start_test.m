function nfail = start_test(strict,every)
%START_TEST  Validation of the starts, of GLS detrending with the first observation weighted, and of their refusals.
%
%   nfail = START_TEST compares these programs with the reference values of
%   the Julia engine DFLimit.jl in validation/start_ref.txt (a copy of
%   c/test/start_ref.txt, written by c/test/start_ref.jl; the tags are in the
%   header of that file): the distribution functions, densities and quantiles
%   of the three t-ratios (one step, detrending first, GLS detrending, there
%   also with the first observation weighted, DFDET_WEIGHT_FIRST) with a zero,
%   a fixed and a stationary start, with and without volatility regimes; the
%   large starts with the finer grids; the calls that DFLimit.jl refuses, which
%   must be refused here, and its NaN; t_*; the coefficient statistic, the
%   linear form, the moments, MSB and MZ_alpha; the point-optimal statistic and
%   the power envelope under a stationary start.  Then the values of the
%   papers' examples to their four digits (GLS detrending of Elliott,
%   Rothenberg and Stock; Elliott, 1999), relations that hold exactly (one
%   regime cut in two, the sign of the start, the inversion on paths against
%   the formula along parabolas) and the wording of the refusals.  START_TEST(
%   true) raises an error at the end when a check has failed; START_TEST(
%   strict,every) takes every every-th law of the reference file only (1).
%   With the folder c/mex ahead on the path the C engine computes what it takes.
%
%   See also DFDET_TEST, EXT_TEST, PAR_TEST, DFDET_WEIGHT_FIRST.
if nargin < 1 || isempty(strict), strict = false; end
if nargin < 2 || isempty(every), every = 1; end
here = fileparts(mfilename('fullpath'));
ws = warning('off','dfdet:parabola'); wr = warning('off','dfdet:rounding'); wc = warning('off','dfdet:contour'); wi = warning('off','ltratio:inversion'); wd = warning('off','ltratio:det');
cl = onCleanup(@() warning([ws wr wc wi wd]));
G = containers.Map(); nfail = 0; NERR = 0; NNAN = 0; t00 = tic;
    function chk(g_,got_,want_,tol_,what_)
        got_ = got_(:); want_ = want_(:); dd_ = abs(got_ - want_);
        tol_ = tol_ + 0*got_; tol_(isnan(want_)) = 0; dd_(isnan(got_) & isnan(want_)) = 0; dd_(isinf(want_) & got_ == want_) = 0; bad_ = ~(dd_ <= tol_);
        dm_ = max([0; dd_]); if any(isnan(dd_)), dm_ = Inf; end
        add_(g_,numel(got_),nnz(bad_),dm_);
        if any(bad_), k_ = find(bad_,1); fprintf('FAIL %-8s %.150s: %.17g vs %.17g\n',g_,what_,got_(k_),want_(k_)); end
    end
    function add_(g_,n_,f_,d_)
        if ~isKey(G,g_), G(g_) = [0 0 0]; end
        v_ = G(g_); G(g_) = [v_(1) + n_, v_(2) + f_, max(v_(3),d_)]; nfail = nfail + f_;
    end
    function chkerr(g_,f_,frag_,what_)
        try, f_(); add_(g_,1,1,Inf); fprintf('FAIL %-8s %s: no error\n',g_,what_);
        catch ME_
            ok_ = contains(ME_.message,frag_); add_(g_,1,~ok_,0);
            if ~ok_, fprintf('FAIL %-8s %s: "%s" without "%s"\n',g_,what_,ME_.message,frag_); end
        end
    end

% ---- the reference file
DS = cell(1,64); VS = cell(1,8); starts = {'zero','fixed','stationary'}; nlaw = 0;
L = strsplit(fileread(fullfile(here,'validation','start_ref.txt')),newline);
for il = 1:numel(L)
    ln = L{il}; if isempty(ln) || ln(1) == '#', continue, end
    sp = find(ln == ' ',1); tag = ln(1:sp-1); rest = ln(sp+1:end);
    refused = strfind(rest,'ERR |'); if ~isempty(refused), rest = rest(1:refused(1)-1); end
    a = sscanf(rest,'%f').';
    if strcmp(tag,'D')
        K = a(2); np = a(3); m = a(4) + 1; br = a(7:7+np); C = cell(1,np);
        for j = 1:np, C{j} = reshape(a(7 + np + (j-1)*m*K + (1:m*K)),m,K); end
        D = dfdet_determ(br,C,sprintf('design %d',a(1)),a(5) ~= 0);
        if a(6) == 1, D = dfdet_detrend_first(D); elseif a(6) == 2, D = dfdet_weight_first(D); end
        DS{a(1)} = D; continue
    elseif strcmp(tag,'V'), VS{a(1)} = volpath(a(3:1+a(2)),a(2+a(2):end)); continue
    end
    nlaw = nlaw + 1; if mod(nlaw,every) ~= 0, continue, end
    want = []; rt = 0; at = 1e-9; g = tag;
    if tag(1) == 'P'
        D = DS{a(1)}; o = struct('start',starts{a(2)+1},'g0',a(3));
        switch tag(2)
            case {'F','f'}
                n = a(6); x = a(6 + (1:n)); want = a(7+n:end);
                if tag(2) == 'F', fun = @() pt_cdf(x,D,a(4),a(5),o); else, fun = @() pt_pdf(x,D,a(4),a(5),o); end
            case 'Q', want = a(6:end); fun = @() pt_quantile(a(5),D,a(4),o); rt = 1e-9;
            case 'W', want = a(7:end); o.alpha = a(6); fun = @() ptpow(a(5),D,a(4),o); rt = 1e-9;
            case 'E', n = a(5); x = a(5 + (1:n)); want = a(6+n:end); o.alpha = a(4); fun = @() pt_envelope(x,D,o);
        end
    else
        D = DS{a(1)}; vid = a(2); o = struct('start',starts{a(3)+1},'g0',a(4)); if ~isnan(a(5)), o.gls = a(5); end
        o.c0 = a(6); nc = a(7); c = a(7 + (1:nc)); a = a(8+nc:end);
        if vid, o.vol = VS{vid}; g = [tag ' vol']; end
        switch tag
            case {'F','f'}
                n = a(1); x = a(1 + (1:n)); want = a(2+n:end);
                if tag == 'F', fun = @() dfdet_cdf(x,D,c,o); else, fun = @() dfdet_pdf(x,D,c,o); rt = 1e-9; end
            case 'Q', want = a(2:end); fun = @() dfdet_icdf(a(1),D,c,o); at = 1e-8;
            case 'T', want = a; at = 0; rt = 1e-9; gl = []; if isfield(o,'gls'), gl = o.gls; end
                fun = @() dfdet_tstar(dfdet_startmodel(D,c,o.start,o.g0,gl),c);
            case 'C', n = a(1); x = a(1 + (1:n)); want = a(2+n:end); fun = @() dfdet_coef_cdf(x,D,c,o); at = 1e-8;
            case 'L', n = a(2); x = a(2 + (1:n)); want = a(3+n:end); o = rmfield(o,'c0'); fun = @() dfdet_lin_cdf(x,a(1),D,c,o); at = 1e-8;
            case 'M', want = a(2:end); fun = @() dfdet_mom(a(1),D,c,o); at = 1e-8; rt = 1e-8;
            case 'S', n = a(1); x = a(1 + (1:n)); want = a(2+n:end); o = rmfield(o,'c0'); fun = @() msb_cdf(x,D,c,o); at = 1e-8;
            case 's', want = a(2:end); o = rmfield(o,'c0'); fun = @() msb_quantile(a(1),D,c,o); at = 1e-8;
            case 'Z', n = a(1); x = a(1 + (1:n)); want = a(2+n:end); fun = @() mza_cdf(x,D,c,o); at = 1e-8;
            case 'z', want = a(2:end); fun = @() mza_quantile(a(1),D,c,o); at = 1e-8; rt = 1e-7;
        end
    end
    try, v = fun(); er = ''; catch ME, er = ME.message; if ~strncmp(ME.identifier,'dfdet:',6) && ~strncmp(ME.identifier,'ltratio:',8), er = ['UNEXPECTED ' getReport(ME,'basic')]; end, end
    if ~isempty(refused)
        NERR = NERR + 1; ok = ~isempty(er) && ~strncmp(er,'UNEXPECTED',10); add_('refusal',1,~ok,0);
        if ~ok, fprintf('FAIL refusal  %.180s: %s\n',ln,er); end
    elseif ~isempty(er), add_(g,1,1,Inf); fprintf('FAIL %-8s an error where Julia computes: %s (%.180s)\n',g,er,ln);
    else, NNAN = NNAN + nnz(isnan(want)); chk(g,v,want,at + rt*abs(want(:)),ln);
    end
end

% ---- the papers' examples, to four digits
mu = dfdet_trend(0); tau = dfdet_trend(1); B = dfdet_perron('B',0.4); C = dfdet_perron('C',0.6); W = @dfdet_weight_first;
E = dfdet_determ([0 0.5 1],{[1 0; 0 1],[0 0; 0 1]},'a level before 0.5, a trend');
st = @(cb) struct('gls',cb,'start','stationary'); cs = -5:-5:-20; tol = 6e-5;
T = {'intercept, cbar = -7',mu,-7,NaN,cs,[0.1859 0.4301 0.6371 0.7623]; 'linear trend, cbar = -13.5',tau,-13.5,NaN,-20,0.6884; ...
     'Perron C at 0.6, cbar = -13.5',C,-13.5,NaN,-20,0.5112; ...
     'weighted, intercept',W(mu),-10,-2.7367,cs,[0.1467 0.3842 0.6935 0.9068]; 'weighted, linear trend',W(tau),-10,-3.1725,cs,[0.0972 0.2378 0.4759 0.7334]; ...
     'weighted, intercept, cbar = -15',W(mu),-15,-2.7796,[],[]; 'weighted, linear trend, cbar = -15',W(tau),-15,-3.2395,[],[]; ...
     'weighted, Perron B at 0.4',W(B),-10,-3.5654,-10,0.1610; 'weighted, Perron A at 0.5',W(dfdet_perron('A',0.5)),-10,-3.1725,-10,0.2378; ...
     'weighted, Perron C at 0.6',W(C),-10,-3.5894,-10,0.1598; 'weighted, a level before 0.5 and a trend',W(E),-10,-2.8405,-10,0.3369};
for i = 1:size(T,1)
    q = dfdet_icdf(0.05,T{i,2},0,struct('gls',T{i,3}));
    if ~isnan(T{i,4}), chk('example',q,T{i,4},tol,T{i,1}); end
    for k = 1:numel(T{i,5}), chk('example',dfdet_cdf(q,T{i,2},T{i,5}(k),st(T{i,3})),T{i,6}(k),tol,T{i,1}); end
end
trq = [0.7649 2.8476 6.1543 10.6588]; tre = [0.1007 0.2498 0.4969 0.7547]; Bq = [0.5787 2.1500 4.6515 8.0674]; Be = [0.0779 0.1626 0.3214 0.5397];
P = {'intercept',mu,[1.3105 4.6452 9.8667 16.9439],[0.1963 0.5147 0.8296 0.9699]; 'linear trend',tau,trq,tre; 'Perron B at 0.4',B,Bq,Be; ...
     'Perron A at 0.5',dfdet_perron('A',0.5),trq,tre; 'Perron C at 0.6',C,Bq,Be};
so = struct('start','stationary');
for i = 1:size(P,1)
    for k = 1:4, chk('example',pt_quantile(0.05,W(P{i,2}),cs(k)),P{i,3}(k),tol,['point-optimal, ' P{i,1}]); end
    chk('example',pt_envelope(cs,W(P{i,2}),so),P{i,4},tol,['envelope, ' P{i,1}]);
end
chk('example',power_envelope(cs,W(mu),so),P{1,4},tol,'power_envelope, intercept');
[~,p] = pt_power([-5 -15 -20],W(mu),-10,so); chk('example',p,[0.1949 0.8263 0.9648],tol,'point-optimal against -10, intercept');
q = pt_quantile(0.05,W(tau),-10); go = so; go.method = 'grid';
chk('grid',pt_cdf([q 2*q],W(tau),-10,-10,go),pt_cdf([q 2*q],W(tau),-10,-10,so),1e-7,'the fixed grid, linear trend');

% ---- relations that hold exactly
V1 = volpath(0.35,[1 1]); r1 = dfdet_determ([0 1],{[1; 1]},'1 + r'); r = dfdet_determ([0 1],{[0; 1]},'r'); fB = dfdet_detrend_first(B); xs = -4:1.5:1;
U = {tau,-13.5; r,-13.5; r1,-13.5; C,-13.5; dfdet_detrend_first(r1),[]; fB,[]; tau,[]; W(B),-10; W(tau),-10};
for i = 1:size(U,1)
    for s = 1:2
        if s == 2 && strcmp(U{i,1}.detrend,'weighted'), continue, end
        o = struct('start','stationary'); w = sprintf('case %d, stationary',i); if s == 2, o = struct('start','fixed','g0',1.5); w = sprintf('case %d, fixed',i); end
        if ~isempty(U{i,2}), o.gls = U{i,2}; end
        F = dfdet_cdf(xs,U{i,1},-5,o); ov = o; ov.vol = V1; tl = [1e-10 1e-9];
        chk('regimes',dfdet_cdf(xs,U{i,1},-5,ov),F,tl(s),w);
        if s == 2, om = o; om.g0 = -1.5; chk('sign',dfdet_cdf(xs,U{i,1},-5,om),F,1e-13,w); end
        tl = [1e-8 1e-7]; chk('paths',dfdet_cdf_old(xs,U{i,1},-5,o),F,tl(s),w);
    end
end
chk('span',dfdet_cdf(xs,dfdet_perron('A',0.5),-10,st(-13.5)),dfdet_cdf(xs,tau,-10,st(-13.5)),1e-10,'Perron A is the linear trend');
chk('span',dfdet_cdf(xs,tau,0,struct('gls',-13.5,'g0',3)),dfdet_cdf(xs,tau,0,struct('gls',-13.5)),1e-10,'a fixed start at the unit root');
V2 = volpath(0.35,[3 1]);
chk('case',ltratio_cdf(xs,'DU',-5,struct('g0',0.5,'vol',V2)),dfdet_cdf(xs,mu,-5,struct('g0',0.5,'vol',V2)),1e-12,'case DU, g0 = 0.5, under regimes');
chk('case',ltratio_cdf(xs,tau,-5,st(-13.5)),dfdet_cdf(xs,tau,-5,st(-13.5)),1e-12,'ltratio_cdf with a design, GLS, stationary start');
chk('case',ltratio_cdf(xs,W(tau),-5,struct('gls',-10)),dfdet_cdf(xs,W(tau),-5,struct('gls',-10)),1e-12,'ltratio_cdf with a design, the first observation weighted');

% ---- the wording of the refusals
f = @(D,c,varargin) @() dfdet_cdf(-2,D,c,struct(varargin{:}));
lv = 'but not for a level that is present only before a break';
chkerr('wording',f(E,-5,'gls',-13.5,'start','stationary'),lv,'GLS, a level before a break, stationary');
chkerr('wording',f(E,-5,'gls',-13.5,'g0',1),lv,'GLS, a level before a break, fixed');
chkerr('wording',f(E,-5,'gls',-13.5,'start','stationary','vol',V2),lv,'GLS, a level before a break, regimes');
chkerr('wording',f(tau,0,'gls',-13.5,'start','stationary'),'needs c < 0','GLS, stationary, c = 0');
chkerr('wording',f(fB,-5,'gls',-13.5),'detrends first already','detrend_first with gls');
chkerr('wording',f(W(tau),-5),'give opts.gls','weight_first without gls'); chkerr('wording',f(W(tau),-5,'vol',V2),'give opts.gls','weight_first without gls, regimes');
chkerr('wording',f(W(tau),-5,'gls',-10,'g0',1),'fixed start','weight_first, fixed'); chkerr('wording',f(W(tau),-5,'gls',-10,'g0',1,'vol',V2),'fixed start','weight_first, fixed, regimes');
chkerr('wording',f(tau,-20,'gls',-13.5,'g0',11),'at most 200','GLS, fixed, beyond the range'); chkerr('wording',f(tau,-20,'gls',-13.5,'g0',3,'c0',1),'and 50 with c0','GLS, fixed, beyond the range with c0');
chkerr('wording',f(tau,-20,'g0',100,'vol',V2),'at most 500','regimes, fixed, beyond the range');
chkerr('wording',f(tau,-5,'g0',1,'vol',V2,'verified',true),'does not compute the distribution with a fixed start','regimes, fixed, verified');
chkerr('wording',@() W(fB),'detrends first already','weight_first of detrend_first'); chkerr('wording',@() dfdet_detrend_first(W(tau)),'has no such regression','detrend_first of weight_first');
chkerr('wording',@() pt_cdf(4,tau,-10,-5,so),'implemented for the zero start only','pt_cdf, one-step design, stationary');
chkerr('wording',@() pt_cdf(4,W(tau),-10,-5,struct('g0',1)),'not a fixed start','pt_cdf, weighted, fixed'); chkerr('wording',@() pt_cdf(4,W(tau),-10,0,so),'needs c < 0','pt_cdf, weighted, c = 0');
chkerr('wording',@() pt_envelope(-5,W(tau)),'under the stationary start','pt_envelope, weighted, no start');
chkerr('wording',@() pt_quantile(0.05,W(r),-10),'needs a constant in the span','pt_quantile, no intercept');

n = 0;
for g = keys(G), v = G(g{1}); n = n + v(1); fprintf('%-8s %5d checks, %d failed, largest deviation %.2e\n',g{1},v); end
fprintf('start_test: %d checks (%d NaN, %d refusals), %d failed, %.0f s\n',n,NNAN,NERR,nfail,toc(t00));
if strict && nfail > 0, error('start_test:failed','start_test: %d checks failed.',nfail); end
end

function v = ptpow(c,D,cbar,o)
[b,p] = pt_power(c,D,cbar,o); v = [b p];
end
