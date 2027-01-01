function nfail = par_test(quick,strict)
%PAR_TEST  Validation of the formula along parabolas (DFDET_PAR) against the Julia package (DFLimit.jl, src/DFPar.jl).
%
%   nfail = PAR_TEST compares the distribution functions, densities and
%   quantiles of the t-ratio that DFDET_CDF, DFDET_PDF, DFDET_ICDF and
%   LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF compute by the formula along
%   parabolas with the reference values of the Julia package in
%   validation/par_ref.txt (written by validation/par_ref.jl), and Psi itself
%   (DFDET_PAR('psi')) on assorted omega, prints each comparison with its
%   tolerance and a PASS/FAIL mark and returns the number of failures;
%   PAR_TEST(true) skips the Psi tables, the fixed start with a large
%   |c g0| and the old engines' reference files, PAR_TEST(quick,true) raises an error at the end
%   when a check has failed.  The groups (those of the Julia checks
%   dev/parabola_src/verify5.jl, dev/parabola/verify3.jl and verify4.jl):
%    1. designs, starts, GLS detrending, the statistic that detrends first,
%       c0 of both signs and a vector c (verify5.jl, section 2);
%    2. the side on which the parabola turns, with the point x* (verify3.jl A);
%    3. a fixed start with |c g0| from 24 to 91 (verify3.jl B);
%    4. a vector c, variance regimes, the model by two sweeps (verify4.jl V);
%    5. above the unit root up to c = 12, c0 = 0 and c0 = c (verify4.jl C);
%    6. the six classical case strings at c = 0, -5, -20, -80, case DG, a
%       fixed start and c0 > 0 through a case string (LTRATIO_*);
%    7. Psi and dPsi/dlog|omega| (on the turning side S and A) at 31 values of
%       log|omega| from -40 to 50 on both sides, for fifteen laws;
%    8. the refusals (c > 12, the removed options method and engine, a rule
%       of the old evaluation without verified, a vector c without vol, no
%       second evaluation for verified, a fixed start g0 ~= 0 above c = 4);
%    9. the behaviour of the Julia tests (test/parabola.jl): verified = true
%       (no warning where the old engines agree, the formula's values; NaN
%       with the warning dfdet:verified with vtol = 1e-17, also for a
%       quantile; a variance path), a vector of
%       arguments against scalar calls, the tangency x* (Inf), non-finite x,
%       F in [0, 1] far in the tails,
%       the cache of eight laws and DFDET_CACHE('clear'), the guard (a table
%       marked unresolved hands its values to the old engines, with the
%       warning dfdet:parabola; with a fixed start the nodes' checks of the
%       transform, which the numerator from the one circle of before
%       19 December 2026 trips, and verified = true returning NaN where the
%       checks are off and the value wrong; the two evaluations of the old
%       engine there are left out with PAR_TEST(true)), the old functions,
%       rho ~= 1;
%   10. the reference values of the old general engine that DFDET_TEST
%       checks (validation/det_ref.txt: distribution functions, densities,
%       quantiles, also through LTRATIO_* with designs and case strings), by
%       the new functions at DFDET_TEST's tolerances (1e-8, quantiles 1e-6);
%       (the lines of engine = 'classical' left out: they hold the classical
%       programs' own values);
%   11. the regime lines of EXT_TEST's references (validation/ext_ref.txt:
%       volatility paths, the regime variants, case strings with opts.vol;
%       validation/step_ref.txt: the model by two sweeps at 18 and 55
%       regimes), by the new functions at the tolerance of each line but at
%       least 5e-10 (the old engines' values against the formula: 2.0e-10 in
%       one density at 18 regimes, the same in Julia);
%   12. the side on which the parabola turns by the ray split: the cases of
%       the Julia testset "the turning
%       side: the ray split against the windowed split", the two above the
%       unit root with c0 > c (no longer handed on), eleven further laws,
%       a fixed start with |c g0| = 80 (whose table the guard handed on
%       before the fixes of group 13), each with x* (1 +- 1e-3) and
%       x* (1 +- 3%) where c0 > 0, and the break of each law's table
%       (exact); S and A of sixteen turning laws are in group 7;
%   13. the four fixes that followed in DFLimit.jl (src/DFPar.jl): the
%       monotone side above the unit root with c0 < c (the peak's root out
%       of the interpolated coefficients; twelve laws, c = 8 to 12), a fixed
%       start with |c g0| from 50 to 120 (the noncentral phase rate
%       unwrapped, the extrapolation near z = 0 within the start's scale;
%       twelve laws and d(r) = 1 + r at c = 0, g0 = 1), near x* far below
%       the unit root (A integrated on the table's leaves; nine laws at
%       x*(1 + e)), and A turning along its tail in y (a fixed start
%       g0 = 2, c = -60 and -30; the rule with Euler's transformation),
%       the laws of the Julia tests and further laws of each kind;
%   14. the fixes that hand nothing to the old engines (DFLimit.jl,
%       src/DFPar.jl): the laws of their Julia tests (fixed starts far
%       below the unit root and at c = 3 to 4, GLS above the unit root,
%       c0 = 2c exactly), held-out laws at three quantiles, the turning side
%       of twelve laws on 201 points, and no deterministic terms at c = 0,
%       c0 = 15 on 401 points across x = -36 to -33 (where S's and A's rules
%       in y disagreed on the break: F off by 1.5e-5 before; group 9 checks
%       that F does not fall there);
%   15. a normal component by the shift of the argument (DFLimit.jl, the
%       section of that name of src/DFPar.jl; validation/shift_ref.txt,
%       written by validation/shift_ref.jl): rho tau_c0 + sqrt(1 - rho^2) Z on
%       30 laws (no deterministic terms to a quadratic trend and breaks, the
%       three starts, c from -300 to 11.5, c0 zero and not, rho from -0.95 to
%       0.999 with |rho| = 0.05), F and f on 14 points with x = 0 and +-1e-4
%       and four quantiles, by DFDET_CDF, DFDET_PDF, DFDET_ICDF (the MATLAB
%       programs) and, with the folder of the MEX file ahead on the path, by
%       LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF with the design (the C router);
%       and the rule (method 'auto' is the shift, verified = true the rule of
%       before, the refusal of 'shift' outside the formula's range), a vector
%       against scalar calls, the cache of eight shifted laws, the lines and
%       the parabola region (DFDET_REGION) on the formula.
%   16. a fixed start with two breaks or more (the last eight laws of
%       validation/par_ref.txt; they are Raymond Kan's): model A with breaks
%       at 0.05, 0.5, 0.95 at c = 2.99 and 3, at 0.25, 0.5, 0.75 at c = 3.37
%       and at 0.3, 0.7 at c = 3.95; model B with three breaks at c = -1;
%       models A and C with six breaks at c = 0 and -5.  Until 19 December
%       2026 the programs returned other values in these laws, most of them
%       without a warning (the coefficients of the start's numerator in
%       nodedata of DFDET_PAR came from one circle and lost their leading
%       terms to rounding).
%   And for every law: the guard hands values on to the old engines for the
%   same laws as in Julia (info.nhanded > 0 where Julia's count is).
%   Groups 7, 10 and 11 are left out with PAR_TEST(true).
%   Tolerances: 1e-10 absolute for distribution functions (against the
%   reference set into [0, 1], as they are returned since December 14, 2026;
%   DFLimit.jl gives up to 1 + 1.1e-10), 1e-10 relative to
%   max(1, |f|) for densities (2e-10 within |x| < 0.1, where the density is
%   the Chebyshev series that each program fits through its formula and
%   accepts at 1e-10 max(1, |f|): with a fixed start and |c g0| >= 25 the two
%   differ there by up to 1.6e-10, both off by about 1e-8 from the old
%   engines; with the values of the C engine, the folder of the MEX file
%   ahead on the path, 1e-9 there for such a fixed start, the listed
%   exception of the C engine's tests, as C and Julia differ there by up to
%   2.4e-10), 1e-9 relative to max(1, |q|) for quantiles (the search stops at
%   |dx| < 1e-11 max(1, |x|); at c = 12 the quantiles lie at 3500 to 55000,
%   where the density is 1e-5), 1e-9 relative to
%   max(1, |Psi|) for Psi (at log|omega| < -30 with a fixed start the
%   derivative carries a rounding of order 1e-10 in both programs).
%
%   See also DFDET_PAR, DFDET_CDF, LTRATIO_CDF, DFDET_TEST.
if nargin < 1 || isempty(quick), quick = false; end
if nargin < 2 || isempty(strict), strict = false; end
here = fileparts(mfilename('fullpath'));
nfail = 0; ntest = 0; t00 = tic;
G = containers.Map();                                  % per group: the number of comparisons and the largest deviation
wsv = warning; sc = ltratio_switch('shortcuts',false); cl = onCleanup(@() back_(wsv,sc));    % (the formula, also for the laws of DFDET_CLASSIC)
warning('off','dfdet:parabola'); warning('off','ltratio:brittle'); warning('off','dfdet:brittle');
L = strsplit(strtrim(fileread(fullfile(here,'validation','par_ref.txt'))),newline);
laws = containers.Map();
n2 = 0;                                                % (the quantiles that pass by the second criterion only, QERR)
nh = containers.Map(); ngd = 0; ngbad = 0;              % (the values each law handed on, from info.nhanded; the guard's check)
cur = '';
for i = 1:numel(L)
    l = strtrim(L{i}); if isempty(l) || l(1) == '#', continue, end
    p = strtrim(strsplit(l,'|'));
    h = strsplit(p{1},' '); func = h{1};
    if strcmp(func,'law')
        laws(h{2}) = struct('tok',h{3},'c',str2double(strsplit(h{4},',')),'opts',h{5}); continue
    end
    if strcmp(func,'handed')
        % (the guard: values handed on to the old engines for the same laws as in Julia; the counts themselves may differ,
        % as the quantile searches take their own steps)
        nj = str2double(p{2}); nm = 0; if isKey(nh,h{2}), nm = nh(h{2}); end
        if isKey(nh,h{2})
            ngd = ngd + 1;
            if (nm > 0) ~= (nj > 0) || nj > 0
                Lw = laws(h{2});
                check(sprintf('the guard, %-4s %-10s c = %-14s %-34s: handed on %d (Julia %d)',h{2},Lw.tok,num2str(Lw.c),Lw.opts,nm,nj),double((nm > 0) ~= (nj > 0)),0);
                ngbad = ngbad + ((nm > 0) ~= (nj > 0));
            end
        end
        continue
    end
    g = group_(func,h,laws);
    if quick && (strcmp(g,'7. Psi') || strcmp(g,'3. fixed start, |c g0| 24 to 91')), continue, end
    if ~strcmp(g,cur), cur = g; fprintf('\n=== %s ===\n',g); end
    args = num_(p{2});
    t0 = tic;
    switch func
        case {'cdf','pdf','icdf'}
            Lw = laws(h{2}); D = design_(Lw.tok); o = opts_(Lw.opts); ref = num_(p{3});
            switch func
                case 'cdf', [v,inf_] = dfdet_cdf(args,D,Lw.c,o); err = maxabs(v,min(max(ref,0),1),false); tol = 1e-10;   % (the reference in [0, 1], as F is returned)
                case 'pdf', [v,inf_] = dfdet_pdf(args,D,Lw.c,o); err = maxabs(v,ref,true,args,gapf_(o,Lw.c)); tol = 1e-10;
                case 'icdf', [v,inf_] = dfdet_icdf(args,D,Lw.c,o); [err,k2] = qerr(v,ref,@(y) dfdet_pdf(y,D,Lw.c,o)); n2 = n2 + k2; tol = 1e-9;
            end
            if ~isKey(nh,h{2}), nh(h{2}) = 0; end
            nh(h{2}) = nh(h{2}) + inf_.nhanded;
            lab = sprintf('%-5s %-4s %-10s c = %-14s %-34s',func,h{2},Lw.tok,num2str(Lw.c),Lw.opts);
        case {'lcdf','lpdf','licdf'}
            cas = h{2}; c = str2double(h{3}); o = opts_(h{4}); ref = num_(p{3});
            switch func
                case 'lcdf', v = ltratio_cdf(args,cas,c,o); err = maxabs(v,min(max(ref,0),1),false); tol = 1e-10;
                case 'lpdf', v = ltratio_pdf(args,cas,c,o); err = maxabs(v,ref,true,args,gapf_(o,c)); tol = 1e-10;
                case 'licdf', v = ltratio_icdf(args,cas,c,o); [err,k2] = qerr(v,ref,@(y) ltratio_pdf(y,cas,c,o)); n2 = n2 + k2; tol = 1e-9;
            end
            lab = sprintf('%-5s %-4s c = %-6g %-28s',func,cas,c,h{4});
        case 'psi'
            Lw = laws(h{2}); D = design_(Lw.tok); o = opts_(Lw.opts); sg = str2double(h{3});
            Q = dfdet_par('law',D,Lw.c,o);
            [ps,pd] = dfdet_par('psi',Q,args,sg);
            r = reshape(num_(p{3}),4,[]);
            rp = complex(r(1,:),r(2,:)); rd = complex(r(3,:),r(4,:));
            err = max([abs(ps(:).' - rp)./max(1,abs(rp)), abs(pd(:).' - rd)./max(1,abs(rd))]);
            % (1e-9: at log|omega| < -30 with a fixed start dPsi/dlog|omega| is a difference of nearly equal terms and carries
            % a rounding of order 1e-10 relative in both programs, 1.1e-10 for no deterministic terms, c = -20, g0 = 2.5;
            % elsewhere the two agree to 1e-13)
            tol = 1e-9; ref = [rp rd];
            lab = sprintf('psi   %-4s %-10s c = %-14s %-34s sg = %+d',h{2},Lw.tok,num2str(Lw.c),Lw.opts,sg);
        case 'brk'
            Lw = laws(h{2}); D = design_(Lw.tok); o = opts_(Lw.opts); sg = str2double(h{3}); ref = num_(p{2});
            lb = dfdet_par('break',dfdet_par('law',D,Lw.c,o),sg);
            err = abs(lb - ref); tol = 0;
            lab = sprintf('break %-4s %-10s c = %-14s %-34s sg = %+d, L_b = %g',h{2},Lw.tok,num2str(Lw.c),Lw.opts,sg,ref);
        case 'err'
            fn = h{2}; dtok = h{3}; c = str2double(strsplit(h{4},',')); o = struct; if numel(h) > 4, o = opts_(h{5}); end
            err = errcheck(fn,dtok,c,o,args,p{3}); tol = 0; ref = 1;
            lab = sprintf('error %-13s %-4s c = %-8s %-28s "%s"',fn,dtok,h{4},strjoin(h(5:end),' '),p{3});
        otherwise
            continue
    end
    tt = toc(t0);
    check(sprintf('%s (%d values, %.2f s)',lab,numel(ref),tt),err,tol);
    if ~isKey(G,g), G(g) = [0 0]; end
    gv = G(g); G(g) = [gv(1) + numel(ref), max(gv(2),err)];
end

if ~quick
    fprintf('\n=== 10. the reference values of the old general engine (validation/det_ref.txt) by the formula ===\n');
    % (the distribution functions, densities and quantiles of DFDET_TEST, and of the router lines with designs and case
    % strings, at its tolerances, 1e-8 and 1e-6 for quantiles: the options method, engine, rule dropped, c <= 12)
    R = strsplit(strtrim(fileread(fullfile(here,'validation','det_ref.txt'))),newline);
    dev = 0; nv = 0; t0 = tic; nl = 0;
    for i = 1:numel(R)
        l = strtrim(R{i}); if isempty(l) || l(1) == '#', continue, end
        p = strtrim(strsplit(l,'|')); h = strsplit(p{1},' '); func = h{1};
        if ~any(strcmp(func,{'cdf','pdf','icdf','rcdf','rpdf','ricdf'})), continue, end
        c = str2double(h{3}); if c > 12, continue, end
        % (the lines of the classical programs, engine=classical, hold their values: at x* = -2 in case DU with c0 = 2
        % their one evaluation of the density is off by 1.8e-5 from the general engine's, which the formula matches)
        if contains(h{4},'engine=classical'), continue, end
        o = opts_(h{4}); for f = {'method','engine','rule'}, if isfield(o,f{1}), o = rmfield(o,f{1}); end, end
        args = num_(p{2}); ref = num_(p{3}); dtok = h{2};
        if any(strcmp(dtok,{'DK','DU','DT','SK','SU','ST','DG'})), D = dtok; else, D = detdesign_(dtok); end
        switch func
            case 'cdf', v = dfdet_cdf(args,D,c,o); tol = 1e-8;
            case 'pdf', v = dfdet_pdf(args,D,c,o); tol = 1e-8;
            case 'icdf', v = dfdet_icdf(args,D,c,o); tol = 1e-6;
            case 'rcdf', v = ltratio_cdf(args,D,c,o); tol = 1e-8;
            case 'rpdf', v = ltratio_pdf(args,D,c,o); tol = 1e-8;
            case 'ricdf', v = ltratio_icdf(args,D,c,o); tol = 1e-6;
        end
        e = maxabs(v,ref,false); nl = nl + 1; nv = nv + numel(ref); dev = max(dev,e);
        if e > tol, check(sprintf('%-6s %-14s c = %-6g %s',func,dtok,c,h{4}),e,tol); end
    end
    check(sprintf('the %d lines of det_ref.txt (%d values; %.0f s): the largest deviation within the tolerance of each',nl,nv,toc(t0)),double(dev > 1e-6),0);
    G('10. det_ref.txt (old engine, Julia)') = [nv dev];

    fprintf('\n=== 11. the regimes of the old engines'' references (validation/ext_ref.txt, step_ref.txt) by the formula ===\n');
    % (the distribution functions, densities and quantiles with a volatility path, the regime variants, the case strings
    % with opts.vol, and the model by two sweeps at 18 and 55 regimes, at the tolerance of each line)
    [nv,dev,nl,t] = regimes_(here,@check);
    check(sprintf('the %d lines of ext_ref.txt and step_ref.txt (%d values; %.0f s): each within its tolerance',nl,nv,t),0,0);
    G('11. ext_ref.txt, step_ref.txt (regimes)') = [nv dev];
end

check(sprintf('the guard hands values on for the same laws as in Julia (%d laws; the mismatches above)',ngd),ngbad,0);

fprintf('\n=== 9. the behaviour of the Julia tests (test/parabola.jl) ===\n');
% verified = true where the old engines agree: no warning, the formula's values
x = [-3 -2 -1];
lastwarn(''); F = ltratio_cdf(x,'DU',-5,struct('verified',true)); [~,wid] = lastwarn;
check('ltratio_cdf case DU, verified = true: no dfdet:verified warning',double(strcmp(wid,'dfdet:verified')),0);
check('ltratio_cdf case DU, verified = true: the formula''s values',max(abs(F - ltratio_cdf(x,'DU',-5))),0);
Fo = ltratio_cdf_old(x,'DU',-5,struct('verified',true,'engine','classical'));
check('ltratio_cdf case DU against the old classical engine, verified',max(abs(F - Fo)),1e-9);
lastwarn(''); Gv = dfdet_cdf(x,dfdet_perron('C',0.5),-5,struct('verified',true)); [~,wid] = lastwarn;
check('dfdet_cdf, a break, verified = true: no warning, the formula''s values',double(strcmp(wid,'dfdet:verified')) + max(abs(Gv - dfdet_cdf(x,dfdet_perron('C',0.5),-5))),0);
q = dfdet_icdf(0.05,dfdet_trend(1),-5,struct('verified',true));
check('dfdet_icdf, verified: the old engine''s F at the quantile',abs(dfdet_cdf_old(q,dfdet_trend(1),-5) - 0.05),1e-9);
check('verified = true without a second evaluation (case DK, g0 = 2.5): one evaluation computes',double(~isfinite(ltratio_cdf(-2,'DK',0,struct('g0',2.5)))),0);
% a fixed start (g0 ~= 0) above c = 4 is refused (the err lines of group 8); c = 3 and 4, and g0 = 0 above it, are
% computed; the old functions keep their range
check('ltratio_cdf case DU, c = 3, g0 = 1.5: computed',double(~isfinite(ltratio_cdf(0.5,'DU',3,struct('g0',1.5)))),0);
check('dfdet_cdf, an intercept at c = 4 (the limit), g0 = 2: computed',double(~isfinite(dfdet_cdf(30,dfdet_trend(0),4,struct('start','fixed','g0',2)))),0);
check('dfdet_cdf, start fixed with g0 = 0 at c = 9: the zero start',max(abs(dfdet_cdf(x,dfdet_trend(0),9,struct('start','fixed','g0',0)) - dfdet_cdf(x,dfdet_trend(0),9))),0);
check('dfdet_cdf_old at c = 5 with g0 = 1 (the old range): computed',double(~isfinite(dfdet_cdf_old(-2,dfdet_trend(0),5,struct('g0',1)))),0);
% verified with vtol below the agreement: NaN with the warning dfdet:verified (the formula's value until 19 December 2026),
% a NaN argument NaN; a quantile whose check fails NaN; with a variance path (the general engine's check)
% (at an argument the two evaluations may be equal to the last bit, and the value is returned: NaN or the old engine's value)
xv = [linspace(-4,0,20) NaN]; warning('on','dfdet:verified'); lastwarn(''); Fw = ltratio_cdf(xv,'DU',-5,struct('verified',true,'vtol',1e-17)); [msg,wid] = lastwarn;
Fo = ltratio_cdf_old(xv,'DU',-5,struct('verified',true,'engine','classical')); kn = isnan(Fw(1:20)); nn = nnz(kn);
check('verified, vtol = 1e-17: NaN with the warning dfdet:verified, which counts the arguments', ...
    double(~strcmp(wid,'dfdet:verified')) + (nn == 0) + ~isnan(Fw(21)) + any(Fw(~kn) ~= Fo(~kn)) + ~contains(msg,sprintf('NaN is returned at the %d argument',nn)),0);
lastwarn(''); pw = linspace(0.03,0.97,20); qw = dfdet_icdf(pw,dfdet_trend(1),-5,struct('verified',true,'vtol',1e-30)); [~,wid] = lastwarn;
k = ~isnan(qw); Fw = 0; if any(k), Fw = max(abs(dfdet_cdf(qw(k),dfdet_trend(1),-5) - dfdet_cdf_old(qw(k),dfdet_trend(1),-5,struct('verified',true)))); end
check('dfdet_icdf, verified, vtol = 1e-30: NaN with the warning dfdet:verified',double(~strcmp(wid,'dfdet:verified')) + all(k) + Fw,0);
V3 = volpath([0.2 0.7],[1 0.4 2.5]);
lastwarn(''); Fv = dfdet_cdf([-3 -2],dfdet_trend(1),[-2 -15 -6],struct('vol',V3,'verified',true)); [~,wid] = lastwarn;
check('verified with a variance path (the general engine''s checked inversion): no warning, the formula''s values', ...
    double(strcmp(wid,'dfdet:verified')) + max(abs(Fv - dfdet_cdf([-3 -2],dfdet_trend(1),[-2 -15 -6],struct('vol',V3)))),0);
% a vector of arguments against scalar calls
xs = linspace(-4,1,40);
for k = 1:3
    switch k
        case 1, D = dfdet_trend(0); c = -5; o = struct;
        case 2, D = dfdet_trend(-1); c = 0; o = struct('c0',2);
        case 3, D = dfdet_trend(1); c = -10; o = struct('start','stationary');
    end
    dfdet_cache('clear');
    Fv = dfdet_cdf(xs,D,c,o); Fs = arrayfun(@(y) dfdet_cdf(y,D,c,o),xs);
    fv = dfdet_pdf(xs,D,c,o); fs = arrayfun(@(y) dfdet_pdf(y,D,c,o),xs);
    check(sprintf('vector of arguments = scalar calls, law %d (F and f)',k),max(abs([Fv - Fs, fv - fs])),0);
end
% the tangency x* = -2 sqrt(lam c0): no deterministic terms, c0 = 2 (x* = -2); a fixed start g0 = 1 (lam = 1)
f = dfdet_pdf([-2*(1 - 1e-3) -2 -2*(1 + 1e-3)],dfdet_trend(-1),0,struct('c0',2));
check('the density at x* = -2 (c0 = 2, no deterministic terms) is Inf, finite beside it',double(~(isinf(f(2)) && all(isfinite(f([1 3]))))),0);
check('ltratio_pdf at x* = -2 sqrt(2), case DK, c0 = 2, g0 = 1: Inf',double(~isinf(ltratio_pdf(-2*sqrt(2),'DK',0,struct('c0',2,'g0',1)))),0);
% the quantile search takes a step below the tolerance only where the density is finite and positive: next to x* (c0 > 0),
% where the density is infinite and every step is zero, from starts at x* itself, and from starts so far out that the
% density is zero or lost in rounding
for q = {dfdet_trend(-1),-2,8; dfdet_trend(-1),0,2; dfdet_perron('B',0.5),-5,3; dfdet_trend(1),-10,1.5}.'
    [D,c,c0] = q{:}; o = struct('c0',c0); xs = -2*sqrt(c0/2); Fs = dfdet_cdf(xs,D,c,o); e = 0;
    p = Fs + [-0.03 -1e-3 -1e-5 0 1e-5 1e-3 0.03]; p = [p(p > 1e-6 & p < 1 - 1e-6), 0.05, 0.5, 0.9];
    for x0 = [-1.5 xs 2*xs xs-0.5 -80 80 -1e4], o.x0 = x0; e = max([e, abs(dfdet_cdf(dfdet_icdf(p,D,c,o),D,c,rmfield(o,'x0')) - p)],[],'includenan'); end
    check(sprintf('F(q(p)) = p around F(x*), c = %g, c0 = %g, seven starts of the search, %s',c,c0,char(D.name)),e,1e-10);
end
% non-finite x
F = dfdet_cdf([-Inf NaN -2 Inf],dfdet_trend(1),-5); f = dfdet_pdf([-Inf NaN -2 Inf],dfdet_trend(1),-5);
check('F(-Inf), F(NaN), F(Inf) = 0, NaN, 1; f = 0, NaN, 0',abs(F(1)) + ~isnan(F(2)) + abs(F(4) - 1) + abs(f(1)) + ~isnan(f(2)) + abs(f(4)),0);
% far in the tails F is returned in [0, 1] (December 14, 2026: the rounding left values up to about 1e-10 outside, as case DT
% with g0 = 1.5 at c = -50, F(-20) = -1.9e-12 and F(20) = 1 + 1.4e-12 in C; set to 0 or 1, as the C engine does)
xt = [-100 -50 -20 -10 10 20 50 100];
F = [ltratio_cdf(xt,'DT',-50,struct('g0',1.5)), ltratio_cdf(xt,'DG',5,struct('c0',2)), dfdet_cdf(xt,dfdet_perron('A',0.3),5,struct('c0',2))];
check('far tails (|x| = 10 to 100; case DT, g0 = 1.5, c = -50; case DG, c = 5, c0 = 2; Perron A): F in [0, 1]',max([0, -min(F), max(F) - 1]),0);
% (the cache of laws and the guard below are those of the MATLAB programs: with the folder of the MEX file ahead on the
% path the calls stay in MATLAB for them, LTRATIO_SWITCH('mex', false))
mexsw = ltratio_switch('mex',false);
% the cache of laws: eight, the last used kept, emptied by dfdet_cache('clear')
dfdet_cache('clear');
a = ltratio_cdf(-2,'DT',-7);
for c = -1:-1:-12, ltratio_cdf(-2,'DT',c); end
n = nlaws_();
check('the cache keeps at most eight laws',double(n > 8),0);
dfdet_cache('clear');
check('dfdet_cache(''clear'') empties the cache of laws',nlaws_(),0);
check('a law built again gives the same value',abs(ltratio_cdf(-2,'DT',-7) - a),0);
% the guard: a law whose table is marked unresolved hands the values of a law without a fixed start to the old
% engines, the classical programs for a classical case and the general engine otherwise, with the warning dfdet:parabola
for k = 1:2
    if k == 1, D = dfdet_trend(0); else, D = dfdet_perron('C',0.5); end
    dfdet_cache('clear'); x = [-3 -2.2];
    dfdet_cdf(x,D,-5);                                           % (the law and the table of q < 0)
    Q = dfdet_par('law',D,-5,struct()); Q.tabs{1}.unres = 1; Q.tabs{1}.ur(:) = 1; dfdet_cache('put','parlaw',Q.key,Q); dfdet_par('warnreset');
    warning('on','dfdet:parabola'); lastwarn(''); [F,info] = dfdet_cdf(x,D,-5); [~,wid] = lastwarn; warning('off','dfdet:parabola');
    if k == 1, Fo = arrayfun(@(y) ltratio_cdf_old(y,'DU',-5,struct('engine','classical')),x); else, Fo = arrayfun(@(y) dfdet_cdf_old(y,D,-5),x); end
    check(sprintf('the guard, %s: the old engine''s values, nhanded = 2, the warning dfdet:parabola',char(D.name)), ...
        max(abs(F - Fo)) + abs(info.nhanded - 2) + ~strcmp(wid,'dfdet:parabola'),0);
end
% the guard's checks at the nodes with a fixed start (EXPCHK of DFDET_PAR; the Julia testset "the guard's checks at the
% nodes, and verified = true where the two evaluations differ"): model A with breaks at 0.05, 0.5, 0.95, c = c0 = 2.99,
% g0 = 2 (a law of group 16), F(-2.455) = 0.013386465893 by DFLimit.jl.  The shipped rule passes them; the numerator
% from the one circle (as before 19 December 2026, DFDET_PAR('dev','NCIRC',false)) trips them and the value is NaN with the
% warning that names them; with the checks off as well (thresholds Inf) the table's check is alone.
% What the one circle then returns depends on the rounding of the machine (at this argument a value off by 3e-9 to order
% one without a warning, or the table's check trips: the C engine on Windows), so that it is printed and not tested;
% verified = true where the two evaluations differ is tested in group 9 with a tolerance that cannot be met
A3 = dfdet_perron('A',[0.05 0.5 0.95]); oA = struct('c0',2.99,'start','fixed','g0',2); FA = 0.013386465893; xA = -2.455;
% (the closed form of one regime, LTRATIO_SWITCH('fast',false): the blocks have their numerator from determinants, without circles, and
% above the unit root no such check)
fs = ltratio_switch('fast',false); dfdet_cache('clear'); dfdet_par('warnreset'); warning('on','dfdet:parabola'); warning('on','dfdet:verified');
Q = dfdet_par('law',A3,2.99,oA);
check(sprintf('the nodes'' checks, %s, c = c0 = 2.99, g0 = 2: chk below 1e-10 (%.3g), lphi at most 0 (%.3g)',char(A3.name),Q.chk,Q.lphi), ...
    double(~(Q.chk < 1e-10 && Q.lphi <= 0)),0);
lastwarn(''); [F,info] = dfdet_cdf(xA,A3,2.99,oA); [~,wid] = lastwarn;
check('the shipped rule: F(-2.455) as in DFLimit.jl, nothing handed on, no warning',abs(F - FA) + info.nhanded + ~isempty(wid),1e-9);
Q = dfdet_par('law',dfdet_perron('C',[0.05 0.1 0.15 0.2 0.25 0.3]),-5,struct());
check('a law without a fixed start (Perron C, six breaks, c = -5): chk = lphi = 0, no checks made',abs(Q.chk) + abs(Q.lphi),0);
dfdet_par('dev','NCIRC',false); dfdet_cache('clear'); dfdet_par('warnreset');
Q = dfdet_par('law',A3,2.99,oA);
check(sprintf('the numerator from the one circle: the nodes'' checks trip (chk %.3g, lphi %.3g)',Q.chk,Q.lphi),double(~(Q.chk > 1e-9 || Q.lphi > 1e-8)),0);
lastwarn(''); [F,info] = dfdet_cdf(xA,A3,2.99,oA); [msg,wid] = lastwarn;
check('the one circle: the guard trips, NaN, the warning dfdet:parabola names the check', ...
    double(~(info.nhanded == 1 && isnan(F) && strcmp(wid,'dfdet:parabola') && contains(msg,'does not reproduce the fixed start''s exponent at its nodes') && contains(msg,'NaN is returned'))),0);
dfdet_par('dev','CHKMAX',Inf); dfdet_par('dev','PHIMAX',Inf); dfdet_cache('clear'); dfdet_par('warnreset');
lastwarn(''); [F,info] = dfdet_cdf(xA,A3,2.99,oA); [~,wid] = lastwarn;
fprintf('  ----  the one circle with the checks off (not tested): F off by %.3g on this machine, %d handed on, warning ''%s''\n',abs(F - FA),info.nhanded,wid);
dfdet_par('dev','NCIRC',[]); dfdet_par('dev','CHKMAX',[]); dfdet_par('dev','PHIMAX',[]); dfdet_cache('clear'); ltratio_switch('fast',fs);
warning('off','dfdet:parabola');
dfdet_cache('clear');
ltratio_switch('mex',mexsw);
% with the folder of the MEX file ahead on the path: the calls go to the C engine (info.engine), the MATLAB route stays
% reachable (LTRATIO_SWITCH('mex', false)), and the two agree
if ltratio_croute('on')
    x = [-3.5 -2.86 -2 -1 0.3 2];
    [F1,i1] = ltratio_cdf(x,'DU',-5); [f1,j1] = dfdet_pdf(x,dfdet_perron('C',0.5),-10,struct('c0',1)); [q1,k1] = ltratio_icdf([0.05 0.5],'DT',2,struct('g0',1));
    mexsw = ltratio_switch('mex',false);
    [F2,i2] = ltratio_cdf(x,'DU',-5); [f2,j2] = dfdet_pdf(x,dfdet_perron('C',0.5),-10,struct('c0',1)); [q2,k2] = ltratio_icdf([0.05 0.5],'DT',2,struct('g0',1));
    ltratio_switch('mex',mexsw);
    check('the MEX folder ahead: info.engine ''C''; with LTRATIO_SWITCH(''mex'', false) ''MATLAB''', ...
        double(~(strcmp(i1.engine,'C') && strcmp(j1.engine,'C') && strcmp(k1.engine,'C') && strcmp(i2.engine,'MATLAB') && strcmp(j2.engine,'MATLAB') && strcmp(k2.engine,'MATLAB'))),0);
    check('the C engine against the MATLAB route (F, f relative to max(1, f), q relative to max(1, |q|))', ...
        max([abs(F1 - F2), abs(f1 - f2)./max(1,abs(f2)), abs(q1 - q2)./max(1,abs(q2)), abs(k1.F - k2.F)]),1e-12);
    check('the C engine: info.nhanded, info.conv as the MATLAB route',abs(i1.nhanded - i2.nhanded) + any(k1.conv ~= k2.conv),0);
end
% the turning side's rules in y agree on the break: no deterministic terms, c = 0, c0 = 15, where S's rule ended before the
% break's image and A's did not (F jumped by 1.5e-5 at x = -34.9 and fell beyond): F does not fall across x = -36 to -33;
% and A dying out past its break (no deterministic terms, g0 = 5, c = -150 and -300, c0 = 7): F in [0, 1] and not falling
% from the 1e-4 point less 2 to 0 (to 1e-9, as the Julia test)
xs = linspace(-36,-33,401); F = dfdet_cdf(xs,dfdet_trend(-1),0,struct('c0',15));
check('no det, c = 0, c0 = 15: F does not fall across x = -36 to -33 (401 points)',max([0, -diff(F)]),1e-13);
for c = [-150 -300]
    o = struct('start','fixed','g0',5,'c0',7); q = dfdet_icdf(1e-4,dfdet_trend(-1),c,o);
    F = dfdet_cdf(linspace(q - 2,0,200),dfdet_trend(-1),c,o);
    check(sprintf('no det, g0 = 5, c = %d, c0 = 7: F in [0, 1] and not falling (200 points)',c),max([0, -min(F), max(F) - 1, -diff(F)]),1e-9);
end
% the old functions are callable
check('the old functions: ltratio_cdf_old, dfdet_pdf_old, ltratio_icdf_old, dfdet_icdf_old', ...
    double(~all(isfinite([ltratio_cdf_old(-2,'DU',-5), dfdet_pdf_old(-2,dfdet_trend(1),-5), ltratio_icdf_old(0.05,'DU'), dfdet_icdf_old(0.05,dfdet_trend(0))]))),0);
% rho ~= 1 (a normal component): the old functions, the same values
check('rho = 0.6: ltratio_cdf = ltratio_cdf_old',abs(ltratio_cdf(-2,'DU',-5,struct('rho',0.6)) - ltratio_cdf_old(-2,'DU',-5,struct('rho',0.6))),0);

fprintf('\n=== 15. a normal component by the shift of the argument (validation/shift_ref.txt) ===\n');
% (F 1e-10, f 1e-10 relative to max(1, |f|), quantiles 1e-9 relative to max(1, |q|), as above; the MATLAB programs, and with
% the folder of the MEX file ahead the C router through LTRATIO_* with the design.  The quantiles of the MATLAB programs
% from opts.x0 = -1.5, the start of DFLimit.jl, as their own start, the normal approximation with the moments of the
% t-ratio, costs seconds on the old engines for some laws)
R = strsplit(strtrim(fileread(fullfile(here,'validation','shift_ref.txt'))),newline);
slaws = containers.Map(); dev = [0 0 0]; devc = [0 0 0]; nv = 0; t0 = tic; hm = ltratio_croute('on');
mexsw = ltratio_switch('mex');
for i = 1:numel(R)
    l = strtrim(R{i}); if isempty(l) || l(1) == '#', continue, end
    p = strtrim(strsplit(l,'|')); h = strsplit(p{1},' '); func = h{1};
    if strcmp(func,'law'), slaws(h{2}) = struct('tok',h{3},'c',str2double(h{4}),'opts',h{5}); dfdet_cache('clear'); continue, end
    Lw = slaws(h{2}); D = design_(Lw.tok); o = opts_(Lw.opts); args = num_(p{2}); ref = num_(p{3});
    k = find(strcmp(func,{'cdf','pdf','icdf'}));
    switch func
        case 'cdf', v = dfdet_cdf(args,D,Lw.c,o); e = maxabs(v,ref,false); tol = 1e-10;
        case 'pdf', v = dfdet_pdf(args,D,Lw.c,o); e = maxabs(v,ref,true); tol = 1e-10;
        case 'icdf', ox = o; ox.x0 = -1.5; v = dfdet_icdf(args,D,Lw.c,ox); e = maxabs(v,ref,true); tol = 1e-9;
    end
    nv = nv + numel(ref); dev(k) = max(dev(k),e);
    lab = sprintf('%-5s %-4s %-12s c = %-6g %s',func,h{2},Lw.tok,Lw.c,Lw.opts);
    check([lab ' (MATLAB)'],e,tol);
    if hm && mexsw
        switch func
            case 'cdf', v = ltratio_cdf(args,D,Lw.c,o); e = maxabs(v,ref,false);
            case 'pdf', v = ltratio_pdf(args,D,Lw.c,o); e = maxabs(v,ref,true);
            case 'icdf', v = ltratio_icdf(args,D,Lw.c,o); e = maxabs(v,ref,true);
        end
        devc(k) = max(devc(k),e);
        check([lab ' (C)'],e,tol);
    end
end
G('15. a normal component, the shift (MATLAB)') = [nv max(dev)];
fprintf('  the shift of the argument against Julia (%d values, %.0f s): MATLAB F %.2e, f %.2e, q %.2e',nv,toc(t0),dev);
if hm && mexsw, fprintf('; C F %.2e, f %.2e, q %.2e',devc); G('15. a normal component, the shift (C)') = [nv max(devc)]; end
fprintf('\n');
% the rule: method 'auto' takes the shift (the same values as 'shift' by name), verified = true the rule of before (here
% the lines, whose values are returned where the normal average agrees), 'shift' refused outside the formula's range
D = dfdet_trend(1); c0 = cadf_c0(-10,0.7); xs = linspace(-5,2,40); o = struct('rho',0.7,'c0',c0);
dfdet_cache('clear');
Fa = dfdet_cdf(xs,D,-10,o); Fs = dfdet_cdf(xs,D,-10,setf_(o,'method','shift'));
check('method ''auto'' is the shift of the argument (linear trend, c = -10, rho = 0.7, cadf_c0)',max(abs(Fa - Fs)),0);
Fsc = arrayfun(@(y) dfdet_cdf(y,D,-10,o),xs);
check('a vector of 40 points against the scalar calls',max(abs(Fa - Fsc)),0);
Fl = dfdet_cdf(xs(1:5:end),D,-10,setf_(o,'method','lines'));
check('the shift against the lines (MATLAB programs; 8 points)',max(abs(Fa(1:5:end) - Fl)),1e-10);
x3 = [-3 -1.5 0.5];
warning('on','dfdet:verified'); lastwarn('');
Fv = dfdet_cdf(x3,dfdet_trend(0),-5,struct('rho',0.7,'verified',true)); [~,wid] = lastwarn;
Fl = dfdet_cdf(x3,dfdet_trend(0),-5,struct('rho',0.7,'method','lines'));
check('verified = true: the rule of before (the lines'' values, no warning)',max(abs(Fv - Fl)) + strcmp(wid,'dfdet:verified'),0);
e = 0;
for k = 1:3
    switch k
        case 1, ok = errcheckf_(@() dfdet_cdf(-2,dfdet_trend(0),13,struct('rho',0.5,'method','shift')),'method = ''shift''');
        case 2, ok = errcheckf_(@() dfdet_cdf(-2,dfdet_trend(0),4.5,struct('rho',0.5,'g0',1,'method','shift')),'method = ''shift''');
        case 3, ok = errcheckf_(@() dfdet_icdf(0.05,dfdet_trend(0),-1e-5,struct('rho',0.5,'start','stationary','method','shift')),'method = ''shift''');
    end
    e = e + ~ok;
end
check('method ''shift'' refused at c = 13, with a fixed start at c = 4.5, with a stationary start at c = -1e-5',e,0);
F1 = dfdet_cdf(x3,dfdet_trend(1),-5,struct('rho',-0.7,'c0',2)); F2 = dfdet_cdf(-x3,dfdet_trend(1),-5,struct('rho',0.7,'c0',2));
check('rho = -0.7 by the reflection of the shift',max(abs(F1 - (1 - F2))),1e-15);
qv = dfdet_icdf(0.05,D,-10,o); Fq = dfdet_cdf(qv,D,-10,o);
check('the quantile (from the moments of the t-ratio): F(q) = 0.05',abs(Fq - 0.05),1e-10);
% the cache of shifted laws: eight, the last used kept, emptied by dfdet_cache('clear')
dfdet_cache('clear');
for k = 1:11, dfdet_cdf(-2,dfdet_trend(0),-5,struct('rho',0.05*k)); end
check('the cache keeps at most eight shifted laws',double(dfdet_cache('count','parslaw') ~= 8),0);
dfdet_cache('clear');
check('dfdet_cache(''clear'') empties the cache of shifted laws',dfdet_cache('count','parslaw'),0);
% the parabola region is the t-ratio's distribution function by the formula (DFDET_CDF), within rounding of the old engines
P1 = dfdet_region(struct('type','parabola','x',-3),dfdet_trend(0),-5); P2 = dfdet_region(struct('type','parabola','x',-1,'c0',3),dfdet_trend(0),-5,struct('start','stationary'));
check('the parabola region = dfdet_cdf (two laws)',abs(P1 - dfdet_cdf(-3,dfdet_trend(0),-5)) + abs(P2 - dfdet_cdf(-1,dfdet_trend(0),-5,struct('c0',3,'start','stationary'))),0);
check('the parabola region against the old engines (dfdet_cdf_old)',max(abs([P1 - dfdet_cdf_old(-3,dfdet_trend(0),-5), P2 - dfdet_cdf_old(-1,dfdet_trend(0),-5,struct('c0',3,'start','stationary'))])),1e-10);
if hm && mexsw
    % (the C engine's shift through the router against the MATLAB programs' shift)
    Fc = ltratio_cdf(xs,D,-10,o); fc = ltratio_pdf(xs,D,-10,o); fm = dfdet_pdf(xs,D,-10,o);
    check('the C router''s shift against the MATLAB programs'' (F, f relative to max(1, f))',max([abs(Fc - Fa), abs(fc - fm)./max(1,abs(fm))]),1e-12);
    Fcs = ltratio_cdf(xs,D,-10,setf_(o,'method','shift'));
    check('the C router: method ''shift'' by name is method ''auto''',max(abs(Fcs - Fc)),0);
end

fprintf('\n=== summary ===\n');
k = keys(G);
for i = 1:numel(k), gv = G(k{i}); fprintf('  %-40s %6d values, largest deviation %.2e\n',k{i},gv(1),gv(2)); end
fprintf('\nquantiles off by more than 1e-9 that agree in probability, |dq| f(q) <= 1e-10: %d\n',n2);
fprintf('PAR_TEST: %d of %d checks failed (%.0f s)\n',nfail,ntest,toc(t00));
if strict && nfail > 0, error('par_test:fail','par_test: %d checks failed.',nfail); end

    function check(name,err,tol)
        ntest = ntest + 1;
        ok = err <= tol;
        if ~ok, nfail = nfail + 1; end
        mk = 'PASS'; if ~ok, mk = 'FAIL'; end
        fprintf('  %s  %-112s err %.2e (tol %.0e)\n',mk,name,err,tol);
    end
end

function o = setf_(o,f,v)
o.(f) = v;
end

function ok = errcheckf_(f,txt)
% whether the call fails with a message that contains txt
ok = false;
try, f(); catch ME, ok = contains(ME.message,txt); if ~ok, fprintf('      (message: %s)\n',ME.message); end, end
end

function n = nlaws_()
% the number of laws in the cache (DFDET_CACHE keeps them under 'parlaw')
n = dfdet_cache('count','parlaw');
end

function g = group_(func,h,laws)
switch func
    case {'cdf','pdf','icdf'}
        id = str2double(h{2}(2:end));
        if id <= 11, g = '1. designs, starts, c0, vector c';
        elseif id <= 27, g = '2. the turning side';
        elseif id <= 36, g = '3. fixed start, |c g0| 24 to 91';
        elseif id <= 46, g = '4. a vector c, regimes';
        elseif id <= 87, g = '5. above the unit root';
        elseif id <= 131, g = '12. the turning side by the ray';
        elseif id <= 168, g = '13. the fixes after the turning side';
        elseif id <= 213, g = '14. nothing handed to the old engines';
        else, g = '16. a fixed start with two breaks or more';
        end
    case {'lcdf','lpdf','licdf'}, g = '6. case strings';
    case 'psi', g = '7. Psi';
    case 'err', g = '8. refusals';
    case 'brk', g = '12. the turning side by the ray';
    otherwise, g = 'other';
end
end

function [e,n2] = qerr(v,ref,pdf)
% the largest deviation of quantiles relative to max(1, |ref|), those left out that agree in probability, |dq| f(q) <=
% 1e-10 (far in the tails the rounding of F, some 1e-14, is above 1e-9 in q); n2 of them are above 1e-9
v = v(:); ref = ref(:); n2 = 0;
if numel(v) == numel(ref)
    k = find(abs(v - ref) > 1e-9*max(1,abs(ref)) & isfinite(v) & isfinite(ref));
    for i = k.', if abs(v(i) - ref(i))*pdf(ref(i)) <= 1e-10, v(i) = ref(i); n2 = n2 + 1; end, end
end
e = maxabs(v,ref,true);
end

function e = maxabs(v,ref,rel,x,gf)
% the largest deviation (rel: relative to max(1, |ref|)); with the arguments x of a density, the deviation inside the gap
% |x| < 0.1 counted at gf (0.5: half) its size (there the values are the Chebyshev series that DFDET_PAR fits through the
% formula and accepts at 1e-10 max(1, |f|) from it, so that two programs may differ by twice that)
if nargin < 5, gf = 0.5; end
v = v(:); ref = ref(:);
if numel(v) ~= numel(ref), e = Inf; return, end
inf_ = isinf(ref);
if any(v(inf_) ~= ref(inf_)), e = Inf; return, end
d = abs(v(~inf_) - ref(~inf_));
if rel, d = d./max(1,abs(ref(~inf_))); end
if nargin > 3, x = x(:); x = x(~inf_); d(abs(x) < 0.1) = d(abs(x) < 0.1)*gf; end
e = max([0; d]);
if any(isnan(v(~inf_)) ~= isnan(ref(~inf_))), e = Inf; end
end

function gf = gapf_(o,c)
% the weight of the deviation of a density inside the gap |x| < 0.1 (MAXABS): one half; with the values of the C engine
% (the folder of the MEX file ahead on the path) and a fixed start with |c g0| >= 25, a tenth, which is 1e-9 there, the
% exception of the C engine's own tests (c/dfl_test_par.c: the C and Julia values differ by up to 2.4e-10 there, both
% about 1e-8 off the old engines, for a true density of order 1e-40)
gf = 0.5;
if isfield(o,'g0') && ~isempty(o.g0) && abs(c(1)*o.g0) >= 25 && ltratio_switch('mex') && ltratio_croute('on'), gf = 0.1; end
end

function e = errcheck(fn,dtok,c,o,args,txt)
% 0 where the call fails with a message that contains txt, 1 otherwise
e = 1;
try
    switch fn
        case 'dfdet_cdf', dfdet_cdf(args,design_(dtok),c,o);
        case 'dfdet_pdf', dfdet_pdf(args,design_(dtok),c,o);
        case 'dfdet_icdf', dfdet_icdf(args,design_(dtok),c,o);
        case 'ltratio_cdf', ltratio_cdf(args,dtok,c,o);
        case 'ltratio_pdf', ltratio_pdf(args,dtok,c,o);
        case 'ltratio_icdf', ltratio_icdf(args,dtok,c,o);
    end
catch ME
    if contains(ME.message,txt), e = 0; else, fprintf('      (message: %s)\n',ME.message); end
end
end

function D = design_(tok)
% the design tokens of validation/par_ref.jl
df = numel(tok) > 2 && strcmp(tok(end-1:end),'df');
if df, tok = tok(1:end-2); end
if tok(1) == 't', D = dfdet_trend(str2double(tok(2:end)));
elseif tok(1) == 'p', D = dfdet_perron(tok(2),str2double(strsplit(tok(3:end),',')));
elseif strcmp(tok,'d1r'), D = dfdet_determ([0 1],{[1; 1]},'1+r');     % (d(r) = 1 + r, one regressor)
else, error('par_test: unknown design %s.',tok);
end
if df, D = dfdet_detrend_first(D); end
end

function o = opts_(s)
% key=value pairs separated by commas; vol=b1;b2/w1;w2;w3 (VOLPATH)
o = struct;
if strcmp(s,'-'), return, end
kv = strsplit(s,',');
for k = 1:numel(kv)
    e = strsplit(kv{k},'=');
    if strcmp(e{1},'vol')
        bw = strsplit(e{2},'/'); o.vol = volpath(str2double(strsplit(bw{1},';')),str2double(strsplit(bw{2},';')));
        continue
    end
    v = str2double(e{2});
    if isnan(v) && ~strcmp(e{2},'NaN'), o.(e{1}) = e{2}; else, o.(e{1}) = v; end
end
end

function v = num_(s)
s = strtrim(s);
if isempty(s), v = zeros(1,0); else, v = str2double(strsplit(s,' ')); end
end

function [nv,dev,nl,tt] = regimes_(here,check)
% the regime lines of ext_ref.txt (vval, vquant, rval, rquant, rcase) and step_ref.txt (sval cdf, pdf) by the new functions
t0 = tic; nv = 0; dev = 0; nl = 0;
for file = {'ext_ref.txt','step_ref.txt'}
    L = strsplit(strtrim(fileread(fullfile(here,'validation',file{1}))),newline);
    Ds = {}; Vs = {};
    for i = 1:numel(L)
        l = strtrim(L{i}); if isempty(l) || l(1) == '#', continue, end
        w = strsplit(l,' '); tag = w{1};
        switch tag
            case 'design'
                id = str2double(w{2});
                if strcmp(w{3},'trend'), Ds{id} = dfdet_trend(str2double(w{4})); %#ok<AGROW>
                else, q = str2double(w{5}); Ds{id} = dfdet_perron(w{4},str2double(w(6:5+q))); end %#ok<AGROW>
                continue
            case 'vol'
                id = str2double(w{2}); nb = str2double(w{3});
                Vs{id} = volpath(str2double(w(4:3+nb)),str2double(w(4+nb:4+2*nb))); %#ok<AGROW>
                continue
            case 'path'
                id = str2double(w{2}); B = str2double(w{3});
                Vs{id} = volpath((1:B-1)/B,str2double(w(4:3+B))); %#ok<AGROW>
                continue
            case {'vval','vquant'}
                k0 = 2; if strcmp(tag,'vval'), k0 = 3; end
                D = Ds{str2double(w{k0})}; V = Vs{str2double(w{k0+1})}; nc = str2double(w{k0+2}); c = str2double(w(k0+3:k0+2+nc));
                num = str2double(w(k0+3+nc:end));
                if strcmp(tag,'vval')
                    c0 = num(1); n = num(2); x = num(3:2+n); ref = num(4+n:3+2*n); tol = num(end); o = struct('vol',V,'c0',c0);
                    if strcmp(w{2},'cdf'), v = dfdet_cdf(x,D,c,o); else, v = dfdet_pdf(x,D,c,o); end
                else
                    v = dfdet_icdf(num(2),D,c,struct('vol',V,'c0',num(1))); ref = num(3); tol = num(4);
                end
            case {'rval','rquant','sval'}
                if strcmp(tag,'sval') && ~any(strcmp(w{2},{'cdf','pdf'})), continue, end
                if strcmp(tag,'sval') && strcmp(file{1},'ext_ref.txt'), continue, end
                k0 = 2; if ~strcmp(tag,'rquant'), k0 = 3; end
                D = Ds{str2double(w{k0})}; V = Vs{str2double(w{k0+1})}; nc = str2double(w{k0+2}); c = str2double(w(k0+3:k0+2+nc)); k = k0 + 3 + nc;
                st = str2double(w{k}); gl = str2double(w{k+1}); fi = str2double(w{k+2}); num = str2double(w(k+3:end));
                if fi == 1, D = dfdet_detrend_first(D); end
                stn = {'zero','fixed','stationary'};
                o = struct('vol',V,'start',stn{st + 1}); if ~isnan(gl), o.gls = gl; end
                if all(c == c(1)) && strcmp(tag,'sval'), c = c(1); end
                if strcmp(tag,'rquant')
                    o.c0 = num(1); v = dfdet_icdf(num(2),D,c,o); ref = num(3); tol = num(4);
                else
                    o.c0 = num(1); n = num(2); x = num(3:2+n); ref = num(4+n:3+2*n); tol = num(end);
                    if strcmp(w{2},'cdf'), v = dfdet_cdf(x,D,c,o); else, v = dfdet_pdf(x,D,c,o); end
                end
            case 'rcase'
                fn = w{2}; cas = w{3}; V = Vs{str2double(w{4})}; nc = str2double(w{5}); c = str2double(w(6:5+nc));
                num = str2double(w(6+nc:end)); c0 = num(1); n = num(2); x = num(3:2+n); ref = num(4+n:3+2*n); tol = num(end);
                o = struct('vol',V,'c0',c0);
                switch fn
                    case 'cdf', v = ltratio_cdf(x,cas,c,o);
                    case 'pdf', v = ltratio_pdf(x,cas,c,o);
                    otherwise, v = ltratio_icdf(x,cas,c,o);
                end
            otherwise
                continue
        end
        if strcmp(tag,'rquant') || strcmp(tag,'vquant') || (strcmp(tag,'rcase') && ~any(strcmp(w{2},{'cdf','pdf'}))), e = maxabs(v,ref,true); else, e = maxabs(v,ref,false); end
        % (the old engines' values against the formula: the tolerance of the line, at least 5e-10; for the model by two
        % sweeps at 18 regimes with a break and changing c the formula is 2.0e-10 from the old engine in the density,
        % in Julia as in these programs)
        tol = max(tol,5e-10);
        nl = nl + 1; nv = nv + numel(ref); dev = max(dev,e);
        if ~(e <= tol), check(sprintf('%s: %s',file{1},l(1:min(end,90))),e,tol); end
    end
end
tt = toc(t0);
end

function D = detdesign_(tok)
% the designs of validation/det_ref.jl (DFDET_TEST)
switch tok
    case 'fourier', D = dfdet_fdesign(@(r) [1, sin(2*pi*r), cos(2*pi*r)]);
    case 'lt3', D = dfdet_ltrend(3);
    case 'lt8', D = dfdet_ltrend(8);
    case 'dfm'
        P = dfdet_perron('C',0.3); n = 500; X = zeros(n,4);
        for t = 1:n, r = t/n; j = 1 + (r > 0.3); X(t,:) = dfdet_peval(P.C{j},r); end
        D = dfdet_design_from_matrix(X);
    case 'dfmb'
        n = 400; t = (1:n)';
        D = dfdet_design_from_matrix([ones(n,1), t/n, double(t > 120)],struct('breaks',120));
    case 'df', D = dfdet_detrend_first(dfdet_perron('B',0.5));
    case 'lev', D = dfdet_determ([0 0.4 1],{[1 1; 1 0],[1 0; 1 0]},'1 + r, 1{r < 0.4}');
    case 'fdC', D = dfdet_fdesign(@(r) [1, r, double(r > 0.4), max(r - 0.4,0)],0.4);
    otherwise
        if tok(1) == 't', D = dfdet_trend(str2double(tok(2:end))); return, end
        if tok(1) == 'p', D = dfdet_perron(tok(2),str2double(strsplit(tok(3:end),','))); return, end
        error('par_test: unknown design %s.',tok);
end
end

function back_(w,sc)
warning(w); ltratio_switch('shortcuts',sc);
end
