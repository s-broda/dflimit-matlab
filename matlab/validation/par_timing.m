function T = par_timing(nrep,cases)
%PAR_TIMING  Timings of the formula along parabolas against the old route of the MATLAB programs.
%
%   T = PAR_TIMING(nrep) times, for the cases of dev/parabola/thousand2.jl of
%   DFLimit.jl (sixteen designs: no deterministic terms, an intercept, a linear
%   trend at c = 0, -10, -80, an intercept at c = 2, a stationary and a fixed
%   start, GLS detrending, breaks, a variance path of two and of 200 regimes,
%   c = c0), the distribution function by LTRATIO_CDF (the formula along
%   parabolas, DFDET_PAR) and by LTRATIO_CDF_OLD (the old route: the router
%   between the classical programs and the general engine): one value from
%   scratch (at the 5% point), 1,000 values from scratch (900 on a uniform
%   grid over the central 99.9% of the law, 50 in each tail out to probability
%   1e-6, the grid of thousand2.jl) and a further value after them (at the 5%
%   point plus 0.0123), the minimum of nrep repetitions (default 2; the old
%   route's 1,000 values once, as they take 10 to 60 s), and the
%   largest difference of the two routes over the 1,000 values.  The shortcuts
%   are switched off for the run (LTRATIO_SWITCH 'shortcuts'), so that every
%   value of the first route comes from the formula.  From scratch:
%   the caches of the laws and of the general engine emptied (DFDET_CACHE
%   'clear'), and for the old route also the data caches of the classical
%   programs (CLEAR of DFX_CORE, TR_LIMDIST, TR_CONTOUR, TR_LINCOND, the
%   caches that scratch! of thousand2.jl empties; MATLAB reads these files
%   again, a few ms); the constants (rules in y, Gauss nodes, the path tables)
%   are kept, as Julia keeps its module constants.  The
%   rows go to validation/par_timing.txt with the power source of the Mac
%   (pmset).  PAR_TIMING(nrep,k) runs the cases k only.
%   T = PAR_TIMING(nrep,'turn'): the first value from scratch on the side on
%   which the parabola turns (the cases of the timing of
%   dev/parabola/verify4.jl: x the 5% point plus 0.1, or the 97.5% point plus
%   0.1 for c0 < 0), by both routes, into validation/par_timing_turn.txt.
%
%   See also PAR_TEST, DFDET_PAR, LTRATIO_CDF.
if nargin < 1 || isempty(nrep), nrep = 2; end
here = fileparts(mfilename('fullpath'));
V200 = volpath(linspace(0.005,0.995,199),1 + 0.5*sin(6*(1:200)/200));
C = {
    'no deterministic terms, c = 0',            dfdet_trend(-1), 0,   struct()
    'intercept, c = 0',                         dfdet_trend(0),  0,   struct()
    'linear trend, c = 0',                      dfdet_trend(1),  0,   struct()
    'linear trend, c = -10',                    dfdet_trend(1), -10,  struct()
    'linear trend, c = -80',                    dfdet_trend(1), -80,  struct()
    'intercept, c = 2',                         dfdet_trend(0),  2,   struct()
    'intercept, stationary start, c = -10',     dfdet_trend(0), -10,  struct('start','stationary')
    'intercept, fixed start 1, c = -10',        dfdet_trend(0), -10,  struct('g0',1)
    'linear trend, GLS at -13.5, c = -10',      dfdet_trend(1), -10,  struct('gls',-13.5)
    'level and slope break at 0.5, c = 0',      dfdet_perron('C',0.5), 0, struct()
    'level and slope break at 0.5, c = -10',    dfdet_perron('C',0.5), -10, struct()
    'two breaks at 0.3 and 0.7, c = -20',       dfdet_perron('C',[0.3 0.7]), -20, struct()
    'linear trend, sd triples at 0.3, c = -10', dfdet_trend(1), -10,  struct('vol',volpath(0.3,[1 3]))
    'linear trend, 200 variance regimes, c = -10', dfdet_trend(1), -10, struct('vol',V200)
    'intercept, c = c0 = -5',                   dfdet_trend(0), -5,   struct('c0',-5)
    'linear trend, c = c0 = -10',               dfdet_trend(1), -10,  struct('c0',-10)};
if nargin > 1 && ischar(cases), T = turn_timing(nrep,here); return, end
if nargin < 2 || isempty(cases), cases = 1:size(C,1); end
[~,batt] = system('pmset -g batt'); batt = strtrim(strtok(batt,newline));
ws = warning('off','all'); cl = onCleanup(@() warning(ws));
sc = ltratio_switch('shortcuts'); ltratio_switch('shortcuts',false);             % the times are the formula's:
cl2 = onCleanup(@() ltratio_switch('shortcuts',sc));                               % no fixed polynomials
warmup();
fid = fopen(fullfile(here,'par_timing.txt'),'w');
out = @(varargin) cellfun(@(f) fprintf(f,varargin{:}),{1,fid},'UniformOutput',false);
out('%s; %s; MATLAB %s, nrep = %d (another job may have been running on the machine)\n',datestr(now,'yyyy-mm-dd HH:MM'),batt,version,nrep);
out('%-46s | %-27s | %-27s | %-27s | %s\n','model','one value from scratch (ms)','1,000 values from scratch (ms)','a further value (ms)','max diff');
out('%-46s | %13s %13s | %13s %13s | %13s %13s |\n','','parabola','old route','parabola','old route','parabola','old route');
T = zeros(numel(cases),7);
for i = 1:numel(cases)
    j = cases(i); nm = C{j,1}; D = C{j,2}; c = C{j,3}; o = C{j,4};
    q = ltratio_icdf([1e-6 5e-4 0.05 1 - 5e-4 1 - 1e-6],D,c,o);
    g1 = linspace(q(1),q(2),51); g2 = linspace(q(2),q(4),900); g3 = linspace(q(4),q(5),51);
    grid = [g1(1:50) g2 g3(2:51)];
    x1 = q(3); x2 = q(3) + 0.0123;
    t = Inf(1,6);
    for r = 1:nrep
        scratch(false); t0 = tic; ltratio_cdf(x1,D,c,o); t(1) = min(t(1),toc(t0));
        scratch(true);  t0 = tic; ltratio_cdf_old(x1,D,c,o); t(2) = min(t(2),toc(t0));
        scratch(false); t0 = tic; Fp = ltratio_cdf(grid,D,c,o); t(3) = min(t(3),toc(t0));
        t0 = tic; ltratio_cdf(x2,D,c,o); t(5) = min(t(5),toc(t0));
        if r == 1                                    % (the old route's 1,000 values once: 10 to 60 s each)
            scratch(true);  t0 = tic; Fo = ltratio_cdf_old(grid,D,c,o); t(4) = toc(t0);
        end
        t0 = tic; ltratio_cdf_old(x2,D,c,o); t(6) = min(t(6),toc(t0));
    end
    d = max(abs(Fp - Fo));
    T(i,:) = [1e3*t d];
    out('%-46s | %13.1f %13.1f | %13.1f %13.1f | %13.2f %13.2f | %.1e\n',nm,1e3*t,d);
end
fclose(fid);
end

function scratch(old)
% the caches emptied: the laws and the general engine's; for the old route also the classical programs' persistent caches
dfdet_cache('clear');
if old, clear dfx_core tr_limdist tr_contour tr_lincond; end
end

function T = turn_timing(nrep,here)
% the first value on the turning side from scratch (verify4.jl, mode time)
V3 = volpath([0.2 0.7],[1 0.4 2.5]);
C = {
    'intercept, c = 0, c0 = 1.2',                         dfdet_trend(0), 0,     struct('c0',1.2),  0.05
    'linear trend, c = -11, c0 = 3.3',                    dfdet_trend(1), -11,   struct('c0',3.3),  0.05
    'no deterministic terms, c = -2, c0 = 8',             dfdet_trend(-1), -2,   struct('c0',8),    0.05
    'intercept, c = -35, c0 = 6',                         dfdet_trend(0), -35,   struct('c0',6),    0.05
    'cubic trend, c = -7, c0 = 0.8',                      dfdet_trend(3), -7,    struct('c0',0.8),  0.05
    'level break at 0.62, c = -3, c0 = 2.7',              dfdet_perron('A',0.62), -3, struct('c0',2.7), 0.05
    'linear trend, GLS at -13.5, c = -13.5, c0 = 1.6',    dfdet_trend(1), -13.5, struct('gls',-13.5,'c0',1.6), 0.05
    'intercept, stationary start, c = -6, c0 = 4',        dfdet_trend(0), -6,    struct('start','stationary','c0',4), 0.05
    'intercept, fixed start 0.6, c = -8, c0 = 2.4',       dfdet_trend(0), -8,    struct('g0',0.6,'c0',2.4), 0.05
    'linear trend, three variance regimes, c = -9, c0 = 1.1', dfdet_trend(1), -9, struct('vol',V3,'c0',1.1), 0.05
    'intercept, c = c0 = -7 (upper tail)',                dfdet_trend(0), -7,    struct('c0',-7),   0.975
    'linear trend, c = -2, c0 = -15 (upper tail)',        dfdet_trend(1), -2,    struct('c0',-15),  0.975
    'two breaks at 0.25 and 0.6, c = -7, c0 = -4 (upper tail)', dfdet_perron('C',[0.25 0.6]), -7, struct('c0',-4), 0.975};
[~,batt] = system('pmset -g batt'); batt = strtrim(strtok(batt,newline));
ws = warning('off','all'); cl = onCleanup(@() warning(ws));
warmup();
fid = fopen(fullfile(here,'par_timing_turn.txt'),'w');
out = @(varargin) cellfun(@(f) fprintf(f,varargin{:}),{1,fid},'UniformOutput',false);
out('%s; %s; MATLAB %s, nrep = %d (another job may have been running on the machine)\n',datestr(now,'yyyy-mm-dd HH:MM'),batt,version,nrep);
out('%-58s | %9s | %12s | %12s | %s\n','one value from scratch on the turning side','argument','parabola (ms)','old route (ms)','difference');
T = zeros(size(C,1),3);
for j = 1:size(C,1)
    D = C{j,2}; c = C{j,3}; o = C{j,4};
    x = ltratio_icdf(C{j,5},D,c,o) + 0.1;
    t = Inf(1,2);
    for r = 1:nrep
        scratch(false); t0 = tic; Fp = ltratio_cdf(x,D,c,o); t(1) = min(t(1),toc(t0));
        scratch(true);  t0 = tic; Fo = ltratio_cdf_old(x,D,c,o); t(2) = min(t(2),toc(t0));
    end
    T(j,:) = [1e3*t abs(Fp - Fo)];
    out('%-58s | %9.4f | %12.1f | %12.1f | %.1e\n',C{j,1},x,1e3*t,abs(Fp - Fo));
end
fclose(fid);
end

function warmup()
% the code of both routes read and compiled before the first timing (MATLAB's first call of a function is slower)
x = linspace(-4,1,12);
ltratio_cdf(x,'DU',-5); ltratio_cdf(-2,'DU',-5,struct('c0',2)); ltratio_cdf(x,dfdet_perron('C',0.5),-5);
ltratio_cdf_old(x,'DU',-5); ltratio_cdf_old(-2,'DU',-5,struct('c0',2)); ltratio_cdf_old(x,dfdet_perron('C',0.5),-5);
ltratio_icdf(0.05,'DT',-5);
dfdet_cache('clear');
end
