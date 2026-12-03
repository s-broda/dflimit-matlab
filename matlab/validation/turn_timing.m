function T = turn_timing(mainfolder,nrep,cases)
%TURN_TIMING  The side on which the parabola turns: the ray split against the windowed split of version 0.6.0.
%
%   T = TURN_TIMING(mainfolder) times, for the thirteen turning cases of
%   the benchmark of DFLimit.jl, the distribution
%   function by DFDET_PAR of these programs (the split of Psi at the turn
%   closed by the ray) and by the DFDET_PAR of version 0.6.0 (the windowed
%   split), a copy of which, renamed DFDET_PAR_MAIN, lies in the folder
%   mainfolder; both in this MATLAB session, the native MATLAB code (the C
%   engine switched off, LTRATIO_SWITCH('mex', false)).  As bench.jl: one
%   value from scratch (the 5% point plus 0.1, or the 97.5% point plus 0.1
%   for c0 < 0; the caches of laws emptied, DFDET_CACHE('clear')), a further
%   value (the mean of 50 values near it on the filled table), 181 values from
%   scratch (the 1e-4 to the 1 - 1e-4 point) and 1,000 values from scratch
%   (the grid of bench.jl: 50 from the 1e-6 to the 5e-4 point, 900 to the
%   1 - 5e-4 point, 50 to the 1 - 1e-6 point); the minimum of nrep
%   repetitions (default 3) after a warm-up of both programs, and the largest
%   difference of the two over the 1,000 values (F; f relative to
%   max(1, |f|)).  The rows go to validation/turn_timing.txt with the power
%   source of the Mac (pmset).  TURN_TIMING(mainfolder,nrep,k) runs the cases
%   k only.
%
%   See also PAR_TIMING, PAR_TEST, DFDET_PAR.
if nargin < 2 || isempty(nrep), nrep = 3; end
here = fileparts(mfilename('fullpath'));
addpath(mainfolder);
if ~exist('dfdet_par_main','file'), error('turn_timing: no dfdet_par_main in %s.',mainfolder); end
mexsw = ltratio_switch('mex',false); cm = onCleanup(@() ltratio_switch('mex',mexsw));
V3 = volpath([0.2 0.7],[1 0.4 2.5]);
C = {
    'intercept, c = 0, c0 = 1.2',               dfdet_trend(0),  0,    struct('c0',1.2),  0.05
    'linear trend, c = -11, c0 = 3.3',          dfdet_trend(1), -11,   struct('c0',3.3),  0.05
    'no det, c = -2, c0 = 8',                   dfdet_trend(-1), -2,   struct('c0',8),    0.05
    'intercept, c = -35, c0 = 6',               dfdet_trend(0), -35,   struct('c0',6),    0.05
    'cubic trend, c = -7, c0 = 0.8',            dfdet_trend(3), -7,    struct('c0',0.8),  0.05
    'level break 0.62, c = -3, c0 = 2.7',       dfdet_perron('A',0.62), -3, struct('c0',2.7), 0.05
    'trend GLS -13.5, c = -13.5, c0 = 1.6',     dfdet_trend(1), -13.5, struct('gls',-13.5,'c0',1.6), 0.05
    'intercept, stat, c = -6, c0 = 4',          dfdet_trend(0), -6,    struct('start','stationary','c0',4), 0.05
    'intercept, fixed 0.6, c = -8, c0 = 2.4',   dfdet_trend(0), -8,    struct('start','fixed','g0',0.6,'c0',2.4), 0.05
    'trend, 3 regimes, c = -9, c0 = 1.1',       dfdet_trend(1), -9,    struct('vol',V3,'c0',1.1), 0.05
    'intercept, c = c0 = -7 (upper)',           dfdet_trend(0), -7,    struct('c0',-7),   0.975
    'trend, c = -2, c0 = -15 (upper)',          dfdet_trend(1), -2,    struct('c0',-15),  0.975
    'DU, c = -7, c0 = 2',                       dfdet_trend(0), -7,    struct('c0',2),    0.05};
if nargin < 3 || isempty(cases), cases = 1:size(C,1); end
[~,batt] = system('pmset -g batt'); batt = strtrim(strtok(batt,newline));
ws = warning('off','all'); cw = onCleanup(@() warning(ws));
% (warm-up: both programs once on a law of their own, so that no first call is timed)
for f = {@newcdf,@maincdf}, dfdet_cache('clear'); f{1}([-3 -1 -0.05 1],dfdet_trend(0),-7,struct('c0',2)); end
fid = fopen(fullfile(here,'turn_timing.txt'),'w'); cf = onCleanup(@() fclose(fid));
out = @(varargin) cellfun(@(f) fprintf(f,varargin{:}),{1,fid},'UniformOutput',false);
out('%s; %s; MATLAB %s, nrep = %d, the native MATLAB code (mex off); new = this dfdet_par (the ray split), 0.6.0 = dfdet_par_main (the windowed split)\n', ...
    datestr(now,'yyyy-mm-dd HH:MM'),batt,version,nrep);
out('%-40s | %-19s | %-19s | %-19s | %-19s | %s\n','case','first value, ms','further, us','181 values, ms','1,000 values, ms','max |dF|, max |df|/max(1,|f|)');
out('%-40s | %8s %10s | %8s %10s | %8s %10s | %8s %10s |\n','','new','0.6.0','new','0.6.0','new','0.6.0','new','0.6.0');
T = zeros(numel(cases),10);
for i = 1:numel(cases)
    j = cases(i); nm = C{j,1}; D = C{j,2}; c = C{j,3}; o = C{j,4}; p = C{j,5};
    dfdet_cache('clear');
    q = dfdet_icdf([1e-6 1e-4 5e-4 p 1 - 5e-4 1 - 1e-4 1 - 1e-6],D,c,o);
    x1 = q(4) + 0.1;
    xs = linspace(q(2),q(6),181);
    g1 = linspace(q(1),q(3),51); g2 = linspace(q(3),q(5),900); g3 = linspace(q(5),q(7),51);
    g = [g1(1:50) g2 g3(2:51)];
    near = x1*(1 + 0.002*(1:50));
    t = Inf(2,4); F = cell(1,2); fv = cell(1,2);
    progs = {@newcdf,@maincdf};
    for r = 1:nrep
        for e = 1:2
            fn = progs{e};
            dfdet_cache('clear'); t0 = tic; fn(x1,D,c,o); t(e,1) = min(t(e,1),toc(t0));
            for k = 1:50, fn(near(k),D,c,o); end                   % (the table filled)
            t0 = tic; for k = 1:50, fn(near(k),D,c,o); end; t(e,2) = min(t(e,2),toc(t0)/50);
            dfdet_cache('clear'); t0 = tic; fn(xs,D,c,o); t(e,3) = min(t(e,3),toc(t0));
            dfdet_cache('clear'); t0 = tic; F{e} = fn(g,D,c,o); t(e,4) = min(t(e,4),toc(t0));
        end
    end
    dfdet_cache('clear'); fv{1} = newpdf(g,D,c,o); dfdet_cache('clear'); fv{2} = mainpdf(g,D,c,o);
    dF = max(abs(F{1} - F{2})); df = max(abs(fv{1} - fv{2})./max(1,abs(fv{2})));
    T(i,:) = [1e3*t(:,1).' 1e6*t(:,2).' 1e3*t(:,3).' 1e3*t(:,4).' dF df];
    out('%-40s | %8.1f %10.1f | %8.1f %10.1f | %8.1f %10.1f | %8.1f %10.1f | %.1e %.1e\n',nm,T(i,1:8),dF,df);
end
dfdet_cache('clear');
end

function F = newcdf(x,D,c,o), F = dfdet_par('dist','dfdet_cdf',1,D,x,c,o); end
function F = maincdf(x,D,c,o), F = dfdet_par_main('dist','dfdet_cdf',1,D,x,c,o); end
function f = newpdf(x,D,c,o), f = dfdet_par('dist','dfdet_pdf',2,D,x,c,o); end
function f = mainpdf(x,D,c,o), f = dfdet_par_main('dist','dfdet_pdf',2,D,x,c,o); end
