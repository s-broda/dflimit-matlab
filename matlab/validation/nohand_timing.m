function T = nohand_timing(mainfolder,nrep)
%NOHAND_TIMING  The fixes that hand nothing to the old engines: this DFDET_PAR against the one before them.
%
%   T = NOHAND_TIMING(mainfolder) times the distribution function by the
%   DFDET_PAR of these programs and by the one before the fixes of DFLimit.jl
%   (src/DFPar.jl) that hand nothing to the old engines, a copy of which,
%   renamed DFDET_PAR_MAIN, lies in the folder mainfolder; both in this MATLAB
%   session, the native MATLAB code (LTRATIO_SWITCH('mex', false)), through
%   DFDET_PAR('dist', ...): the thirteen turning laws of TURN_TIMING (zero and
%   stationary starts and small fixed starts, where nothing should change)
%   and three fixed-start laws the fixes touch (an intercept at c = 3,
%   g0 = 5, c0 = 2.75: the turn's cap; a trend at c = 3, g0 = 5: the peak
%   split whatever its width; no deterministic terms at c = -300, g0 = 5,
%   c0 = 7: A's panels in y).  One value from scratch (the 5% point plus 0.1,
%   the 97.5% point plus 0.1 for c0 < 0, the median for the last three) and
%   a further value (the mean of 50 near it on the filled table); the minimum
%   of nrep repetitions (default 3) after a warm-up of both programs; the
%   values handed to the old engines and the largest difference of the two
%   over the further values.  The rows go to validation/nohand_timing.txt
%   with the power source of the Mac.
%
%   See also TURN_TIMING, OPEN_TIMING, DFDET_PAR.
if nargin < 2 || isempty(nrep), nrep = 3; end
here = fileparts(mfilename('fullpath'));
addpath(mainfolder);
if ~exist('dfdet_par_main','file'), error('nohand_timing: no dfdet_par_main in %s.',mainfolder); end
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
    'DU, c = -7, c0 = 2',                       dfdet_trend(0), -7,    struct('c0',2),    0.05
    'intercept, fixed 5, c = 3, c0 = 2.75',     dfdet_trend(0),  3,    struct('start','fixed','g0',5,'c0',2.75), 0.5
    'trend, fixed 5, c = 3',                    dfdet_trend(1),  3,    struct('start','fixed','g0',5), 0.5
    'no det, fixed 5, c = -300, c0 = 7',        dfdet_trend(-1), -300, struct('start','fixed','g0',5,'c0',7), 0.5};
[~,batt] = system('pmset -g batt'); batt = strtrim(strtok(batt,newline));
ws = warning('off','all'); cw = onCleanup(@() warning(ws));
for f = {@newcdf,@maincdf}, dfdet_cache('clear'); f{1}([-3 -1 -0.05 1],dfdet_trend(0),-7,struct('c0',2)); end
fid = fopen(fullfile(here,'nohand_timing.txt'),'w'); cf = onCleanup(@() fclose(fid));
out = @(varargin) cellfun(@(f) fprintf(f,varargin{:}),{1,fid},'UniformOutput',false);
out('%s; %s; MATLAB %s, nrep = %d, the native MATLAB code (mex off); new = this dfdet_par, before = dfdet_par_main (the version before the fixes)\n', ...
    datestr(now,'yyyy-mm-dd HH:MM'),batt,version,nrep);
out('%-40s | %-10s | %-21s | %-21s | %-13s | %s\n','case','argument','first value, ms','further, us','handed on','max |dF|');
out('%-40s | %-10s | %9s %11s | %9s %11s | %6s %6s |\n','','','new','before','new','before','new','before');
T = NaN(size(C,1),6);
for i = 1:size(C,1)
    nm = C{i,1}; D = C{i,2}; c = C{i,3}; o = C{i,4}; p = C{i,5};
    dfdet_cache('clear');
    if p == 0.5, x1 = dfdet_icdf(p,D,c,o); else, x1 = dfdet_icdf(p,D,c,o) + 0.1; end
    near = x1*(1 + 0.002*(1:50));
    t = Inf(2,2); nh = zeros(1,2); Fv = cell(1,2); err = {'',''};
    progs = {@newcdf,@maincdf};
    for e = 1:2
        fn = progs{e};
        try
            for r = 1:nrep
                dfdet_cache('clear'); t0 = tic; [~,in] = fn(x1,D,c,o); t(e,1) = min(t(e,1),toc(t0)); n1 = in.nhanded;
                for k = 1:50, fn(near(k),D,c,o); end                   % (the table filled)
                v = zeros(1,50); n2 = 0;
                t0 = tic; for k = 1:50, [v(k),in] = fn(near(k),D,c,o); n2 = n2 + in.nhanded; end; t(e,2) = min(t(e,2),toc(t0)/50);
                nh(e) = max(nh(e),n1 + n2); Fv{e} = v;
            end
        catch ME
            err{e} = ME.message;
        end
    end
    d = NaN; if all(cellfun(@isempty,err)), d = max(abs(Fv{1} - Fv{2})); end
    T(i,:) = [1e3*t(:,1).' 1e6*t(:,2).' nh];
    out('%-40s | %10.4g | %9.1f %11.1f | %9.1f %11.1f | %6d %6d | %.1e%s\n',nm,x1,T(i,1:4),nh,d,errtext(err));
end
dfdet_cache('clear');
end

function s = errtext(err)
s = '';
if ~isempty(err{1}), s = [s ' (new raised: ' err{1}(1:min(end,80)) ')']; end
if ~isempty(err{2}), s = [s ' (before raised: ' err{2}(1:min(end,80)) ')']; end
end

function [F,info] = newcdf(x,D,c,o), [F,info] = dfdet_par('dist','dfdet_cdf',1,D,x,c,o); end
function [F,info] = maincdf(x,D,c,o), [F,info] = dfdet_par_main('dist','dfdet_cdf',1,D,x,c,o); end
