function T = open_timing(mainfolder,nrep)
%OPEN_TIMING  The four fixes that followed the turning side: this DFDET_PAR against the one before them.
%
%   T = OPEN_TIMING(mainfolder) times what the fixes of DFLimit.jl
%   (src/DFPar.jl) changed, by the DFDET_PAR of these programs and by the one
%   before them, a copy of which, renamed DFDET_PAR_MAIN, lies in the folder
%   mainfolder; both in this MATLAB session, the native MATLAB code (the C
%   engine switched off, LTRATIO_SWITCH('mex', false)), the distribution
%   function by DFDET_PAR('dist', ...):
%    - the monotone side above the unit root with c0 = c - 1 (c = 10, 11, 12:
%      no deterministic terms, an intercept, an intercept), a value from
%      scratch at the median and a further value (the mean of 50 values near
%      it on the filled table), where the version before handed the values to
%      the old engines;
%    - a further value near x* (x*(1 + 1e-3), the mean of 50), on the turning
%      side of three laws;
%    - a fixed start with |c g0| >= 80 (an intercept, g0 = 1, c = -80,
%      c0 = 2; a trend, g0 = 3, c = -40; no deterministic terms, g0 = 1,
%      c = -100, c0 = 2), a value from scratch at the 1% point and a further
%      value near the median.
%   The minimum of nrep repetitions (default 3) after a warm-up of both
%   programs; the values handed to the old engines by each (info.nhanded) and
%   the largest difference of the two programs over the timed values.  The
%   rows go to validation/open_timing.txt with the power source of the Mac.
%
%   See also TURN_TIMING, PAR_TIMING, DFDET_PAR.
if nargin < 2 || isempty(nrep), nrep = 3; end
here = fileparts(mfilename('fullpath'));
addpath(mainfolder);
if ~exist('dfdet_par_main','file'), error('open_timing: no dfdet_par_main in %s.',mainfolder); end
mexsw = ltratio_switch('mex',false); cm = onCleanup(@() ltratio_switch('mex',mexsw));
C = {
    'mono', 'no det, c = 10, c0 = 9',                  dfdet_trend(-1), 10,  struct('c0',9)
    'mono', 'intercept, c = 11, c0 = 10',              dfdet_trend(0),  11,  struct('c0',10)
    'mono', 'intercept, c = 12, c0 = 11',              dfdet_trend(0),  12,  struct('c0',11)
    'xstar','intercept, c = -7, c0 = 2',               dfdet_trend(0),  -7,  struct('c0',2)
    'xstar','no det, c = 0, c0 = 2',                   dfdet_trend(-1),  0,  struct('c0',2)
    'xstar','no det, c = -80, c0 = 2',                 dfdet_trend(-1), -80, struct('c0',2)
    'fixed','intercept, fixed 1, c = -80, c0 = 2',     dfdet_trend(0),  -80, struct('start','fixed','g0',1,'c0',2)
    'fixed','trend, fixed 3, c = -40',                 dfdet_trend(1),  -40, struct('start','fixed','g0',3)
    'fixed','no det, fixed 1, c = -100, c0 = 2',       dfdet_trend(-1), -100, struct('start','fixed','g0',1,'c0',2)};
[~,batt] = system('pmset -g batt'); batt = strtrim(strtok(batt,newline));
ws = warning('off','all'); cw = onCleanup(@() warning(ws));
for f = {@newcdf,@maincdf}, dfdet_cache('clear'); f{1}([-3 -1 -0.05 1],dfdet_trend(0),-7,struct('c0',2)); end
fid = fopen(fullfile(here,'open_timing.txt'),'w'); cf = onCleanup(@() fclose(fid));
out = @(varargin) cellfun(@(f) fprintf(f,varargin{:}),{1,fid},'UniformOutput',false);
out('%s; %s; MATLAB %s, nrep = %d, the native MATLAB code (mex off); new = this dfdet_par, before = dfdet_par_main (the version before the fixes)\n', ...
    datestr(now,'yyyy-mm-dd HH:MM'),batt,version,nrep);
out('%-38s | %-10s | %-21s | %-21s | %-13s | %s\n','case','argument','first value, ms','further, us','handed on','max |dF|');
out('%-38s | %-10s | %9s %11s | %9s %11s | %6s %6s |\n','','','new','before','new','before','new','before');
T = NaN(size(C,1),6);
for i = 1:size(C,1)
    kind = C{i,1}; nm = C{i,2}; D = C{i,3}; c = C{i,4}; o = C{i,5};
    dfdet_cache('clear');
    switch kind
        case 'mono', x1 = dfdet_icdf(0.5,D,c,o); near = x1*(1 + 0.002*(1:50));
        case 'xstar', Q = dfdet_par('law',D,c,o); xst = -2*sqrt(Q.lam*o.c0); x1 = xst*(1 + 1e-3); near = xst*(1 + 1e-3 + 1e-5*(1:50));
        case 'fixed', q = dfdet_icdf([0.01 0.5],D,c,o); x1 = q(1); near = q(2)*(1 + 0.002*(1:50));
    end
    t = Inf(2,2); nh = zeros(1,2); Fv = cell(1,2); err = {'',''};
    progs = {@newcdf,@maincdf};
    for e = 1:2
        fn = progs{e};
        try
            for r = 1:nrep
                if ~strcmp(kind,'xstar')
                    dfdet_cache('clear'); t0 = tic; [~,in] = fn(x1,D,c,o); t(e,1) = min(t(e,1),toc(t0)); nh(e) = in.nhanded;
                else
                    dfdet_cache('clear'); fn(x1,D,c,o);
                end
                for k = 1:50, fn(near(k),D,c,o); end                   % (the table filled)
                v = zeros(1,50); n2 = 0;
                t0 = tic; for k = 1:50, [v(k),in] = fn(near(k),D,c,o); n2 = n2 + in.nhanded; end; t(e,2) = min(t(e,2),toc(t0)/50);
                nh(e) = max(nh(e),n2); Fv{e} = v;
            end
        catch ME
            err{e} = ME.message;
        end
    end
    d = NaN; if all(cellfun(@isempty,err)), d = max(abs(Fv{1} - Fv{2})); end
    T(i,:) = [1e3*t(:,1).' 1e6*t(:,2).' nh];
    out('%-38s | %10.4g | %9.1f %11.1f | %9.1f %11.1f | %6d %6d | %.1e%s\n',nm,x1,T(i,1:4),nh,d,errtext(err));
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
