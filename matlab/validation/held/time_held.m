% my own timings of the new functions: from scratch (cache cleared) one value, 1,000 values, and a further value
addpath(fullfile(fileparts(mfilename('fullpath')),'..','..'));   % (matlab/)
warning('off','all');
cases = {'DK',0,struct; 'DU',0,struct; 'DT',0,struct; 'DT',-13.5,struct; 'SU',-10,struct; 'DU',-7,struct('c0',2); 'DT',-25,struct('g0',1)};
x1000 = linspace(-6,2,1000);
ltratio_cdf(-1,'DU',-1); dfdet_cache('clear');                 % warm up the code
fprintf('%-4s %6s %-10s %10s %10s %12s\n','case','c','opts','first ms','1000 ms','further ms');
for i = 1:size(cases,1)
    cas = cases{i,1}; c = cases{i,2}; o = cases{i,3};
    t1 = Inf; t2 = Inf; t3 = Inf;
    for r = 1:3
        dfdet_cache('clear'); tic; ltratio_cdf(-2.86,cas,c,o); t1 = min(t1,toc);
        tic; for k = 1:20, ltratio_cdf(-2.86 + 0.01*k,cas,c,o); end; t3 = min(t3,toc/20);
        dfdet_cache('clear'); tic; ltratio_cdf(x1000,cas,c,o); t2 = min(t2,toc);
    end
    f = fieldnames(o); s = '-'; if ~isempty(f), s = sprintf('%s=%g',f{1},o.(f{1})); end
    fprintf('%-4s %6g %-10s %10.1f %10.1f %12.3f\n',cas,c,s,1e3*t1,1e3*t2,1e3*t3);
end
