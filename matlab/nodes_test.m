function nfail = nodes_test(quick,strict)
%NODES_TEST  The blocks above the unit root and for many trend functions, and the turning side, against stored values.
%
%   nfail = NODES_TEST makes the checks of test/nodes.jl of the Julia engine
%   DFLimit.jl (and of c/dfl_test_nodes.c) that concern the MATLAB programs
%   and returns the number of failures: laws of one regime by merged blocks
%   (DFDET_TREE) against the closed form of their transform
%   (LTRATIO_SWITCH('fast',false)); then the distribution function and the
%   density of 43 laws on both sides of the unit root, with the local null on
%   both sides, against the values of DFLimit.jl (validation/nodes_ref.txt, a
%   copy of c/test/nodes_ref.txt).  The programs of MATLAB only: the MEX file
%   is switched off meanwhile.
%   NODES_TEST(true) takes every third law; NODES_TEST(quick,true) raises an
%   error at the end when a check has failed.
%
%   See also DFDET_TREE, DFDET_PAR, FAST_TEST, SPANS_TEST, FARSTART_TEST.
if nargin < 1 || isempty(quick), quick = false; end
if nargin < 2 || isempty(strict), strict = false; end
here = fileparts(mfilename('fullpath')); nc = 0; nf = 0; t00 = tic; st = 1; if quick, st = 3; end
s1 = ltratio_switch('mex',false); s2 = ltratio_switch('shortcuts',false); s3 = ltratio_switch('fast',true); ws = warning; warning('off','dfdet:parabola');
cl = onCleanup(@() restore_(s1,s2,s3,ws));
W = {'t0',1,struct; 't1',6,struct('c0',6); 'C:0.3',3,struct('c0',-5); 't0',2,struct('g0',2); 't1',3,struct('gls',-13.5); 't0',10,struct; 't1',-5,struct('g0',3,'gls',-10)
     't0',-10,struct('g0',2,'c0',-10,'gls',-7); 'L9',-5,struct; 't12',0,struct('gls',-13.5); 'B:0.1,0.22,0.34,0.46,0.58,0.7,0.82',-5,struct('c0',-5)
     'B:0.05,0.1,0.15,0.2,0.25',2,struct('g0',2); 'C:0.05,0.1,0.15,0.2,0.25,0.3,0.35',-5,struct('g0',2)};
mF = 0; mf = 0;
for i = 1:st:size(W,1)
    [d,c,o] = W{i,:}; D = design(d); oq = o; oq.tol = 1e-3; x = dfdet_icdf([0.01 0.4 0.97],D,c,oq); F = dfdet_cdf(x,D,c,o); f = dfdet_pdf(x,D,c,o);
    ltratio_switch('fast',false); G = dfdet_cdf(x,D,c,o); g = dfdet_pdf(x,D,c,o); ltratio_switch('fast',true);
    [nc,nf,mF,mf] = put(nc,nf,mF,mf,[F - G; f - g],[1e-10 1e-9],sprintf('%s, c = %g, against the closed form',d,c));
end
fprintf('one regime by blocks against the closed form: F %.1e, density %.1e\n',mF,mf);
S = strsplit(strtrim(fileread(fullfile(here,'validation','nodes_ref.txt'))),newline); S = S(~startsWith(S,'#'));
R = cellfun(@(l) strsplit(strtrim(l)),S,'UniformOutput',false); [ks,~,ik] = unique(cellfun(@(r) strjoin(r(1:7),' '),R,'UniformOutput',false),'stable');
mF = 0; mf = 0; sn = {'zero','fixed','stationary'};
for j = 1:st:numel(ks)
    r = R(ik == j); a = str2double(r{1}(2:7)); v = cell2mat(cellfun(@(s) str2double(s(8:10)).',r,'UniformOutput',false));
    o = struct('start',sn{a(2) + 1},'g0',a(3),'c0',a(4)); if a(5) ~= 0, o.gls = a(5); end, if a(6), o.vol = volpath([0.3 0.7],[1 2 0.6]); end
    D = design(r{1}{1}); [nc,nf,mF,mf] = put(nc,nf,mF,mf,[dfdet_cdf(v(1,:),D,a(1),o) - v(2,:); dfdet_pdf(v(1,:),D,a(1),o) - v(3,:)],[1e-9 1e-9],ks{j});
end
fprintf('%d laws against DFLimit.jl: F %.1e, density %.1e\n',numel(1:st:numel(ks)),mF,mf);
nfail = nf; fprintf('%d checks, %d failed (%.0f s)\n',nc,nf,toc(t00));
if strict && nfail > 0, error('nodes_test: %d checks failed.',nfail); end
end

function [nc,nf,mF,mf] = put(nc,nf,mF,mf,d,tol,w)
e = max(abs(d),[],2,'includenan').'; nc = nc + 2; mF = max(mF,e(1)); mf = max(mf,e(2)); b = ~(e < tol); nf = nf + nnz(b);
if any(b), fprintf('FAIL %s: F %.3g, density %.3g\n',w,e); end
end

function D = design(s)
% t1 the trend of order 1, L9 that of order 9 in the Legendre basis, C:0.3,0.5 Perron's model C with its breaks
if s(1) == 't', D = dfdet_trend(str2double(s(2:end))); elseif s(1) == 'L', D = dfdet_ltrend(str2double(s(2:end))); else, D = dfdet_perron(s(1),str2double(strsplit(s(3:end),','))); end
end

function restore_(s1,s2,s3,ws)
ltratio_switch('mex',s1); ltratio_switch('shortcuts',s2); ltratio_switch('fast',s3); warning(ws); dfdet_cache('clear');
end
