function nfail = ext_test(strict)
%EXT_TEST  Validation of the extensions of the limit against the Julia engine DFLimit.jl (and the MEX file).
%
%   nfail = EXT_TEST compares the extensions of the general engine of these
%   programs (VOLPATH and opts.vol, opts.rho, CADF_C0, PREDICTIVE_C0,
%   HEGY_T3_CDF, HEGY_T3_PDF, HEGY_T3_QUANTILE) with the reference values of
%   the Julia engine in validation/ext_ref.txt (written by dev/ext_ref.jl of
%   DFLimit.jl; the tags in its header): the volatility transform D(s,t), its
%   roots and t_*, the distribution functions, densities and quantiles with
%   volatility regimes, with a normal component (both routes, the predictive
%   regression) and of the first seasonal t-ratio, and the regime variants
%   (GLS detrending, the statistic that detrends first, the stationary start of
%   the first regime: the transform, its roots and t_*, the distribution
%   functions, densities and quantiles, the case strings SU, ST and DG with
%   opts.vol, and the warning of a brittle spot), with the tolerance of each
%   line (1e-9 for distribution functions and densities, 1e-10 for the
%   transforms and t3, 1e-7 for quantiles); the argument errors of the file
%   (and a fixed start under regimes refused with the message of DFLimit.jl);
%   the limiting cases (one regime is the engine itself, a dummy regime
%   boundary changes nothing, also for the three variants, the transform at a
%   constant variance is the engine's, the transfer matrices without
%   deterministic terms, the endpoints and the reflection of rho; the shift
%   of the argument, the default computation of a normal component since
%   December 6, 2026, against the inversion on two lines and the normal
%   average, its refusal outside the formula's range); and, where
%   the MEX file ltratio_mex is found (the folder c/mex of the repository is
%   appended to the path for the test), the MATLAB programs against the C
%   engine, the regime variants included.  Then the regimes by two sweeps
%   (DFDET_STEP, the transform whose cost is linear in the number of regimes)
%   and the variance profile of a series (VARIANCE_PROFILE) against
%   validation/step_ref.txt (written by c/test/step_ref.jl from DFLimit.jl;
%   the cases of test/extensions/order_n.jl and profile.jl there): the
%   transform, t_*, the distribution functions, densities and 5% points at 18
%   and 55 regimes, the two routes against each other at 18 regimes, the
%   choice of the model, many regimes of equal variance, a regime of
%   negligible variance, the profile, its p-values and 5% points at the
%   Treasury bill series of the lead paper's illustration
%   (validation/tb3ms.txt), its rule and its refusals, and with the MEX file
%   the C engine on the same lines.  It prints each group
%   with its count and largest deviation and returns the number of failures;
%   EXT_TEST(true) raises an error at the end when a check has failed.  (The
%   second seasonal t-ratio and the F statistic are not part of the release
%   0.5.0; their lines left the reference file on November 27, 2026.)
%   About five minutes.
%
%   See also DFDET_TEST, VOLPATH, HEGY_T3_CDF.
if nargin < 1 || isempty(strict), strict = false; end
here = fileparts(mfilename('fullpath'));
mexdir = fullfile(here,'..','c','mex');
if exist(mexdir,'dir') && exist('ltratio_mex','file') ~= 3, addpath(mexdir,'-end'); end
hasmex = exist('ltratio_mex','file') == 3;
G = containers.Map(); nfail = 0; t00 = tic;
ws = warning('off','dfdet:rounding'); wc = warning('off','dfdet:contour'); wv = warning('off','dfdet:verified');
cl = onCleanup(@() warning([ws wc wv]));
    function chk(g_,got_,want_,tol_,what_)
        % (nested: its variables end in _ so that the test's own are not shared)
        got_ = got_(:); want_ = want_(:); if isscalar(want_), want_ = repmat(want_,size(got_)); end
        dd_ = max([0; abs(got_ - want_)]);
        if numel(got_) ~= numel(want_) || any(isnan(got_) ~= isnan(want_)), dd_ = Inf; end
        if ~isKey(G,g_), G(g_) = [0 0 0]; end
        gv_ = G(g_); gv_(1) = gv_(1) + 1; gv_(2) = max(gv_(2),dd_);
        if ~(dd_ <= tol_), nfail = nfail + 1; gv_(3) = gv_(3) + 1; fprintf('FAIL %-10s %s: deviation %.3g (tolerance %.1g)\n',g_,what_,dd_,tol_); end
        G(g_) = gv_;
    end
    function chkwarn(g_,msg_,frag_,what_)
        % (the message of the last warning holds the fragment)
        if ~isKey(G,g_), G(g_) = [0 0 0]; end
        gv_ = G(g_); gv_(1) = gv_(1) + 1;
        if isempty(strfind(msg_,frag_)), nfail = nfail + 1; gv_(3) = gv_(3) + 1; fprintf('FAIL %-10s %s: warning "%s" without "%s"\n',g_,what_,msg_,frag_); end
        G(g_) = gv_;
    end
    function chkerr(g_,f_,frag_,what_)
        msg_ = '';
        try, f_(); catch ME_, msg_ = ME_.message; end
        if ~isKey(G,g_), G(g_) = [0 0 0]; end
        gv_ = G(g_); gv_(1) = gv_(1) + 1;
        if isempty(strfind(msg_,frag_)), nfail = nfail + 1; gv_(3) = gv_(3) + 1; fprintf('FAIL %-10s %s: "%s" without "%s"\n',g_,what_,msg_,frag_); end
        G(g_) = gv_;
    end
L = strsplit(strtrim(fileread(fullfile(here,'validation','ext_ref.txt'))),newline);
Ds = {}; Vs = {};
for i = 1:numel(L)
    l = strtrim(L{i}); if isempty(l) || l(1) == '#', continue, end
    w = strsplit(l,' '); tag = w{1};
    switch tag
        case 'design'
            id = str2double(w{2});
            if strcmp(w{3},'trend'), Ds{id} = dfdet_trend(str2double(w{4})); %#ok<AGROW>
            else, q = str2double(w{5}); Ds{id} = dfdet_perron(w{4},str2double(w(6:5+q))); end %#ok<AGROW>
        case 'vol'
            id = str2double(w{2}); nb = str2double(w{3});
            Vs{id} = volpath(str2double(w(4:3+nb)),str2double(w(4+nb:4+2*nb))); %#ok<AGROW>
        case {'vdval','vroots','vtstar','vval','vquant'}
            k0 = 2; fn = '';
            if strcmp(tag,'vval'), fn = w{2}; k0 = 3; end
            D = Ds{str2double(w{k0})}; V = Vs{str2double(w{k0+1})}; nc = str2double(w{k0+2}); c = str2double(w(k0+3:k0+2+nc)); k = k0 + 3 + nc;
            num = str2double(w(k:end));
            switch tag
                case 'vdval'
                    VM = dfdet_vol('model',D,V,c);
                    d = dfdet_vol('dval',VM,complex(num(1),num(2)),complex(num(3),num(4)));
                    chk('vdval',abs(d - complex(num(5),num(6))),0,num(7),l(1:min(end,60)));
                case 'vroots'
                    VM = dfdet_vol('model',D,V,c);
                    [~,ld,mu] = dfdet_mgf(VM,0,complex(num(1),num(2)));
                    r = num(4); ref = complex(num(5:2:4+2*r),num(6:2:5+2*r));
                    chk('vroots',real(ld),num(3),num(end),l(1:min(end,60)));
                    mu = sortc(mu); ref = sortc(ref(:));
                    chk('vroots',abs(mu - ref),0,num(end)*max(abs(ref)),[l(1:min(end,60)) ' roots']);
                case 'vtstar'
                    VM = dfdet_vol('model',D,V,c);
                    chk('vtstar',dfdet_tstar(VM,min(c)),num(1),num(2),l(1:min(end,60)));
                case 'vval'
                    c0 = num(1); n = num(2); x = num(3:2+n); ref = num(4+n:3+2*n); tol = num(end);
                    o = struct('vol',V,'c0',c0);
                    if strcmp(fn,'cdf'), v = dfdet_cdf_old(x,D,c,o); else, v = dfdet_pdf_old(x,D,c,o); end
                    chk(['v' fn],v,ref,tol,l(1:min(end,60)));
                    if hasmex, chk(['mexv' fn],v,mexdet(fn,D,x,c(1),[c0 NaN NaN NaN NaN NaN NaN NaN NaN NaN NaN numel(V.om) V.lam(2:end-1) V.om c]),1e-12,l(1:min(end,60))); end
                case 'vquant'
                    q = dfdet_icdf_old(num(2),D,c,struct('vol',V,'c0',num(1)));
                    chk('vquant',q,num(3),num(4),l(1:min(end,60)));
            end
        case {'rdval','rroots','rtstar','rval','rquant','rwarn'}
            % the regime variants: <var> = did vid nc c.. start gls first (start 0 zero, 2 stationary; gls cbar or NaN;
            % first 1 for the statistic that detrends first of the design)
            frag = ''; ll = l;
            if strcmp(tag,'rwarn'), b_ = strfind(ll,' | '); frag = strtrim(ll(b_(1)+3:end)); ll = ll(1:b_(1)-1); end
            w = strsplit(ll,' ');
            k0 = 2; fn = '';
            if strcmp(tag,'rval'), fn = w{2}; k0 = 3; end
            D = Ds{str2double(w{k0})}; V = Vs{str2double(w{k0+1})}; nc = str2double(w{k0+2}); c = str2double(w(k0+3:k0+2+nc)); k = k0 + 3 + nc;
            st = str2double(w{k}); gl = str2double(w{k+1}); fi = str2double(w{k+2});
            num = str2double(w(k+3:end));
            if fi == 1, D = dfdet_detrend_first(D); end
            stn = {'zero','fixed','stationary'}; stv = stn{st + 1};
            if isnan(gl), glv = []; else, glv = gl; end
            o = struct('vol',V,'start',stv,'gls',glv);
            switch tag
                case 'rdval'
                    VM = dfdet_vol('model',D,V,c,stv,0,glv);
                    d = dfdet_vol('dval',VM,complex(num(1),num(2)),complex(num(3),num(4)));
                    chk('rdval',abs(d - complex(num(5),num(6))),0,num(7),l(1:min(end,60)));
                case 'rroots'
                    VM = dfdet_vol('model',D,V,c,stv,0,glv);
                    [~,ld,mu] = dfdet_mgf(VM,0,complex(num(1),num(2)));
                    r = num(4); ref = complex(num(5:2:4+2*r),num(6:2:5+2*r));
                    chk('rroots',real(ld),num(3),num(end),l(1:min(end,60)));
                    mu = sortc(mu); ref = sortc(ref(:));
                    chk('rroots',abs(mu - ref),0,num(end)*max(abs(ref)),[l(1:min(end,60)) ' roots']);
                case 'rtstar'
                    VM = dfdet_vol('model',D,V,c,stv,0,glv);
                    chk('rtstar',dfdet_tstar(VM,min(c)),num(1),num(2),l(1:min(end,60)));
                case 'rval'
                    c0 = num(1); n = num(2); x = num(3:2+n); ref = num(4+n:3+2*n); tol = num(end);
                    o.c0 = c0;
                    if strcmp(fn,'cdf'), v = dfdet_cdf_old(x,D,c,o); else, v = dfdet_pdf_old(x,D,c,o); end
                    chk(['r' fn],v,ref,tol,l(1:min(end,60)));
                    if hasmex, chk(['mexr' fn],v,mexdet(fn,D,x,c(1),[c0 st 0 gl 0 NaN NaN NaN NaN NaN NaN numel(V.om) V.lam(2:end-1) V.om c]),1e-12,l(1:min(end,60))); end
                case 'rquant'
                    o.c0 = num(1);
                    chk('rquant',dfdet_icdf_old(num(2),D,c,o),num(3),num(4),l(1:min(end,60)));
                case 'rwarn'
                    % (the distribution function at one point, which warns with a message that holds the fragment)
                    o.c0 = num(1);
                    lastwarn(''); wb_ = warning('off','backtrace');
                    v = dfdet_cdf_old(num(2),D,c,o);
                    warning(wb_); msg = lastwarn;
                    chk('rwarn',v,num(3),num(4),l(1:min(end,60)));
                    chkwarn('rwarn',msg,frag,[l(1:min(end,60)) ' warns']);
            end
        case 'rcase'
            % a case string with opts.vol: cdf, pdf, icdf (x the probabilities)
            fn = w{2}; cas = w{3}; V = Vs{str2double(w{4})}; nc = str2double(w{5}); c = str2double(w(6:5+nc));
            num = str2double(w(6+nc:end)); c0 = num(1); n = num(2); x = num(3:2+n); ref = num(4+n:3+2*n); tol = num(end);
            o = struct('vol',V,'c0',c0);
            switch fn
                case 'cdf', v = ltratio_cdf_old(x,cas,c,o);
                case 'pdf', v = ltratio_pdf_old(x,cas,c,o);
                otherwise, v = ltratio_icdf_old(x,cas,c,o);
            end
            chk(['rcase' fn],v,ref,tol,l(1:min(end,60)));
            % (1e-11: with GLS detrending and c0 < 0 the two engines differ by 1.3e-12 in the density of case DG)
            if hasmex, chk(['mexrcase' fn],v,mexcase(fn,cas,x,c,c0,V),tern(strcmp(fn,'icdf'),1e-9,1e-11),l(1:min(end,60))); end
        case {'cval','cquant'}
            if strcmp(tag,'cval')
                fn = w{2}; D = Ds{str2double(w{3})}; st = str2double(w{4}); num = str2double(w([5:8 10:end]));
                g0 = num(1); c = num(2); c0 = num(3); rho = num(4); m = w{9};
                n = num(5); x = num(6:5+n); ref = num(7+n:6+2*n); tol = num(end);
                stn = {'zero','fixed','stationary'};
                o = struct('c0',c0,'start',stn{st + 1},'g0',g0,'rho',rho);
                if rho ~= 0, o.method = m; end
                if strcmp(fn,'cdf'), v = dfdet_cdf_old(x,D,c,o); else, v = dfdet_pdf_old(x,D,c,o); end
                chk(['c' fn],v,ref,tol,l(1:min(end,70)));
                if hasmex
                    mc = 0; if rho ~= 0, mc = 3 + strcmp(m,'mixture'); end
                    chk(['mexc' fn],v,mexdet(fn,D,x,c,[c0 st g0 NaN 0 mc NaN NaN NaN NaN rho]),1e-11,l(1:min(end,70)));
                end
            else
                D = Ds{str2double(w{2})}; num = str2double(w(4:end));
                q = dfdet_icdf_old(num(5),D,num(2),struct('c0',num(3),'rho',num(4)));
                chk('cquant',q,num(6),num(7),l(1:min(end,60)));
            end
        case 'sval'
            fn = w{2}; if ~strncmp(fn,'t3',2), continue, end
            D = Ds{str2double(w{3})}; num = str2double(w(4:end)); c = num(1); c0 = num(2); vid = num(3);
            n = num(4); x = num(5:4+n); ref = num(6+n:5+2*n); tol = num(end);
            o = struct('c0',c0); cc = c; if vid > 0, o.vol = Vs{vid}; cc = [c c]; end
            if strcmp(fn,'t3cdf'), v = hegy_t3_cdf(x,D,cc,o); else, v = hegy_t3_pdf(x,D,cc,o); end
            chk(fn,v,ref,tol,l(1:min(end,60)));
            if hasmex
                ov = [c0 NaN NaN NaN NaN NaN NaN NaN NaN NaN NaN]; if vid > 0, ov = [ov numel(Vs{vid}.om) Vs{vid}.lam(2:end-1) Vs{vid}.om cc]; end
                chk(['mex' fn],v,mexdet(fn,D,x,c,ov),1e-12,l(1:min(end,60)));
            end
        case 'squant'
            if ~strcmp(w{2},'t3'), continue, end
            D = Ds{str2double(w{3})}; num = str2double(w(4:end));
            chk('t3quant',hegy_t3_quantile(num(2),D,num(1)),num(3),num(4),l(1:min(end,60)));
    end
end
% the argument errors of the reference file (the fragments of the messages)
T0 = dfdet_trend(0); T1 = dfdet_trend(1); V2 = volpath(0.3,[1 3]);
chkerr('errors',@() volpath(1.2),'must lie in (0, 1)','volpath, a break date at 1.2');
chkerr('errors',@() volpath([0.5 0.3]),'strictly increasing','volpath, break dates 0.5, 0.3');
chkerr('errors',@() volpath(0.5,1),'one standard deviation omega per regime','volpath, one omega for two regimes');
chkerr('errors',@() volpath(0.5,[1 -1]),'finite and positive','volpath, omega -1');
chkerr('errors',@() dfdet_cdf_old(-2,T0,2,struct('vol',V2)),'must be at most 0','dfdet_cdf vol, c = 2');
% (the fixed start under regimes: the message of DFLimit.jl with g0 ~= 0 for gamma0 != 0)
chkerr('errors',@() dfdet_cdf_old(-2,T0,-5,struct('vol',V2,'start','fixed','g0',1)),'fixed start (g0 ~= 0) is not computed','dfdet_cdf vol, fixed start g0 = 1');
chkerr('errors',@() dfdet_cdf_old(-2,T0,[0 -5],struct('vol',V2,'start','stationary')),'needs c < 0 on the first regime','dfdet_cdf vol, stationary start, c = 0 on the first regime');
chkerr('errors',@() dfdet_cdf_old(-2,dfdet_detrend_first(T1),-5,struct('vol',V2,'gls',-13.5)),'detrends first already','dfdet_cdf vol, detrend_first and gls = -13.5');
chkerr('errors',@() dfdet_cdf_old(-2,T1,-5,struct('vol',V2,'gls',-13.5,'start','stationary')),'zero start only','dfdet_cdf vol, gls = -13.5 and a stationary start');
chkerr('errors',@() dfdet_cdf_old(-2,dfdet_detrend_first(T1),-5,struct('vol',V2,'start','stationary')),'zero start only','dfdet_cdf vol, detrend_first and a stationary start');
chkerr('errors',@() dfdet_cdf_old(-2,T0,[0 -1 0],struct('vol',V2)),'one value per regime','dfdet_cdf vol, three c for two regimes');
chkerr('errors',@() dfdet_cdf_old(-2,T0,[0 -1]),'needs a volatility path','dfdet_cdf c a vector without vol');
chkerr('errors',@() dfdet_cdf_old(-2,T0,-5,struct('vol',V2,'rho',0.5)),'rho and vol together','dfdet_cdf vol and rho = 0.5');
chkerr('errors',@() dfdet_cdf_old(-2,T0,-5,struct('rho',1.5)),'rho must lie in [-1, 1]','dfdet_cdf rho = 1.5');
chkerr('errors',@() dfdet_cdf_old(-2,T1,-5,struct('rho',0.5,'gls',-13.5)),'GLS detrending','dfdet_cdf rho = 0.5, gls = -13.5');
chkerr('errors',@() dfdet_cdf_old(-2,T0,-5,struct('rho',0.5,'g0',1,'method','lines')),'zero or a stationary start','dfdet_cdf rho = 0.5, lines, fixed start');
% (the methods of rho without it, rho = 1: refused with the message of DFLimit.jl for a method other than 'auto', 'line'
% and 'paths'; in the MEX file the message of the C engine, the same words; November 26, 2026)
LM_ = 'method must be ''auto'', ''line'' (the line integral with the explicit kernel';
for m_ = {'lines','mixture','shift'}
    chkerr('errors',@() dfdet_cdf_old(-2,T0,-5,struct('method',m_{1})),LM_,['dfdet_cdf rho = 1, method ' m_{1}]);
    chkerr('errors',@() dfdet_pdf_old(-2,T0,-5,struct('method',m_{1})),LM_,['dfdet_pdf rho = 1, method ' m_{1}]);
    chkerr('errors',@() dfdet_icdf_old(0.05,T0,-5,struct('method',m_{1})),LM_,['dfdet_icdf rho = 1, method ' m_{1}]);
    if hasmex
        d_ = ltratio_croute('design',T0);
        chkerr('errors',@() ltratio_mex('det','cdf_old',d_{:},-2,-5,[0 0 0 NaN 0 3 + strcmp(m_{1},'mixture') + 2*strcmp(m_{1},'shift')]), ...
               'method must be ''auto'', ''line'' (the line integral with the explicit kernel) or ''paths'' (the inversion on paths around the roots)',['the MEX file, dist_cdf rho = 1, method ' m_{1}]);
    end
end
% (the shift of the argument by name outside the formula's range: c > 12, a fixed start above c = 4, a stationary start above
% c = -1e-4; December 6, 2026)
chkerr('errors',@() dfdet_cdf_old(-2,T0,13,struct('rho',0.5,'method','shift')),'method = ''shift''','dfdet_cdf rho = 0.5, method shift, c = 13');
chkerr('errors',@() dfdet_cdf_old(-2,T0,4.5,struct('rho',0.5,'g0',1,'method','shift')),'method = ''shift''','dfdet_cdf rho = 0.5, method shift, fixed start, c = 4.5');
chkerr('errors',@() dfdet_icdf_old(0.05,T0,-1e-5,struct('rho',0.5,'start','stationary','method','shift')),'method = ''shift''','dfdet_icdf rho = 0.5, method shift, stationary start, c = -1e-5');
if hasmex
    d_ = ltratio_croute('design',T0);
    chkerr('errors',@() ltratio_mex('det','cdf_old',d_{:},-2,13,[0 0 0 NaN 0 5 NaN NaN NaN NaN 0.5]),'method = ''shift''','the MEX file, dist_cdf rho = 0.5, method shift, c = 13');
end
chkerr('errors',@() cadf_c0(-5,0),'not be 0','cadf_c0 rho = 0');
chkerr('errors',@() hegy_t3_cdf(1,T0,1),'must be at most 0','hegy_t3_cdf c = 1');
chkerr('errors',@() dfdet_cdf_old(-2,T0,-5,struct('vol',V2,'method','line')),'method must be ''auto'' or ''paths''','dfdet_cdf vol, method line');
chkerr('errors',@() ltratio_cdf_old(-2,'DU',0,struct('vol',V2,'engine','classical')),'engine = ''classical''','ltratio_cdf vol, engine classical');
chkerr('errors',@() ltratio_cdf_old(-2,'DU',[0 -1]),'needs a volatility path','ltratio_cdf c a vector without vol');
% the fixed start under regimes, refused with the message of DFLimit.jl (VOL_FIXED_MSG) by every route; with one regime the
% engine itself computes it
VF_ = dfdet_msg('vol_fixed');
% (the routines that hand the call to the C router where the MEX folder is ahead on the path: the C engine's words,
% "(gamma0 != 0)" for "(g0 ~= 0)", the rest of the message the same)
VFC_ = VF_(strfind(VF_,') is not computed') + 2:end);
chkerr('vfixed',@() dfdet_cdf_old(-2,T0,-5,struct('vol',V2,'g0',1)),VF_,'dfdet_cdf vol, g0 = 1 (start fixed by default)');
chkerr('vfixed',@() dfdet_pdf_old(-2,T1,[-5 0],struct('vol',V2,'start','fixed','g0',-2)),VF_,'dfdet_pdf vol, fixed start g0 = -2');
chkerr('vfixed',@() dfdet_icdf_old(0.05,T0,-5,struct('vol',V2,'start','fixed','g0',1)),VF_,'dfdet_icdf vol, fixed start g0 = 1');
chkerr('vfixed',@() ltratio_cdf_old(-2,'DU',-5,struct('vol',V2,'g0',1)),VFC_,'ltratio_cdf DU vol, g0 = 1');
chkerr('vfixed',@() ltratio_icdf_old(0.05,T1,-5,struct('vol',V2,'g0',1)),VFC_,'ltratio_icdf of a design, vol, g0 = 1');
chkerr('vfixed',@() dfdet_vol('model',T0,V2,[-5 -5],'fixed',1),VF_,'the model with a fixed start');
chk('vfixed',dfdet_cdf_old([-3 -2],T0,-5,struct('vol',volpath([]),'g0',1)),dfdet_cdf_old([-3 -2],T0,-5,struct('g0',1)),0,'one regime with a fixed start: the engine');
% the limiting cases
xs = [-4 -2.86 -1 0.5];
for D = {T0, dfdet_perron('B',0.5)}
    for c = [0 -10]
        chk('vone',dfdet_cdf_old(xs,D{1},c,struct('vol',volpath([]))),dfdet_cdf_old(xs,D{1},c),0,'one regime: F');
        chk('vone',dfdet_pdf_old(xs,D{1},c,struct('vol',volpath([]))),dfdet_pdf_old(xs,D{1},c),0,'one regime: f');
    end
end
for D = {dfdet_trend(-1), T0, T1, dfdet_perron('C',0.6)}
    for c = [0 -10]
        V = volpath(0.4,[1 1]);
        chk('vdummy',dfdet_cdf_old(xs,D{1},c,struct('vol',V)),dfdet_cdf_old(xs,D{1},c,struct('method','paths')),1e-12,sprintf('a dummy boundary, c = %g: F',c));
        chk('vdummy',dfdet_pdf_old(xs,D{1},c,struct('vol',V)),dfdet_pdf_old(xs,D{1},c,struct('method','paths')),1e-12,sprintf('a dummy boundary, c = %g: f',c));
    end
end
% the three variants with a dummy boundary at a constant variance and persistence: the engine itself with the same start,
% GLS detrending or design that detrends first (its inversion on paths), and the transform at a constant variance
Vd = volpath(0.4,[1 1]);
var_ = {T1,'zero',-13.5,[0 -10]; T0,'zero',-7,[0 -5]; dfdet_perron('C',0.6),'zero',-13.5,-5; ...
        dfdet_detrend_first(T1),'zero',[],[0 -10]; dfdet_detrend_first(dfdet_perron('B',0.5)),'zero',[],[0 -5]; ...
        dfdet_detrend_first(dfdet_trend(2)),'zero',[],-3; ...
        T0,'stationary',[],[-5 -10]; T1,'stationary',[],-5; dfdet_trend(-1),'stationary',[],-2; dfdet_perron('A',0.3),'stationary',[],-10};
for i_ = 1:size(var_,1)
    [D,stv,glv,cs_] = var_{i_,:};
    for c = cs_
        w_ = sprintf('%s, start %s, gls %s, c = %g',D.name,stv,num2str(glv),c);
        oe = struct('start',stv,'gls',glv,'method','paths'); ov = struct('vol',Vd,'start',stv,'gls',glv);
        chk('rdummy',dfdet_cdf_old(xs,D,c,ov),dfdet_cdf_old(xs,D,c,oe),1e-12,['a dummy boundary: F, ' w_]);
        chk('rdummy',dfdet_pdf_old(xs,D,c,ov),dfdet_pdf_old(xs,D,c,oe),1e-12,['a dummy boundary: f, ' w_]);
        VM = dfdet_vol('model',D,Vd,[c c],stv,0,glv); Mo = dfdet_startmodel(D,c,stv,0,glv);
        for st = [0.3 -2; 0.2+0.7i 0.3-4i; 0.1 -50+20i].'
            a = dfdet_vol('dval',VM,st(1),st(2)); b = dfdet_dval(Mo,c,st(1),st(2));
            chk('rconst',abs(a - b)/abs(b),0,1e-10,['the transform at a constant variance, ' w_]);
        end
        chk('rconst',dfdet_tstar(VM,c),dfdet_tstar(Mo,c),1e-12*dfdet_tstar(Mo,c),['t_* at a constant variance, ' w_]);
    end
end
for D = {dfdet_trend(-1), T0, T1, dfdet_perron('A',0.3)}
    for c = [0 -5]
        VM = dfdet_vol('model',D{1},volpath(0.4,[1 1]),[c c]); Mo = dfdet_startmodel(D{1},c,'zero',0,[]);
        for st = [0.3 -2; 0.2+0.7i 0.3-4i; 0.1 -50+20i].'
            a = dfdet_vol('dval',VM,st(1),st(2)); b = dfdet_dval(Mo,c,st(1),st(2));
            chk('vconst',abs(a - b)/abs(b),0,1e-10,'the transform at a constant variance');
        end
    end
end
for k = 1:2
    if k == 1, V = volpath(0.3,[1 3]); cr = [0 0]; else, V = volpath([0.1 0.3 0.6 0.8],[1 2 0.5 3 1.5]); cr = [-1 0 -4 -2 0]; end
    VM = dfdet_vol('model',dfdet_trend(-1),V,cr);
    for st = [0.3 -2; 0.2+0.7i 0.3-4i; 0 3].'
        chk('vtransfer',abs(dfdet_vol('dval',VM,st(1),st(2))/transfer_d0(V,cr,st(1),st(2)) - 1),0,1e-11,'the transfer matrices');
    end
end
x4 = [-3 -1 0.5 2];
chk('rhoends',dfdet_cdf_old(x4,T0,-5,struct('rho',0)),erfc(-x4/sqrt(2))/2,1e-15,'rho = 0');
chk('rhoends',dfdet_cdf_old(x4,T0,-5,struct('rho',-1)),1 - dfdet_cdf_old(-x4,T0,-5),1e-15,'rho = -1');
chk('rhoends',dfdet_cdf_old(x4,T0,-5,struct('rho',-0.7,'method','lines')),1 - dfdet_cdf_old(-x4,T0,-5,struct('rho',0.7,'method','lines')),1e-15,'rho = -0.7 by the reflection');
chk('rhoends',dfdet_cdf_old([-Inf Inf],T0,-5,struct('rho',-0.7)),[0 1],0,'rho = -0.7 at -Inf, Inf');
chk('rhoends',cadf_c0(-5,sqrt(0.5)),5,1e-13,'cadf_c0(-5, sqrt(0.5))');
chk('rhoends',predictive_c0(-5,-0.95,1),-5 + 1/0.95,1e-14,'predictive_c0(-5, -0.95, 1)');
% the shift of the argument (the default since December 6, 2026) against the inversion on two lines (F 1e-10, f 1e-9) and
% the normal average on the old engines (1e-9 and 1e-8; above the unit root and with a fixed start, where only it applies
% besides, two points: each value takes seconds there): laws of the testset "the shift of the argument" of
% test/extensions/cov.jl of DFLimit.jl; with the MEX file the C engine's shift (method 5) against these programs' (1e-11)
xz = [-4 -2 -0.7 -1e-3 0 1e-3 0.6 2.5];
SL = {dfdet_trend(-1), 0, 0.3, 0, 'zero', 0, 'lines', xz; T0, -10, 0.7, cadf_c0(-10,0.7), 'zero', 0, 'lines', xz;
      T1, -5, 0.5, predictive_c0(-5,-0.5,2), 'zero', 0, 'lines', xz; T0, -10, 0.99, predictive_c0(-10,0.99), 'zero', 0, 'lines', xz;
      T1, -5, 0.6, cadf_c0(-5,0.6), 'stationary', 0, 'lines', xz; dfdet_trend(-1), -10, 0.1, 990, 'zero', 0, 'lines', xz;
      T0, -10, 0.5, -12, 'fixed', 1, 'mixture', [-2 0.6]; T0, 2, 0.6, 1, 'zero', 0, 'mixture', [-2 0.6]};
for k = 1:size(SL,1)
    [D_,c_,r_,c0_,st_,g0_,m_,x_] = SL{k,:};
    o_ = struct('rho',r_,'c0',c0_,'start',st_,'g0',g0_,'method','shift');
    Fs_ = dfdet_cdf_old(x_,D_,c_,o_); fs_ = dfdet_pdf_old(x_,D_,c_,o_);
    o2_ = o_; o2_.method = m_; li_ = strcmp(m_,'lines');
    nm_ = 'design'; if isfield(D_,'name') && ~isempty(D_.name), nm_ = char(D_.name); end
    w_ = sprintf('%s c %g rho %g c0 %g %s g0 %g: the shift against the %s',nm_,c_,r_,c0_,st_,g0_,m_);
    chk('shift',Fs_,dfdet_cdf_old(x_,D_,c_,o2_),tern(li_,1e-10,1e-9),['F ' w_]);
    chk('shift',fs_,dfdet_pdf_old(x_,D_,c_,o2_),tern(li_,1e-9,1e-8),['f ' w_]);
    if hasmex
        mc_ = [c0_ find(strcmp(st_,{'zero','fixed','stationary'})) - 1 g0_ NaN 0 5 NaN NaN NaN NaN r_];
        chk('mexshift',Fs_,mexdet('cdf',D_,x_,c_,mc_),1e-11,['F ' w_ ', the C engine']);
        chk('mexshift',fs_,mexdet('pdf',D_,x_,c_,mc_),1e-11,['f ' w_ ', the C engine']);
    end
end
chk('shiftrule',dfdet_cdf_old(xz,T1,-5,struct('rho',0.7,'c0',2)),dfdet_cdf_old(xz,T1,-5,struct('rho',0.7,'c0',2,'method','shift')),0,'method ''auto'' is the shift of the argument');
chk('shiftrule',dfdet_cdf_old(xz,T1,-5,struct('rho',-0.7,'c0',2)),1 - dfdet_cdf_old(-xz,T1,-5,struct('rho',0.7,'c0',2)),1e-15,'rho = -0.7 by the reflection (shift)');
F_ = dfdet_cdf_old([-1-1e-3 -1+1e-3],T1,-3,struct('rho',sqrt(0.5),'c0',-1));
chk('shiftrule',(F_(2) - F_(1))/2e-3,dfdet_pdf_old(-1,T1,-3,struct('rho',sqrt(0.5),'c0',-1)),1e-6,'the density against the difference quotient (shift)');
h = 1e-3;
F = dfdet_cdf_old([-2-h -2+h],T1,[-3 0 -10],struct('vol',volpath([0.2 0.7],[2 1 0.5])));
chk('vdensity',(F(2) - F(1))/(2*h),dfdet_pdf_old(-2,T1,[-3 0 -10],struct('vol',volpath([0.2 0.7],[2 1 0.5]))),1e-6,'the density against the difference quotient');
q = ltratio_icdf_old(0.05,'DU',0,struct('vol',V2));
chk('vclassical',ltratio_cdf_old(q,'DU',0,struct('vol',V2)),0.05,1e-9,'ltratio_icdf with vol: F at the quantile');
chk('vclassical',ltratio_cdf_old([-3 -2],'DU',-5,struct('vol',V2)),dfdet_cdf_old([-3 -2],T0,-5,struct('vol',V2)),tern(hasmex && ltratio_croute('on'),1e-12,0),'ltratio_cdf with vol is dfdet_cdf of the design (the C router ahead on the path: within 1e-12)');
% the outer contour under regimes: a root near the imaginary axis far out (the testset of test/extensions/regimes.jl of
% DFLimit.jl; cases in which the thin step on the 45-degree hyperbola lost 1.4e-6 to 3.8e-4 at every x, and in the far
% upper tail the range check of the distribution function refused the value: an early regime of high variance with a
% break in the deterministic terms or a persistence that changes; DFDET_VOL 'startphi').  The default distribution
% function against the checked computation, nondecreasing, at one at x = 5, the density not negative, no call refused
% (and against the MEX file)
xu = [-4 -2 -1 0 0.5 1 1.5 2 3 5];
Vu = volpath([0.2 0.7],[2 1 0.5]);
up_ = {dfdet_perron('B',0.5),Vu,[-5 0 -10],struct(),'model B at 0.5, c = (-5, 0, -10)'; ...
       dfdet_perron('C',0.4),volpath(0.3,[3 1]),[-5 -5],struct('start','stationary'),'model C at 0.4, stationary'; ...
       dfdet_perron('B',0.3),volpath(0.2,[5 1]),[-5 -20],struct(),'model B at 0.3, c = (-5, -20)'; ...
       dfdet_perron('B',0.5),Vu,[-20 0 -10],struct('c0',1),'model B at 0.5, c = (-20, 0, -10), c0 = 1'};
for i_ = 1:size(up_,1)
    [D,V,c,ou,w_] = up_{i_,:}; ou.vol = V; ov = ou; ov.verified = true;
    F = NaN(size(xu)); f = NaN(size(xu)); msg_ = '';
    try, F = dfdet_cdf_old(xu,D,c,ou); f = dfdet_pdf_old(xu,D,c,ou); catch ME_, msg_ = ME_.message; end
    chk('upper',double(~isempty(msg_)),0,0,[w_ ': no call refused ' msg_]);
    chk('upper',F,dfdet_cdf_old(xu,D,c,ov),1e-10,[w_ ': F against verified']);
    chk('upper',double(~(all(diff(F) > -1e-11) && 1 - F(end) < 1e-11)),0,0,[w_ ': F nondecreasing and at one at x = 5']);
    chk('upper',double(~(min(f) > -1e-11)),0,0,[w_ ': the density above -1e-11']);
    if hasmex
        st_ = 0; if isfield(ou,'start'), st_ = 2; end
        c0_ = 0; if isfield(ou,'c0'), c0_ = ou.c0; end
        chk('mexupper',F,mexdet('cdf',D,xu,c(1),[c0_ st_ 0 NaN 0 NaN NaN NaN NaN NaN NaN numel(V.om) V.lam(2:end-1) V.om c]),1e-12,[w_ ': F against the MEX file']);
    end
end
% (the regime path's angle and step factors; the engine's designs keep 45 degrees)
VM = dfdet_vol('model',dfdet_perron('B',0.5),Vu,[-5 0 -10]); CP = dfdet_cpath(VM,min(VM.cr));
chk('upperphi',CP.phi,70*pi/180,0,'the regime path of case 1 starts at 70 degrees');
chk('upperphi',[dfdet_vol('startphi') dfdet_vol('hfac',1.5,'thin') dfdet_vol('hfac',1.5,'outer') dfdet_vol('hfac',1,'present') dfdet_vol('hfac',0.7,'given')],[70*pi/180 2 2 1 0.7],0,'the constants of the regime path');
CP = dfdet_cpath(dfdet_startmodel(T1,-5,'zero',0,[]),-5);
chk('upperphi',CP.phi,pi/4,0,'the engine''s path of trend(1) at c = -5 starts at 45 degrees');
% ---------------------------------------------------------------------------------------------------------------------
% the regimes by two sweeps (DFDET_STEP: the transform whose cost is linear in the number of regimes, from DFDET_STEP('min')
% = 6 regimes on) and the variance profile of a series (VARIANCE_PROFILE), against the Julia engine (validation/step_ref.txt,
% written by c/test/step_ref.jl from DFLimit.jl with src/DFDet_step.jl; the tags in its header) at 18 and 55 regimes, the
% two routes against each other at 18 regimes (the model of DFDET_VOL, whose Nystrom estimate of t_* takes seconds there),
% the choice of the model, the Treasury bill series of the lead paper's illustration (validation/tb3ms.txt) with the
% p-values and 5% points at its profile, the rule and the refusals of the profile; and the MEX file where it is found
SL = strsplit(strtrim(fileread(fullfile(here,'validation','step_ref.txt'))),newline);
fid_ = fopen(fullfile(here,'validation','tb3ms.txt')); TBL = textscan(fid_,'%s','Delimiter','\n'); fclose(fid_);
TBL = TBL{1}; TBL = TBL(~cellfun(@isempty,TBL) & ~strncmp(TBL,'#',1)); ytb = str2double(TBL);
SD = {}; SP = {}; SS = {[] ytb []};
for i = 1:numel(SL)
    l = strtrim(SL{i}); if isempty(l) || l(1) == '#', continue, end
    w = strsplit(l,' '); tag = w{1};
    switch tag
        case 'design'
            id = str2double(w{2});
            if strcmp(w{3},'trend'), SD{id} = dfdet_trend(str2double(w{4})); %#ok<AGROW>
            else, q = str2double(w{5}); SD{id} = dfdet_perron(w{4},str2double(w(6:5+q))); end %#ok<AGROW>
        case 'path'
            id = str2double(w{2}); B = str2double(w{3});
            SP{id} = volpath((1:B-1)/B,str2double(w(4:3+B))); %#ok<AGROW>
        case 'series'
            id = str2double(w{2}); n = str2double(w{3}); SS{id} = str2double(w(4:3+n)).'; %#ok<AGROW>
        case {'sdval','sdlit','ststar','sval','squant'}
            k0 = 2; fn = '';
            if strcmp(tag,'sval'), fn = w{2}; k0 = 3; end
            D = SD{str2double(w{k0})}; V = SP{str2double(w{k0+1})}; nc = str2double(w{k0+2}); c = str2double(w(k0+3:k0+2+nc)); k = k0 + 3 + nc;
            st = str2double(w{k}); gl = str2double(w{k+1}); fi = str2double(w{k+2}); num = str2double(w(k+3:end));
            if fi == 1, D = dfdet_detrend_first(D); end
            stn = {'zero','fixed','stationary'}; stv = stn{st + 1};
            if isnan(gl), glv = []; else, glv = gl; end
            B = numel(V.om); w_ = sprintf('%s, %d regimes, c(1) = %g, start %s%s',D.name,B,c(1),stv,tern(isempty(glv),'',', GLS'));
            if all(c == c(1)), cc = c(1); else, cc = c; end
            o = struct('vol',V,'start',stv,'gls',glv);
            switch tag
                case {'sdval','sdlit'}
                    SM = dfdet_step('model',D,V,c,stv,glv);
                    d = dfdet_step('dval',SM,complex(num(1),num(2)),complex(num(3),num(4)),strcmp(tag,'sdlit'));
                    chk(tag,abs(d - complex(num(5),num(6))),0,num(7),[w_ ': D(s,t)']);
                    if B <= 18 && strcmp(tag,'sdval')
                        VM = dfdet_vol('model',D,V,c,stv,0,glv); dv = dfdet_vol('dval',VM,complex(num(1),num(2)),complex(num(3),num(4)));
                        chk('sroutes',abs(d - dv)/max(1,abs(dv)),0,tern(num(4) == 0 && num(3) > 0,1e-8,1e-9),[w_ ': D(s,t) by the two routes']);
                    end
                case 'ststar'
                    SM = dfdet_step('model',D,V,c,stv,glv); [ts,m_] = dfdet_tstar(SM,min(c));
                    chk('ststar',ts,num(1),num(2),[w_ ': t_*']); chk('ststar',m_,1,0,[w_ ': a simple zero']);
                    if B <= 18
                        VM = dfdet_vol('model',D,V,c,stv,0,glv);
                        chk('sroutes',abs(dfdet_tstar(VM,min(c)) - ts)/ts,0,1e-10,[w_ ': t_* by the two routes']);
                    end
                case 'sval'
                    c0 = num(1); n = num(2); x = num(3:2+n); ref = num(4+n:3+2*n); tol = num(end);
                    o.c0 = c0;
                    if strcmp(fn,'cdf'), v = dfdet_cdf_old(x,D,cc,o); else, v = dfdet_pdf_old(x,D,cc,o); end
                    chk(['s' fn],v,ref,tol,w_);
                    if B <= 18
                        s0_ = dfdet_step('min'); dfdet_step('min',Inf);
                        try
                            if strcmp(fn,'cdf'), vv = dfdet_cdf_old(x,D,cc,o); else, vv = dfdet_pdf_old(x,D,cc,o); end
                        catch ME_, vv = NaN(size(x)); fprintf('  (%s)\n',ME_.message); end
                        dfdet_step('min',s0_);
                        chk('sroutes',v,vv,1e-11,[w_ ': ' fn ' by the two routes']);
                    end
                    if hasmex, chk(['mexs' fn],v,mexdet(fn,D,x,c(1),[c0 st 0 gl 0 NaN NaN NaN NaN NaN NaN B V.lam(2:end-1) V.om c]),1e-12,w_); end
                case 'squant'
                    o.c0 = num(1); o.x0 = num(3);
                    q = dfdet_icdf_old(num(2),D,cc,o);
                    chk('squant',q,num(4),num(5),[w_ ': the 5% point']);
                    if hasmex, chk('mexsquant',q,mexdet('icdf',D,num(2),c(1),{num(3),1e-10,[num(1) st 0 gl 0 NaN NaN NaN NaN NaN NaN B V.lam(2:end-1) V.om c]}),1e-9,w_); end
            end
        case 'prof'
            sid = str2double(w{2}); D = SD{str2double(w{3})}; fi = str2double(w{4}); k = str2double(w{5}); rs = str2double(w{6}); n = str2double(w{7});
            om = str2double(w(8:7+n)); tol = str2double(w{8+n});
            if fi == 1, D = dfdet_detrend_first(D); end
            rsn = {'null','level'};
            w_ = sprintf('series %d (%d observations), %s, lags %d, residuals %s',sid,n,D.name,k,rsn{rs + 1});
            Vp = variance_profile(SS{sid},D,k,rsn{rs + 1});
            chk('profile',Vp.om,om,tol*max(abs(om)),w_);
            chk('profile',[numel(Vp.om) Vp.lam(end) numel(Vp.lam)],[n 1 n + 1],0,[w_ ': one regime per observation']);
            if hasmex
                d_ = ltratio_croute('design',D); [b_,om_] = ltratio_mex('det','profile',d_{:},SS{sid},k,rs);
                chk('mexprofile',[b_(:); om_(:)],[Vp.lam(2:end-1).'; Vp.om(:)],1e-12,w_);
            end
        case {'pval','pquant'}
            q_ = strcmp(tag,'pquant');
            sid = str2double(w{2}); D = SD{str2double(w{3})}; fi = str2double(w{4}); gl = str2double(w{5}); k = str2double(w{6}); rs = str2double(w{7});
            num = str2double(w(8:end));
            if fi == 1, D = dfdet_detrend_first(D); end
            rsn = {'null','level'}; V = variance_profile(SS{sid},D,k,rsn{rs + 1});
            o = struct('vol',V); if ~isnan(gl), o.gls = gl; end
            w_ = sprintf('the Treasury bill series, %s%s, lags %d, residuals %s',D.name,tern(isnan(gl),'',', GLS'),k,rsn{rs + 1});
            if q_
                o.x0 = num(2); v = dfdet_icdf_old(num(1),D,0,o);
                chk('pquant',v,num(3),num(4),[w_ ': the 5% point']);
                if hasmex, chk('mexpquant',v,mexdet('icdf',D,num(1),0,{num(2),1e-10,[0 0 0 gl 0 NaN NaN NaN NaN NaN NaN numel(V.om) V.lam(2:end-1) V.om]}),1e-9,w_); end
            else
                v = dfdet_cdf_old(num(1),D,0,o);
                chk('pval',v,num(2),num(3),[w_ ': the p-value']);
                if hasmex, chk('mexpval',v,mexdet('cdf',D,num(1),0,[0 0 0 gl 0 NaN NaN NaN NaN NaN NaN numel(V.om) V.lam(2:end-1) V.om]),1e-12,w_); end
            end
    end
end
% the choice of the model (vol_args): the model of DFDET_VOL below six regimes and for the seasonal statistic, the model by
% two sweeps from six on, with GLS detrending and a stationary start too; one regime the engine itself
rp_ = @(B) volpath((1:B-1)/B,exp(1.3*sin(1.7*(1:B)) + 0.6*cos(0.37*(1:B).^2)));
chk('schoice',dfdet_step('min'),6,0,'the threshold is 6');
[VM,~] = dfdet_vol('args','f',T1,0,struct('vol',rp_(5)),'zero',0,[]); chk('schoice',isfield(VM,'step'),0,0,'5 regimes: the model with a functional per regime');
[VM,~] = dfdet_vol('args','f',T1,0,struct('vol',rp_(6)),'zero',0,[]); chk('schoice',isfield(VM,'step'),1,0,'6 regimes: the model by two sweeps');
[VM,~] = dfdet_vol('args','f',T1,0,struct('vol',rp_(40)),'zero',0,[],true); chk('schoice',isfield(VM,'step'),0,0,'40 regimes, dense (the seasonal statistic): the model with a functional per regime');
[VM,~] = dfdet_vol('args','f',T1,-3,struct('vol',rp_(9)),'stationary',0,[]); chk('schoice',isfield(VM,'step'),1,0,'9 regimes, a stationary start: by two sweeps');
[VM,~] = dfdet_vol('args','f',dfdet_perron('B',0.4),0,struct('vol',rp_(9)),'zero',0,-17); chk('schoice',isfield(VM,'step'),1,0,'9 regimes, GLS detrending: by two sweeps');
dfdet_step('min',Inf); [VM,~] = dfdet_vol('args','f',T1,0,struct('vol',rp_(40)),'zero',0,[]); dfdet_step('min',6);
chk('schoice',isfield(VM,'step'),0,0,'40 regimes with the threshold at Inf: the model with a functional per regime');
chkerr('schoice',@() dfdet_cdf_old(-3,T1,-2,struct('vol',rp_(9),'start','fixed','g0',1)),'fixed start','9 regimes: a fixed start is refused');
chkerr('schoice',@() dfdet_cdf_old(-3,T1,0,struct('vol',rp_(9),'start','stationary')),'c < 0','9 regimes: the stationary start needs c < 0 on the first regime');
h1_ = hegy_t3_cdf(-3,T0,0,struct('vol',rp_(9))); dfdet_step('min',Inf); h2_ = hegy_t3_cdf(-3,T0,0,struct('vol',rp_(9))); dfdet_step('min',6);
chk('schoice',h1_,h2_,0,'the seasonal t-ratio at 9 regimes: the same whatever the threshold');
% many regimes of equal variance are the engine without regimes; a regime of negligible variance does no harm
for B = [240 661]
    V = volpath((1:B-1)/B);
    chk('smany',dfdet_cdf_old(-3.41,T1,0,struct('vol',V)),dfdet_cdf_old(-3.41,T1,0,struct('method','paths')),1e-10,sprintf('trend(1), %d regimes of equal variance',B));
    chk('smany',dfdet_cdf_old(-3.41,T1,-7,struct('vol',V,'start','stationary')),dfdet_cdf_old(-3.41,T1,-7,struct('start','stationary','method','paths')),1e-10,sprintf('trend(1), %d regimes of equal variance, stationary start',B));
end
om0 = exp(1.3*sin(1.7*(1:120)) + 0.6*cos(0.37*(1:120).^2));
for pos = [37 49 120]
    Fn = zeros(1,3); e_ = [1e-6 1e-8 1e-14];
    for j = 1:3
        om = om0; om(pos) = om(pos)*e_(j); lastwarn('');
        Fn(j) = dfdet_cdf_old(-3.6,T1,0,struct('vol',volpath((1:119)/120,om)));
        chk('snegl',double(~isempty(lastwarn)),0,0,sprintf('regime %d of 120 at %g of its standard deviation: no warning',pos,e_(j)));
    end
    chk('snegl',Fn(2:3),Fn(1),1e-9,sprintf('regime %d of 120 at 1e-8 and 1e-14 of its standard deviation against 1e-6',pos));
end
% the rule of the profile (validation/tb3ms.txt) and its refusals
lamtb = 342/681; Vc = variance_profile(ytb,dfdet_perron('C',lamtb),19);
chk('srule',[numel(ytb) ytb(1) ytb(end)],[681 1.47 3],0,'the Treasury bill series');
chk('srule',Vc.om(343),Vc.om(344),0,'the observation after the break takes the next one''s');
chk('srule',Vc.om(1:20),Vc.om(1),0,'the first 20 observations take one value');
e2_ = Vc.om.^2; sh_ = sum(e2_(343:378))/sum(e2_);
chk('srule',double(sh_ > 0.48 && sh_ < 0.52),1,0,'the 36 months from October 1979 carry half the variance');
chk('srule',variance_profile(ytb,T1,19).om(343),2.572141545798,1e-9,'trend(1): observation 343 (the value of the package''s test)');
chk('srule',variance_profile(ytb,dfdet_detrend_first(dfdet_perron('B',lamtb)),19).om,variance_profile(ytb,dfdet_perron('B',lamtb),19).om,0,'the statistic that detrends first has the trend functions of its design');
yz_ = cumsum(sin(3.1*(1:60)) + 0.4*cos(0.7*(1:60).^2));
chkerr('serr',@() variance_profile(yz_,T1,0,'ols'),'''null''','variance_profile, residuals ''ols''');
chkerr('serr',@() variance_profile(yz_,T1,-1),'negative','variance_profile, lags -1');
chkerr('serr',@() variance_profile([yz_ NaN],T1),'finite','variance_profile, a series with NaN');
chkerr('serr',@() variance_profile(yz_(1:12),T1,4),'too few','variance_profile, 12 observations and 4 lags');
chkerr('serr',@() variance_profile(1:40,T1),'zero','variance_profile, a series without noise');
if hasmex
    % the threshold of the C engine through the MEX file, and its two routes at 18 regimes
    chk('mexschoice',ltratio_mex('switch','step_min'),6,0,'the C threshold is 6');
    V = rp_(18); ov = [0 NaN NaN NaN NaN NaN NaN NaN NaN NaN NaN 18 V.lam(2:end-1) V.om];
    F1_ = mexdet('cdf',T1,[-5 -4 -3],0,ov); ltratio_mex('switch','step_min',Inf);
    F2_ = mexdet('cdf',T1,[-5 -4 -3],0,ov); ltratio_mex('switch','step_min',6);
    chk('mexschoice',F1_,F2_,1e-11,'the C engine at 18 regimes: the two routes');
    chk('mexschoice',ltratio_mex('switch','step_min'),6,0,'the C threshold restored');
end
% the summary
fprintf('%-12s %8s %8s %12s\n','group','values','failed','largest dev');
ks = keys(G);
for k = 1:numel(ks), v = G(ks{k}); fprintf('%-12s %8d %8d %12.2e\n',ks{k},v(1),v(3),v(2)); end
fprintf('ext_test: %d failed (%.0f s; MEX file %s)\n',nfail,toc(t00),tern(hasmex,'checked','not found'));
if strict && nfail > 0, error('ext_test:fail','ext_test: %d checks failed',nfail); end
end

function v = mexdet(fn,D,x,c,o)
% (o the options vector, or a cell of the arguments after c that ends with it: x0, tol, opts for 'icdf'; the t-ratio's
% old functions of the MEX file, 'cdf_old', 'pdf_old', 'icdf_old', which this suite of the old engines checks)
if any(strcmp(fn,{'cdf','pdf','icdf'})), fn = [fn '_old']; end
d = ltratio_croute('design',D);
if iscell(o), v = ltratio_mex('det',fn,d{:},x,c,o{:}); else, v = ltratio_mex('det',fn,d{:},x,c,o); end
end
function v = mexcase(fn,cas,x,c,c0,V)
% a case string with a volatility path on the C router of the MEX file (as LTRATIO_EXT: the case as [model start g0],
% the extensions as [verified rho nreg breaks omega c])
cs = upper(cas);
if strcmp(cs,'DG'), spec = [4 0 0]; else, st = 0; if cs(1) == 'S', st = 2; end, spec = [find('KUT' == cs(2)) st 0]; end
ev = [0 1 numel(V.om) V.lam(2:end-1) V.om c(:).'];
if strcmp(fn,'icdf'), v = ltratio_mex('route','icdf_old',0,spec,x,c(1),c0,1e-10,0,ev);
else, v = ltratio_mex('route',[fn '_old'],0,spec,x,c(1),c0,0,ev); end
end
function z = sortc(z)
[~,i] = sortrows([real(z(:)) imag(z(:))]); z = z(i);
end
function d = transfer_d0(V,cr,s,t)
% the determinant without deterministic terms by the transfer matrices of the regimes (the backward equation)
x = [1; s];
for i = numel(V.om):-1:1
    l = V.lam(i+1) - V.lam(i); c = cr(i); w2 = V.om(i)^2;
    th = sqrt(complex(c^2 - 2*t*w2));
    ch = cosh(th*l); if abs(th*l) < 1e-6, sh = l*(1 + (th*l)^2/6); else, sh = sinh(th*l)/th; end
    x = exp(c*l)*[(ch - c*sh)*x(1) - w2*sh*x(2); 2*t*sh*x(1) + (ch + c*sh)*x(2)];
end
d = x(1);
end
function s = tern(c,a,b)
if c, s = a; else, s = b; end
end
