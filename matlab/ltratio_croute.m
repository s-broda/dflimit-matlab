function varargout = ltratio_croute(op,varargin)
%LTRATIO_CROUTE  The C router of the two engines (the MEX file LTRATIO_MEX) under the user-level routines.
%
%   tf = LTRATIO_CROUTE('on'): whether the folder of the MEX file of the C
%   engine (c/mex in the repository, the folder of a downloaded zip: the MEX
%   file with its drop-ins DFX_CORE, TR_LIMDIST, ...) is ahead of these
%   programs on the path (LTRATIO_MEX exists and DFX_CORE resolves to its
%   folder).  Then LTRATIO_CDF_OLD, LTRATIO_PDF_OLD, LTRATIO_ICDF_OLD (while
%   LTRATIO_CDF, LTRATIO_PDF, LTRATIO_ICDF, DFDET_CDF, DFDET_PDF, DFDET_ICDF
%   hand theirs to the C engine's formula along parabolas through DFDET_PAR,
%   unless LTRATIO_SWITCH('mex', false)), LTRATIO_MOM,
%   COEF_CDF, COEF_ICDF, ADFMAX_CDF, ADFMAX_PDF, LTRATIO_LINCDF,
%   POWER_ENVELOPE and LTRATIO_REGION hand a call with a design or a case
%   string (opts.engine 'auto' by default, for a case string as for a
%   design, as LTRATIO of the MEX folder and the Julia, R and Python
%   packages do), without options of the MATLAB engines, to the C router
%   (dfl_engine_* of c/dfl_det_route.c): its
%   choice of engine (dfl_autoengine, set by the timings of the two C
%   engines) and both engines in C, with the warnings of the C engine
%   (ltratio:brittle where the router takes the classical engine in a regime
%   in which one evaluation is brittle, ltratio:bound, ltratio:det).  Such a
%   call has in opts at most the fields c0, g0, start, gls, engine ('auto'
%   or 'general'), method ('auto'), verified (false) and those of the
%   function (tol for the quantiles, cbar for the linear form, alpha for the
%   envelope).  With engine = 'classical', a representation named, the
%   checked computation or further options the routines compute as without
%   the router: the classical programs on the C engine through the drop-ins,
%   the general engine in MATLAB.  The checks of the arguments are those of
%   the MATLAB routines (the same errors), and the second output (info) has
%   the field engine = 'C router' (and the fields the function names below;
%   the counts of the representations of LTRATIO_CDF, ndouble, ncontour,
%   ngeneral, are NaN: the C router does not report them).
%
%   tf = LTRATIO_CROUTE('use',cas,opts,extra,inv): whether the call goes to the
%   C router (on, a design or opts.engine, plain); inv true for the routines
%   with the devices of Bao and Kan (the coefficient statistic, the moments,
%   the linear form, the envelope), whose opts.method ('auto', 'inversion' or
%   'jets', 'engine', and for COEF_CDF, COEF_ICDF the representations of the
%   t-ratio), opts.tol and opts.verified the C router takes as well (its
%   dfl_inv_opts), and which return the error estimates as a second output.
%   tf = LTRATIO_CROUTE('plain',opts,extra): whether opts has only the
%   fields of such a call (and those in the cell extra).
%   [F,info] = LTRATIO_CROUTE('dist',x,cas,c,opts,mode), mode 'cdf' or 'pdf';
%   [q,info] = LTRATIO_CROUTE('icdf',p,cas,c,opts) (info.F, info.conv: the
%   distribution function at q, |F - p| < 1e-6); [m,info] =
%   LTRATIO_CROUTE('mom',p,cas,c,opts); F = LTRATIO_CROUTE('coef',y,cas,c,
%   opts); y = LTRATIO_CROUTE('coeficdf',p,cas,c,opts); [F,info] =
%   LTRATIO_CROUTE('adfmax',x,cas,c,opts,mode); P = LTRATIO_CROUTE('lincdf',
%   b,a,cas,c,opts); P = LTRATIO_CROUTE('envelope',c,cas,opts); [P,info] =
%   LTRATIO_CROUTE('region',bnd,cas,c,opts) (tf = LTRATIO_CROUTE('bnd',bnd):
%   the boundaries of the C router, types line, parabola and wap without v0,
%   brks, g).
%   d = LTRATIO_CROUTE('design',D): {br, C, loc, first} (first: 0 the
%   one-step regression, 1 DFDET_DETREND_FIRST, 2 DFDET_WEIGHT_FIRST) of a design for the
%   MEX file (the coefficient matrices of the pieces side by side, padded to
%   a common degree).
%
%   See also LTRATIO_ENGINE, LTRATIO_ROUTE, LTRATIO_CDF.
switch op
    case 'on'
        m = which('ltratio_mex');
        tf = ~isempty(m) && exist('ltratio_mex','file') == 3;
        if tf, d = which('dfx_core'); tf = ~isempty(d) && strcmp(fileparts(d),fileparts(m)); end
        varargout = {tf};
    case 'use'
        % (a design or a case string, with opts.engine or without it ('auto', the default): the C router; options of
        % the MATLAB engines, a method other than 'auto', verified and opts.engine = 'classical' keep the classical
        % programs, as LTRATIO of the MEX folder, the Julia package and the R and Python packages do)
        cas = varargin{1}; opts = varargin{2}; extra = {}; if numel(varargin) > 2, extra = varargin{3}; end %#ok<NASGU>
        inv = numel(varargin) > 3 && varargin{4};
        if inv
            % (the options of the single inversion: method, tol, verified; the representations named go to the C router
            % with the coefficient statistic, which passes them to the engines as its method)
            ok = isstruct(opts) && all(ismember(fieldnames(opts),[{'c0','g0','start','gls','engine','method','verified','tol'} extra]));
            if ok && isfield(opts,'engine') && ~isempty(opts.engine), ok = (ischar(opts.engine) || isstring(opts.engine)) && any(strcmpi(char(opts.engine),{'auto','classical','general'})); end
            if ok && isfield(opts,'method') && ~isempty(opts.method), ok = imethod_(opts) >= 0; end
            varargout = {ok && ltratio_croute('on')}; return
        end
        varargout = {ltratio_croute('plain',opts,extra) && ltratio_croute('on')};
    case 'usemethod'
        % (ltratio_dist, ltratio_icdf: a design, or engine = 'general', with opts.method 'line' or 'paths', the general
        % engine's line integral with the explicit kernel or its inversion on paths, otherwise plain: the C router, method
        % 1 or 4 of dfl_engine_dist)
        cas = varargin{1}; opts = varargin{2}; extra = {}; if numel(varargin) > 2, extra = varargin{3}; end
        m = 'auto'; if isfield(opts,'method') && ~isempty(opts.method), m = opts.method; end
        en = 'auto'; if isfield(opts,'engine') && ~isempty(opts.engine), en = opts.engine; end
        gen = ~(ischar(cas) || isstring(cas)) || ((ischar(en) || isstring(en)) && strcmpi(char(en),'general'));
        ok = gen && (ischar(m) || isstring(m)) && any(strcmpi(char(m),{'line','paths'})) && ltratio_croute('plain',rmf_(opts,'method'),extra) && ltratio_croute('on');
        varargout = {ok};
    case 'plain'
        opts = varargin{1}; extra = {}; if numel(varargin) > 1, extra = varargin{2}; end
        if ~isstruct(opts), varargout = {false}; return, end
        ok = all(ismember(fieldnames(opts),[{'c0','g0','start','gls','engine','method','verified'} extra]));
        if ok && isfield(opts,'method') && ~isempty(opts.method), ok = (ischar(opts.method) || isstring(opts.method)) && strcmpi(char(opts.method),'auto'); end
        if ok && isfield(opts,'verified') && ~isempty(opts.verified), ok = ~logical(opts.verified); end
        if ok && isfield(opts,'engine') && ~isempty(opts.engine), ok = (ischar(opts.engine) || isstring(opts.engine)) && any(strcmpi(char(opts.engine),{'auto','general'})); end
        varargout = {ok};
    case 'design'
        varargout = {design_(varargin{1})};
    case 'bnd'
        b = varargin{1};
        varargout = {isstruct(b) && isfield(b,'type') && any(strcmpi(char(b.type),{'line','parabola','wap'})) && ~any(isfield(b,{'v0','brks','g'}))};
    case 'dist'
        [x,cas,c,opts,mode] = varargin{:}; t0 = tic;
        [spec,e,c0] = spec_(cas,c,opts);
        if ~(isnumeric(x) && isreal(x)), error('ltratio:args','ltratio_%s: x must be real.',mode); end
        F = reshape(ltratio_mex('route',[mode '_old'],e,spec{:},double(x),double(c),double(c0),gmethod_(opts)),size(x));   % (the router's old functions: 'cdf', 'pdf', 'icdf' of the MEX file are the formula along parabolas)
        mth = {'auto','line','','','paths'}; mth = mth{gmethod_(opts) + 1};
        varargout = {F,struct('method',mth,'engine','C router','ndouble',NaN,'ncontour',NaN,'ngeneral',NaN,'time',toc(t0))};
    case 'icdf'
        [p,cas,c,opts] = varargin{:};
        [spec,e,c0] = spec_(cas,c,rmf_(opts,'tol'));
        if ~(isnumeric(p) && isreal(p) && all(p(:) > 0 & p(:) < 1)), error('ltratio:args','ltratio_icdf: p must lie in (0,1).'); end
        tol = getf_(opts,'tol',1e-10);
        q = reshape(ltratio_mex('route','icdf_old',e,spec{:},double(p),double(c),double(c0),double(tol),gmethod_(opts)),size(p));
        info = struct('engine','C router');
        if nargout > 1
            ws = warning('off','ltratio:brittle');       % (the regime was named by the quantile search)
            Fq = reshape(ltratio_mex('route','cdf_old',e,spec{:},q,double(c),double(c0)),size(p));
            warning(ws);
            info = struct('F',Fq,'iter',NaN(size(p)),'conv',abs(Fq - p) < 1e-6,'engine','C router');
        end
        varargout = {q,info};
    case 'mom'
        [p,cas,c,opts] = varargin{:};
        [spec,e,c0] = spec_(cas,c,iopts_(opts),'inv');
        if ~(isnumeric(p) && isscalar(p) && p == round(p) && p >= 1), error('ltratio:args','ltratio_mom: p must be a positive integer.'); end
        [m,er] = ltratio_mex('route','mom',e,spec{:},double(p),double(c),double(c0),imethod_(opts),getf_(opts,'tol',NaN),getf_(opts,'verified',0));
        varargout = {m,struct('err',er,'engine','C router')};
    case {'coef','coeficdf','coefpdf'}
        [y,cas,c,opts] = varargin{:};
        [spec,e,c0] = spec_(cas,c,iopts_(opts),'inv');
        im = imethod_(opts); vf = getf_(opts,'verified',0);
        if any(strcmp(op,{'coef','coefpdf'}))
            if ~(isnumeric(y) && isreal(y)), error('ltratio:args','%s: y must be real.',strrep(op,'coef','coef_cdf')); end
            w = 'coefcdf'; if strcmp(op,'coefpdf'), w = 'coefpdf'; end
            [v,er] = ltratio_mex('route',w,e,spec{:},double(y),double(c),double(c0),im,getf_(opts,'tol',NaN),vf);
        else
            if ~(isnumeric(y) && isreal(y) && all(y(:) > 0 & y(:) < 1)), error('ltratio:args','coef_icdf: p must lie in (0,1).'); end
            [v,er] = ltratio_mex('route','coeficdf',e,spec{:},double(y),double(c),double(c0),getf_(opts,'tol',1e-9),im,vf);
        end
        varargout = {reshape(v,size(y)),reshape(er,size(y))};
    case 'coefmom'
        [p,cas,c,opts] = varargin{:};
        [spec,e,c0] = spec_(cas,c,iopts_(opts),'inv');
        [m,er] = ltratio_mex('route','coefmom',e,spec{:},double(p),double(c),double(c0),imethod_(opts),getf_(opts,'tol',NaN));
        varargout = {m,er};
    case 'adfmax'
        [x,cas,c,opts,mode] = varargin{:};
        [spec,e] = spec_(cas,c,opts,'adfmax');
        if ~(isnumeric(x) && isreal(x)), error('ltratio:args','adfmax: x must be real.'); end
        F = reshape(ltratio_mex('route',['adf' mode],e,spec{:},double(x),double(c)),size(x));
        varargout = {F,struct('engine','C router')};
    case 'lincdf'
        [b,a,cas,c,opts] = varargin{:};
        if ~(isnumeric(c) && isscalar(c) && isreal(c) && isfinite(c)), error('ltratio:args','ltratio_lincdf: c must be a finite real scalar.'); end
        if c < -550, error('ltratio:args','ltratio_lincdf: c must be at least -550 (the range in which the programs are checked; the moments fail from about c = -600, the line integral from about c = -650).'); end
        if ~(isnumeric(a) && isscalar(a) && isreal(a)), error('ltratio:args','ltratio_lincdf: a must be a real scalar (NaN: the distribution of V).'); end
        if ~(isnumeric(b) && isreal(b)), error('ltratio:args','ltratio_lincdf: b must be real.'); end
        e = engine_(opts); cb = getf_(opts,'cbar',NaN);
        im = imethod_(opts); io = {im, getf_(opts,'tol',NaN), getf_(opts,'verified',0)};
        if ischar(cas) || isstring(cas)
            cs = upper(char(cas)); if strcmp(cs,'DU'), cs = 'DK'; end
            if ~any(strcmp(cs,{'DK','DG'})), error('ltratio:args','ltratio_lincdf: the case must be DK or DG.'); end
            [P,er] = ltratio_mex('route','lincdf',e,[1 + 3*strcmp(cs,'DG') 0 0],double(b),double(c),double(a),double(cb),io{:});
        else
            % (a design: the router's linear form, the six classical cases by the single inversion of Bao and Kan, the other
            % designs by the general engine)
            S = ltratio_spec(cas,opts); d = design_(S.D); sc = struct('zero',0,'fixed',1,'stationary',2); gls = NaN; if ~isempty(S.gls), gls = S.gls; end
            [P,er] = ltratio_mex('route','lincdf',e,0,d{:},sc.(S.start),S.g0,gls,double(b),double(c),double(a),NaN,io{:});
        end
        varargout = {reshape(P,size(b)),reshape(er,size(b))};
    case 'envelope'
        [c,cas,opts] = varargin{:};
        e = engine_(opts); alpha = getf_(opts,'alpha',0.05);
        if ~(isnumeric(alpha) && isscalar(alpha) && alpha > 0 && alpha < 1), error('ltratio:args','power_envelope: the level opts.alpha must lie in (0, 1).'); end
        if ~(isnumeric(c) && isreal(c)), error('ltratio:args','power_envelope: c must be real.'); end
        if ischar(cas) || isstring(cas)
            cs = upper(char(cas)); if strcmp(cs,'DU'), cs = 'DK'; end
            if ~any(strcmp(cs,{'DK','DG'})), error('ltratio:args','power_envelope: the case must be DK (or DU) or DG.'); end
        else
            cs = '';
            for q = -1:1
                T = dfdet_trend(q); D = cas;
                if isequal(D.br,T.br) && numel(D.C) == 1 && isequal(size(D.C{1}),size(T.C{1})) && isequal(D.C{1},T.C{1}) && ~D.loc && strcmp(D.detrend,'onestep')
                    if q < 1, cs = 'DK'; else, cs = 'DG'; end
                end
            end
        end
        er = NaN(size(c));
        if ~isempty(cs)
            [P,er] = ltratio_mex('route','envelope',e,[1 + 3*strcmp(cs,'DG') 0 0],double(c),double(alpha),imethod_(opts),getf_(opts,'tol',NaN),getf_(opts,'verified',0));
        else
            % (another design: the envelope of the general construction, the point-optimal statistic against cbar = c, in C)
            d = design_(cas);
            P = ltratio_mex('det','ptenvelope',d{:},double(c),double(alpha));
        end
        varargout = {reshape(P,size(c)),reshape(er,size(c))};
    case 'region'
        [bnd,cas,c,opts] = varargin{:};
        if ~(isnumeric(c) && isscalar(c) && isreal(c) && isfinite(c)), error('ltratio:args','ltratio_region: c must be a finite real scalar.'); end
        if c < -550, error('ltratio:args','ltratio_region: c must be at least -550 (the range in which the programs are checked).'); end
        e = engine_(opts);
        if ischar(cas) || isstring(cas)
            if ~strcmpi(cas,'DK'), error('ltratio:args','ltratio_region: the case must be DK (zero start).'); end
            spec = {[1 0 0]};
        else
            spec = spec_(cas,c,opts);
        end
        switch lower(char(bnd.type))
            case 'line', ty = 1; p1 = bnd.a; p2 = bnd.b;
            case 'parabola', ty = 2; p1 = bnd.x; p2 = 0; if isfield(bnd,'c0') && ~isempty(bnd.c0), p2 = bnd.c0; end
            otherwise, ty = 3; p1 = bnd.k; p2 = bnd.omega;
        end
        P = ltratio_mex('route','region',e,spec{:},ty,double(c),double(p1),double(p2));
        varargout = {P,struct('engine','C router')};
    otherwise
        error('ltratio:args','ltratio_croute: unknown operation %s.',op);
end
end

function [spec,e,c0] = spec_(cas,c,opts,what)
% the computation for LTRATIO_MEX('route', ...): a case string (after the checks of LTRATIO_ARGS), or a design that is a
% classical case the classical programs accept, as [model start g0]; another design as 0, br, C, loc, first, start, g0, gls
if nargin < 4, what = ''; end
e = engine_(opts);
oc = rmf_(rmf_(rmf_(opts,'engine'),'start'),'gls');
c0 = getf_(opts,'c0',0); g0 = getf_(opts,'g0',0);
if ischar(cas) || isstring(cas)
    cs = upper(char(cas));
    if isempty(what), ltratio_args(cs,c,rmf_(oc,'method')); end        % (the errors of the MATLAB routines; ADFmax: adfmax_dist checks; the general engine's methods checked by the router)
    if strcmp(what,'inv'), ltratio_args(cs,c,rmf_(oc,'method'),false); end   % (the single inversion: the checks of the C and Julia engines)
    if strcmp(cs,'DG'), spec = {[4 0 0]}; return, end
    if ~(numel(cs) == 2 && any(cs(1) == 'DS') && any(cs(2) == 'KUT')), error('ltratio:args','ltratio: the case must be one of DK, DU, DT, SK, SU, ST, DG.'); end
    st = 0; if cs(1) == 'S', st = 2; elseif g0 ~= 0, st = 1; end
    spec = {[find('KUT' == cs(2)) st g0]};
    return
end
S = ltratio_spec(cas,opts);
sc = struct('zero',0,'fixed',1,'stationary',2);
if ~isempty(S.case) && gmethod_(opts) ~= 4 && ltratio_route('valid',S,c,oc)
    spec = spec_(S.case,c,setfield(oc,'g0',S.g0),'checked'); %#ok<SFLD>
    return
end
d = design_(S.D); gls = NaN; if ~isempty(S.gls), gls = S.gls; end
spec = [{0} d {sc.(S.start), S.g0, gls}];
end

function m = gmethod_(opts)
% the method of the router for the general engine's opts.method: 0 'auto', 1 'line' (the line integral; for a classical
% case the classical one), 4 'paths' (the general engine's inversion on paths)
m = 0; s = 'auto'; if isfield(opts,'method') && ~isempty(opts.method), s = opts.method; end
if (ischar(s) || isstring(s)) && strcmpi(char(s),'line'), m = 1; elseif (ischar(s) || isstring(s)) && strcmpi(char(s),'paths'), m = 4; end
end

function d = design_(D)
% br, the coefficient matrices side by side (padded to a common degree), loc, first
np = numel(D.C); dg = max(cellfun(@(M) size(M,1),D.C)); K = size(D.C{1},2);
C = zeros(dg,K*np);
for j = 1:np, M = D.C{j}; C(1:size(M,1),(j-1)*K+1:j*K) = M; end
if K == 0, C = zeros(1,0); end
d = {double(D.br(:)'), C, double(logical(D.loc)), double(find(strcmp(D.detrend,{'onestep','first','weighted'})) - 1)};
end

function o = detopts_(S,c0)
% [c0 start g0 gls verified] of the general engine of the MEX file
sc = struct('zero',0,'fixed',1,'stationary',2); gls = NaN; if ~isempty(S.gls), gls = S.gls; end
o = [c0 sc.(S.start) S.g0 gls 0];
end

function e = engine_(opts)
e = 0;
if isfield(opts,'engine') && ~isempty(opts.engine) && strcmpi(char(opts.engine),'general'), e = 2; end
if isfield(opts,'engine') && ~isempty(opts.engine) && strcmpi(char(opts.engine),'classical'), e = 1; end
end

function m = imethod_(opts)
% opts.method of the routines with the devices of Bao and Kan as the C router's code (dfl_inv_opts): 0 'auto', 5
% 'inversion' or 'jets', 6 'engine', 1..3 the representations of the t-ratio ('single' or 'line', 'double' or
% 'conditional', 'contour'); -1 another
m = 0; if ~isfield(opts,'method') || isempty(opts.method), return, end
if ~(ischar(opts.method) || isstring(opts.method)), m = -1; return, end
switch lower(char(opts.method))
    case 'auto', m = 0;
    case {'inversion','jets'}, m = 5;
    case 'engine', m = 6;
    case {'single','line'}, m = 1;
    case {'double','conditional'}, m = 2;
    case 'contour', m = 3;
    otherwise, m = -1;
end
end

function o = iopts_(opts)
% the options without those of the single inversion (for the checks of the classical programs in spec_)
o = rmf_(rmf_(rmf_(opts,'tol'),'method'),'verified');
end

function o = rmf_(o,f)
if isfield(o,f), o = rmfield(o,f); end
end

function v = getf_(o,f,d)
if isfield(o,f) && ~isempty(o.(f)), v = double(o.(f)); else, v = d; end
end
