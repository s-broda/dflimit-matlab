function varargout = dfdet_tree(op,varargin)
%DFDET_TREE  The transform at imaginary arguments by blocks of regimes that are merged beforehand.
%
%   The two sweeps of DFDET_STEP visit every regime at every t.  Here the
%   regimes are merged once per law into blocks, and one evaluation at t
%   visits about sqrt(2 |t|/32) blocks, whatever the number of regimes; a law
%   without regimes is one regime cut into equal pieces.
%
%   On a block [a, b] of regimes let Phi(r,u) be the transfer matrix of
%   u' = [c omega^2; -2t -c] u from u to r.  The block enters the transform
%   through M = Phi(b,a), R_i = int g_i(r) Phi_1.(r,a) dr, V_i = int g_i(r)
%   Phi(b,r) e_2 dr and L_ji = int int_{r < u} g_j(u) g_i(r) Phi_12(u,r) dr du
%   (g_i the trend functions, all integrals over the block), together the
%   matrix E = [M V; R L] of order 2 + p.  A block 1 followed by a block 2 is
%   the block
%      E = [M_2; R_2] [M_1 V_1] + [0 V_2; R_1 L_1 + L_2].                 (*)
%   Every entry is an entire function of t with real Taylor coefficients, of
%   the size x^k/(2k)! with x = 2 |t| (int omega^2)(b - a), so that for
%   x <= 32 some nineteen coefficients give it to rounding.  The coefficients
%   of one regime are closed forms (LEAVES), those of a block follow from (*)
%   by multiplication of polynomials (MERGE), level by level; no quadrature
%   and no exponential.  A block carries the |t| up to which it may be used,
%   x <= 32 and int |c| <= 4 (16 and 1 above the unit root); an evaluation
%   takes the largest blocks that its t allows.  Blocks end at the jumps of the trend functions, whose J(a)
%   are functionals.
%
%   The evaluation is that of the two sweeps with blocks for sub-steps: Psi
%   backward and F forward, with T_i = R_i Psi(a), F_i = R_i F(a) (Psi and F
%   the vectors of the solutions at the left end of the block) and the running
%   sum H_i of the F_i,
%      W Cov{z_i,z_j} = sum over blocks {T_i (H_j + F_j) + T_j H_i} - W L_ji.
%   At t = i tau a polynomial with real coefficients is two real polynomials
%   in tau^2, and all values of t of a call are taken together: the values of
%   the blocks are one matrix product, the sweeps loops over the blocks, the
%   linear algebra at the end an elimination on all t at once.
%
%   T = DFDET_TREE('model',D,c,Mo,gls,tol): the blocks of the law whose model is
%   Mo (DFDET_STARTMODEL, or DFDET_VOL, DFDET_STEP with regimes), c the local
%   alternative (used without regimes), for the arguments t = i z^2 up to the
%   z where the transform falls below tol.
%   [lD,C,N,cf] = DFDET_TREE('eval',T,tau): log D_V(t) and the coefficients C (a
%   column a value of tau) of D(s,t)/D_V(t) in s at t = i tau; with a fixed
%   start cf and the coefficients N of the start's part, E1(s) = s N(s)/P(s)
%   (DFDET_FIXE1), P the polynomial of C.
%   mu = DFDET_TREE('roots',C): the reciprocal roots of the polynomials of C.
%
%   DFDET_PAR takes its grid from here; LTRATIO_SWITCH('fast',false) returns
%   to one evaluation of DFDET_MGF a node.
%
%   See also DFDET_STEP, DFDET_PAR, DFDET_MGF, LTRATIO_SWITCH.
switch op
    case 'model', varargout = {tree_model(varargin{:})};
    case 'eval', [a,b,c,d] = tree_eval(varargin{:}); varargout = {a,b,c,d};
    case 'roots', varargout = {tree_roots(varargin{:})};
    otherwise, error('dfdet:args','dfdet_tree: unknown operation %s.',op);
end
end

function [X,CM,DEL,DMAX] = consts(up)
% the largest 2 |t| (int omega^2)(length) and int |c| of a block, the size of the first term left out of its series, the
% largest degree.  Where a c is above zero (up) the blocks are shorter: there E[.] carries e^{c h} with a transform of the size
% e^{-c h}, and a longer block loses the digits between (a cubic trend, c = 3.6, g0 = 2.4: F off by 9e-10 at (32, 4))
X = 32; CM = 4; DEL = 1e-17; DMAX = 40;
if nargin > 0 && up, X = 16; CM = 1; end
end

% ---------------------------------------------------------------------------------------------------- the blocks ------
function T = tree_model(D,c,Mo,gls,tol)
M = []; regs = isfield(Mo,'vm');
if regs
    if isfield(Mo,'step'), M = Mo; else, V = struct('lam',Mo.lam,'om',Mo.om); cr = Mo.cr; end
else
    V = struct('lam',[0 1],'om',1); cr = c;
end
if strcmp(Mo.start,'fixed')
    Mi = Mo; if regs, Mi = dfdet_startmodel(D,-1,'fixed',Mo.g0,gls); end
    den = Mi.cq ~= 0 || any(Mi.bq ~= 0);                          % (the start in the denominator: DFDET_GLS)
    if den, M = dfdet_step('model',D,V,cr,'zero',gls,Mi.P); else, M = dfdet_step('model',D,V,cr,'zero',gls); end
    M.start = 'fixed'; M.g0 = Mi.g0; M.yb = Mi.yb; M.bq = Mi.bq(:); M.cq = Mi.cq;
elseif isempty(M)
    M = dfdet_step('model',D,V,cr,Mo.start,gls);
end
T = tree_build(M,zcap(M,tol)^2);
end

function z = zcap(M,tol)
% a z up to which the transform at i z^2 is needed at most: |D| about exp(sum l (Re theta + c)), so |D|^{-1/2} < tol from
% sum l (Re theta + c) = 2 log(1/tol) on; a margin for the factors that are not exponential (about |theta| a trend function)
lev = 2*log(1/tol) + 8 + 5*M.P.p; zs = 8*1.2.^(0:39);
c = M.c(:).'; o2 = M.om2(:).'; len = M.L(:);
if all(c == c(1)) && all(o2 == o2(1)), c = c(1); o2 = o2(1); len = sum(len); end
t2 = (2*zs(:).^2)*o2;
s = (sqrt((sqrt(c.^4 + t2.^2) + c.^2)/2) + c)*len;
k = find(s >= lev,1); if isempty(k), k = numel(zs); end
z = zs(k);
end

function T = tree_build(M,tcap)
up = any(M.c > 0); [X,CM,DEL,DMAX] = consts(up);
% the leaves: the regimes, cut where one is too long for a block
ns = max(1,max(ceil(M.L.*sqrt(2*tcap*M.om2/X)),ceil(abs(M.c).*M.L/CM)));
n = sum(ns); first = cumsum([1 ns(1:end-1)]);
if n == numel(ns)
    h = M.L; om2 = M.om2; c = M.c; pc = M.pc; r0 = M.r0; jx = M.jidx;
else
    ir = repelem(1:numel(ns),ns); h = M.L(ir)./ns(ir); om2 = M.om2(ir); c = M.c(ir); pc = M.pc(ir);
    r0 = M.r0(ir) + ((1:n) - first(ir)).*h; jx = zeros(1,n); jx(first) = M.jidx;
end
% the levels: blocks of two neighbours of the level before within a stretch between two jumps (the last of an odd
% number is carried up); of a level the largest |t| of each block (0: not to be used), its left leaf and the coefficients
% (degree + 1) x (2 + p)^2 x blocks
V = om2.*h; H = h; Ca = abs(c).*h; lf = 1:n; sid = cumsum(jx > 0); sid = sid - sid(1) + 1; tn = zeros(1,0); d = 0;
lev = struct('E',{},'tn',{},'Vh',{},'lf',{},'ch',{});
ch = zeros(2,0); E = [];
while true
    Vh = V.*H; tn = min(tcap,X*(1 + 1e-9)./(2*Vh)); tn(Ca > CM*(1 + 1e-9)) = 0;
    if ~any(tn > 0), break, end
    d0 = d; d = tdeg(max(2*tn.*Vh),DEL,DMAX);
    if isempty(lev), E = leaves(M.P,h,om2,c,pc,r0,d); else, E = merge(E,ch,d0,d); end
    lev(end+1) = struct('E',E,'tn',tn,'Vh',Vh,'lf',lf,'ch',ch); %#ok<AGROW>
    m = numel(V); if m == max(sid), break, end
    pos = (1:m) - cummax([1, (2:m).*(diff(sid) > 0)]);           % (the place of a block in its stretch, from 0)
    a = find(mod(pos,2) == 0); b = a + 1; b(b > m) = 1; two = a < m & sid(b) == sid(a); b(~two) = 0;
    ch = [a; b]; bb = b(two);
    Va = V(a); Ha = H(a); Cc = Ca(a);
    Va(two) = Va(two) + V(bb); Ha(two) = Ha(two) + H(bb); Cc(two) = Cc(two) + Ca(bb);
    V = Va; H = Ha; Ca = Cc; lf = lf(a); sid = sid(a);
end
cn = M.c(end);
T = struct('M',M,'tcap',tcap,'lev',lev,'n',n,'jx',jx,'cn',cn,'up',up);
end

function d = tdeg(x,del,dmax)
% the degree at which the Taylor series of a block with 2 |t| (int omega^2)(length) = x is cut: x^d/(2d + 1)! <= del
d = 1; a = x/6;
while a > del && d < dmax, d = d + 1; a = a*x/((2*d)*(2*d + 1)); end
end

function E = leaves(P,h,om2,c,pc,r0,d)
% the coefficients of the powers t^k, k <= d, of the regimes (closed forms): with x = r/h, y = -2 omega^2 h^2, C =
% cosh(theta r) = sum_e (theta h)^e x^e/e! and S = sinh(theta r)/theta over even e, (theta h)^{2m} = {(c h)^2 + y t}^m; the
% integrals against x^a are int_0^1 x^a x^e = 1/(e + a + 1), int_0^1 x^a (1 - x)^e/e! = a!/(e + a + 1)! and
% int_0^1 u^b int_0^u x^a (u - x)^{e+1}/(e + 1)! dx du = a!/{(e + a + 2)! (e + a + b + 3)}
n = numel(h); p = P.p; q = 2 + p; K = d + 1;
E = zeros(K,q,q,n);
sh = @(x) reshape(x,1,1,1,n);
ch = c.*h; ga = ch.^2;
if all(abs(ga - ga(1)) <= 1e-13*ga(1)), ga = ga(1); end          % (regimes of equal length have it equal to rounding only)
ng = 1; for j = 1:numel(P.g), ng = max(ng,size(P.g{j},1)); end
TB = tables(ng,K); gp = ga.^((0:22)'); nu = numel(ga);
yk = reshape((-2*om2.*h.*h).^((0:d)'),K,1,1,n);
Cc = reshape(TB.C*gp,K,1,1,nu); Sc = reshape(TB.S*gp,K,1,1,nu);
E(:,1,1,:) = yk.*(Cc + sh(ch).*Sc); E(:,2,2,:) = yk.*(Cc - sh(ch).*Sc);
E(:,1,2,:) = sh(om2.*h).*yk.*Sc;
E21 = -2*sh(h).*yk.*Sc; E(2:K,2,1,:) = E21(1:K-1,:,:,:);
if p == 0, return, end
% the trend functions on the leaf in powers of (r - r0)/h: the Taylor shift to r0 (repeated Horner), then the scale
qc = zeros(ng,p,n);
for j = 1:numel(P.g)
    s = find(pc == j); if isempty(s), continue, end
    G = P.g{j}; m = size(G,1); dx = reshape(r0(s) - P.off(j),1,1,[]); Q = repmat(G,1,1,numel(s));
    for a = 1:m-1, for b = m-1:-1:a, Q(b,:,:) = Q(b,:,:) + dx.*Q(b+1,:,:); end, end
    qc(1:m,:,s) = Q;
end
qc = qc.*reshape(h.^((0:ng-1)'),ng,1,n);
R1 = zeros(K,p,1,n); R2 = R1; V1 = zeros(K,1,p,n); V2 = V1; Lm = zeros(K,p,p,n);
for a = 1:ng
    ia = (a - 1)*K + (1:K);
    mC = reshape(TB.mC(ia,:)*gp,K,1,1,nu); mS = reshape(TB.mS(ia,:)*gp,K,1,1,nu);
    vC = reshape(TB.vC(ia,:)*gp,K,1,1,nu); vS = reshape(TB.vS(ia,:)*gp,K,1,1,nu);
    gr = reshape(qc(a,:,:),1,p,1,n); gc = reshape(qc(a,:,:),1,1,p,n);
    R1 = R1 + gr.*(mC + sh(ch).*mS); R2 = R2 + gr.*mS;
    V1 = V1 + gc.*vS; V2 = V2 + gc.*(vC - sh(ch).*vS);
    if nu == 1, continue, end
    for b = 1:ng
        ib = ((a - 1)*ng + b - 1)*K + (1:K);
        Lm = Lm + reshape(TB.w(ib,:)*gp,K,1,1,nu).*reshape(qc(b,:,:),1,p,1,n).*gc;
    end
end
if nu == 1                                                       % (one c h: the sum over the pairs of powers as two matrix products)
    Z = reshape(permute(reshape(TB.w*gp,K,ng,ng),[1 3 2]),K*ng,ng)*reshape(qc,ng,p*n); Z = reshape(Z,K,ng,p,n);
    for l = 1:n, Lm(:,:,:,l) = reshape(reshape(permute(Z(:,:,:,l),[1 3 2]),K*p,ng)*qc(:,:,l),K,p,p); end
end
f1 = sh(h).*yk; f2 = sh(om2.*h.*h).*yk; f3 = sh(om2.*h.^3).*yk;
E(:,3:q,1,:) = f1.*R1; E(:,3:q,2,:) = f2.*R2;
E(:,1,3:q,:) = f2.*V1; E(:,2,3:q,:) = f1.*V2; E(:,3:q,3:q,:) = f3.*Lm;
end

function TB = tables(ng,K)
% the numbers of LEAVES that multiply (c h)^{2j}, j = 0..22, for the powers t^k, k < K, and the powers a, b < ng of x
persistent S NG KK
if ~isempty(S) && ng == NG && K <= KK
    TB = S; if K == KK, return, end
    pick = @(X,m) X(reshape((1:K)' + KK*(0:m-1),[],1),:);
    TB = struct('C',S.C(1:K,:),'S',S.S(1:K,:),'mC',pick(S.mC,ng),'mS',pick(S.mS,ng),'vC',pick(S.vC,ng),'vS',pick(S.vS,ng),'w',pick(S.w,ng^2));
    return
end
fac = [cumprod([1 1:170]) inf(1,200)]; f = @(m) reshape(fac(m + 1),size(m));
[k,j] = ndgrid(0:K-1,0:22); e = 2*(k + j); B = f(k + j)./(f(k).*f(j));
S = struct('C',B./f(e),'S',B./f(e + 1),'mC',[],'mS',[],'vC',[],'vS',[],'w',[]);
for a = 0:ng-1
    S.mC = [S.mC; B./f(e)./(e + a + 1)]; S.mS = [S.mS; B./f(e + 1)./(e + a + 2)];
    S.vC = [S.vC; B*f(a)./f(e + a + 1)]; S.vS = [S.vS; B*f(a)./f(e + a + 2)];
    for b = 0:ng-1, S.w = [S.w; B*f(a)./f(e + a + 2)./(e + a + b + 3)]; end
end
NG = ng; KK = K; TB = S;
end

function E = merge(E0,ch,d0,d)
% the blocks of the pairs ch of blocks of the level before (0: carried up), by (*): the product of the polynomials of
% [M_2; R_2] (degree d0) and [M_1 V_1], a matrix product a pair, cut at the degree d
persistent PM
if isempty(PM), PM = ~isempty(which('pagemtimes')); end
q = size(E0,2); m = size(ch,2); K0 = d0 + 1; K = d + 1;
E = zeros(K,q,q,m); kk = 1:min(K,K0);
one = find(ch(2,:) == 0); if ~isempty(one), E(kk,:,:,one) = E0(kk,:,:,ch(1,one)); end
two = find(ch(2,:) > 0); m2 = numel(two); if m2 == 0, return, end
A = E0(:,:,:,ch(1,two)); B = E0(:,:,:,ch(2,two));
% the block Toeplitz matrix of [M_2; R_2]: rows (k, i), columns (k_1, h), the coefficient k - k_1 (else a zero)
Z = reshape(B(:,:,1:2,:),K0*q*2,m2); Z(end+1,:) = 0;
[k,i,k1,hh] = ndgrid(0:d,1:q,0:d0,1:2); dk = k - k1; ix = dk + 1 + K0*((i - 1) + q*(hh - 1)); ix(dk < 0 | dk > d0) = K0*q*2 + 1;
Z = reshape(Z(ix(:),:),K*q,K0*2,m2);
Y = reshape(A(:,1:2,:,:),K0*2,q,m2);
if PM
    G = pagemtimes(Z,Y);
else
    G = zeros(K*q,q,m2); for r = 1:m2, G(:,:,r) = Z(:,:,r)*Y(:,:,r); end
end
G = reshape(G,K,q,q,m2);
if q > 2
    G(kk,3:q,:,:) = G(kk,3:q,:,:) + A(kk,3:q,:,:);
    G(kk,:,3:q,:) = G(kk,:,3:q,:) + B(kk,:,3:q,:);
end
E(:,:,:,two) = G;
end

% ------------------------------------------------------------------------------------------------ the evaluation ------
function [lD,C,N,cf] = tree_eval(T,tau)
% all values of tau together, in groups of similar size where that spares blocks
tau = tau(:); nt = numel(tau); M = T.M; r = M.r;
if max(abs(tau)) > T.tcap, T = tree_build(M,1.5*max(abs(tau))); end
lD = complex(zeros(1,nt)); C = complex(zeros(r + 1,nt)); N = complex(zeros(r,nt)); cf = lD;
[ts,ix] = sort(abs(tau)); i2 = nt;
while i2 > 0
    i1 = find(ts >= ts(i2)/9,1); if i2 - i1 < 47, i1 = max(1,min(i1,i2 - 47)); end
    k = ix(i1:i2);
    [lD(k),C(:,k),N(:,k),cf(k)] = eval1(T,tau(k));
    i2 = i1 - 1;
end
end

function [lD,C,N,cf] = eval1(T,tau)
[~,~,DEL,DMAX] = consts();
M = T.M; P = M.P; p = P.p; q = 2 + p; nt = numel(tau); tm = max(abs(tau)); nj = P.nj; iz = 1 + nj + (1:p); Nn = M.N; r = M.r;
% the largest blocks that serve |t| = tm, their values at all t (lanes x (2 + p)^2 x blocks), in their order
x = -tau.^2; B = cell(1,0); lf = zeros(1,0); cov = false(1,numel(T.lev(end).tn));
for l = numel(T.lev):-1:1
    Lv = T.lev(l);
    s = ~cov & tm <= Lv.tn*(1 + 1e-12);
    if any(s)
        d = min(size(Lv.E,1) - 1,tdeg(2*tm*max(Lv.Vh(s)),DEL,DMAX));
        E = Lv.E(:,:,:,s); m = nnz(s);
        ke = 0:2:d; ko = 1:2:d;
        re = x.^(ke/2)*reshape(E(ke+1,:,:,:),numel(ke),[]); im_ = (tau.*x.^((ko - 1)/2))*reshape(E(ko+1,:,:,:),numel(ko),[]);
        B{end+1} = reshape(complex(re,im_),nt,q*q,m); lf = [lf Lv.lf(s)]; %#ok<AGROW>
    end
    if l > 1
        c1 = false(1,numel(T.lev(l-1).tn)); cs = cov | s; c1(Lv.ch(1,cs)) = true; b = Lv.ch(2,cs); c1(b(b > 0)) = true; cov = c1;
    end
end
if ~all(cov | s), error('dfdet:tree','dfdet_tree: |t| = %g is beyond the range of the blocks.',tm); end
if numel(B) == 1, B = B{1}; else, B = cat(3,B{:}); end
[lf,o] = sort(lf); if ~isequal(o,1:numel(o)), B = B(:,:,o); end
K = numel(lf); jx = T.jx(lf);                                   % (the jump at the left end of each block)
M11 = reshape(B(:,1,:),nt,K); M21 = reshape(B(:,2,:),nt,K); M12 = reshape(B(:,1+q,:),nt,K); M22 = reshape(B(:,2+q,:),nt,K);
% (the terminal value of the two sweeps; above the unit root one that vanishes with t, like |t|/c: with the other one W grows
% like e^c where D_V is e^{-c} + |t| e^c/(2 c^2), and the determinant of M_0 lost the digits of e^{2c}, 1e-7 at c = 10; with
% none the covariances grow like e^{2c})
if T.cn > 0, b1 = -(1 + 0.5i)*2*abs(tau)./(T.cn + sqrt(T.cn^2 + 2*abs(tau))); else, b1 = -(1 + 0.5i)*(T.cn + sqrt(complex(T.cn^2,-2*tau))); end
% backward: u(a) = M^{-1} u(b), M^{-1} = [M22 -M12; -M21 M11], a new scale every eighth block
p1 = complex(zeros(nt,K)); p2 = p1; ls = zeros(nt,K);
a = complex(ones(nt,1)); b = b1; sc = zeros(nt,1);
for k = K:-1:1
    an = M22(:,k).*a - M12(:,k).*b; b = M11(:,k).*b - M21(:,k).*a; a = an;
    if mod(k,8) == 1, f = max(abs(a),abs(b)); sc = sc + log(f); a = a./f; b = b./f; end
    p1(:,k) = a; p2(:,k) = b; ls(:,k) = sc;
end
L0 = ls(:,1); W = p1(:,1) - M.v0*p2(:,1); iW = 1./W;            % (the Wronskian is e^{L0} W)
% forward
f1 = p1; f2 = p1; as = ls; sf = ones(nt,K);
a = complex(M.v0*ones(nt,1)); b = complex(ones(nt,1)); sc = zeros(nt,1);
for k = 1:K
    f1(:,k) = a; f2(:,k) = b; as(:,k) = sc;
    an = M11(:,k).*a + M12(:,k).*b; b = M21(:,k).*a + M22(:,k).*b; a = an;
    if mod(k,8) == 0, f = max(abs(a),abs(b)); sc = sc + log(f); f = 1./f; a = a.*f; b = b.*f; sf(:,k) = f; end
end
S = complex(zeros(nt,Nn,Nn));
fac = exp(as + ls - L0).*iW;                                    % (e^{scales}/W, lanes x blocks)
stat = strcmp(M.start,'stationary'); fix = strcmp(M.start,'fixed');
lin = fix && (M.cq ~= 0 || any(M.bq ~= 0));                     % (a fixed start in the denominator)
if p > 0
    R1 = B(:,3:q,:); R2 = B(:,q+3:2*q,:); s3 = @(v) reshape(v,nt,1,K);
    Tr = R1.*s3(p1) + R2.*s3(p2); Fr = R1.*s3(f1) + R2.*s3(f2);
    Hr = complex(zeros(nt,p,K)); H = complex(zeros(nt,p));
    for k = 1:K
        Hr(:,:,k) = H; H = H + Fr(:,:,k); if mod(k,8) == 0, H = H.*sf(:,k); end
    end
    Tf = Tr.*s3(fac); HF = Hr + Fr;
    ic = 2 + (1:p);
    for i = 1:p
        for j = i:p
            v = sum(reshape(Tf(:,i,:).*HF(:,j,:) + Tf(:,j,:).*Hr(:,i,:) - B(:,ic(j) + q*(ic(i) - 1),:),nt,K),2);
            S(:,iz(i),iz(j)) = v; S(:,iz(j),iz(i)) = v;
        end
    end
end
% the point functionals: J(0) with a normal start, J at the jumps, with the earlier ones, themselves and z
kp = find(jx > 0); ip = 1 + jx(kp); if stat, kp = [1 kp]; ip = [Nn ip]; end
eN = exp(sc - L0).*iW;
for m = 1:numel(kp)
    k = kp(m); ps = p1(:,k).*iW;
    for g = 1:m
        v = exp(as(:,kp(g)) + ls(:,k) - L0).*f1(:,kp(g)).*ps; S(:,ip(g),ip(m)) = v; S(:,ip(m),ip(g)) = v;
    end
    if p > 0
        g = k:K; w = exp(as(:,k) + ls(:,g) - L0).*(iW.*f1(:,k));
        v = fac(:,k).*p1(:,k).*Hr(:,:,k) + sum(Tr(:,:,g).*reshape(w,nt,1,numel(g)),3);
        S(:,ip(m),iz) = v; S(:,iz,ip(m)) = v;
    end
    v = exp(as(:,k) - L0).*f1(:,k).*iW; S(:,1,ip(m)) = v; S(:,ip(m),1) = v;
end
S(:,1,1) = eN.*a;
if p > 0, v = eN.*H; S(:,1,iz) = v; S(:,iz,1) = v; end
% a fixed start: the mean of the functionals under the tilt per unit of J(0)
mn = complex(zeros(nt,Nn,0));
if fix
    ip1 = 1./p1(:,1); mn = complex(zeros(nt,Nn)); mn(:,1) = exp(-L0).*ip1; e = exp(ls - L0).*ip1;
    for k = find(jx > 0), mn(:,1 + jx(k)) = e(:,k).*p1(:,k); end
    if p > 0, mn(:,iz) = sum(Tr.*reshape(e,nt,1,K),3); end
end
% M_0' = I - 2 t Sigma B + b_1 Sigma E_11, Gauss without row exchanges on all t; H = 2 Dv L' M_0'^{-1} Sigma L
t = 1i*tau; Sr = reshape(S,nt*Nn,Nn);
A = -2*t.*reshape(Sr*M.B,nt,Nn,Nn); A(:,:,1) = A(:,:,1) + b1.*S(:,:,1);
for i = 1:Nn, A(:,i,i) = A(:,i,i) + 1; end
Y = cat(3,reshape(Sr*M.Lx,nt,Nn,r),mn); if lin, Y = cat(3,Y,reshape(Sr*M.bq,nt,Nn)); end
A0 = A; Y0 = Y;
dt = complex(ones(nt,1)); bad = false(nt,1);
for k = 1:Nn
    pv = A(:,k,k); dt = dt.*pv; i = k+1:Nn;
    if ~isempty(i)
        bad = bad | ~(abs(pv).^2 > 1e-3*max(abs(A(:,i,k)).^2,[],2));
        f = A(:,i,k)./pv; A(:,i,i) = A(:,i,i) - f.*A(:,k,i); Y(:,i,:) = Y(:,i,:) - f.*Y(:,k,:);
    end
end
for k = Nn:-1:1
    i = k+1:Nn; v = Y(:,k,:); if ~isempty(i), v = v - sum(reshape(A(:,k,i),nt,1,1,[]).*permute(Y(:,i,:),[1 4 3 2]),4); end
    Y(:,k,:) = v./A(:,k,k);
end
for l = find(bad).'                                             % (a small pivot: with row exchanges)
    Al = reshape(A0(l,:,:),Nn,Nn); dt(l) = det(Al); Y(l,:,:) = Al\reshape(Y0(l,:,:),Nn,[]);
end
lD = (L0 + log(W) + M.C1 + log(dt)).';
Hh = complex(zeros(nt,r,r));
for j = 1:r, Hh(:,:,j) = Y(:,:,j)*(2*M.Lx.*M.Dv(:).'); end
C = ccoef(Hh,nt,r);
N = complex(zeros(r,nt)); cf = complex(zeros(1,nt));
if fix
    % cf = phi(0)/2 + m' M_0^{-1} (t B - b_1/2 E_11) m, and N(s) = w' Dv adj(I - s H') w, w = L' (M_0'^{-1} m + yb), by
    % FIXNUM.  With the start in the denominator (GLS detrending) V has J(0) b' (ell + J(0)
    % y) + J(0)^2 cq more, b = M.bq, y = M.yb: t b/2 in the right-hand side of cf, then t (cq + b' y + b' m/2 + h' (t (B m + b/2) -
    % b_1/2 E_11 m)) with h = M_0'^{-1} Sigma b, and t h in w
    g = Y(:,:,r+1);
    cf = p2(:,1).*ip1/2 + sum(g.*(t.*(mn*M.B)),2) - b1/2.*g(:,1).*mn(:,1);
    if lin
        h = Y(:,:,r+2); bh = M.bq.'/2;
        cf = cf + t.*(g*bh.') + t.*(M.cq + M.bq.'*M.yb(:) + mn*bh.' + sum(h.*(t.*(mn*M.B + bh)),2) - b1/2.*h(:,1).*mn(:,1));
        g = g + t.*h;
    end
    cf = cf.';
    if r > 0, [N,C] = fixnum(Hh,(g + M.yb(:).')*M.Lx,M.Dv(:).',C,T.up); end
end
C = reshape(C,r + 1,nt);
end

function q = adjform(H,x,y,C)
% the coefficients (a column a lane) of x' adj(I - s A) y, A' = H(l,:,:), from those of det(I - s A) in C and a second determinant,
%    det(I - s (A - kap y x')) = det(I - s A) + kap s x' adj(I - s A) y,
% kap such that the two matrices are of one size.  (The recursion v_k = A v_{k-1} + C_k y of before loses digits with every step:
% a fixed start with twelve trend functions or more had its density off by 1e-9 to 1e-6.)
[nt,n,~] = size(H); q = complex(zeros(n,nt));
a = max(reshape(abs(H).^2,nt,[]),[],2); ax = max(abs(x).^2,[],2); ay = max(abs(y).^2,[],2);
s = n > 1 & a > 0 & ax > 0 & ay > 0; z = find(~s); q(1,z) = sum(x(z,:).*y(z,:),2).';
if ~any(s), return, end
kap = sqrt(a(s)./(ax(s).*ay(s)));
D = ccoef(H(s,:,:) - x(s,:).*reshape(kap.*y(s,:),[],1,n),nnz(s),n);
q(:,s) = (D(2:n+1,:) - C(2:n+1,s))./kap.';
end

function [N,C] = fixnum(H,w,Dv,C,up)
% N(s) = (Dv w)' adj(I - s A) w, A' = H(l,:,:), a column a lane: ADJFORM on the whole matrix, but above the unit root (up), where one
% eigenvalue mu of A is far above the others (it grows like e^{2c}), with that one split off: the recursion of before multiplied by A
% r - 1 times and kept nothing of the leading coefficients, which the integrand needs at a large s (a level and a trend with a
% break, c = 9, g0 = 6: exp(g0^2 s N/P) overflowed).  The eigenvector z (largest component one) by iteration, and with S = [1 0; z_2 I]
%    S^{-1} A S = [mu b'; 0 A_2],  det(I - s A) = (1 - s mu) P_2(s),  N = x_1 y_1 P_2 + s x_1 b' v(s) + (1 - s mu) x_2' v(s),
% x = S' Dv w, y = S^{-1} w, v(s) = adj(I - s A_2) y_2.  Where the iteration does not settle no eigenvalue is far above the others,
% and the whole matrix loses nothing.  C is det(I - s A), replaced in the lanes that split
[nt,r] = size(w); N = complex(zeros(r,nt)); x = w.*Dv; y = w; d = false(nt,1); z = complex(ones(nt,r)); pv = ones(nt,1);
if up && r > 1
    act = true(nt,1);
    for it = 1:24
        j = find(act); if isempty(j), break, end
        u = reshape(sum(H(j,:,:).*z(j,:),2),numel(j),r); [~,q] = max(abs(u),[],2); uq = u((1:numel(j)).' + numel(j)*(q - 1));
        u = u./uq; e = max(abs(u - z(j,:)),[],2); z(j,:) = u; pv(j) = q; d(j) = e <= 1e-15; act(j) = ~(d(j) | uq == 0);
    end
end
j = find(~d); if ~isempty(j), N(:,j) = adjform(H(j,:,:),x(j,:),y(j,:),C(:,j)); end
j = find(d); if isempty(j), return, end
H = H(j,:,:); x = x(j,:); y = y(j,:); z = z(j,:); pv = pv(j); m = numel(j); n = r - 1;
for q = 2:r                                                      % (the largest component first)
    s = pv == q; if ~any(s), continue, end
    a = H(s,1,:); H(s,1,:) = H(s,q,:); H(s,q,:) = a; a = H(s,:,1); H(s,:,1) = H(s,:,q); H(s,:,q) = a;
    a = z(s,1); z(s,1) = z(s,q); z(s,q) = a; a = x(s,1); x(s,1) = x(s,q); x(s,q) = a; a = y(s,1); y(s,1) = y(s,q); y(s,q) = a;
end
mu = sum(H(:,:,1).*z,2).'; z2 = z(:,2:r); i = 2:r;
x1 = (x(:,1) + sum(z2.*x(:,i),2)).'; y2 = y(:,i) - z2.*y(:,1); b = H(:,i,1); H2 = H(:,i,i) - b.*reshape(z2,m,1,n);
c = ccoef(H2,m,n); O = zeros(1,m); C(:,j) = [c; O] - mu.*[O; c];
v = adjform(H2,b,y2,c); a = adjform(H2,x(:,i),y2,c);
N(:,j) = (x1.*y(:,1).').*c + x1.*[O; v] + [a; O] - mu.*[O; a];
end

function C = ccoef(H,nt,r)
% the coefficients of det(I - s H) in s (a column a lane): closed forms up to order 2, else H to Hessenberg form by
% elimination with pivoting, then the recursion for its leading characteristic polynomials
C = complex(zeros(r + 1,nt)); C(1,:) = 1;
if r == 0, return, end
if r == 1, C(2,:) = -H(:).'; return, end
if r == 2
    C(2,:) = -(H(:,1,1) + H(:,2,2)).'; C(3,:) = (H(:,1,1).*H(:,2,2) - H(:,1,2).*H(:,2,1)).'; return
end
for k = 1:r-2
    [am,pv] = max(abs(H(:,k+1:r,k)),[],2); pv = pv + k;
    for v = k+2:r
        s = pv == v; if ~any(s), continue, end
        x = H(s,k+1,:); H(s,k+1,:) = H(s,v,:); H(s,v,:) = x;
        x = H(s,:,k+1); H(s,:,k+1) = H(s,:,v); H(s,:,v) = x;
    end
    i = k+2:r; pk = H(:,k+1,k); pk(am == 0) = 1;
    f = H(:,i,k)./pk;
    H(:,i,k:r) = H(:,i,k:r) - f.*H(:,k+1,k:r);
    H(:,:,k+1) = H(:,:,k+1) + reshape(sum(H(:,:,i).*reshape(f,nt,1,numel(i)),3),nt,r);
end
% q_i(s) = det(I - s H_i): q_i = (1 - s h_ii) q_{i-1} - sum_m s^{m+1} h_{i-m,i} (prod of m subdiagonals) q_{i-m-1}
Q = complex(zeros(nt,r + 1,r + 1)); Q(:,1,1) = 1;
for i = 1:r
    Q(:,:,i+1) = Q(:,:,i); Q(:,2:i+1,i+1) = Q(:,2:i+1,i+1) - H(:,i,i).*Q(:,1:i,i);
    sb = ones(nt,1);
    for m = 1:i-1
        sb = sb.*H(:,i-m+1,i-m); k = 0:i-m-1;
        Q(:,k+m+2,i+1) = Q(:,k+m+2,i+1) - H(:,i-m,i).*sb.*Q(:,k+1,i-m);
    end
end
C = Q(:,:,r+1).';
end

function mu = tree_roots(C)
% the reciprocal roots of the polynomials of the columns of C: the eigenvalues of the companion matrix of x^r + C_1 x^{r-1} + ...
r = size(C,1) - 1; mu = complex(zeros(r,size(C,2)));
for l = 1:size(C,2)
    K = complex(zeros(r)); if r > 0, K(1,:) = -C(2:end,l).'; K(2:r+1:end-r) = 1; mu(:,l) = eig(K); end
end
end
