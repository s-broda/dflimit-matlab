function G = dfdet_gram(F,br,loc)
%DFDET_GRAM  The Gram matrix of piecewise polynomials on [0, 1].
%   G = DFDET_GRAM(F,br,loc): G(a,b) = int_0^1 f_a f_b, F{j} the coefficients (rows r^k, a column a function) on the piece
%   br(j) < r <= br(j+1), of r - br(j) with loc.  Shared by DFDET_PREP and DFDET_GLS.
n = size(F{1},2); deg = size(F{1},1) - 1;
G = zeros(n);
if loc
    % local coefficients: Gauss-Legendre with deg + 2 nodes per piece (exact for the products), on the values (the sum of
    % the products of the monomial coefficients would cancel quadratically at high degree)
    [z,w] = glrule(deg + 2);
    for j = 1:numel(F)
        L = br(j+1) - br(j);
        V = dfdet_peval(F{j},L*z);
        G = G + V'*(V.*(L*w));
    end
    G = (G + G')/2;
    return
end
kl = (0:deg)' + (0:deg) + 1;
for j = 1:numel(F)
    M = (br(j+1).^kl - br(j).^kl)./kl;
    G = G + F{j}'*M*F{j};
end
G = (G + G')/2;
end
