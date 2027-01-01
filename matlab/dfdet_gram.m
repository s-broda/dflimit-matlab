function G = dfdet_gram(F,br,loc)
%DFDET_GRAM  The Gram matrix of piecewise polynomials on [0, 1].
%   G = DFDET_GRAM(F,br,loc): G(a,b) = int_0^1 f_a f_b, F{j} the coefficients (rows r^k, a column a function) on the piece
%   br(j) < r <= br(j+1), of r - br(j) with loc.  Shared by DFDET_PREP and DFDET_GLS.
% S'S with S the values at deg + 1 Gauss-Legendre nodes a piece (DFDET_SPAN), exact for the products (the sum of the products of
% the monomial coefficients would cancel quadratically at high degree)
S = dfdet_span('nodal',F,br,loc); G = S'*S; G = (G + G')/2;
end
