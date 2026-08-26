function F = allen_cahn(X, L, theta)
%ALLEN_CAHN Right-hand side of the matrix Allen--Cahn equation.
%   F = ALLEN_CAHN(X,L,theta) evaluates
%
%       F(X) = theta*(L*X + X*L) + X - X.^3.
%
%   Inputs
%   ------
%   X     : matrix, current state.
%   L     : matrix, discrete Laplace operator.
%   theta : positive scalar, diffusion parameter.
%
%   Output
%   ------
%   F     : matrix, right-hand side evaluated at X.

    F = theta*(L*X+X*L)+X-X.^3;
end
