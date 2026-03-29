function F = allen_cahn(X,L,theta)
%ALLEN_CAHN Right-hand side of the matrix Allen--Cahn equation.
%   F = ALLEN_CAHN(X,L,theta) evaluates the nonlinear operator
%
%       F = theta * (L*X + X*L) + X - X.^3,
%
%   where X.^3 denotes the entrywise cubic term.
%
%   Inputs
%   ------
%   X : matrix
%       Current matrix state.
%
%   L : matrix
%       Discrete Laplace operator.
%
%   theta : scalar
%       Diffusion parameter.
%
%   Output
%   ------
%   F : matrix
%       Value of the right-hand side at X.

F = theta*(L*X+X*L)+X-X.^3;

end
