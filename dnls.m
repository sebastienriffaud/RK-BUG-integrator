function F = dnls(X, D, theta)
%DNLS Right-hand side of the discrete nonlinear Schrödinger equation.
%   F = DNLS(X,D,theta) evaluates
%
%       F(X) = 1i*((X*D + D*X)/2 + theta*(abs(X).^2).*X).
%
%   Inputs
%   ------
%   X     : matrix, current state.
%   D     : matrix, nearest-neighbor coupling operator.
%   theta : scalar, nonlinearity parameter.
%
%   Output
%   ------
%   F     : matrix, right-hand side evaluated at X.

    F = 1i*((X*D + D*X)/2 + theta*(abs(X).^2).*X);
end
