function F = dnls(X,D,theta)
%DNLS Right-hand side of the discrete nonlinear Schr"odinger equation.
%   F = DNLS(X,D,theta) evaluates the nonlinear operator
%
%       F = 1i * ( (X*D + D*X)/2 + theta * (abs(X).^2).*X ).
%
%   Inputs
%   ------
%   X : matrix
%       Current matrix state.
%
%   D : matrix
%       Discrete nearest-neighbor coupling operator.
%
%   theta : scalar
%       Nonlinearity parameter.
%
%   Output
%   ------
%   F : matrix
%       Value of the right-hand side at X.

F = 1i*((X*D+D*X)/2+theta*(abs(X).^2).*X);

end
