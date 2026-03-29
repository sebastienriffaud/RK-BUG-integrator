function F = lyapunov(X,L,C,theta)
%LYAPUNOV Right-hand side of the Lyapunov equation.
%   F = LYAPUNOV(X,L,C,theta) evaluates the affine operator
%
%       F = L*X + X*L + theta*C.
%
%   Inputs
%   ------
%   X : matrix
%       Current matrix state.
%
%   L : matrix
%       Discrete linear operator.
%
%   C : matrix
%       Forcing matrix.
%
%   theta : scalar
%       Scaling parameter.
%
%   Output
%   ------
%   F : matrix
%       Value of the right-hand side at X.

F = L*X+X*L+theta*C;

end
