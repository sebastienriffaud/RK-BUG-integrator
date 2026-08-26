function F = lyapunov(X, L, C, theta)
%LYAPUNOV Right-hand side of the differential Lyapunov equation.
%   F = LYAPUNOV(X,L,C,theta) evaluates
%
%       F(X) = L*X + X*L + theta*C.
%
%   Inputs
%   ------
%   X     : matrix, current state.
%   L     : matrix, discrete linear operator.
%   C     : matrix, forcing term.
%   theta : scalar, forcing amplitude.
%
%   Output
%   ------
%   F     : matrix, right-hand side evaluated at X.

    F = L*X+X*L+theta*C;
end
