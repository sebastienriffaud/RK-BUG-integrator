function [A,b,c] = butcher_tableaux(scheme)
%BUTCHER_TABLEAUX Butcher tableaux for explicit Runge--Kutta methods.
%   [A,b,c] = BUTCHER_TABLEAUX(scheme) returns the strictly lower
%   triangular matrix A, the weight vector b, and the node vector c of the
%   explicit Runge--Kutta scheme specified by scheme.
%
%   Supported methods
%   -----------------
%   "euler"    : Forward Euler method (order 1)
%   "midpoint" : Explicit midpoint method (order 2)
%   "heun"     : Heun's method (order 2)
%   "heun3"    : Heun's third-order method (order 3)
%   "ssp33"    : Third-order SSP Runge--Kutta method (order 3)
%   "rk4"      : Classical fourth-order Runge--Kutta method (order 4)
%   "rkf5"     : Fehlberg fifth-order Runge--Kutta method (order 5)
%
%   Inputs
%   ------
%   scheme : string
%       Name of the requested Runge--Kutta method.
%
%   Outputs
%   -------
%   A : matrix
%       Strictly lower triangular Runge--Kutta matrix.
%
%   b : row vector
%       Weights of the final Runge--Kutta combination.
%
%   c : column vector
%       Stage nodes.

    arguments
        scheme (1,1) string
    end

    switch scheme
        case "euler"
            A = 0;
            b = 1;
            c = 0;

        case "midpoint"
            A = [0,   0;
                 1/2, 0];
            b = [0, 1];
            c = [0; 1/2];

        case "heun"
            A = [0, 0;
                 1, 0];
            b = [1/2, 1/2];
            c = [0; 1];

        case "heun3"
            A = [0,   0,   0;
                 1/3, 0,   0;
                 0,   2/3, 0];
            b = [1/4, 0, 3/4];
            c = [0; 1/3; 2/3];

        case "ssp33"
            A = [0,   0,   0;
                 1,   0,   0;
                 1/4, 1/4, 0];
            b = [1/6, 1/6, 2/3];
            c = [0; 1; 1/2];

        case "rk4"
            A = [0,   0,   0, 0;
                 1/2, 0,   0, 0;
                 0,   1/2, 0, 0;
                 0,   0,   1, 0];
            b = [1/6, 1/3, 1/3, 1/6];
            c = [0; 1/2; 1/2; 1];

        case "rkf5"
            A = [0,           0,           0,            0,           0,      0;
                 1/4,         0,           0,            0,           0,      0;
                 3/32,        9/32,        0,            0,           0,      0;
                 1932/2197,  -7200/2197,   7296/2197,    0,           0,      0;
                 439/216,    -8,           3680/513,    -845/4104,    0,      0;
                 -8/27,       2,          -3544/2565,    1859/4104,   -11/40, 0];
            b = [16/135, 0, 6656/12825, 28561/56430, -9/50, 2/55];
            c = [0; 1/4; 3/8; 12/13; 1; 1/2];

        otherwise
            error('butcher_tableaux:UnknownMethod','Unknown Runge--Kutta method "%s".',scheme);
    end
end
