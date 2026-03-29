function [t,Nt,X0,F] = setup(testcase,dt)
%SETUP Construct a benchmark matrix ODE and its associated data.
%   [t,Nt,X0,F] = SETUP(testcase,dt) returns the time grid, the number of
%   time steps, the initial value, and the right-hand side operator for the
%   selected test problem.
%
%   Inputs
%   ------
%   testcase : string
%       Name of the test problem. Supported values are:
%           "allen-cahn" : Allen--Cahn equation
%           "lyapunov"   : Lyapunov equation
%           "dnls"       : discrete nonlinear Schr"odinger equation
%
%   dt : positive scalar
%       Time-step size used to define the temporal grid.
%
%   Outputs
%   -------
%   t : row vector
%       Time grid t = [0, dt, 2*dt, ..., Nt*dt].
%
%   Nt : integer
%       Number of time steps.
%
%   X0 : matrix
%       Initial value associated with the selected test problem.
%
%   F : function handle
%       Right-hand side operator of the matrix ODE, written in the form
%
%           X'(t) = F(t,X(t)).

arguments
    testcase (1,1) string
    dt (1,1) double {mustBePositive}
end

switch testcase
    case "allen-cahn"
        T = 10;
        xa = 0;
        xb = 2*pi;
        n = 128;
        x = linspace(xa,xb,n)';
        dx = x(2)-x(1);
        X0 = ((exp(-tan(x).^2)+exp(-tan(x').^2)).*sin(x).*sin(x'))./(1+exp(abs(csc(-x/2)))+exp(abs(csc(-x'/2))));
        L = spdiags([ones(n,1) -2*ones(n,1) ones(n,1)],[-1 0 1],n,n)/(dx^2);
        F = @(t,X) allen_cahn(X,L,1e-2);

    case "lyapunov"
        T = 1;
        xa = -pi;
        xb = pi;
        n = 128;
        x = linspace(xa,xb,n)';
        dx = x(2)-x(1);
        X0 = sin(x).*sin(x');
        L = spdiags([ones(n,1) -2*ones(n,1) ones(n,1)],[-1 0 1],n,n)/dx^2;
        C = zeros(n,n);
        for k=1:11
            C = C+10^(1-k)*exp(-k*(x.^2+(x').^2));
        end
        C = C./norm(C,'fro');
        F = @(t,X) lyapunov(X,L,C,1);

    case "dnls"
        T = 5;
        n = 128;
        x = 1:n;
        X0 = exp(-(x'-60).^2/100-(x-50).^2/100)+exp(-(x'-50).^2/100-(x-40).^2/100);
        D = spdiags(ones(n,2),[-1 1],n,n);
        F = @(t,X) dnls(X,D,0.3);

    otherwise
        error('setup:UnknownTestcase','Unknown testcase "%s".', testcase);
end

Nt = floor(T/dt);
t = (0:Nt)*dt;

end
