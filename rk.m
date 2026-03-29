function [t,X] = rk(testcase,dt,scheme)
%RK Integrate a matrix ODE with a fixed-step explicit Runge--Kutta method.
%   [t,X] = RK(testcase,dt,scheme) returns the time grid t and the full
%   matrix trajectory X(:,:,k) associated with the selected test problem
%   and explicit Runge--Kutta scheme.
%
%   Inputs
%   ------
%   testcase : string
%       Name of the test problem passed to SETUP.
%
%   dt : positive scalar
%       Time-step size.
%
%   scheme : string
%       Name of the explicit Runge--Kutta method passed to
%       BUTCHER_TABLEAUX.
%
%   Outputs
%   -------
%   t : row vector
%       Time grid used by the integrator.
%
%   X : 3D array
%       Full-order trajectory, where X(:,:,k) approximates the solution at
%       time t(k).

    arguments
        testcase (1,1) string
        dt (1,1) double {mustBePositive}
        scheme (1,1) string
    end

    [t,Nt,X0,F] = setup(testcase,dt);
    [A,b,c] = butcher_tableaux(scheme);
    s = numel(b);
    K_stage = cell(s,1);

    X = zeros(size(X0,1),size(X0,2),Nt+1);
    X(:,:,1) = X0;

    for k=1:Nt
        t_old = t(k);
        X_old = X(:,:,k);

        % Intermediate stages.
        K_stage{1} = F(t_old,X_old);
        for i=2:s
            X_stage = X_old;
            for j=1:i-1
                if A(i,j)~=0
                    X_stage = X_stage+(dt*A(i,j))*K_stage{j};
                end
            end
            K_stage{i} = F(t_old+dt*c(i),X_stage);
        end

        % Final stage.
        X_new = X_old;
        for i=1:s
            if b(i)~=0
                X_new = X_new+(dt*b(i))*K_stage{i};
            end
        end
        X(:,:,k+1) = X_new;
    end
end
