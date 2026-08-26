function err = time_error(X1, X2)
%TIME_ERROR Compute the maximum trajectory error between two solutions.
%   err = TIME_ERROR(X1,X2) returns the maximum Frobenius-norm error over
%   time between two matrix-valued trajectories. The associated time steps
%   must be nested.
%
%   Inputs
%   ------
%   X1, X2 : 3D arrays, matrix-valued trajectories.
%
%   Output
%   ------
%   err    : nonnegative scalar, maximum error at matching time points.

    arguments
        X1 double
        X2 double
    end

    n1 = size(X1,3);
    n2 = size(X2,3);

    if n1 >= n2
        factor = (n1-1)/(n2-1);
        if abs(factor - round(factor)) > 1e-12
            error('time_error:IncompatibleTimeGrids', 'The time steps of the two trajectories must be nested.');
        end
        idx = 1:round(factor):n1;
        err = max(vecnorm(reshape(X1(:,:,idx) - X2, [], n2)));
    else
        factor = (n2-1)/(n1-1);
        if abs(factor - round(factor)) > 1e-12
            error('time_error:IncompatibleTimeGrids', 'The time steps of the two trajectories must be nested.');
        end
        idx = 1:round(factor):n2;
        err = max(vecnorm(reshape(X1 - X2(:,:,idx), [], n1)));
    end
end
