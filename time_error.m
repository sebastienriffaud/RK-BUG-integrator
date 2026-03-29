function err = time_error(X1,X2)
%TIME_ERROR Compute the maximum trajectory error between two solutions.
%   err = TIME_ERROR(X1,X2) returns the maximum Frobenius-norm error over
%   time between two matrix-valued trajectories X1 and X2.
%
%   Inputs
%   ------
%   X1, X2 : 3D arrays
%       Arrays whose slices X1(:,:,k) and X2(:,:,k) represent the matrix
%       solution at the k-th time instant.
%
%   Output
%   ------
%   err : nonnegative scalar
%       Maximum Frobenius-norm error over all matching time indices.
%
%   Important
%   ---------
%   The two time steps must be nested: the larger time step must be an
%   integer multiple of the smaller one.

n1 = size(X1,3);
n2 = size(X2,3);

if n1>=n2
    ratio = (n1-1)/(n2-1);
    if abs(ratio-round(ratio))>1e-12
        error('time_error:IncompatibleTimeGrids','The two time grids must be nested: the larger time step must be an integer multiple of the smaller one.');
    end
    ind = 1:round(ratio):n1;
    err = max(vecnorm(reshape(X1(:,:,ind)-X2,[],n2)));
else
    ratio = (n2-1)/(n1-1);
    if abs(ratio-round(ratio))>1e-12
        error('time_error:IncompatibleTimeGrids','The two time grids must be nested: the larger time step must be an integer multiple of the smaller one.');
    end
    ind = 1:round(ratio):n2;
    err = max(vecnorm(reshape(X1-X2(:,:,ind),[],n1)));
end

end
