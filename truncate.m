function [U,S,V] = truncate(Uhat,Shat,Vhat,rank)
%TRUNCATE Compress a low-rank factorization to a prescribed rank.
%   [U,S,V] = TRUNCATE(Uhat,Shat,Vhat,rank) computes the SVD of the core
%   matrix Shat and returns truncated factors such that
%
%       U*S*V' approx Uhat*Shat*Vhat'.
%
%   Inputs
%   ------
%   Uhat, Vhat : matrices
%       Left and right orthonormal bases.
%
%   Shat : matrix
%       Core matrix represented in the bases Uhat and Vhat.
%
%   rank : positive integer
%       Target truncation rank.
%
%   Outputs
%   -------
%   U, S, V : matrices
%       Truncated low-rank factors.

    arguments
        Uhat double
        Shat double
        Vhat double
        rank (1,1) double {mustBeInteger, mustBePositive}
    end

    [U_core,S_core,V_core] = svd(Shat,'econ');
    r = min([rank size(U_core,2) size(V_core,2)]);

    U = Uhat*U_core(:,1:r);
    S = S_core(1:r,1:r);
    V = Vhat*V_core(:,1:r);
end
