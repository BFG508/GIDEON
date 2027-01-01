function A = symmetricPSD(A, tolerance)
%==========================================================================
% symmetricPSD - Symmetrize covariance-like matrices and repair only real
%                PSD violations / floating-point round-off.
%
% Fast path:
%   Positive-definite covariance matrices are overwhelmingly common during
%   EKF propagation. A Cholesky test is much cheaper than an eigendecomposition
%   and returns immediately when the matrix is already valid.
%==========================================================================
    if nargin<2 || isempty(tolerance), tolerance=1e-12; end
    A=(A+A')/2;

    % Cheap fast path for the normal EKF case.
    [~,p]=chol(A);
    if p==0
        return;
    end

    % Semidefinite measurement covariances and genuine round-off violations
    % use the robust eigenvalue path.
    [V,D]=eig(A);
    d=real(diag(D));
    scale=max(1,norm(A,'fro'));
    if min(d)<-tolerance*scale
        error('GIDEON:CovariancePSD','Matrix is materially indefinite (min eigenvalue %.3e).',min(d));
    end
    d=max(d,0);
    A=real(V*diag(d)*V');
    A=(A+A')/2;
end
