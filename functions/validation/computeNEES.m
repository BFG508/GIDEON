function nees = computeNEES(errorVector, covariance)
%==========================================================================
% computeNEES - Compute the Normalized Estimation Error Squared (NEES).
%
% The same machine-scale jitter used previously is retained. For the normal
% positive-definite EKF case a Cholesky triangular solve is used; MATLAB's
% generic backslash solver is retained as a robust fallback. No matrix inverse
% is formed and the statistic is mathematically unchanged.
%==========================================================================
    e=errorVector(:);
    P=(covariance+covariance')/2;
    jitter=max(1e-15,eps(max(1,norm(P,'fro'))));
    P=P+jitter*eye(size(P));
    [L,p]=chol(P,'lower');
    if p==0
        y=L\e;
        nees=y'*y;
    else
        nees=e'*(P\e);
    end
end
