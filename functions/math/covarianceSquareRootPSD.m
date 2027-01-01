function S = covarianceSquareRootPSD(P)
%==========================================================================
% covarianceSquareRootPSD - Stable square root of a PSD covariance matrix.
%
% Uses Cholesky for positive-definite matrices and falls back to an eigenvalue
% square root only for rank-deficient PSD cases.
%==========================================================================
    P=(P+P')/2;
    [L,p]=chol(P,'lower');
    if p==0
        S=L;
        return;
    end
    [V,D]=eig(P);
    d=real(diag(D));
    scale=max(1,norm(P,'fro'));
    if min(d)<-1e-12*scale
        error('GIDEON:CovariancePSD','Covariance is materially indefinite (min eigenvalue %.3e).',min(d));
    end
    S=real(V*diag(sqrt(max(d,0))));
end
