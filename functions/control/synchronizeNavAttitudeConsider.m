function EKF = synchronizeNavAttitudeConsider(EKF, attitudeCov)
%==========================================================================
% synchronizeNavAttitudeConsider - Synchronize external attitude covariance.
%
% The normalized navigation/attitude cross-correlation is transported from
% Ptheta_old to Ptheta_new. In the normal SPD case the mapping is formed from
% Cholesky factors with a triangular solve, avoiding the former per-sample
% pseudoinverse/SVD. Rank-deficient PSD cases retain the robust square-root /
% pinv fallback.
%==========================================================================
    if nargin<2||isempty(attitudeCov),return;end
    Pnew=symmetricPSD(attitudeCov(1:3,1:3));
    if ~isfield(EKF,'attitudeConsiderInitialized')||~EKF.attitudeConsiderInitialized
        EKF=resetNavAttitudeConsider(EKF,Pnew); return;
    end
    Pold=symmetricPSD(EKF.PThetaConsider);
    if norm(Pnew-Pold,'fro')<=1e-14*max(1,norm(Pold,'fro'))
        EKF.PThetaConsider=Pnew; return;
    end

    [Lold,pOld]=chol(Pold,'lower');
    [Lnew,pNew]=chol(Pnew,'lower');
    if pOld==0 && pNew==0
        % A*Lold=Lnew -> A=Lnew/Lold. This is the same square-root mapping
        % as Snew*inv(Sold), evaluated with a stable triangular solve.
        A=Lnew/Lold;
        EKF.PxTheta=EKF.PxTheta*A';
    else
        Sold=covarianceSquareRootPSD(Pold);
        Snew=covarianceSquareRootPSD(Pnew);
        if norm(Sold,'fro')<=eps
            EKF.PxTheta=zeros(18,3);
        else
            A=Snew*pinv(Sold);
            EKF.PxTheta=EKF.PxTheta*A';
        end
    end
    EKF.PThetaConsider=Pnew;
end
