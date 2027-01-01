function EKF = predictEKFNavigation(EKF, forceMeas, qECI2B, dt, GNSS, attitudeCov)
%==========================================================================
% predictEKFNavigation - Propagate the 18-state PV-EKF with central+J2 gravity,
%                  measured specific force, explicit RW/GM accel bias, and
%                  persistent Schmidt/consider attitude uncertainty.
%
% PERFORMANCE NOTES:
%   The Schmidt/consider propagation uses the exact block structure
%       [Phi, GammaTheta; 0, I]
%   instead of forming/exponentiating a dense 21x21 augmented matrix every
%   IMU sample. Phi and GammaTheta are evaluated with accuracy-controlled
%   small-step series and automatic expm fallback for larger steps.
%==========================================================================

    if nargin<6,attitudeCov=[];end
    if ~isempty(attitudeCov),EKF=synchronizeNavAttitudeConsider(EKF,attitudeCov);end

    r=EKF.x(1:3); v=EKF.x(4:6);
    bRW=EKF.x(7:9); bGM=EKF.x(10:12);
    rGM=EKF.x(13:15); vGM=EKF.x(16:18);
    fBody=forceMeas(:)-bRW-bGM;
    Cb2i=quat2dcm(qECI2B)';
    fECI=Cb2i*fBody;

    calc=@(p)gravityJ2Acceleration(p)+fECI;
    v1=v; a1=calc(r);
    r2=r+0.5*v1*dt; v2=v+0.5*a1*dt; a2=calc(r2);
    r3=r+0.5*v2*dt; v3=v+0.5*a2*dt; a3=calc(r3);
    r4=r+v3*dt; v4=v+a3*dt; a4=calc(r4);
    EKF.x(1:3)=r+(dt/6)*(v1+2*v2+2*v3+v4);
    EKF.x(4:6)=v+(dt/6)*(a1+2*a2+2*a3+a4);
    EKF.x(10:12)=bGM*exp(-dt/max(EKF.noise.accelBiasGMTau,eps));
    EKF.x(13:15)=rGM*exp(-dt/GNSS.tauPos);
    EKF.x(16:18)=vGM*exp(-dt/GNSS.tauVel);

    % Build F once, using the already available Cb2i, then discretize Phi,
    % Qd and (when required) GammaTheta from one shared set of matrix powers.
    [~,F]=computeSTMNavigation(r,qECI2B,dt,GNSS,EKF.noise.accelBiasGMTau,Cb2i,false);
    Qc=computeProcessNoiseDensityNav(EKF,Cb2i,GNSS);

    hasConsider=isfield(EKF,'attitudeConsiderInitialized')&&EKF.attitudeConsiderInitialized;
    if hasConsider
        FxTheta=zeros(18,3);
        FxTheta(4:6,:)=-Cb2i*skew3(fBody);
    else
        FxTheta=zeros(18,0);
    end
    [Phi,Qd,GammaTheta]=discretizeLinearSystemShared(F,Qc,dt,FxTheta,6,4,6,0.05);

    if ~hasConsider
        PhiP=Phi*EKF.P;
        EKF.P=PhiP*Phi'+Qd;
        EKF.P=symmetricPSD(EKF.P);
        return;
    end

    % Schmidt/consider block propagation. Cross terms are formed once and
    % reused together with their transpose, reducing dense multiplications
    % while remaining algebraically identical to the augmented covariance.
    Pxx=EKF.P;
    Pxth=EKF.PxTheta;
    Pth=EKF.PThetaConsider;
    PhiPxx=Phi*Pxx;
    PhiPxth=Phi*Pxth;
    GammaPth=GammaTheta*Pth;
    crossTerm=PhiPxth*GammaTheta';
    EKF.P = PhiPxx*Phi' + crossTerm + crossTerm' ...
          + GammaPth*GammaTheta' + Qd;
    EKF.PxTheta = PhiPxth + GammaPth;
    EKF.PThetaConsider = Pth;
    EKF.P=symmetricPSD(EKF.P);
end
