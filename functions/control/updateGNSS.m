function [EKF, stats] = updateGNSS(EKF, rMeas, vMeas, leverArm, qECI2B, omegaBody, attitudeCov, omegaCov, measurementCov)
%==========================================================================
% updateGNSS - GNSS antenna PVT update for the 18-state PV-EKF.
%
% Estimated attitude is handled as a Schmidt/consider parameter when its
% covariance is available. The navigation state is corrected, while the
% external attitude state itself is not. This retains navigation-attitude
% cross-covariance and avoids treating the same attitude uncertainty as fresh
% independent measurement noise on every update.
%==========================================================================

    if nargin<7,attitudeCov=[];end
    if nargin<8,omegaCov=[];end
    if nargin<9||isempty(measurementCov),measurementCov=EKF.rGNSS;end
    if ~isempty(attitudeCov),EKF=synchronizeNavAttitudeConsider(EKF,attitudeCov);end

    Cb2i=quat2dcm(qECI2B)';
    L=leverArm(:); w=omegaBody(:);
    rLever=Cb2i*L;
    vLeverBody=cross(w,L);
    vLever=Cb2i*vLeverBody;
    rPred=EKF.x(1:3)+rLever+EKF.x(13:15);
    vPred=EKF.x(4:6)+vLever+EKF.x(16:18);
    y=[rMeas(:);vMeas(:)]-[rPred;vPred];

    I3=eye(3); O=zeros(3);
    Hx=[I3,O,O,O,I3,O; O,I3,O,O,O,I3];
    validateattributes(measurementCov,{'numeric'},{'size',[6 6],'finite','real'});
    Rbase=symmetricPSD(measurementCov);
    if ~isempty(omegaCov)
        Jomega=[zeros(3);-Cb2i*skew3(L)];
        Rbase=Rbase+Jomega*omegaCov*Jomega';
    end
    Rbase=symmetricPSD(Rbase);

    useConsider=isfield(EKF,'attitudeConsiderInitialized')&&EKF.attitudeConsiderInitialized;
    if useConsider
        Htheta=[-Cb2i*skew3(L);-Cb2i*skew3(vLeverBody)];
        Paug=[EKF.P,EKF.PxTheta;EKF.PxTheta',EKF.PThetaConsider];
        Haug=[Hx,Htheta];
        Reff=Rbase+Htheta*EKF.PThetaConsider*Htheta';
        S=Haug*Paug*Haug'+Rbase;
        S=(S+S')/2;
        Pxy=EKF.P*Hx'+EKF.PxTheta*Htheta';
        Kx=solveSPDRight(Pxy,S);
        EKF.x=EKF.x+Kx*y;

        % Schmidt update: zero gain on the external attitude consider state.
        Kaug=[Kx;zeros(3,6)];
        Iaug=eye(21);
        IKH=Iaug-Kaug*Haug;
        Paug=IKH*Paug*IKH'+Kaug*Rbase*Kaug';
        Paug=symmetricPSD(Paug);
        EKF.P=Paug(1:18,1:18);
        EKF.PxTheta=Paug(1:18,19:21);
        EKF.PThetaConsider=Paug(19:21,19:21);
    else
        S=Hx*EKF.P*Hx'+Rbase;
        S=(S+S')/2;
        K=solveSPDRight(EKF.P*Hx',S);
        EKF.x=EKF.x+K*y;
        In=eye(size(EKF.P,1));IKH=In-K*Hx;
        EKF.P=IKH*EKF.P*IKH'+K*Rbase*K';
        EKF.P=symmetricPSD(EKF.P);
        Reff=Rbase;
    end

    stats.innovation=y;
    stats.S=S;
    stats.rEffective=Reff;
    stats.NIS=quadraticFormSPD(y,S);
    stats.dof=6;
end
