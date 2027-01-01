function EKF = updateMAG(EKF, BMeasCal, bECI)
%==========================================================================
% updateMAG - Calibrated field-vector update for the 12-state MEKF.
%
% Measurement model:
%   z = C(q) bECI + bMagGM + v
% where bMagGM is an explicitly estimated, temporally correlated calibrated
% Body-frame magnetometer drift [nT]. rMAG therefore contains only white and
% quantization uncertainty and repeated MAG samples cannot incorrectly average
% the persistent drift as independent noise.
%==========================================================================

    Cnom=quat2dcm(EKF.qNom);
    BPred=Cnom*bECI(:);
    bMag=EKF.x(EKF.idx.magGM);
    y=BMeasCal(:)-(BPred+bMag);
    H=zeros(3,numel(EKF.x));
    H(:,EKF.idx.theta)=skew3(BPred);
    H(:,EKF.idx.magGM)=eye(3);

    S=H*EKF.P*H'+EKF.rMAG;S=(S+S')/2;
    K=solveSPDRight(EKF.P*H',S);
    EKF.x=EKF.x+K*y;
    I=eye(size(EKF.P));IKH=I-K*H;
    EKF.P=IKH*EKF.P*IKH'+K*EKF.rMAG*K';
    EKF.P=symmetricPSD(EKF.P);

    deltaTheta=EKF.x(EKF.idx.theta);
    EKF.qNom=quatmultiply(EKF.qNom,smallAng2quat(deltaTheta));
    EKF.qNom=EKF.qNom/norm(EKF.qNom);
    EKF.P=resetMEKFCovariance(EKF.P,deltaTheta);
    EKF.x(EKF.idx.theta)=0;
end
