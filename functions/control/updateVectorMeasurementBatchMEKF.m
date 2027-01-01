function [EKF,NIS] = updateVectorMeasurementBatchMEKF(EKF, packets)
%==========================================================================
% updateVectorMeasurementBatchMEKF - Joint MEKF update for one sensor epoch.
%
% Using one joint update is essential for multi-star STR exposures because
% tracker-level frame jitter is correlated across all stars in that image.
%==========================================================================

    NIS=NaN;model=buildVectorBatchMeasurementMEKF(EKF,packets);
    if model.dof==0,return;end
    S=model.H*EKF.P*model.H'+model.R;S=(S+S')/2;
    NIS=quadraticFormSPD(model.y,S);
    K=solveSPDRight(EKF.P*model.H',S);
    EKF.x=EKF.x+K*model.y;
    I=eye(size(EKF.P));IKH=I-K*model.H;
    EKF.P=IKH*EKF.P*IKH'+K*model.R*K';
    EKF.P=symmetricPSD(EKF.P);
    deltaTheta=EKF.x(EKF.idx.theta);
    EKF.qNom=quatmultiply(EKF.qNom,smallAng2quat(deltaTheta));
    EKF.qNom=EKF.qNom/norm(EKF.qNom);
    EKF.P=resetMEKFCovariance(EKF.P,deltaTheta);
    EKF.x(EKF.idx.theta)=0;
end
