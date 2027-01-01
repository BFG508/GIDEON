function EKF = initializeEKFAttitude(IMU, MAG, STR)
%==========================================================================
% initializeEKFAttitude - Initialize the 12-state right-multiplicative MEKF.
%
% State:
%   x = [deltaTheta; gyroBiasRW; gyroBiasGM; magBiasGM]
%
% gyroBiasRW contains constant turn-on bias plus random-walk bias. gyroBiasGM
% and magBiasGM are bounded first-order Gauss-Markov states. magBiasGM is the
% residual calibrated Body-frame magnetic bias [nT], which prevents a
% persistent MAG drift from being incorrectly averaged as white measurement
% noise by repeated vector updates.
%==========================================================================

    fprintf('\n=== Initializing 12-state MEKF ===\n');
    EKF.x=zeros(12,1);
    EKF.qNom=[1;0;0;0];
    EKF.idx.theta=1:3;
    EKF.idx.gyroRW=4:6;
    EKF.idx.gyroGM=7:9;
    EKF.idx.magGM=10:12;

    if isfield(IMU.gyro,'tDeterministicInv'),invGyroCal=IMU.gyro.tDeterministicInv;else,invGyroCal=inv(IMU.gyro.tDeterministic);end
    sigmaAtt0=deg2rad(1);
    sigmaStatic=deg2rad(IMU.gyro.biasStaticLim/3600);
    sigmaGyroGM=deg2rad(IMU.gyro.biasInstability/3600);
    PRW=invGyroCal*(sigmaStatic^2*eye(3))*invGyroCal';
    PGyroGM=invGyroCal*(sigmaGyroGM^2*eye(3))*invGyroCal';

    if isfield(MAG,'mIntrinsicInv'),Jmag=MAG.common.mount.dcmS2B*MAG.mIntrinsicInv;else,MIntrinsic=MAG.mSoftIron*MAG.mNonorth;Jmag=MAG.common.mount.dcmS2B/MIntrinsic;end
    PMagGM=Jmag*(MAG.biasInstability^2*eye(3))*Jmag';

    EKF.P=blkdiag(sigmaAtt0^2*eye(3),PRW,PGyroGM,PMagGM);
    EKF.Q=computeIMUNoiseAttitude(IMU,MAG);
    EKF.gyroBiasGMTau=IMU.gyro.biasInstabilityTau;
    EKF.magBiasGMTau=MAG.biasTau;

    % rMAG contains only calibrated white + quantization uncertainty. The
    % temporally correlated magnetic drift is represented by x(10:12).
    Rraw=computeMAGNoise(MAG);
    if MAG.resolution>0,Rraw=Rraw+(MAG.resolution^2/12)*eye(3);end
    EKF.rMAG=Jmag*Rraw*Jmag';
    EKF.rMAG=(EKF.rMAG+EKF.rMAG')/2;
    EKF.rSTR=computeSTRNoise(STR);

    fprintf(' Initial attitude sigma: %.3f deg\n',rad2deg(sigmaAtt0));
    fprintf(' Initial gyro RW/turn-on sigma: %.3f deg/h\n',rad2deg(sqrt(mean(diag(PRW))))*3600);
    fprintf(' Initial gyro GM sigma: %.3f deg/h\n',rad2deg(sqrt(mean(diag(PGyroGM))))*3600);
    fprintf(' Initial calibrated MAG GM sigma: %.3f nT\n',sqrt(mean(diag(PMagGM))));
    fprintf('=== MEKF Initialization Complete ===\n');
end
