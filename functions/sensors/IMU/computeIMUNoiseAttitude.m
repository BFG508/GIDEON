function Q = computeIMUNoiseAttitude(IMU, MAG)
%==========================================================================
% computeIMUNoiseAttitude - Continuous process-noise PSD for the 12-state MEKF.
%
% State: [deltaTheta; gyroBiasRW; gyroBiasGM; magBiasGM]
% The bounded gyro and magnetometer bias-instability processes are explicit
% first-order Gauss-Markov states. The MAG state is represented after the
% deterministic calibration transform, in Body-frame nT.
%==========================================================================

    if isfield(IMU.gyro,'tDeterministicInv'),invGyroCal=IMU.gyro.tDeterministicInv;else,invGyroCal=inv(IMU.gyro.tDeterministic);end
    sigmaARW=deg2rad(IMU.gyro.ARW)/sqrt(3600);
    sigmaRRW=deg2rad(IMU.gyro.RRW)/(3600*sqrt(3600));
    sigmaGyroGM=deg2rad(IMU.gyro.biasInstability/3600);

    QAtt=invGyroCal*(sigmaARW^2*eye(3))*invGyroCal';
    QRW=invGyroCal*(sigmaRRW^2*eye(3))*invGyroCal';
    if IMU.gyro.biasInstabilityTau>0
        qGyroGM=2*sigmaGyroGM^2/IMU.gyro.biasInstabilityTau;
    else
        qGyroGM=0;
    end
    QGyroGM=invGyroCal*(qGyroGM*eye(3))*invGyroCal';

    if isfield(MAG,'mIntrinsicInv'),Jmag=MAG.common.mount.dcmS2B*MAG.mIntrinsicInv;else,MIntrinsic=MAG.mSoftIron*MAG.mNonorth;Jmag=MAG.common.mount.dcmS2B/MIntrinsic;end
    if MAG.biasTau>0
        qMagGM=2*MAG.biasInstability^2/MAG.biasTau;
    else
        qMagGM=0;
    end
    QMagGM=Jmag*(qMagGM*eye(3))*Jmag';
    Q=blkdiag(QAtt,QRW,QGyroGM,QMagGM);
    Q=(Q+Q')/2;
end
