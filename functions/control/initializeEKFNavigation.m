function EKF = initializeEKFNavigation(IMU, GNSS)
%==========================================================================
% initializeEKFNavigation - Initialize the 18-state loosely coupled PV-EKF.
%
% State:
%   x=[rECI;vECI;accelBiasRW;accelBiasGM;rGM;vGM]
%==========================================================================

    fprintf('\n=== Initializing 18-state PV-EKF ===\n');
    EKF.x=zeros(18,1);
    g0=gideonConstants().g0MS2;
    sigmaPos0=10; sigmaVel0=1;
    if isfield(IMU.accel,'tDeterministicInv'),invCal=IMU.accel.tDeterministicInv;else,invCal=inv(IMU.accel.tDeterministic);end
    sigmaStatic=IMU.accel.biasStaticLim*1e-3*g0;
    sigmaBI=IMU.accel.biasInstability*1e-6*g0;
    PRW=invCal*(sigmaStatic^2*eye(3))*invCal';
    PGM=invCal*(sigmaBI^2*eye(3))*invCal';
    EKF.P=blkdiag(sigmaPos0^2*eye(3),sigmaVel0^2*eye(3),PRW,PGM, ...
        GNSS.sigmaPosGM^2*eye(3),GNSS.sigmaVelGM^2*eye(3));

    [QV,QRW,QGM]=computeIMUNoiseNavigation(IMU);
    EKF.noise.qvBody=QV;
    EKF.noise.qrwBody=QRW;
    EKF.noise.qgmBody=QGM;
    EKF.noise.accelBiasGMTau=IMU.accel.biasInstabilityTau;
    EKF.noise.sigmaPosGM=GNSS.sigmaPosGM;
    EKF.noise.sigmaVelGM=GNSS.sigmaVelGM;
    EKF.rGNSS=blkdiag(GNSS.sigmaPosWhite^2*eye(3),GNSS.sigmaVelWhite^2*eye(3));
    EKF.PxTheta=zeros(18,3);
    EKF.PThetaConsider=zeros(3);
    EKF.attitudeConsiderInitialized=false;
    EKF.Q=[]; % Process covariance is state-dependent and computed at propagation time.

    fprintf(' Position/velocity initial sigma: %.1f m / %.1f m/s\n',sigmaPos0,sigmaVel0);
    fprintf(' Accelerometer RW/turn-on and GM bias represented separately.\n');
    fprintf('=== PV-EKF Initialization Complete ===\n');
end
