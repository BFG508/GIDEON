function [packets, runtime] = sampleIMUMeasurement(IMU, t, truth, env, runtime, dt)
%==========================================================================
% sampleIMUMeasurement - Packetized IMU model with native-rate stochastic
%                        states and covariance transformed through calibration.
%==========================================================================

    if nargin<5||isempty(runtime),runtime=struct();end
    if nargin<6||isempty(dt),dt=IMU.dt;end
    dt=max(dt,eps);
    if ~isfield(runtime,'gyroRW'),runtime.gyroRW=zeros(3,1);end
    if ~isfield(runtime,'accelRW'),runtime.accelRW=zeros(3,1);end
    if ~isfield(runtime,'gyroBI'),runtime.gyroBI=zeros(3,1);end
    if ~isfield(runtime,'accelBI'),runtime.accelBI=zeros(3,1);end
    if ~isfield(runtime,'gyroFailure'),runtime.gyroFailure=struct();end
    if ~isfield(runtime,'accelFailure'),runtime.accelFailure=struct();end
    if ~isfield(runtime,'initialized'),runtime.initialized=false;end
    if ~isfield(runtime,'lastOmega'),runtime.lastOmega=truth.omegaTrue(:);end

    gyroPerf=computeSensorDegradation(IMU.gyro.common,t,env);
    accelPerf=computeSensorDegradation(IMU.accel.common,t,env);
    gyroARW=deg2rad(IMU.gyro.ARW)/sqrt(3600);
    gyroRRW=deg2rad(IMU.gyro.RRW)/(3600*sqrt(3600));
    gyroBISigma=deg2rad(IMU.gyro.biasInstability/3600);
    g0=gideonConstants().g0MS2;
    accelVRW=IMU.accel.VRW*1e-6*g0;
    accelRW=IMU.accel.biasRandomWalk*1e-6*g0/sqrt(3600);
    accelBISigma=IMU.accel.biasInstability*1e-6*g0;

    if runtime.initialized
        runtime.gyroRW=runtime.gyroRW+gyroRRW*sqrt(dt)*randn(3,1);
        runtime.accelRW=runtime.accelRW+accelRW*sqrt(dt)*randn(3,1);
        aG=exp(-dt/IMU.gyro.biasInstabilityTau);
        aA=exp(-dt/IMU.accel.biasInstabilityTau);
        runtime.gyroBI=aG*runtime.gyroBI+gyroBISigma*sqrt(max(1-aG^2,0))*randn(3,1);
        runtime.accelBI=aA*runtime.accelBI+accelBISigma*sqrt(max(1-aA^2,0))*randn(3,1);
    else
        runtime.gyroBI=gyroBISigma*randn(3,1);
        runtime.accelBI=accelBISigma*randn(3,1);
        runtime.initialized=true;
    end

    gyroBiasRW=IMU.gyro.biasStatic+runtime.gyroRW;
    accelBiasRW=IMU.accel.biasStatic+runtime.accelRW;
    gyroBias=(gyroBiasRW+runtime.gyroBI)*gyroPerf.biasMultiplier;
    accelBias=(accelBiasRW+runtime.accelBI)*accelPerf.biasMultiplier;
    gyroSigma=gyroARW/sqrt(dt)*gyroPerf.noiseMultiplier;
    accelSigma=accelVRW/sqrt(dt)*accelPerf.noiseMultiplier;

    omega=truth.omegaTrue(:);
    alpha=(omega-runtime.lastOmega)/dt;
    rLever=IMU.common.mount.positionBodyM(:);
    rotationalAcceleration=cross(alpha,rLever)+cross(omega,cross(omega,rLever));
    forceAtSensor=truth.forceTrueBody(:)+rotationalAcceleration;
    runtime.lastOmega=omega;

    gyroIntrinsic=IMU.gyro.mSF*IMU.gyro.mNonorth;
    accelIntrinsic=IMU.accel.mSF*IMU.accel.mNonorth;
    % Rate-integrating gyro: report the mean rate since the previous sample.
    if isfield(truth,'omegaMeanInterval')
        omegaGyro=truth.omegaMeanInterval(:);
    elseif isfield(runtime,'lastQ')&&t>runtime.lastTime
        wPair=intervalMeanBodyRate([runtime.lastTime,t],[runtime.lastQ,truth.qTrue(:)],omega);
        omegaGyro=wPair(:,2);
    else
        omegaGyro=omega;
    end
    runtime.lastQ=truth.qTrue(:);runtime.lastTime=t;
    omegaSensor=IMU.gyro.common.mount.dcmB2S*omegaGyro;
    forceSensor=IMU.accel.common.mount.dcmB2S*forceAtSensor;
    rawGyro=gyroIntrinsic*omegaSensor+gyroBias+gyroSigma*randn(3,1);
    rawAccel=accelIntrinsic*forceSensor+accelBias+accelSigma*randn(3,1);
    gyroCalSensor=gyroIntrinsic\rawGyro;
    accelCalSensor=accelIntrinsic\rawAccel;
    gyroCal=IMU.gyro.common.mount.dcmS2B*gyroCalSensor;
    accelCal=IMU.accel.common.mount.dcmS2B*accelCalSensor;

    Jg=IMU.gyro.common.mount.dcmS2B/gyroIntrinsic;
    Ja=IMU.accel.common.mount.dcmS2B/accelIntrinsic;
    Rg=Jg*(gyroSigma^2*eye(3))*Jg';
    Ra=Ja*(accelSigma^2*eye(3))*Ja';

    metaG.biasTruthCalibrated=Jg*gyroBias;
    metaG.biasRWTruthCalibrated=Jg*(gyroBiasRW*gyroPerf.biasMultiplier);
    metaG.biasGMTruthCalibrated=Jg*(runtime.gyroBI*gyroPerf.biasMultiplier);
    metaG.rawMeasurement=rawGyro;
    metaA.biasTruthCalibrated=Ja*accelBias;
    metaA.biasRWTruthCalibrated=Ja*(accelBiasRW*accelPerf.biasMultiplier);
    metaA.biasGMTruthCalibrated=Ja*(runtime.accelBI*accelPerf.biasMultiplier);
    metaA.rawMeasurement=rawAccel;
    metaA.leverArmBodyM=rLever;
    metaA.rotationalAccelerationMS2=rotationalAcceleration;

    pG=buildMeasurementPacket(IMU.gyro.common,t,gyroCal,Rg,"BODY",IMU.gyro.common.enabled,qualityStatus(gyroPerf),gyroPerf.quality,metaG);
    pA=buildMeasurementPacket(IMU.accel.common,t,accelCal,Ra,"BODY",IMU.accel.common.enabled,qualityStatus(accelPerf),accelPerf.quality,metaA);
    if ~IMU.gyro.common.enabled,pG.status="DISABLED";pG.quality=0;end
    if ~IMU.accel.common.enabled,pA.status="DISABLED";pA.quality=0;end
    [pG,runtime.gyroFailure]=applySensorFailures(pG,IMU.gyro.common,t,runtime.gyroFailure);
    [pA,runtime.accelFailure]=applySensorFailures(pA,IMU.accel.common,t,runtime.accelFailure);
    packets={pG,pA};
end

function s=qualityStatus(perf)
    if perf.progress>0,s="DEGRADED";else,s="VALID";end
end
