function [packet, runtime] = sampleMAGMeasurement(MAG, t, truth, env, runtime, dt)
%==========================================================================
% sampleMAGMeasurement - Native-rate calibrated 3-DOF magnetometer
%                        packet with calibration-aware covariance.
%==========================================================================

    if nargin<5||isempty(runtime),runtime=struct();end
    if nargin<6||isempty(dt),dt=MAG.dt;end
    if ~isfield(runtime,'biasDyn'),runtime.biasDyn=zeros(3,1);end
    if ~isfield(runtime,'failure'),runtime.failure=struct();end
    if ~isfield(runtime,'initialized'),runtime.initialized=false;end

    perf=computeSensorDegradation(MAG.common,t,env);
    if runtime.initialized
        a=exp(-max(dt,eps)/MAG.biasTau);
        runtime.biasDyn=a*runtime.biasDyn+MAG.biasInstability*sqrt(max(1-a^2,0))*randn(3,1);
    else
        runtime.biasDyn=MAG.biasInstability*randn(3,1);
        runtime.initialized=true;
    end

    BBody=quat2dcm(truth.qTrue(:))*truth.bECI(:);
    BSensor=MAG.common.mount.dcmB2S*BBody;
    if isfield(MAG,'mIntrinsic'),MIntrinsic=MAG.mIntrinsic;else,MIntrinsic=MAG.mSoftIron*MAG.mNonorth;end
    bias=(MAG.biasHardIron+runtime.biasDyn)*perf.biasMultiplier;
    sigma=MAG.sigmaWhite*perf.noiseMultiplier;
    raw=MIntrinsic*BSensor+bias+sigma*randn(3,1);
    raw=applySensorQuantization(raw,MAG.resolution,-MAG.range,MAG.range);
    if isfield(MAG,'mIntrinsicInv'),calibratedSensor=MAG.mIntrinsicInv*(raw-MAG.biasHardIron*perf.biasMultiplier);else,calibratedSensor=MIntrinsic\(raw-MAG.biasHardIron*perf.biasMultiplier);end
    calibrated=MAG.common.mount.dcmS2B*calibratedSensor;

    if isfield(MAG,'mIntrinsicInv'),Jcal=MAG.common.mount.dcmS2B*MAG.mIntrinsicInv;else,Jcal=MAG.common.mount.dcmS2B/MIntrinsic;end
    % The correlated magnetic drift is an explicit MEKF state. Packet R
    % therefore contains independent white + quantization uncertainty only.
    Rraw=(sigma^2+MAG.resolution^2/12)*eye(3);
    Rcal=Jcal*Rraw*Jcal';
    if norm(calibrated)<=eps
        packet=buildMeasurementPacket(MAG.common,t,nan(3,1),nan(3),"BODY_NT",false,"INVALID_NORM",0,struct());return;
    end
    % Preserve the calibrated field magnitude. The modular MEKF uses the
    % same 3-DOF dimensional MAG model as the standalone update, which is
    % required to observe all components of the explicit magnetic-bias state.
    value=calibrated;
    R=symmetricPSD(Rcal);

    metadata.referenceECI=truth.bECI(:)/norm(truth.bECI(:));
    metadata.referenceMagnitudeNT=norm(truth.bECI(:));
    metadata.rawMeasurementNT=raw;
    metadata.calibratedMeasurementNT=calibrated;
    metadata.biasTruthCalibratedNT=Jcal*(runtime.biasDyn*perf.biasMultiplier);
    status="VALID";if perf.progress>0,status="DEGRADED";end
    packet=buildMeasurementPacket(MAG.common,t,value,R,"BODY_NT",true,status,perf.quality,metadata);
    [packet,runtime.failure]=applySensorFailures(packet,MAG.common,t,runtime.failure);
end
