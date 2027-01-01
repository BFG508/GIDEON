function [QV, QRW, QGM] = computeIMUNoiseNavigation(IMU)
%==========================================================================
% computeIMUNoiseNavigation - Calibrated accelerometer process-noise PSDs for the
%                       18-state navigation EKF.
%
% Outputs:
%   QV  - specific-force white-noise PSD in calibrated Body axes
%   QRW - accelerometer random-walk bias driving PSD
%   QGM - first-order GM bias driving PSD
%==========================================================================

    g0=gideonConstants().g0MS2;
    if isfield(IMU.accel,'tDeterministicInv'),invCal=IMU.accel.tDeterministicInv;else,invCal=inv(IMU.accel.tDeterministic);end
    sigmaVRW=IMU.accel.VRW*1e-6*g0;
    sigmaRW=IMU.accel.biasRandomWalk*1e-6*g0/sqrt(3600);
    sigmaBI=IMU.accel.biasInstability*1e-6*g0;

    QV=invCal*(sigmaVRW^2*eye(3))*invCal';
    QRW=invCal*(sigmaRW^2*eye(3))*invCal';
    if IMU.accel.biasInstabilityTau>0
        qBI=2*sigmaBI^2/IMU.accel.biasInstabilityTau;
    else
        qBI=0;
    end
    QGM=invCal*(qBI*eye(3))*invCal';
end
