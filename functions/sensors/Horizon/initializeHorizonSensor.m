function Horizon = initializeHorizonSensor()
%==========================================================================
% initializeHorizonSensor - Initialize an Earth/Horizon Sensor model for LEO
%                           nadir-vector determination.
%
% Outputs:
%   Horizon - Horizon Sensor configuration with common interface, mounting,
%             FOV, altitude range, angular accuracy, intrusion limits, and
%             degradation settings
%==========================================================================

    dcmB2S = dcmFromBoresight([0;0;1],0);
    Horizon.common = initializeSensorCommon("HORIZON1","HORIZON",2,[0;0;0.50],dcmB2S);
    Horizon.common.enabled = false;
    Horizon.common.powerW = 6.0;
    Horizon.common.powerPriority = 3;

    Horizon.mode = "earth_vector";
    Horizon.detector = "infrared";
    Horizon.fovDeg = 120;
    Horizon.accuracyDeg = 0.08;
    % Deterministic tangent-plane calibration offset. The nominal coefficient
    % is removed in the published calibrated measurement; aging can leave a
    % residual through the generic biasMultiplier.
    Horizon.biasTangentDeg = [0.01;-0.005];
    Horizon.maxRateDegS = 3;
    Horizon.sunExclusionDeg = 25;
    Horizon.moonExclusionDeg = 10;
    Horizon.minAltitudeM = 150e3;
    Horizon.maxAltitudeM = 2000e3;
    Horizon.referenceAltitudeM = 500e3;
    Horizon.altitudeNoiseSensitivity = 0.20;
end
