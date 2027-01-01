function FSS = initializeFSS()
%==========================================================================
% initializeFSS - Initialize a modular Fine Sun Sensor model.
%
% Outputs:
%   FSS - Fine Sun Sensor configuration including common interface, mounting,
%         angular accuracy, FOV, quantization, rate sensitivity, and aging
%==========================================================================

    dcmB2S = dcmFromBoresight([1;0;0],0);
    FSS.common = initializeSensorCommon("FSS1","FSS",5,[0.40;0;0],dcmB2S);
    FSS.common.enabled = false;
    FSS.common.powerW = 3.0;
    FSS.common.powerPriority = 2;

    FSS.fovDeg = 60;
    FSS.accuracyCrossDeg = 0.02;
    FSS.accuracyAlongDeg = 0.02;
    % Deterministic focal-plane zero offsets identified by ground calibration.
    % generateFSSMeasurement simulates them in the raw angles and removes the
    % nominal coefficients before publishing the calibrated packet. Aging can
    % leave a deliberate residual through biasMultiplier for resilience tests.
    FSS.biasAlphaDeg = 0.002;
    FSS.biasBetaDeg = -0.001;
    FSS.quantizationBits = 16;
    FSS.maxAngularRateDegS = 5;
    FSS.rateNoiseCoeffDegPerDegS = 0.002;
end
