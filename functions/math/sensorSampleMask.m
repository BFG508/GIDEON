function mask = sensorSampleMask(t, sampleTime)
%==========================================================================
% sensorSampleMask - Identify native sensor-sampling instants on a common
%                    simulation time vector.
%
% Inputs:
%   t          - Common simulation time vector                             [s]
%   sampleTime - Native sensor sampling period                             [s]
%
% Outputs:
%   mask       - Logical vector, true only at valid sensor sample instants
%
% Method:
%   The elapsed time is normalized by sampleTime and compared with the
%   nearest integer using a floating-point-tolerant phase test. The first
%   time sample is always retained as a valid sensor epoch.
%
% Notes:
%   This utility prevents sensor stochastic processes from being propagated
%   at the faster common integration rate when the sensor itself is slower.
%==========================================================================

    if sampleTime <= 0
        error('sensorSampleMask: sampleTime must be positive.');
    end
    t = t(:)';
    phase = (t - t(1)) / sampleTime;
    tol = 100 * eps(max(1, max(abs(phase))));
    mask = abs(phase - round(phase)) <= max(tol, 1e-10);
    if ~isempty(mask)
        mask(1) = true;
    end
end
