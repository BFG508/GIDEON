function sensor = setSensorMounting(sensor, positionBodyM, dcmB2S)
%==========================================================================
% setSensorMounting - Update sensor position and orientation while preserving
%                     the common Body/Sensor DCM convention.
%
% Inputs:
%   sensor         - Sensor structure containing .common
%   positionBodyM - New Body-frame sensor reference position              [m]
%   dcmB2S        - New Body-to-Sensor direction cosine matrix             [-]
%
% Outputs:
%   sensor - Updated sensor structure with consistent dcmB2S/dcmS2B fields
%==========================================================================

    validateattributes(positionBodyM,{'numeric'},{'size',[3,1],'finite'});
    validateattributes(dcmB2S,{'numeric'},{'size',[3,3],'finite'});
    sensor.common.mount.positionBodyM=positionBodyM(:);
    sensor.common.mount.dcmB2S=dcmB2S;
    sensor.common.mount.dcmS2B=dcmB2S.';

    % Composite IMUs expose independent gyro/accelerometer packets but share
    % the same physical housing unless the user later overrides a channel.
    if isfield(sensor,'gyro') && isfield(sensor.gyro,'common')
        sensor.gyro.common.mount=sensor.common.mount;
    end
    if isfield(sensor,'accel') && isfield(sensor.accel,'common')
        sensor.accel.common.mount=sensor.common.mount;
    end
    validateSensorConfig(sensor);
end
