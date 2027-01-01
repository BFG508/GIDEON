function sensors = defaultSensorConfig(spacecraft)
%==========================================================================
% defaultSensorConfig - Assemble all GIDEON sensor models through the common
%                       modular sensor interface.
%
% Inputs:
%   spacecraft - Spacecraft geometry configuration; optional
%
% Outputs:
%   sensors - Structure containing IMU, MAG, GNSS, STR, CSS, FSS, and
%             Horizon Sensor configurations
%
% Notes:
%   IMU, MAG, GNSS, STR, and CSS are enabled by default. FSS and Horizon are
%   installed but disabled so they can be activated by scenario/configuration
%   without source-code changes.
%==========================================================================

    if nargin < 1 || isempty(spacecraft), spacecraft = defaultSpacecraftConfig(); end

    sensors.IMU = initializeIMU();
    sensors.MAG = initializeMAG();
    sensors.GNSS = initializeGNSS();
    sensors.STR = initializeSTR(2);
    sensors.CSS = initializeCSS();
    sensors.FSS = initializeFSS();
    sensors.Horizon = initializeHorizonSensor();

    % Optical sensors consume the same configurable spacecraft keep-out cones.
    for k = 1:numel(sensors.STR)
        sensors.STR(k).common.occlusion.enabled = true;
        sensors.STR(k).common.occlusion.keepOutCones = spacecraft.keepOutCones;
        sensors.STR(k).common.occlusion.bodyBox.enabled = true;
        sensors.STR(k).common.occlusion.bodyBox.dimensionsM = spacecraft.bodyDimensionsM;
    end
    for k = 1:numel(sensors.CSS.heads)
        sensors.CSS.heads(k).common.occlusion.enabled = true;
        sensors.CSS.heads(k).common.occlusion.keepOutCones = spacecraft.keepOutCones;
        sensors.CSS.heads(k).common.occlusion.bodyBox.enabled = true;
        sensors.CSS.heads(k).common.occlusion.bodyBox.dimensionsM = spacecraft.bodyDimensionsM;
    end
    sensors.FSS.common.occlusion.enabled = true;
    sensors.FSS.common.occlusion.keepOutCones = spacecraft.keepOutCones;
    sensors.FSS.common.occlusion.bodyBox.enabled = true;
    sensors.FSS.common.occlusion.bodyBox.dimensionsM = spacecraft.bodyDimensionsM;
    sensors.Horizon.common.occlusion.enabled = true;
    sensors.Horizon.common.occlusion.keepOutCones = spacecraft.keepOutCones;
    sensors.Horizon.common.occlusion.bodyBox.enabled = true;
    sensors.Horizon.common.occlusion.bodyBox.dimensionsM = spacecraft.bodyDimensionsM;
end
