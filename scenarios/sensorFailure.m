function config = sensorFailure(seed)
%==========================================================================
% sensorFailure - Configure a multi-fault scenario for FDIR and AOCS mode
%                 reconfiguration studies.
%
% Outputs:
%   config - Complete modular GIDEON configuration
%==========================================================================

    if nargin<1||isempty(seed),seed=42;end
    config=nominalLEO(seed);
    config.simulation.durationS=600;

    config.sensors.STR(1).common.failure.enabled=true;
    config.sensors.STR(1).common.failure.mode="hard";
    config.sensors.STR(1).common.failure.startTimeS=150;
    if numel(config.sensors.STR)>1
        config.sensors.STR(2).common.failure.enabled=true;
        config.sensors.STR(2).common.failure.mode="hard";
        config.sensors.STR(2).common.failure.startTimeS=180;
    end

    config.sensors.FSS.common.failure.enabled=true;
    config.sensors.FSS.common.failure.mode="noise_increase";
    config.sensors.FSS.common.failure.startTimeS=250;
    config.sensors.FSS.common.failure.value=5;

    config.sensors.MAG.common.failure.enabled=true;
    config.sensors.MAG.common.failure.mode="bias_jump";
    config.sensors.MAG.common.failure.startTimeS=350;
    config.sensors.MAG.common.failure.value=0.03;

    config.sensors.CSS.common.failure.enabled=true;
    config.sensors.CSS.common.failure.mode="dropout";
    config.sensors.CSS.common.failure.startTimeS=450;
    config.sensors.CSS.common.failure.probability=0.25;
end
