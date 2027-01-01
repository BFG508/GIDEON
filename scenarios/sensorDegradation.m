function config = sensorDegradation(seed)
%==========================================================================
% sensorDegradation - Configure an accelerated aging scenario exercising the
%                     generic temporal degradation framework.
%
% Outputs:
%   config - Complete modular GIDEON configuration
%
% Notes:
%   lifeReference is intentionally shortened for simulation observability;
%   replace it with mission-life values for engineering analyses.
%==========================================================================

    if nargin<1||isempty(seed),seed=42;end
    config=nominalLEO(seed);
    config.simulation.durationS=600;
    names={'IMU','MAG','GNSS','CSS','FSS','Horizon'};
    for k=1:numel(names)
        item=config.sensors.(names{k});
        item.common.degradation.enabled=true;
        item.common.degradation.driver="time";
        item.common.degradation.model="linear";
        item.common.degradation.lifeReference=config.simulation.durationS;
        config.sensors.(names{k})=item;
    end
    config.sensors.IMU.gyro.common.degradation=config.sensors.IMU.common.degradation;
    config.sensors.IMU.accel.common.degradation=config.sensors.IMU.common.degradation;
    for k=1:numel(config.sensors.STR)
        config.sensors.STR(k).common.degradation.enabled=true;
        config.sensors.STR(k).common.degradation.driver="time";
        config.sensors.STR(k).common.degradation.lifeReference=config.simulation.durationS;
    end
    for k=1:numel(config.sensors.CSS.heads)
        config.sensors.CSS.heads(k).common.degradation=config.sensors.CSS.common.degradation;
    end
end
