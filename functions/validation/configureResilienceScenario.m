function config = configureResilienceScenario(name, seed, campaignDurationS)
%==========================================================================
% configureResilienceScenario - Build one resilience scenario on the common
%                               Monte Carlo campaign horizon.
%
% Inputs:
%   name               - Scenario identifier
%   seed               - Deterministic hardware/configuration seed
%   campaignDurationS - Common campaign duration [s]
%
% Outputs:
%   config - Complete modular GIDEON configuration
%
% Important:
%   sensorDegradation and sensorFailure are useful standalone 600 s demos.
%   A shorter resilience Monte Carlo must not silently keep their 600 s aging
%   and fault schedules. This helper maps those scenario definitions onto the
%   requested campaign horizon while preserving their intended EOL/fault
%   progression. Numerical rates and sensor models are not changed.
%==========================================================================

    if nargin<2||isempty(seed),seed=42;end
    if nargin<3||isempty(campaignDurationS),campaignDurationS=180;end
    name=lower(string(name));

    switch name
        case "nominal"
            config=nominalLEO(seed);
        case "aging"
            config=sensorDegradation(seed);
        case "dropout"
            config=nominalLEO(seed);
            config.sensors.CSS.common.failure.enabled=true;
            config.sensors.CSS.common.failure.mode="dropout";
            config.sensors.CSS.common.failure.startTimeS=30;
            config.sensors.CSS.common.failure.probability=0.3;
        case "bias_drift"
            config=sensorDegradation(seed);
            config.sensors.MAG.common.degradation.endOfLife.biasMultiplier=4;
        case "degraded_accuracy"
            config=sensorDegradation(seed);
            config.sensors.FSS.common.degradation.endOfLife.noiseMultiplier=6;
        case "reconfiguration"
            config=sensorFailure(seed);
        otherwise
            error('GIDEON:Scenario','Unknown resilience scenario: %s',name);
    end

    originalDuration=config.simulation.durationS;
    config.simulation.durationS=campaignDurationS;

    if ismember(name,["aging","bias_drift","degraded_accuracy"])
        config.sensors=alignDegradationLife(config.sensors,campaignDurationS);
    end

    if name=="reconfiguration" && originalDuration>0
        config.sensors=rescaleFailureTimes(config.sensors,campaignDurationS/originalDuration);
    end
end

function sensors=alignDegradationLife(sensors,durationS)
    topNames={'IMU','MAG','GNSS','CSS','FSS','Horizon'};
    for k=1:numel(topNames)
        name=topNames{k};
        if isfield(sensors,name)&&isfield(sensors.(name),'common')
            sensors.(name).common=setLifeReference(sensors.(name).common,durationS);
        end
    end
    sensors.IMU.gyro.common=setLifeReference(sensors.IMU.gyro.common,durationS);
    sensors.IMU.accel.common=setLifeReference(sensors.IMU.accel.common,durationS);
    for k=1:numel(sensors.STR)
        sensors.STR(k).common=setLifeReference(sensors.STR(k).common,durationS);
    end
    for k=1:numel(sensors.CSS.heads)
        sensors.CSS.heads(k).common=setLifeReference(sensors.CSS.heads(k).common,durationS);
    end
end

function common=setLifeReference(common,durationS)
    if isfield(common,'degradation')&&common.degradation.enabled&& ...
       lower(string(common.degradation.driver))=="time"
        common.degradation.lifeReference=durationS;
    end
end

function sensors=rescaleFailureTimes(sensors,scale)
    topNames={'IMU','MAG','GNSS','CSS','FSS','Horizon'};
    for k=1:numel(topNames)
        name=topNames{k};
        if isfield(sensors,name)&&isfield(sensors.(name),'common')
            sensors.(name).common=scaleFailure(sensors.(name).common,scale);
        end
    end
    sensors.IMU.gyro.common=scaleFailure(sensors.IMU.gyro.common,scale);
    sensors.IMU.accel.common=scaleFailure(sensors.IMU.accel.common,scale);
    for k=1:numel(sensors.STR)
        sensors.STR(k).common=scaleFailure(sensors.STR(k).common,scale);
    end
    for k=1:numel(sensors.CSS.heads)
        sensors.CSS.heads(k).common=scaleFailure(sensors.CSS.heads(k).common,scale);
    end
end

function common=scaleFailure(common,scale)
    if ~isfield(common,'failure')||~common.failure.enabled,return;end
    if isfinite(common.failure.startTimeS)
        common.failure.startTimeS=common.failure.startTimeS*scale;
    end
    if isfinite(common.failure.durationS)
        common.failure.durationS=common.failure.durationS*scale;
    end
    if isfield(common.failure,'periodS')&&isfinite(common.failure.periodS)
        common.failure.periodS=common.failure.periodS*scale;
    end
end
