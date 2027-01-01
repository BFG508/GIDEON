function config = createDefaultGideonConfig(seed)
%==========================================================================
% createDefaultGideonConfig - Assemble a complete reproducible GIDEON
%                             configuration in one editable structure.
%
% Inputs:
%   seed   - Master hardware/configuration RNG seed; optional, default = 42
%
% Outputs:
%   config - Simulation, orbit, environment, spacecraft, sensors, AOCS,
%            actuator, and EPS configuration.
%
% Reproducibility:
%   Independent seeds prevent measurement/failure/actuator randomness from
%   changing the physical truth or randomized hardware realization.
%==========================================================================

    if nargin<1 || isempty(seed), seed=42; end
    previousRng = rng;
    cleanup = onCleanup(@()rng(previousRng));
    rng(seed,'twister');

    config.simulation = defaultSimulationConfig();
    config.simulation.seed = seed;
    config.simulation.hardwareSeed = seed;
    config.simulation.truthSeed = seed + 10000;
    config.simulation.measurementSeed = seed + 100000;
    config.simulation.failureSeed = seed + 200000;
    config.simulation.actuatorSeed = seed + 300000;
    config.simulation.navigationSeed = seed + 400000;

    config.orbit = defaultOrbitConfig();
    config.environment = defaultEnvironmentConfig();
    config.spacecraft = defaultSpacecraftConfig();
    config.sensors = defaultSensorConfig(config.spacecraft);
    config.aocs = defaultAOCSConfig();
    config.actuators.reactionWheels = initializeReactionWheels();
    config.actuators.reactionWheels.randomSeed = config.simulation.actuatorSeed + 1;
    config.actuators.magnetorquers = initializeMagnetorquers();
    config.eps = initializeSimpleEPS();

    % Assign deterministic, per-sensor fault streams. Measurement noise keeps
    % using the independent measurement stream selected by the runner.
    config.sensors = assignFailureSeeds(config.sensors,config.simulation.failureSeed);
end

function sensors = assignFailureSeeds(sensors,baseSeed)
    sensors.IMU.common.failure.seed = baseSeed + 1;
    sensors.IMU.gyro.common.failure.seed = baseSeed + 2;
    sensors.IMU.accel.common.failure.seed = baseSeed + 3;
    sensors.MAG.common.failure.seed = baseSeed + 10;
    sensors.GNSS.common.failure.seed = baseSeed + 20;
    for k=1:numel(sensors.STR)
        sensors.STR(k).common.failure.seed = baseSeed + 30 + k;
    end
    sensors.CSS.common.failure.seed = baseSeed + 40;
    for k=1:numel(sensors.CSS.heads)
        sensors.CSS.heads(k).common.failure.seed = baseSeed + 50 + k;
    end
    sensors.FSS.common.failure.seed = baseSeed + 60;
    sensors.Horizon.common.failure.seed = baseSeed + 70;
end
