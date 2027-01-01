function simulation = defaultSimulationConfig()
%==========================================================================
% defaultSimulationConfig - Define common GIDEON simulation settings.
%
% Outputs:
%   simulation - Simulation timing, epoch, independent RNG streams,
%                truth rate, and mission-duration configuration
%==========================================================================

    simulation.seed = 42;            % Legacy/master seed
    simulation.hardwareSeed = 42;    % Sensor/hardware realization
    simulation.truthSeed = 10042;    % Orbit/plant realization
    simulation.measurementSeed = 100042; % Measurement stochastic processes
    simulation.failureSeed = 200042; % Fault-injection stochastic processes
    simulation.actuatorSeed = 300042;% Actuator stochastic processes
    simulation.navigationSeed = 400042; % Navigation initial-estimate realization

    simulation.epoch = datetime(2026,1,1,0,0,0,'TimeZone','UTC');
    simulation.durationS = 3600;
    simulation.truthRateHz = 20;
    simulation.baseRateHz = 120;
    simulation.missionDurationS = 5*365.25*86400;

    % Quick regression profile. These durations are intentionally long enough
    % to exercise every algorithm/sensor path, but they do not attempt to
    % reproduce the statistical quality of the standalone/full-duration runs.
    simulation.quick.plotDPI = 120;
    simulation.quick.duration.imuS = 120;
    simulation.quick.duration.magS = 300;
    simulation.quick.duration.gnssS = 300;
    simulation.quick.duration.cssS = 300;
    simulation.quick.duration.fssS = 300;
    simulation.quick.duration.horizonS = 300;
    simulation.quick.duration.ekfAttitudeS = 120;
    simulation.quick.duration.ekfNavigationS = 120;
    simulation.quick.duration.sensorArchitectureS = 60;

    % Figure export configuration (edit this list to select output types).
    simulation.plotting.formats = ".png";
    simulation.plotting.visible = false; % Create figures off-screen; still export normally
    simulation.plotting.dpi = 300;
    simulation.plotting.tileSpacing = 'compact';
    simulation.plotting.padding = 'compact';
end
