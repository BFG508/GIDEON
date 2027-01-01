function env = buildEnvironmentState(config, t, truth)
%==========================================================================
% buildEnvironmentState - Assemble common instantaneous environmental data
%                         used by sensors, actuators, power, and degradation.
%
% Inputs:
%   config - Complete GIDEON configuration
%   t      - Current simulation time                                       [s]
%   truth  - Instantaneous spacecraft truth structure
%
% Outputs:
%   env - Eclipse, illumination, Sun direction, radiation dose, thermal
%         cycles, mission fraction, and power-gate structure
%==========================================================================

    eclipse = computeEclipseState(truth.rECI(:),truth.sunPosECI(:));
    sunDirECI = truth.sunPosECI(:)-truth.rECI(:);
    sunDirECI = sunDirECI/norm(sunDirECI);

    phys = gideonConstants();
    secondsPerYear = phys.daysPerJulianYear*phys.secondsPerDay;
    semiMajorAxis = 1/(2/norm(truth.rECI)-norm(truth.vECI)^2/phys.muEarthM3S2);
    orbitalPeriod = 2*pi*sqrt(semiMajorAxis^3/phys.muEarthM3S2);
    env.eclipseState = eclipse.state;
    env.illuminationFraction = eclipse.illuminationFraction;
    env.sunDirectionECI = sunDirECI;
    env.moonPositionECI = moonPosition(truth.epoch);
    moonDir=env.moonPositionECI(:)-truth.rECI(:);
    env.moonDirectionECI=moonDir/norm(moonDir);
    env.totalIonizingDoseKrad = config.environment.radiation.doseRateKradPerYear*t/secondsPerYear;
    env.thermalCycles = config.environment.thermal.cyclesPerOrbit*t/orbitalPeriod;
    env.missionFraction = min(max(t/max(config.simulation.missionDurationS,eps),0),1);
    env.powerGate = struct();
end
