function orbit = defaultOrbitConfig()
%==========================================================================
% defaultOrbitConfig - Define a physically constrained LEO initialization.
%
% Outputs:
%   orbit - Nominal orbital elements and optional bounded randomization.
%
% Notes:
%   Randomization is expressed in perigee/apogee altitude rather than
%   independently sampling semi-major axis and eccentricity. This prevents
%   accidental generation of unrealistically low LEO perigees.
%==========================================================================

    orbit.randomize = false;
    orbit.perigeeAltitudeM = 500e3;
    orbit.apogeeAltitudeM = 550e3;
    orbit.inclinationDeg = 97.5;
    orbit.raanDeg = 20;
    orbit.aopDeg = 0;
    orbit.trueAnomalyDeg = 0;

    orbit.random.perigeeAltitudeRangeM = [400e3, 600e3];
    orbit.random.apogeeAltitudeRangeM = [450e3, 800e3];
    orbit.random.minimumPerigeeAltitudeM = 250e3;
    orbit.random.inclinationRangeDeg = [0, 180];
    orbit.random.RAANRangeDeg = [0, 360];
    orbit.random.AOPRangeDeg = [0, 360];
    orbit.random.trueAnomalyRangeDeg = [0, 360];
end
