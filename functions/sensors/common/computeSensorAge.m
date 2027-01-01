function age = computeSensorAge(common, t, env)
%==========================================================================
% computeSensorAge - Resolve the active degradation driver for one sensor.
%
% Inputs:
%   common - Common sensor configuration
%   t      - Current simulation time                                       [s]
%   env    - Environment state; optional
%
% Outputs:
%   age - Scalar degradation-driver value in the units selected by
%         common.degradation.driver
%==========================================================================

    if nargin < 3 || isempty(env), env = struct(); end
    driver = lower(string(common.degradation.driver));

    switch driver
        case "time"
            age = max(t,0);
        case "radiationdose"
            age = fieldOrDefault(env,'totalIonizingDoseKrad',0);
        case "thermalcycles"
            age = fieldOrDefault(env,'thermalCycles',0);
        case "missionfraction"
            age = fieldOrDefault(env,'missionFraction',0);
        case "custom"
            age = max(t,0);
        otherwise
            error('GIDEON:DegradationDriver','Unsupported degradation driver: %s',driver);
    end
end

function value = fieldOrDefault(s, name, defaultValue)
    if isstruct(s) && isfield(s,name)
        value = s.(name);
    else
        value = defaultValue;
    end
end
