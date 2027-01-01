function availability = evaluateSensorAvailability(common, t, env, geometry)
%==========================================================================
% evaluateSensorAvailability - Evaluate enable, power, geometry, and random
%                              degradation dropout for one native sample.
%
% Inputs:
%   common   - Common sensor configuration
%   t        - Current simulation time                                      [s]
%   env      - Environment state; optional
%   geometry - Optional structure with .valid and .status fields
%
% Outputs:
%   availability - Structure containing .available, .status, .quality, and
%                  .degradation
%
% Notes:
%   Native scheduling is handled by Sensor Manager. A sensor that is simply
%   not scheduled at the current epoch is therefore not marked unhealthy.
%==========================================================================

    if nargin < 3 || isempty(env), env = struct(); end
    if nargin < 4 || isempty(geometry)
        geometry.valid = true;
        geometry.status = "VALID";
    end

    perf = computeSensorDegradation(common,t,env);
    availability.available = true;
    availability.status = "VALID";
    availability.quality = perf.quality;
    availability.degradation = perf;

    if ~common.enabled
        availability.available = false;
        availability.status = "DISABLED";
        return;
    end

    if isfield(env,'powerGate') && isstruct(env.powerGate) && ...
            isfield(env.powerGate,matlab.lang.makeValidName(char(common.name))) && ...
            ~env.powerGate.(matlab.lang.makeValidName(char(common.name)))
        availability.available = false;
        availability.status = "POWER_OFF";
        return;
    end

    if isfield(geometry,'valid') && ~geometry.valid
        availability.available = false;
        if isfield(geometry,'status'), availability.status = string(geometry.status); else, availability.status = "GEOMETRY"; end
        return;
    end

    if perf.dropoutProbability > 0 && rand() < perf.dropoutProbability
        availability.available = false;
        availability.status = "DEGRADED_DROPOUT";
    elseif perf.progress > 0
        availability.status = "DEGRADED";
    end
end
