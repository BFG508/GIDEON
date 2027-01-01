function perf = computeSensorDegradation(common, t, env)
%==========================================================================
% computeSensorDegradation - Convert mission aging into sensor-performance
%                            multipliers and a normalized quality score.
%
% Inputs:
%   common - Common sensor configuration
%   t      - Current simulation time                                       [s]
%   env    - Environment state containing radiation/thermal mission data
%
% Outputs:
%   perf - Performance structure containing:
%       .progress           - Normalized degradation progress              [-]
%       .sensitivity        - Signal/sensitivity multiplier                [-]
%       .noiseMultiplier    - Measurement-noise multiplier                 [-]
%       .biasMultiplier     - Bias-amplitude multiplier                    [-]
%       .fovMultiplier      - Effective field-of-view multiplier           [-]
%       .dropoutProbability - Additional random-dropout probability        [-]
%       .quality            - Aggregate quality score in [0,1]             [-]
%
% Method:
%   A generic degradation progress variable is computed from time, total
%   ionizing dose, thermal cycles, mission fraction, or a custom function.
%   Sensor-specific models consume the resulting channel multipliers.
%==========================================================================

    if nargin < 3 || isempty(env), env = struct(); end

    perf.progress = 0;
    perf.sensitivity = 1;
    perf.noiseMultiplier = 1;
    perf.biasMultiplier = 1;
    perf.fovMultiplier = 1;
    perf.dropoutProbability = 0;
    perf.quality = 1;

    d = common.degradation;
    if ~d.enabled || lower(string(d.model)) == "none"
        return;
    end

    age = computeSensorAge(common,t,env);
    ref = max(d.lifeReference,eps);
    if lower(string(d.driver)) == "missionfraction"
        ref = 1;
    end
    model = lower(string(d.model));

    switch model
        case "linear"
            x = age/ref;
        case "exponential"
            x = 1-exp(-age/ref);
        case "piecewise"
            x = interp1(d.piecewise.x,d.piecewise.y,age/ref,'linear','extrap');
        case "custom"
            if isempty(d.customFcn)
                error('GIDEON:DegradationModel','Custom degradation requires customFcn.');
            end
            x = d.customFcn(age,common,env);
        otherwise
            error('GIDEON:DegradationModel','Unsupported degradation model: %s',model);
    end

    x = min(max(x,0),1);
    e = d.endOfLife;

    perf.progress = x;
    perf.sensitivity = max(d.floor,1+x*(e.sensitivity-1));
    perf.noiseMultiplier = max(d.floor,1+x*(e.noiseMultiplier-1));
    perf.biasMultiplier = max(d.floor,1+x*(e.biasMultiplier-1));
    perf.fovMultiplier = max(d.floor,1+x*(e.fovMultiplier-1));
    perf.dropoutProbability = min(max(x*e.dropoutProbability,0),1);
    perf.quality = min(max(perf.sensitivity/perf.noiseMultiplier,d.floor),1);
end
