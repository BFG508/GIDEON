function common = initializeSensorCommon(name, type, rate, positionBodyM, dcmB2S)
%==========================================================================
% initializeSensorCommon - Create the common configuration shared by all
%                          GIDEON sensor models.
%
% Inputs:
%   name           - Unique sensor instance name                            [-]
%   type           - Sensor type identifier                                [-]
%   rate           - Native measurement rate                              [Hz]
%   positionBodyM - Sensor reference-point position in Body frame          [m]
%   dcmB2S        - Body-to-Sensor direction cosine matrix                 [-]
%
% Outputs:
%   common - Common sensor configuration containing enable state, mounting,
%            timing, power, health, degradation, failure, and occlusion data
%
% Method:
%   The structure returned here forms the contract used by Sensor Manager,
%   health/degradation utilities, FDIR, power allocation, and all individual
%   sensor models. Sensor-specific parameters remain outside this structure.
%
% Notes:
%   dcmB2S transforms vectors expressed in Body coordinates into the local
%   sensor frame. dcmS2B is stored explicitly as its transpose.
%==========================================================================

    if nargin < 1 || isempty(name), name = "SENSOR"; end
    if nargin < 2 || isempty(type), type = "GENERIC"; end
    if nargin < 3 || isempty(rate), rate = 1; end
    if nargin < 4 || isempty(positionBodyM), positionBodyM = zeros(3,1); end
    if nargin < 5 || isempty(dcmB2S), dcmB2S = eye(3); end

    validateattributes(rate, {'numeric'}, {'scalar','positive','finite'});
    validateattributes(positionBodyM, {'numeric'}, {'size',[3,1],'finite'});
    validateattributes(dcmB2S, {'numeric'}, {'size',[3,3],'finite'});

    common.name    = string(name);
    common.type    = upper(string(type));
    common.enabled = true;
    common.rate    = rate;
    common.dt      = 1/rate;

    common.mount.positionBodyM = positionBodyM(:);
    common.mount.dcmB2S        = dcmB2S;
    common.mount.dcmS2B        = dcmB2S.';

    common.powerW        = 1.0;
    common.powerPriority  = 5;       % 1 = highest priority


    common.degradation.enabled       = false;
    common.degradation.driver        = "time";       % time | radiationDose | thermalCycles | missionFraction | custom
    common.degradation.model         = "linear";     % none | linear | exponential | piecewise | custom
    common.degradation.lifeReference = 5*365.25*86400; % [driver units]
    common.degradation.floor         = 0.05;
    common.degradation.endOfLife.sensitivity       = 0.85;
    common.degradation.endOfLife.noiseMultiplier   = 1.50;
    common.degradation.endOfLife.biasMultiplier    = 1.50;
    common.degradation.endOfLife.fovMultiplier     = 0.98;
    common.degradation.endOfLife.dropoutProbability = 0.01;
    common.degradation.piecewise.x = [0, 1];
    common.degradation.piecewise.y = [0, 1];
    common.degradation.customFcn = [];

    common.failure.enabled     = false;
    common.failure.mode        = "none";  % hard | stuck | bias_jump | noise_increase | scale_factor | intermittent | dropout
    common.failure.startTimeS = inf;
    common.failure.durationS  = inf;
    common.failure.value       = 1;
    common.failure.dutyCycle   = 0.5;
    common.failure.periodS    = 10;
    common.failure.probability = 1;
    common.failure.seed        = 1; % independent fault-injection RNG stream

    common.occlusion.enabled = false;
    common.occlusion.keepOutCones = struct( ...
        'axisBody', {}, 'halfAngleDeg', {}, 'name', {});
    common.occlusion.bodyBox.enabled = false;
    common.occlusion.bodyBox.dimensionsM = [1;1;1];
end
