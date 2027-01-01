%==========================================================================
% mainHSNS.m - Earth/Horizon Sensor Simulation
%==========================================================================
%
% DESCRIPTION:
%   Standalone validation of the modular Earth/Horizon Sensor (HSNS). The
%   script propagates an LEO truth trajectory, aligns the validation boresight
%   with the initial nadir direction, generates noisy nadir-vector measurements,
%   and verifies altitude, bright-body-intrusion, FOV, rate, and degradation
%   behavior over approximately one orbit.
%
% PURPOSE:
%   Provides an independent engineering test of the Horizon Sensor prior to
%   its use by the integrated Sensor Manager and MEKF. The abbreviation HSNS
%   is used for the standalone main file while the implementation remains in
%   functions/sensors/Horizon/ and retains the explicit HORIZON packet type.
%
% ALGORITHM:
%   The spacecraft-to-Earth-center unit vector is transformed to Body/Sensor
%   coordinates. Sensor visibility constraints are evaluated and tangent-plane
%   bias/noise are applied. Measurement covariance scales with altitude and
%   generic temporal degradation before the vector is packetized.
%
% WORKFLOW:
%   1. Initialize Horizon Sensor and representative LEO ground truth
%   2. Align standalone validation boresight with initial nadir direction
%   3. Generate native-rate nadir measurements and availability metadata
%   4. Compare measured and true Body-frame nadir vectors
%   5. Generate diagnostic figures in figures/HSNS/
%
% KEY FEATURES:
%   - Configurable position/orientation, FOV, altitude range, and detector mode
%   - Sun/Moon intrusion, rate limit, self-occlusion, and degradation handling
%   - Altitude-dependent angular covariance and tangent-plane bias/noise
%   - Support for earth_vector and limb_angles output modes
%   - Common health/failure/quality measurement-packet interface
%
% OUTPUTS:
%   - HSNS Body-frame nadir-vector measurement history
%   - Angular-error, availability, quality, altitude, and intrusion statistics
%   - Five diagnostic figures saved under figures/HSNS/
%
% CONFIGURATION:
%   - Sensor parameters:      Edit initializeHorizonSensor.m or structure below
%   - Installed mounting:     Edit defaultSensorConfig.m
%   - Degradation/failures:  Edit Horizon.common
%==========================================================================

clear;
close all;
clc;
cfg = setupGideon(42);

%% ========================================================================
% 1. HORIZON SENSOR HARDWARE PARAMETERS
% =========================================================================

config = createDefaultGideonConfig(42);
Horizon = config.sensors.Horizon;
Horizon.common.enabled = true;
Horizon.mode = "earth_vector";

%% ========================================================================
% 2. SIMULATION SETTINGS & GROUND TRUTH GENERATION
% =========================================================================

epoch   = config.simulation.epoch;
tTotal = resolveMainDuration(90*60,cfg.quick.duration.horizonS); % Full/quick duration [s]
t       = 0:Horizon.common.dt:tTotal;
N       = numel(t);

orbitalElems          = initializeOrbit(epoch);
[scParams, attParams] = initializeSpacecraft();
truth = generateGroundTruth(t, epoch, orbitalElems, scParams, attParams, cfg.truthRate);

% Align the standalone validation mounting with the initial nadir line of
% sight. This does not modify the installed default configuration globally.
dcmECI2B0 = quat2dcm(truth.qTrue(:,1));
nadirECI0 = -truth.rECI(:,1)/norm(truth.rECI(:,1));
nadirBody0 = dcmECI2B0*nadirECI0;
halfBody = config.spacecraft.bodyDimensionsM/2;
surfaceScale = min(halfBody./max(abs(nadirBody0),1e-12));
validationPosition = surfaceScale*nadirBody0;
Horizon = setSensorMounting(Horizon,validationPosition,dcmFromBoresight(nadirBody0,0));

fprintf('\n=== HSNS Ground Truth Complete (%d samples at %.1f Hz) ===\n', N, Horizon.common.rate);

%% ========================================================================
% 3. GENERATE EARTH/HORIZON SENSOR MEASUREMENTS
% =========================================================================

nadirVectorMeas = nan(3,N);
nadirVectorTrue = nan(3,N);
quality         = zeros(1,N);
valid           = false(1,N);
altitudeKm      = zeros(1,N);
sunSepDeg       = zeros(1,N);
moonSepDeg      = zeros(1,N);
angularErrorDeg = nan(1,N);
runtime         = struct();

for k = 1:N
    inst = extractTruthSample(truth,k);
    env  = buildEnvironmentState(config,t(k),inst);
    [packet,runtime] = generateHorizonMeasurement(Horizon,t(k),inst,env,runtime);

    nadirVectorTrue(:,k) = packet.metadata.trueNadirVectorBody;
    altitudeKm(k) = packet.metadata.altitudeM/1e3;
    sunSepDeg(k) = packet.metadata.sunSeparationDeg;
    moonSepDeg(k) = packet.metadata.moonSeparationDeg;
    quality(k) = packet.quality;
    valid(k) = packet.valid;

    if packet.valid && packet.type=="HORIZON"
        nadirVectorMeas(:,k) = packet.value(:);
        c = max(min(dot(packet.value(:),nadirVectorTrue(:,k)),1),-1);
        angularErrorDeg(k) = acosd(c);
    end
end

%% ========================================================================
% 4. VALIDATION AND ERROR ANALYSIS
% =========================================================================

validError = angularErrorDeg(valid & isfinite(angularErrorDeg));
fprintf('\n=== HSNS Validation and Error Analysis ===\n');
fprintf(' Valid measurements:     %.2f %%\n',100*mean(valid));
fprintf(' Altitude range:          %.2f to %.2f km\n',min(altitudeKm),max(altitudeKm));
fprintf(' Minimum Sun separation:  %.2f deg\n',min(sunSepDeg));
fprintf(' Minimum Moon separation: %.2f deg\n',min(moonSepDeg));
if ~isempty(validError)
    fprintf(' Mean angular error:      %.5f deg\n',mean(validError));
    fprintf(' RMS angular error:       %.5f deg\n',sqrt(mean(validError.^2)));
    sortedError = sort(validError); p95 = sortedError(max(1,ceil(0.95*numel(sortedError))));
    fprintf(' 95th percentile error:   %.5f deg\n',p95);
    fprintf(' Maximum angular error:   %.5f deg\n',max(validError));
else
    fprintf(' No valid HSNS measurements were produced.\n');
end

%% ========================================================================
% 5. RESULTS VISUALIZATION
% =========================================================================

saveFlag = 1;
rasterDPI = config.simulation.plotting.dpi;
results.nadirVectorMeas = nadirVectorMeas;
results.nadirVectorTrue = nadirVectorTrue;
results.quality = quality;
results.valid = valid;
results.altitudeKm = altitudeKm;
results.sunSepDeg = sunSepDeg;
results.moonSepDeg = moonSepDeg;
results.angularErrorDeg = angularErrorDeg;
plotHSNSResults(t, results, Horizon, saveFlag, rasterDPI);

fprintf('\n=== All HSNS tasks completed successfully ===\n');
