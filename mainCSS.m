%==========================================================================
% mainCSS.m - Coarse Sun Sensor Simulation
%==========================================================================
%
% DESCRIPTION:
%   Standalone validation of the modular multi-head Coarse Sun Sensor (CSS)
%   array. The script propagates the spacecraft truth trajectory, evaluates
%   eclipse and optical-visibility conditions, generates individual head
%   photocurrents, reconstructs the Body-frame Sun vector, and compares the
%   reconstructed direction with ground truth.
%
% PURPOSE:
%   Provides an engineering-level test of CSS geometry, mounting, cosine
%   response, multi-head reconstruction, noise, quantization, saturation,
%   temporal degradation, eclipse behavior, and fault-ready measurement
%   packet generation independently of the integrated Sensor Manager.
%
% ALGORITHM:
%   For each native CSS sample time:
%     1. Evaluate Sun direction and eclipse illumination from ground truth
%     2. Project the Sun direction into each independently mounted CSS head
%     3. Apply FOV, occlusion, cosine response, electrical errors, and noise
%     4. Reconstruct the Body-frame Sun vector using weighted least squares
%     5. Compute angular error, quality, valid-head count, and availability
%
% WORKFLOW:
%   1. Initialize the default six-head CSS array
%   2. Generate centralized orbital, attitude, and environmental truth
%   3. Generate CSS measurement packets at the native sensor rate
%   4. Validate reconstructed Sun-vector accuracy and sensor availability
%   5. Generate diagnostic figures in figures/CSS/
%
% KEY FEATURES:
%   - Six independently configurable +/-Body-axis CSS heads
%   - Position/orientation mounting through the common sensor interface
%   - Eclipse, FOV, keep-out-cone, and spacecraft self-occlusion handling
%   - Cosine response, dark current, bias, white noise, saturation, and ADC
%   - Generic degradation and failure infrastructure
%   - Weighted multi-head Sun-vector reconstruction with covariance output
%
% OUTPUTS:
%   - CSS measurement packet history and per-head photocurrents
%   - Sun-vector angular-error and sensor-quality statistics
%   - Head availability/duty-cycle statistics
%   - Five diagnostic figures saved under figures/CSS/
%
% CONFIGURATION:
%   - Sensor parameters:      Edit initializeCSS.m or the CSS structure below
%   - Mounting/occlusion:     Edit defaultSensorConfig.m/defaultSpacecraftConfig.m
%   - Degradation/failures:  Edit CSS.common or individual head .common fields
%==========================================================================

clear;
close all;
clc;
cfg = setupGideon(42);

%% ========================================================================
% 1. CSS HARDWARE PARAMETERS
% =========================================================================

config = createDefaultGideonConfig(42);
CSS = config.sensors.CSS;
CSS.common.enabled = true;
for k = 1:numel(CSS.heads)
    CSS.heads(k).common.enabled = true;
end

%% ========================================================================
% 2. SIMULATION SETTINGS & GROUND TRUTH GENERATION
% =========================================================================

epoch   = config.simulation.epoch;
tTotal = resolveMainDuration(90*60,cfg.quick.duration.cssS); % Full/quick duration [s]
t       = 0:CSS.common.dt:tTotal;
N       = numel(t);

orbitalElems          = initializeOrbit(epoch);
[scParams, attParams] = initializeSpacecraft();
truth = generateGroundTruth(t, epoch, orbitalElems, scParams, attParams, cfg.truthRate);

fprintf('\n=== CSS Ground Truth Complete (%d samples at %.1f Hz) ===\n', N, CSS.common.rate);

%% ========================================================================
% 3. GENERATE COARSE SUN SENSOR MEASUREMENTS
% =========================================================================

nHeads = numel(CSS.heads);
currentsA      = nan(nHeads,N);
validHeads      = false(nHeads,N);
sunVectorMeas   = nan(3,N);
sunVectorTrue   = nan(3,N);
quality         = zeros(1,N);
valid           = false(1,N);
illumination    = zeros(1,N);
angularErrorDeg = nan(1,N);
runtime         = struct();

for k = 1:N
    inst = extractTruthSample(truth,k);
    env  = buildEnvironmentState(config,t(k),inst);
    [packet,runtime] = generateCSSMeasurement(CSS,t(k),inst,env,runtime);

    illumination(k) = env.illuminationFraction;
    currentsA(:,k) = packet.metadata.currentsA;
    validHeads(:,k) = packet.metadata.validHeads;
    sunVectorTrue(:,k) = packet.metadata.trueSunVectorBody;
    quality(k) = packet.quality;
    valid(k) = packet.valid;

    if packet.valid
        sunVectorMeas(:,k) = packet.value(:);
        c = max(min(dot(packet.value(:),sunVectorTrue(:,k)),1),-1);
        angularErrorDeg(k) = acosd(c);
    end
end

%% ========================================================================
% 4. VALIDATION AND ERROR ANALYSIS
% =========================================================================

validError = angularErrorDeg(valid & isfinite(angularErrorDeg));
fprintf('\n=== CSS Validation and Error Analysis ===\n');
fprintf(' Valid vector solutions: %.2f %%\n',100*mean(valid));
fprintf(' Mean valid heads:       %.2f / %d\n',mean(sum(validHeads,1)),nHeads);
if ~isempty(validError)
    fprintf(' Mean angular error:     %.4f deg\n',mean(validError));
    fprintf(' RMS angular error:      %.4f deg\n',sqrt(mean(validError.^2)));
    sortedError = sort(validError); p95 = sortedError(max(1,ceil(0.95*numel(sortedError))));
    fprintf(' 95th percentile error:  %.4f deg\n',p95);
    fprintf(' Maximum angular error:  %.4f deg\n',max(validError));
else
    fprintf(' No valid CSS Sun-vector solutions were produced.\n');
end

for h = 1:nHeads
    fprintf(' %-8s valid duty cycle: %.2f %%\n',CSS.heads(h).common.name,100*mean(validHeads(h,:)));
end

%% ========================================================================
% 5. RESULTS VISUALIZATION
% =========================================================================

saveFlag = 1;
rasterDPI = config.simulation.plotting.dpi;
results.currentsA = currentsA;
results.validHeads = validHeads;
results.sunVectorMeas = sunVectorMeas;
results.sunVectorTrue = sunVectorTrue;
results.quality = quality;
results.valid = valid;
results.illumination = illumination;
results.angularErrorDeg = angularErrorDeg;
plotCSSResults(t, results, CSS, saveFlag, rasterDPI);

fprintf('\n=== All CSS tasks completed successfully ===\n');
