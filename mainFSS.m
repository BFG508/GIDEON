%==========================================================================
% mainFSS.m - Fine Sun Sensor Simulation
%==========================================================================
%
% DESCRIPTION:
%   Standalone validation of the modular Fine Sun Sensor (FSS). The script
%   generates a representative LEO truth trajectory, aligns the validation
%   sensor boresight with the initial Sun line of sight, applies the complete
%   FSS angular-measurement model, and evaluates Body-frame Sun-vector errors.
%
% PURPOSE:
%   Validates FSS field of view, mounting, angular bias/noise, rate-dependent
%   performance, ADC quantization, optical availability, temporal degradation,
%   and fault-ready common measurement packets independently of the MEKF.
%
% ALGORITHM:
%   The ideal Sun direction is projected into the local sensor frame and
%   converted to two angular channels. Bias, stochastic error, rate penalty,
%   quantization, degradation, and availability constraints are applied before
%   transforming the measured direction back to the Body frame.
%
% WORKFLOW:
%   1. Initialize the FSS and a representative LEO spacecraft trajectory
%   2. Align the standalone validation mounting with the initial Sun direction
%   3. Generate native-rate FSS measurements through sunlight/eclipse periods
%   4. Compare measured and true Body-frame Sun vectors
%   5. Generate diagnostic figures in figures/FSS/
%
% KEY FEATURES:
%   - Fully configurable Body position and Body-to-Sensor orientation
%   - Cross/along angular accuracy and static angular bias
%   - Rate-dependent noise and maximum angular-rate constraint
%   - FOV, eclipse, self-occlusion, degradation, failure, and quantization
%   - Per-sample covariance, quality, validity, and status metadata
%
% OUTPUTS:
%   - FSS Body-frame Sun-vector history and alpha/beta angular measurements
%   - Angular-error, availability, quality, and illumination statistics
%   - Five diagnostic figures saved under figures/FSS/
%
% CONFIGURATION:
%   - Sensor parameters:      Edit initializeFSS.m or the FSS structure below
%   - Installed mounting:     Edit defaultSensorConfig.m
%   - Degradation/failures:  Edit FSS.common
%==========================================================================

clear;
close all;
clc;
cfg = setupGideon(42);

%% ========================================================================
% 1. FSS HARDWARE PARAMETERS
% =========================================================================

config = createDefaultGideonConfig(42);
FSS = config.sensors.FSS;
FSS.common.enabled = true;

%% ========================================================================
% 2. SIMULATION SETTINGS & GROUND TRUTH GENERATION
% =========================================================================

epoch   = config.simulation.epoch;
tTotal = resolveMainDuration(90*60,cfg.quick.duration.fssS); % Full/quick duration [s]
t       = 0:FSS.common.dt:tTotal;
N       = numel(t);

orbitalElems          = initializeOrbit(epoch);
[scParams, attParams] = initializeSpacecraft();
truth = generateGroundTruth(t, epoch, orbitalElems, scParams, attParams, cfg.truthRate);

% For the standalone sensor validation, point the installed FSS boresight at
% the initial Sun line of sight. The operational mounting remains configurable
% through defaultSensorConfig.m and is not modified globally by this script.
dcmECI2B0 = quat2dcm(truth.qTrue(:,1));
sunECI0 = truth.sunPosECI(:,1)-truth.rECI(:,1);
sunBody0 = dcmECI2B0*(sunECI0/norm(sunECI0));
halfBody = config.spacecraft.bodyDimensionsM/2;
surfaceScale = min(halfBody./max(abs(sunBody0),1e-12));
validationPosition = surfaceScale*sunBody0;
FSS = setSensorMounting(FSS,validationPosition,dcmFromBoresight(sunBody0,0));

fprintf('\n=== FSS Ground Truth Complete (%d samples at %.1f Hz) ===\n', N, FSS.common.rate);

%% ========================================================================
% 3. GENERATE FINE SUN SENSOR MEASUREMENTS
% =========================================================================

sunVectorMeas   = nan(3,N);
sunVectorTrue   = nan(3,N);
alphaDeg        = nan(1,N);
betaDeg         = nan(1,N);
quality         = zeros(1,N);
valid           = false(1,N);
illumination    = zeros(1,N);
angularRateDegS = zeros(1,N);
angularErrorDeg = nan(1,N);
runtime         = struct();

for k = 1:N
    inst = extractTruthSample(truth,k);
    env  = buildEnvironmentState(config,t(k),inst);
    [packet,runtime] = generateFSSMeasurement(FSS,t(k),inst,env,runtime);

    illumination(k) = env.illuminationFraction;
    sunVectorTrue(:,k) = packet.metadata.trueSunVectorBody;
    quality(k) = packet.quality;
    valid(k) = packet.valid;
    if isfield(packet.metadata,'angularRateDegS')
        angularRateDegS(k) = packet.metadata.angularRateDegS;
    else
        angularRateDegS(k) = rad2deg(norm(inst.omegaTrue));
    end

    if packet.valid
        sunVectorMeas(:,k) = packet.value(:);
        alphaDeg(k) = packet.metadata.alphaDeg;
        betaDeg(k)  = packet.metadata.betaDeg;
        c = max(min(dot(packet.value(:),sunVectorTrue(:,k)),1),-1);
        angularErrorDeg(k) = acosd(c);
    end
end

%% ========================================================================
% 4. VALIDATION AND ERROR ANALYSIS
% =========================================================================

validError = angularErrorDeg(valid & isfinite(angularErrorDeg));
fprintf('\n=== FSS Validation and Error Analysis ===\n');
fprintf(' Valid measurements:     %.2f %%\n',100*mean(valid));
if ~isempty(validError)
    fprintf(' Mean angular error:     %.5f deg\n',mean(validError));
    fprintf(' RMS angular error:      %.5f deg\n',sqrt(mean(validError.^2)));
    sortedError = sort(validError); p95 = sortedError(max(1,ceil(0.95*numel(sortedError))));
    fprintf(' 95th percentile error:  %.5f deg\n',p95);
    fprintf(' Maximum angular error:  %.5f deg\n',max(validError));
else
    fprintf(' No valid FSS measurements were produced.\n');
end
fprintf(' Maximum body rate:      %.4f deg/s\n',max(angularRateDegS));

%% ========================================================================
% 5. RESULTS VISUALIZATION
% =========================================================================

saveFlag = 1;
rasterDPI = config.simulation.plotting.dpi;
results.alphaDeg = alphaDeg;
results.betaDeg = betaDeg;
results.sunVectorMeas = sunVectorMeas;
results.sunVectorTrue = sunVectorTrue;
results.quality = quality;
results.valid = valid;
results.illumination = illumination;
results.angularRateDegS = angularRateDegS;
results.angularErrorDeg = angularErrorDeg;
plotFSSResults(t, results, FSS, saveFlag, rasterDPI);

fprintf('\n=== All FSS tasks completed successfully ===\n');
