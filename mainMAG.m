%==========================================================================
% mainMAG.m - Magnetometer Simulation
%==========================================================================
%
% DESCRIPTION:
%   Simulation framework for generating engineering-grade synthetic 3-axis
%   magnetometer data for spacecraft AOCS/GNC development. This script
%   models environmental magnetic fields (IGRF) and realistic sensor error
%   sources including deterministic errors (hard iron, soft iron,
%   non-orthogonality) and stochastic noise processes (white noise, bias
%   instability).
%
% PURPOSE:
%   Demonstrates engineering-grade magnetometer error modeling for spacecraft
%   AOCS/GNC applications using realistic orbital dynamics, Earth magnetic
%   field models, and sensor noise. Validates error models through residual
%   analysis and provides ground truth for calibration algorithm testing.
%
% ALGORITHM:
%   The measurement model follows the standard equation:
%     BMeas = M_det * BTrue + hardIronBias + bDyn + noise
%
%   where:
%     M_det        : mSoftIron * mNonorth * dcmMounting (Deterministic Transform)
%     hardIronBias : Static hard iron bias                 (Constant per run)
%     bDyn         : Dynamic bias drift                    (Gauss-Markov process)
%     noise        : High-frequency white noise            (Gaussian)
%
% WORKFLOW:
%   1. Define MAG hardware parameters (sensor specifications) and generate
%      mounting misalignment and deterministic error matrices
%   2. Propagate orbital trajectory (J2 + Drag + SRP perturbations)
%   3. Compute Earth magnetic field using the portable IGRF model boundary
%   4. Generate truth attitude trajectory and rotate field to body frame
%   5. Simulate MAG measurements with realistic error corruption
%   6. Validate error models: RMS errors, noise statistics, angular errors
%   7. Generate diagnostic plots for calibration validation
%
% KEY FEATURES:
%   - Space-grade magnetometer specifications (Fluxgate/AMR)
%   - Realistic error models: hard/soft iron, bias instability, white noise
%   - Deterministic errors: scale factor, non-orthogonality, mounting
%   - Portable IGRF-13/14 geomagnetic field model with orbital propagation
%   - Attitude dynamics integration for body-frame field
%   - Calibration validation: 3D field clouds, projection plots
%   - Publication-quality figures (formats and raster DPI configurable)
%
% OUTPUTS:
%   - meas:               Structure with corrupted measurements
%   - Error statistics:   RMS field errors, noise verification, angular errors
%   - Ground truth:       Orbital position, attitude, magnetic field vectors
%   - Calibration data:   3D point clouds for ellipsoid fitting algorithms
%   - Diagnostic figures: 4 plots in figures/MAG/ directory
%
% CONFIGURATION:
%   - Sensor parameters:      Edit initializeMAG.m
%   - Orbital elements:       Edit initializeOrbit.m
%   - Spacecraft & Attitude:  Edit initializeSpacecraft.m
%==========================================================================

clear;
close all;
clc;
cfg = setupGideon(42);

%% ========================================================================
% 1. MAG HARDWARE PARAMETERS (typical values from Space-Grade Fluxgate/AMR datasheets)
% =========================================================================

MAG = initializeMAG();

%% ========================================================================
% 2. SIMULATION SETTINGS & GROUND TRUTH GENERATION
% =========================================================================

% Simulation time settings
epoch   = datetime(2026,1,1,0,0,0,'TimeZone','UTC'); % Start date
tTotal = resolveMainDuration(4*60*60,cfg.quick.duration.magS); % Full/quick duration [s]
t       = 0:MAG.dt:tTotal;                          % Time vector [s]
N       = numel(t);

% Initialize orbit and S/C models
orbitalElems          = initializeOrbit(epoch);
[scParams, attParams] = initializeSpacecraft();

% Generate centralized ground truth
truth = generateGroundTruth(t, epoch, orbitalElems, scParams, attParams, cfg.truthRate);

% Rotate magnetic field to body frame
BTrueBody = rotateVectorsByQuaternion(truth.qTrue,truth.bECI,"R2B");

fprintf('\n=== MAG Ground Truth Complete (Mean ||B||: %.0f nT) ===\n', mean(vecnorm(BTrueBody)));

%% ========================================================================
% 3. GENERATE SYNTHETIC MAGNETOMETER MEASUREMENTS
% =========================================================================

meas = generateMAGMeasurements(t, BTrueBody, MAG);

%% ========================================================================
% 4. VALIDATION AND ERROR ANALYSIS
% =========================================================================

fprintf('\n=== MAG Validation and Error Analysis ===\n');

% 1. Reference Truth in Sensor Frame (Ideal Alignment)
%    Corresponds to Step 1 in generateMAGMeasurements: B_MAG = dcmMounting * B_Body
BTrueMAG = MAG.dcmMounting * BTrueBody;

% 2. RMS Error Analysis (Analog Signal vs. Ideal Truth)
%    Comparison using the unquantized analog signal (BClean) to see intrinsic sensor errors
%    (includes calibration errors, bias, and noise)
BErr  = meas.BClean - BTrueMAG;
rmsB = sqrt(mean(BErr.^2, 2));

fprintf('\n--- RMS Error vs. Ideal MAG Truth (Analog) ---\n');
fprintf('  RMS(B_x):  %.2f nT\n', rmsB(1));
fprintf('  RMS(B_y):  %.2f nT\n', rmsB(2));
fprintf('  RMS(B_z):  %.2f nT\n', rmsB(3));

% 3. Noise Verification
%    Reconstruct noise by subtracting known deterministic and bias components from the analog signal
%    w_hat = BClean - (BDet + biasTotal)
noiseEst = meas.BClean - (meas.BDet + meas.biasTotal);
stdNoise = std(noiseEst, 0, 2);

fprintf('\n--- Empirical White Noise Estimation ---\n');
fprintf('  Measured Std:    [%.3f, %.3f, %.3f] nT\n', stdNoise(1), stdNoise(2), stdNoise(3));
fprintf('  Theoretical RMS: %.3f nT\n', MAG.sigmaWhite);

% 4. Angular Alignment Error
%    Compare the direction of the final digital measurement vs. the ideal sensor truth
uTrue = BTrueBody ./ vecnorm(BTrueBody, 2, 1);
uMeas = meas.BCal ./ vecnorm(meas.BCal, 2, 1); % Calibrated body-frame output

cosAng = max(min(sum(uTrue .* uMeas, 1), 1), -1); % Clamp to [-1, 1] for numerical safety
angErr = rad2deg(acos(cosAng));

fprintf('\n--- Calibrated Angular Alignment Error ---\n');
fprintf('  Mean:   %.4f deg\n', mean(angErr));
fprintf('  Std:    %.4f deg\n', std(angErr));
fprintf('  Max:    %.4f deg\n', max(angErr));

%% ========================================================================
% 5. RESULTS VISUALIZATION
% =========================================================================

% Generate comprehensive validation plots
saveFlag = 1;
plotMAGResults(t, BTrueBody, meas, saveFlag);

fprintf('\n=== All tasks completed successfully ===\n');