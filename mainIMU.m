%==========================================================================
% mainIMU.m - Inertial Measurement Unit (IMU) Simulation
%==========================================================================
%
% DESCRIPTION:
%   Simulation framework for generating engineering-grade synthetic IMU data
%   (groscope and accelerometer) for AOCS/GNC development. This script
%   models realistic error sources including deterministic errors (bias,
%   scale factor, misalignment) and stochastic noise processes (ARW/VRW,
%   bias instability, RRW).
%
% PURPOSE:
%   Demonstrates engineering-grade IMU error modeling for spacecraft AOCS/GNC
%   applications using realistic noise processes and deterministic errors.
%   Validates error models through Allan variance analysis and provides
%   filter design guidelines for EFK/EKF implementations.
%
% ALGORITHM:
%   The measurement model follows the standard equation for each sensor type:
%     uMeas = T_det * uTrue + bStatic + bDyn + noise
%
%   where:
%     T_det    : mSF * mNonorth * dcmMounting (Deterministic Transform)
%     bStatic  : Turn-on bias                    (Constant per run)
%     bDyn     : Dynamic bias drift              (Random Walk / Gauss-Markov process)
%     noise    : High-frequency white noise      (ARW/VRW)
%
% WORKFLOW:
%   1. Define IMU hardware parameters (gyro/accel specifications) and
%      generate mounting misalignment and deterministic error matrices
%   2. Create truth trajectory (angular rates and specific forces)
%   3. Simulate IMU measurements with realistic error corruption
%   4. Validate error models: RMS statistics, bias drift analysis,
%      Allan deviation analysis for noise characterization
%   5. Generate diagnostic plots and filter design recommendations
%
% KEY FEATURES:
%   - Space-grade IMU specifications (MEMS/FOG)
%   - Realistic error models: ARW/VRW, bias instability, RRW
%   - Deterministic errors: scale factor, non-orthogonality, mounting
%   - Allan deviation analysis for noise parameter extraction
%   - EKF filter tuning guidelines (Q and R matrices)
%   - Integration error growth quantification
%   - Publication-quality figures (formats and raster DPI configurable)
%
% OUTPUTS:
%   - imuMeas:            Structure with corrupted measurements
%   - Error statistics:   RMS rate/accel errors, bias drift analysis
%   - Allan deviation:    Noise parameters (ARW, VRW, RRW, bias instability)
%   - Filter guidelines:  Recommended Q/R matrices for EFK
%   - Integration errors: Orientation/velocity drift without correction
%   - Diagnostic figures: 7 plots in figures/ directory
%
% CONFIGURATION:
%   - Sensor parameters:      Edit initializeIMU.m
%   - Orbital elements:       Edit initializeOrbit.m
%   - Spacecraft & Attitude:  Edit initializeSpacecraft.m
%==========================================================================

clear;
close all;
clc;
cfg = setupGideon(42);

%% ========================================================================
% 1. IMU HARDWARE PARAMETERS (typical values from Space-Grade MEMS/FOG datasheets)
% =========================================================================

IMU = initializeIMU();

%% ========================================================================
% 2. SIMULATION SETTINGS & GROUND TRUTH GENERATION
% =========================================================================

% Simulation time settings
epoch   = datetime(2026,1,1,0,0,0,'TimeZone','UTC'); % Start date
tTotal = resolveMainDuration(1*60*60,cfg.quick.duration.imuS); % Full/quick duration [s]
t       = 0:IMU.dt:tTotal;                          % Time vector [s]
N       = numel(t);

% Initialize orbit and S/C models
orbitalElems          = initializeOrbit(epoch);
[scParams, attParams] = initializeSpacecraft();

% Generate centralized ground truth
truth = generateGroundTruth(t, epoch, orbitalElems, scParams, attParams, cfg.truthRate);

% Extract true angular velocity from the realistic simulation
omegaTrueBody = truth.omegaTrue;

% Specific force truth
% - Representing a 1g static table test (standard for Allan Variance calibration)
g0             = gideonConstants().g0MS2;                   % [m/s^2]
forceTrueBody = repmat([0; 0; -g0], 1, N); % [m/s^2]

fprintf('\n=== IMU Ground Truth Complete ===\n');
fprintf(' Maximum truth angular rates: [%.3f, %.3f, %.3f] deg/s\n', ...
    max(rad2deg(omegaTrueBody(1,:))), ...
    max(rad2deg(omegaTrueBody(2,:))), ...
    max(rad2deg(omegaTrueBody(3,:))));

%% ========================================================================
% 3. GENERATE SYNTHETIC IMU MEASUREMENTS
% =========================================================================

meas = generateIMUMeasurements(t, omegaTrueBody, forceTrueBody, IMU);

%% ========================================================================
% 4. VALIDATION AND ERROR ANALYSIS
% =========================================================================

fprintf('\n=== IMU Validation and Error Analysis ===\n');

% Gyro statistic errors
gyroErr  = meas.gyro.omegaBodyCalibrated - omegaTrueBody; % [rad/s]
thetaErr = cumsum(gyroErr, 2) * IMU.dt;          % [rad]

    % RMS rate error per axis
    rateRMS = rad2deg(sqrt(mean(gyroErr.^2, 2))); % [deg/s]

    fprintf('\n--- Gyro Rate RMS Error ---\n');
    fprintf(' RMS(ω_x): %.4f deg/s\n', rateRMS(1));
    fprintf(' RMS(ω_y): %.4f deg/s\n', rateRMS(2));
    fprintf(' RMS(ω_z): %.4f deg/s\n', rateRMS(3));

    % Orientation error growth (integrated small-angle error)
    thetaFinal = rad2deg(thetaErr(:, end));

    fprintf('\n--- Integrated Orientation Error (no correction) ---\n');
    fprintf(' After %.1f s:\n', t(end));
    fprintf('  Δθ_x: %.3f deg\n', thetaFinal(1));
    fprintf('  Δθ_y: %.3f deg\n', thetaFinal(2));
    fprintf('  Δθ_z: %.3f deg\n', thetaFinal(3));

    % Gyro dynamic bias statistics
    gyroMeanBiasDyn = mean(rad2deg(meas.gyro.biasDyn) * 3600, 2);
     gyroStdBiasDyn =  std(rad2deg(meas.gyro.biasDyn) * 3600, 0, 2);

    fprintf('\n--- Gyro Dynamic Bias Statistics ---\n');
    fprintf(' x) Mean bias: %.3f deg/h, Std: %.3f deg/h\n', ...
        gyroMeanBiasDyn(1), gyroStdBiasDyn(1));
    fprintf(' y) Mean bias: %.3f deg/h, Std: %.3f deg/h\n', ...
        gyroMeanBiasDyn(2), gyroStdBiasDyn(2));
    fprintf(' z) Mean bias: %.3f deg/h, Std: %.3f deg/h\n', ...
        gyroMeanBiasDyn(3), gyroStdBiasDyn(3));

% Accelerometer statistic errors
accelErr  = meas.accel.forceBodyCalibrated - forceTrueBody; % [m/s²]

    % RMS rate error per axis
    forceRMS = sqrt(mean(accelErr.^2, 2)); % [m/s²]

    fprintf('\n--- Accel Force RMS Error ---\n');
    fprintf(' RMS(f_x): %.4f m/s²\n', forceRMS(1));
    fprintf(' RMS(f_y): %.4f m/s²\n', forceRMS(2));
    fprintf(' RMS(f_z): %.4f m/s²\n', forceRMS(3));

    % Gyro dynamic bias statistics
    accelMeanBiasDyn = mean(meas.accel.biasDyn, 2);
     accelStdBiasDyn =  std(meas.accel.biasDyn, 0, 2);

    fprintf('\n--- Accel Dynamic Bias Statistics ---\n');
    fprintf(' x) Mean bias: %.3f m/s², Std: %.3f m/s²\n', ...
        accelMeanBiasDyn(1), accelStdBiasDyn(1));
    fprintf(' y) Mean bias: %.3f m/s², Std: %.3f m/s²\n', ...
        accelMeanBiasDyn(2), accelStdBiasDyn(2));
    fprintf(' z) Mean bias: %.3f m/s², Std: %.3f m/s²\n', ...
        accelMeanBiasDyn(3), accelStdBiasDyn(3));

% Allan Deviation Analysis (IEEE Std 952 Annex C noise identification)
fprintf('\n--- Allan Deviation Analysis (X-axis representative) ---\n');

    [gyroTau, gyroADEV] = computeAllanDeviation(gyroErr(1,:), IMU.dt);
    gyroAllan = extractAllanNoiseParameters(gyroTau, gyroADEV);

    fprintf('\n Gyro Noise Parameters (Empirical from ADEV):\n');
    fprintf('  Angle Random Walk (ARW):        %.4f deg/√h  (Spec: %.4f)\n', ...
            rad2deg(gyroAllan.N)*60, IMU.gyro.ARW);
    fprintf('  Bias Instability (flicker floor): %.4f deg/h (Spec GM sigma: %.4f)\n', ...
            rad2deg(gyroAllan.B)*3600, IMU.gyro.biasInstability);
    if isnan(gyroAllan.K)
        fprintf('  Rate Random Walk (RRW):         not identifiable (record %.0f s too short; Spec: %.4f deg/h/√h)\n', ...
                t(end), IMU.gyro.RRW);
    else
        fprintf('  Rate Random Walk (RRW):         %.4f deg/h/√h (Spec: %.4f)\n', ...
                rad2deg(gyroAllan.K)*3600*60, IMU.gyro.RRW);
    end
    fprintf('  ADEV minimum at tau:            %.2f s\n', gyroAllan.tauMin);

    [accelTau, accelADEV] = computeAllanDeviation(accelErr(1,:), IMU.dt);
    accelAllan = extractAllanNoiseParameters(accelTau, accelADEV);

    fprintf('\n Accel Noise Parameters (Empirical from ADEV):\n');
    fprintf('  Velocity Random Walk (VRW):     %.2f μg/√Hz  (Spec: %.2f)\n', ...
            accelAllan.N/(1e-6*g0), IMU.accel.VRW);
    fprintf('  Bias Instability (flicker floor): %.2f μg   (Spec GM sigma: %.2f)\n', ...
            accelAllan.B/(1e-6*g0), IMU.accel.biasInstability);
    if isnan(accelAllan.K)
        fprintf('  Accel Bias Random Walk:         not identifiable (record %.0f s too short; Spec: %.2f μg/√h)\n', ...
                t(end), IMU.accel.biasRandomWalk);
    else
        fprintf('  Accel Bias Random Walk:         %.2f μg/√h (Spec: %.2f)\n', ...
                accelAllan.K*60/(1e-6*g0), IMU.accel.biasRandomWalk);
    end
    fprintf('  ADEV minimum at tau:            %.2f s\n', accelAllan.tauMin);

% Filter-design quantities implied by the identified coefficients
fprintf('\n--- Implied Filter Noise Quantities (sample time %.4f s) ---\n', IMU.dt);
fprintf('  Gyro white-noise PSD:   %.3e (rad/s)^2/Hz -> discrete sigma %.3e rad/s\n', ...
        gyroAllan.N^2, gyroAllan.N/sqrt(IMU.dt));
fprintf('  Accel white-noise PSD:  %.3e (m/s^2)^2/Hz -> discrete sigma %.3e m/s^2\n', ...
        accelAllan.N^2, accelAllan.N/sqrt(IMU.dt));
fprintf('  Open-loop attitude error after %.0f s: %.3f deg | velocity error: %.3f m/s\n', ...
        t(end), rad2deg(thetaErr(1,end)), sum(accelErr(1,:))*IMU.dt);

%% ========================================================================
% 5. RESULTS VISUALIZATION
% =========================================================================

% Generate comprehensive validation plots
saveFlag = 1;
plotIMUResults(t, omegaTrueBody, forceTrueBody, meas, saveFlag);

fprintf('\n=== All tasks completed successfully ===\n');
