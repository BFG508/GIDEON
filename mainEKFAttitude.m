%==========================================================================
% mainEKFAttitude.m - Multiplicative Extended Kalman Filter for Attitude
%==========================================================================
%
% DESCRIPTION:
%   End-to-end simulation and validation framework for the 12-state attitude
%   Multiplicative Extended Kalman Filter (MEKF). The estimator fuses a
%   calibrated gyroscope with native-rate magnetometer and star-tracker
%   measurements while propagating a right-multiplicative attitude error.
%
% PURPOSE:
%   Demonstrates spacecraft attitude estimation using realistic orbital and
%   environmental truth, stochastic sensor models, deterministic sensor
%   calibration, and statistically consistent full-state validation.
%
% FILTER STATE:
%   x = [deltaTheta; gyroBiasRW; gyroBiasGM; magBiasGM]
%   where:
%     deltaTheta : Right-multiplicative attitude-error vector              [rad]
%     gyroBiasRW : Turn-on/random-walk gyro-bias error                  [rad/s]
%     gyroBiasGM : First-order Gauss-Markov gyro-bias error                [rad/s]
%     magBiasGM  : Calibrated Body-frame MAG Gauss-Markov bias                [nT]
%
%   The nominal attitude is maintained separately as a scalar-first
%   quaternion qNom and corrected through multiplicative error injection.
%
% WORKFLOW:
%   1. Initialize deterministic project, sensor, orbit, and spacecraft models
%   2. Generate centralized sensor-independent orbital/attitude truth
%   3. Generate calibrated IMU and native-rate MAG measurements
%   4. Load/propagate Hipparcos stars and initialize attitude with TRIAD
%   5. Predict the MEKF at the IMU rate
%   6. Apply MAG and STR updates only at their native sensor epochs
%   7. Compute 9-state core NEES plus 12-state native-MAG-epoch NEES diagnostics
%   8. Generate and optionally save attitude-filter validation figures
%
% KEY FEATURES:
%   - Right-multiplicative MEKF convention used consistently throughout
%   - Covariance reset after quaternion attitude-error injection
%   - Per-star STR measurement covariance
%   - Calibrated magnetometer and gyroscope measurements
%   - Core 9-DOF NEES plus full 12-DOF NEES at native MAG epochs
%   - Reproducible simulations through setupGideon.m
%
% OUTPUTS:
%   - qEst:       Estimated ECI-to-Body quaternion history                  [4xN]
%   - biasEst:    Estimated calibrated gyroscope-bias history               [3xN]
%   - PDiagHist:  Stored covariance diagonal history                       [12xN]
%   - NEES:       Core attitude/gyro 9-state consistency statistic           [1xN]
%   - Figures:    Diagnostic plots in figures/EKF/Attitude/
%
% CONFIGURATION:
%   - Sensor parameters:      initializeIMU.m, initializeMAG.m, initializeSTR.m
%   - Orbit parameters:       initializeOrbit.m
%   - Spacecraft parameters:  initializeSpacecraft.m
%   - Random seed/path setup:    setupGideon.m
%   - Truth rate:                config/defaultSimulationConfig.m
%==========================================================================

close all;
clear;
clc;

%% ========================================================================
%  1. PROJECT, SENSOR, AND SCENARIO INITIALIZATION
% =========================================================================

cfg = setupGideon(42);

fprintf('\n=== Attitude MEKF Initialization ===\n');

IMU  = initializeIMU();
MAG  = initializeMAG();
nSTR = 2;
STR  = initializeSTR(nSTR);

epoch   = datetime(2026,1,1,0,0,0,'TimeZone','UTC');
tTotal = resolveMainDuration(60*60,cfg.quick.duration.ekfAttitudeS); % Full/quick duration [s]
t       = 0:IMU.dt:tTotal;   % Common IMU-rate time grid [s]
N       = numel(t);

orbitalElems          = initializeOrbit(epoch);
[scParams, attParams] = initializeSpacecraft();

%% ========================================================================
%  2. CENTRALIZED GROUND TRUTH GENERATION
% =========================================================================

% Generate one sensor-independent truth trajectory using the fixed internal
% truth rate read from config/defaultSimulationConfig.m.
groundTruth = generateGroundTruth(t, epoch, orbitalElems, ...
                                  scParams, attParams, cfg.truthRate);

qTrue     = groundTruth.qTrue;
omegaTrue = groundTruth.omegaTrue;
bECI     = groundTruth.bECI;

% Rotate the inertial geomagnetic field into the true body frame for the
% magnetometer measurement simulator.
BTrueBody = rotateVectorsByQuaternion(qTrue,bECI,"R2B");

%% ========================================================================
%  3. SENSOR MEASUREMENT GENERATION
% =========================================================================

imuMeas = generateIMUMeasurements( ...
    t, groundTruth.omegaMeanInterval, groundTruth.forceTrueBody, IMU);
magMeas = generateMAGMeasurements(t, BTrueBody, MAG);

% Load Hipparcos once, propagate catalog directions to the simulation epoch,
% and define the native STR update mask on the common time grid.
catalog = loadHipparcosStellarCatalog(STR(1).magnitudeLimit);
catalog = propagateHipparcosCatalog(catalog, epoch);
strMask = sensorSampleMask(t, 1/STR(1).rate);

%% ========================================================================
%  4. MEKF INITIALIZATION
% =========================================================================

EKF = initializeEKFAttitude(IMU, MAG, STR);

% Use a TRIAD solution at t = 0 when at least two valid stars are available.
strContext.rECI = groundTruth.rECI(:,1);
strContext.earthLimbExclusionDeg = STR(1).earthLimbExclusionDeg;
str0 = generateSTRMeasurements(STR, nSTR, catalog, ...
                               quat2dcm(qTrue(:,1)), omegaTrue(:,1), false, strContext);
if sum([str0.nStars]) >= 2
    [EKF.qNom, ~, ~] = solveTRIADAttitude(str0, nSTR);
else
    warning('GIDEON:AttitudeInit', ...
            'Insufficient STR data at t=0; identity initialization retained.');
end

%% ========================================================================
%  5. PREALLOCATE ESTIMATION AND CONSISTENCY HISTORIES
% =========================================================================

qEst       = zeros(4,N);
biasEst    = zeros(3,N);
biasRWEst  = zeros(3,N);
biasGMEst  = zeros(3,N);
magBiasEst = zeros(3,N);
PDiagHist  = zeros(12,N);
NEES       = nan(1,N);      % 9-state attitude/gyro core, every IMU epoch
NEESFull   = nan(1,N);      % 12-state filter, evaluated at MAG epochs

qEst(:,1)      = EKF.qNom;
biasRWEst(:,1) = EKF.x(EKF.idx.gyroRW);
biasGMEst(:,1) = EKF.x(EKF.idx.gyroGM);
magBiasEst(:,1)= EKF.x(EKF.idx.magGM);
biasEst(:,1)   = biasRWEst(:,1) + biasGMEst(:,1);
PDiagHist(:,1) = diag(EKF.P);

errFull0 = computeMEKFErrorState(qEst(:,1), EKF.x, qTrue(:,1), ...
    imuMeas.gyro.biasRWCalibrated(:,1), imuMeas.gyro.biasGMCalibrated(:,1), ...
    magMeas.biasDynCalibrated(:,1));
NEES(1) = computeNEES(errFull0(1:9), EKF.P(1:9,1:9));
if magMeas.valid(1)
    NEESFull(1) = computeNEES(errFull0, EKF.P);
end

%% ========================================================================
%  6. MEKF PROPAGATION AND SENSOR UPDATES
% =========================================================================

fprintf('\n=== Running MEKF ===\n');
progressStep=max(1,round(N/20));
progressTimer=tic;

for k = 2:N
    % Propagate nominal attitude, gyro bias, and covariance at the IMU rate.
    EKF = predictEKFAttitude(EKF, ...
                         imuMeas.gyro.omegaBodyCalibrated(:,k), IMU.dt);

    % Apply the calibrated magnetometer update only at native MAG epochs.
    if magMeas.valid(k)
        EKF = updateMAG(EKF, magMeas.BCal(:,k), bECI(:,k));
    end

    % Generate and consume a fresh STR observation only at native STR epochs.
    if strMask(k)
        strContext.rECI = groundTruth.rECI(:,k);
        m = generateSTRMeasurements(STR, nSTR, catalog, ...
                                    quat2dcm(qTrue(:,k)), ...
                                    omegaTrue(:,k), false, strContext);
        if sum([m.nStars]) >= 1
            EKF = updateSTR(EKF, m, nSTR);
        end
    end

    % Log estimated state and compact covariance history.
    qEst(:,k)      = EKF.qNom;
    biasRWEst(:,k) = EKF.x(EKF.idx.gyroRW);
    biasGMEst(:,k) = EKF.x(EKF.idx.gyroGM);
    magBiasEst(:,k)= EKF.x(EKF.idx.magGM);
    biasEst(:,k)   = biasRWEst(:,k) + biasGMEst(:,k);
    PDiagHist(:,k) = diag(EKF.P);

    % Core attitude/gyro consistency is available at every IMU epoch. The MAG
    % bias truth is only sampled at native MAG epochs, so the full 12-state
    % NEES is evaluated only when that physical sensor state is observed.
    eFull = computeMEKFErrorState(qEst(:,k), EKF.x, qTrue(:,k), ...
        imuMeas.gyro.biasRWCalibrated(:,k), imuMeas.gyro.biasGMCalibrated(:,k), ...
        magMeas.biasDynCalibrated(:,k));
    NEES(k) = computeNEES(eFull(1:9), EKF.P(1:9,1:9));
    if magMeas.valid(k)
        NEESFull(k) = computeNEES(eFull, EKF.P);
    end

    if mod(k,progressStep)==0 || k==N
        fprintf(' MEKF progress: %3.0f%% | elapsed %.1f s\n',100*k/N,toc(progressTimer));
    end
end

fprintf('=== MEKF Propagation Complete ===\n');

%% ========================================================================
%  7. VALIDATION FIGURES
% =========================================================================

saveFlag = 1;
plotEKFAttitudeResults(t, groundTruth, qEst, biasEst, ...
                   PDiagHist, NEES, imuMeas, saveFlag);
validFull=isfinite(NEESFull);
if any(validFull)
    fprintf('Full 12-state MAG-epoch mean NEES: %.3f (expected 12).\n',mean(NEESFull(validFull)));
end

fprintf('\n=== All tasks completed successfully ===\n');
