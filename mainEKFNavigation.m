%==========================================================================
% mainEKFNavigation.m - 18-State Position and Velocity Extended Kalman Filter
%==========================================================================
%
% DESCRIPTION:
%   End-to-end loosely coupled attitude and translational navigation
%   simulation. A real 12-state attitude MEKF supplies estimated attitude and
%   angular rate to a 18-state Position/Velocity EKF (PV-EKF), which fuses
%   calibrated accelerometer specific force with native-rate GNSS PVT data.
%
% PURPOSE:
%   Demonstrates navigation without truth-assisted attitude/oracle inputs.
%   True attitude and angular rate are used only inside sensor simulation and
%   validation; predictEKFNavigation.m and updateGNSS.m consume estimated quantities.
%
% NAVIGATION STATE:
%   x = [rECI; vECI; accelBiasRW; accelBiasGM; rGM; vGM]
%   where:
%     rECI      : Center-of-mass position in ECI                            [m]
%     vECI      : Center-of-mass velocity in ECI                          [m/s]
%     accelBiasRW: Turn-on/random-walk accelerometer bias                 [m/s^2]
%     accelBiasGM: First-order Gauss-Markov accelerometer bias              [m/s^2]
%     rGM       : Correlated GNSS position-error state                      [m]
%     vGM       : Correlated GNSS velocity-error state                    [m/s]
%
% WORKFLOW:
%   1. Initialize deterministic project, sensor, orbit, and spacecraft models
%   2. Generate one centralized orbital/attitude/environment truth trajectory
%   3. Generate IMU, GNSS, MAG, and STR measurements at their native rates
%   4. Run the attitude MEKF and derive qHat/omegaHat from estimated states
%   5. Predict the PV-EKF using calibrated specific force and qHat
%   6. Correct the PV-EKF using native-rate GNSS lever-arm measurements
%   7. Evaluate all 18 navigation states with a full-state NEES
%   8. Generate position, velocity, bias, GM, covariance, and ground-track plots
%
% KEY FEATURES:
%   - No qTrue/omegaTrue oracle inputs to the navigation estimator
%   - Non-gravitational specific force includes the propagated drag/SRP truth
%   - GNSS Gauss-Markov states evolve at the true GNSS sample interval
%   - Full 18-state NEES includes accelerometer and GNSS correlated-error states
%   - Compact covariance logging stores only required diagonal histories
%   - Estimated-attitude WGS84 ground-track diagnostics
%
% OUTPUTS:
%   - rEst/vEst:        Estimated ECI center-of-mass trajectory
%   - biasEst:          Estimated calibrated accelerometer bias
%   - rGMEst/vGMEst:    Estimated GNSS correlated-error states
%   - qAttEst:          Attitude history supplied by the coupled MEKF
%   - PDiagHist:        Navigation covariance diagonal history
%   - NEES:             Full 18-state consistency statistic
%   - Figures:          Diagnostic plots in figures/EKF/Navigation/
%
% CONFIGURATION:
%   - Sensor parameters:      initializeIMU/GNSS/MAG/STR.m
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

IMU  = initializeIMU();
GNSS = initializeGNSS();
MAG  = initializeMAG();
nSTR = 2;
STR  = initializeSTR(nSTR);

epoch   = datetime(2026,1,1,0,0,0,'TimeZone','UTC');
tTotal = resolveMainDuration(60*60,cfg.quick.duration.ekfNavigationS); % Full/quick duration [s]
t       = 0:IMU.dt:tTotal;   % Common IMU-rate time grid [s]
N       = numel(t);

orbitalElems          = initializeOrbit(epoch);
[scParams, attParams] = initializeSpacecraft();

%% ========================================================================
%  2. CENTRALIZED GROUND TRUTH GENERATION
% =========================================================================

groundTruth = generateGroundTruth(t, epoch, orbitalElems, ...
                                  scParams, attParams, cfg.truthRate);

qTrue     = groundTruth.qTrue;
omegaTrue = groundTruth.omegaTrue;
rTrue     = groundTruth.rECI;
vTrue     = groundTruth.vECI;
bECI     = groundTruth.bECI;

%% ========================================================================
%  3. SENSOR MEASUREMENT GENERATION
% =========================================================================

imuMeas = generateIMUMeasurements( ...
    t, groundTruth.omegaMeanInterval, groundTruth.forceTrueBody, IMU);
gnssMeas = generateGNSSMeasurements( ...
    t, rTrue, vTrue, qTrue, omegaTrue, GNSS);

% Generate the sensors consumed by the loosely coupled attitude estimator.
BTrueBody = rotateVectorsByQuaternion(qTrue,bECI,"R2B");
magMeas = generateMAGMeasurements(t, BTrueBody, MAG);

catalog = loadHipparcosStellarCatalog(STR(1).magnitudeLimit);
catalog = propagateHipparcosCatalog(catalog, epoch);
strMask = sensorSampleMask(t, 1/STR(1).rate);

%% ========================================================================
%  4. ATTITUDE MEKF INITIALIZATION
% =========================================================================

AttEKF = initializeEKFAttitude(IMU, MAG, STR);

strContext.rECI = rTrue(:,1);
strContext.earthLimbExclusionDeg = STR(1).earthLimbExclusionDeg;
str0 = generateSTRMeasurements(STR, nSTR, catalog, ...
                               quat2dcm(qTrue(:,1)), omegaTrue(:,1), false, strContext);
if sum([str0.nStars]) >= 2
    [AttEKF.qNom, ~, ~] = solveTRIADAttitude(str0, nSTR);
end

qHat     = AttEKF.qNom;
omegaHat = imuMeas.gyro.omegaBodyCalibrated(:,1) - AttEKF.x(4:6) - AttEKF.x(7:9);

%% ========================================================================
%  5. NAVIGATION EKF INITIALIZATION
% =========================================================================

EKF = initializeEKFNavigation(IMU, GNSS);

% Remove the estimated antenna lever arm from the first GNSS measurement to
% initialize the center-of-mass position and velocity states.
Cb2i       = quat2dcm(qHat)';
EKF.x(1:3) = gnssMeas.rECI(:,1) - Cb2i * GNSS.leverArm;
EKF.x(4:6) = gnssMeas.vECI(:,1) - ...
             Cb2i * cross(omegaHat, GNSS.leverArm);
EKF = resetNavAttitudeConsider(EKF, AttEKF.P(1:3,1:3));

%% ========================================================================
%  6. PREALLOCATE ESTIMATION AND CONSISTENCY HISTORIES
% =========================================================================

rEst      = zeros(3,N);
vEst      = zeros(3,N);
biasEst   = zeros(3,N);
biasRWEst = zeros(3,N);
biasGMEst = zeros(3,N);
rGMEst    = zeros(3,N);
vGMEst    = zeros(3,N);
qAttEst   = zeros(4,N);
PDiagHist = zeros(18,N);
NEES      = nan(1,N);

rEst(:,1)      = EKF.x(1:3);
vEst(:,1)      = EKF.x(4:6);
biasRWEst(:,1) = EKF.x(7:9);
biasGMEst(:,1) = EKF.x(10:12);
biasEst(:,1)   = biasRWEst(:,1) + biasGMEst(:,1);
rGMEst(:,1)    = EKF.x(13:15);
vGMEst(:,1)    = EKF.x(16:18);
qAttEst(:,1)   = qHat;
PDiagHist(:,1) = diag(EKF.P);

% Evaluate the complete 18-state initial estimation error.
e0 = [rEst(:,1)    - rTrue(:,1); ...
      vEst(:,1)    - vTrue(:,1); ...
      biasRWEst(:,1) - imuMeas.accel.biasRWCalibrated(:,1); ...
      biasGMEst(:,1) - imuMeas.accel.biasGMCalibrated(:,1); ...
      rGMEst(:,1)  - gnssMeas.posBiasDyn(:,1); ...
      vGMEst(:,1)  - gnssMeas.velBiasDyn(:,1)];
NEES(1) = computeNEES(e0, EKF.P);

%% ========================================================================
%  7. LOOSELY COUPLED ATTITUDE AND NAVIGATION PROPAGATION
% =========================================================================

fprintf('\n=== Running loose-coupled Attitude + Navigation EKFs ===\n');
progressStep=max(1,round(N/20));
progressTimer=tic;

for k = 2:N
    % --- Strapdown prediction to t_k (causal ordering) ---
    % Construct a midpoint attitude from the pre-update gyro solution for
    % specific-force rotation over [t_{k-1},t_k]. Measurement corrections at
    % t_k are deliberately applied only after this propagation.
    qStart = AttEKF.qNom;
    biasStart = AttEKF.x(4:6) + AttEKF.x(7:9);
    omegaCorr = imuMeas.gyro.omegaBodyCalibrated(:,k) - biasStart;
    qMid = quatint(qStart,omegaCorr,0.5*IMU.dt);
    AttEKF = predictEKFAttitude(AttEKF,imuMeas.gyro.omegaBodyCalibrated(:,k),IMU.dt);

    EKF = predictEKFNavigation(EKF, ...
                         imuMeas.accel.forceBodyCalibrated(:,k), ...
                         qMid, IMU.dt, GNSS, AttEKF.P(1:3,1:3));

    % --- Attitude measurements at t_k ---
    attitudeCorrected = false;
    if magMeas.valid(k)
        BRefEst=simulateGeomagneticField(0,EKF.x(1:3),epoch+seconds(t(k)));
        AttEKF = updateMAG(AttEKF, magMeas.BCal(:,k), BRefEst);
        attitudeCorrected = true;
    end

    if strMask(k)
        strContext.rECI = rTrue(:,k);
        m = generateSTRMeasurements(STR, nSTR, catalog, ...
                                    quat2dcm(qTrue(:,k)), ...
                                    omegaTrue(:,k), false, strContext);
        if sum([m.nStars]) >= 1
            AttEKF = updateSTR(AttEKF, m, nSTR);
            attitudeCorrected = true;
        end
    end
    if attitudeCorrected
        EKF = resetNavAttitudeConsider(EKF, AttEKF.P(1:3,1:3));
    end

    qHat = AttEKF.qNom;
    omegaHat = imuMeas.gyro.omegaBodyCalibrated(:,k) - AttEKF.x(4:6) - AttEKF.x(7:9);

    % --- GNSS correction at t_k ---
    if gnssMeas.valid(k)
        EKF = updateGNSS(EKF, ...
                         gnssMeas.rECI(:,k), gnssMeas.vECI(:,k), ...
                         GNSS.leverArm, qHat, omegaHat, ...
                         AttEKF.P(1:3,1:3), estimateGyroRateCovariance(IMU,AttEKF,IMU.dt));
    end

    rEst(:,k)      = EKF.x(1:3);
    vEst(:,k)      = EKF.x(4:6);
    biasRWEst(:,k) = EKF.x(7:9);
    biasGMEst(:,k) = EKF.x(10:12);
    biasEst(:,k)   = biasRWEst(:,k) + biasGMEst(:,k);
    rGMEst(:,k)    = EKF.x(13:15);
    vGMEst(:,k)    = EKF.x(16:18);
    qAttEst(:,k)   = qHat;
    PDiagHist(:,k) = diag(EKF.P);

    e = [rEst(:,k)    - rTrue(:,k); ...
         vEst(:,k)    - vTrue(:,k); ...
         biasRWEst(:,k) - imuMeas.accel.biasRWCalibrated(:,k); ...
         biasGMEst(:,k) - imuMeas.accel.biasGMCalibrated(:,k); ...
         rGMEst(:,k)  - gnssMeas.posBiasDyn(:,k); ...
         vGMEst(:,k)  - gnssMeas.velBiasDyn(:,k)];
    NEES(k) = computeNEES(e, EKF.P);

    if mod(k,progressStep)==0 || k==N
        fprintf(' PV-EKF progress: %3.0f%% | elapsed %.1f s\n',100*k/N,toc(progressTimer));
    end
end

fprintf('=== Navigation propagation complete ===\n');

%% ========================================================================
%  8. VALIDATION FIGURES
% =========================================================================

saveFlag = 1;
plotEKFNavigationResults(t, groundTruth, rEst, vEst, biasEst, ...
                   rGMEst, vGMEst, PDiagHist, NEES, ...
                   imuMeas, gnssMeas, qAttEst, saveFlag);

fprintf('\n=== All tasks completed successfully ===\n');
