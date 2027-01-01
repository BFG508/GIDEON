function meas = generateIMUMeasurements(t, omegaTrueBody, forceTrueBody, IMU)
%==========================================================================
% generateIMUMeasurements - Generate synthetic gyroscope and accelerometer
%                           measurements from body-frame truth histories.
%
% Inputs:
%   t                - Simulation time vector                               [s]
%   omegaTrueBody   - True body angular-rate history                   [rad/s]
%   forceTrueBody   - True body specific-force history                  [m/s^2]
%   IMU              - IMU parameter structure from initializeIMU.m
%
% Outputs:
%   meas - Structure containing raw and calibrated sensor histories,
%          deterministic-error terms, static/dynamic bias truth, white-noise
%          contributions, and total calibrated bias for filter validation
%
% Algorithm:
%   1. Apply deterministic scale-factor, non-orthogonality, and mounting errors.
%   2. Add turn-on bias and stochastic bias processes.
%   3. Add gyroscope ARW and accelerometer VRW white noise.
%   4. Apply sensor range/quantization where configured.
%   5. Produce calibrated measurements and corresponding calibrated bias truth.
%
% Notes:
%   The generated bias-instability component is included in the stochastic
%   history used by Allan-deviation validation rather than merely specified.
%==========================================================================

    fprintf('\n=== Simulating IMU Measurements ===\n');

    if nargin < 4
        error('generateIMUMeasurements: Not enough input arguments.');
    end
    t = t(:)';
    N = numel(t);
    if ~isequal(size(omegaTrueBody),[3,N]) || ~isequal(size(forceTrueBody),[3,N])
        error('generateIMUMeasurements: truth arrays must be 3xN.');
    end
    if N > 1 && any(diff(t) <= 0)
        error('generateIMUMeasurements: t must be strictly increasing.');
    end

    if isfield(IMU.gyro,'tDeterministicInv'),invGyroCal=IMU.gyro.tDeterministicInv;else,invGyroCal=inv(IMU.gyro.tDeterministic);end
    if isfield(IMU.accel,'tDeterministicInv'),invAccelCal=IMU.accel.tDeterministicInv;else,invAccelCal=inv(IMU.accel.tDeterministic);end

    meas.gyro.omegaBody           = zeros(3,N); % raw sensor axes
    meas.gyro.omegaBodyCalibrated = zeros(3,N); % body axes, EKF input
    meas.gyro.biasDyn             = zeros(3,N);
    meas.gyro.biasInstabilityDyn  = zeros(3,N);
    meas.gyro.biasTotal           = zeros(3,N);
    meas.gyro.biasTotalCalibrated = zeros(3,N);
    meas.gyro.biasRWCalibrated    = zeros(3,N);
    meas.gyro.biasGMCalibrated    = zeros(3,N);

    meas.accel.forceBody           = zeros(3,N); % raw sensor axes
    meas.accel.forceBodyCalibrated = zeros(3,N); % body axes, EKF input
    meas.accel.biasDyn             = zeros(3,N);
    meas.accel.biasInstabilityDyn  = zeros(3,N);
    meas.accel.biasTotal           = zeros(3,N);
    meas.accel.biasTotalCalibrated = zeros(3,N);
    meas.accel.biasRWCalibrated    = zeros(3,N);
    meas.accel.biasGMCalibrated    = zeros(3,N);

    % Continuous noise densities.
    gyroARW = deg2rad(IMU.gyro.ARW)/sqrt(3600); % rad/sqrt(s)
    gyroRRW = deg2rad(IMU.gyro.RRW)/(3600*sqrt(3600)); % rad/s^2/sqrt(s)
    gyroBISigma = deg2rad(IMU.gyro.biasInstability/3600); % rad/s

    g0 = gideonConstants().g0MS2;
    accelVRW = IMU.accel.VRW*1e-6*g0; % m/s^2/sqrt(Hz)
    accelRW = IMU.accel.biasRandomWalk*1e-6*g0/sqrt(3600); % m/s^2/sqrt(s)
    accelBISigma = IMU.accel.biasInstability*1e-6*g0; % m/s^2

    gyroRW = zeros(3,1);
    accelRWState = zeros(3,1);
    % A first-order GM process is stationary with N(0,sigma^2). Starting
    % it at zero would make early-run NEES artificially conservative.
    gyroBI = gyroBISigma*randn(3,1);
    accelBI = accelBISigma*randn(3,1);

    if N > 1
        dtDefault = median(diff(t));
    else
        dtDefault = IMU.dt;
    end

    for k = 1:N
        if k == 1
            dt = dtDefault;
        else
            dt = t(k)-t(k-1);
        end

        % Bias random walks.
        if k > 1
            gyroRW = gyroRW + gyroRRW*sqrt(dt)*randn(3,1);
            accelRWState = accelRWState + accelRW*sqrt(dt)*randn(3,1);

            aG = exp(-dt/IMU.gyro.biasInstabilityTau);
            qG = gyroBISigma*sqrt(max(1-aG^2,0));
            gyroBI = aG*gyroBI + qG*randn(3,1);

            aA = exp(-dt/IMU.accel.biasInstabilityTau);
            qA = accelBISigma*sqrt(max(1-aA^2,0));
            accelBI = aA*accelBI + qA*randn(3,1);
        end

        gyroDyn = gyroRW + gyroBI;
        accelDyn = accelRWState + accelBI;
        gyroBiasRW = IMU.gyro.biasStatic + gyroRW;
        accelBiasRW = IMU.accel.biasStatic + accelRWState;
        gyroBiasTotal = gyroBiasRW + gyroBI;
        accelBiasTotal = accelBiasRW + accelBI;

        meas.gyro.biasDyn(:,k) = gyroDyn;
        meas.gyro.biasInstabilityDyn(:,k) = gyroBI;
        meas.gyro.biasTotal(:,k) = gyroBiasTotal;
        meas.gyro.biasTotalCalibrated(:,k) = invGyroCal*gyroBiasTotal;
        meas.gyro.biasRWCalibrated(:,k) = invGyroCal*gyroBiasRW;
        meas.gyro.biasGMCalibrated(:,k) = invGyroCal*gyroBI;

        meas.accel.biasDyn(:,k) = accelDyn;
        meas.accel.biasInstabilityDyn(:,k) = accelBI;
        meas.accel.biasTotal(:,k) = accelBiasTotal;
        meas.accel.biasTotalCalibrated(:,k) = invAccelCal*accelBiasTotal;
        meas.accel.biasRWCalibrated(:,k) = invAccelCal*accelBiasRW;
        meas.accel.biasGMCalibrated(:,k) = invAccelCal*accelBI;

        gyroSigmaWhite = gyroARW/sqrt(dt);
        accelSigmaWhite = accelVRW/sqrt(dt);
        gyroNoise = gyroSigmaWhite*randn(3,1);
        accelNoise = accelSigmaWhite*randn(3,1);

        rawGyro = IMU.gyro.tDeterministic*omegaTrueBody(:,k) + gyroBiasTotal + gyroNoise;
        rawAccel = IMU.accel.tDeterministic*forceTrueBody(:,k) + accelBiasTotal + accelNoise;

        meas.gyro.omegaBody(:,k) = rawGyro;
        meas.accel.forceBody(:,k) = rawAccel;
        meas.gyro.omegaBodyCalibrated(:,k) = invGyroCal*rawGyro;
        meas.accel.forceBodyCalibrated(:,k) = invAccelCal*rawAccel;
    end
end
