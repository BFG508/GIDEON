function IMU = initializeIMU()
%==========================================================================
% initializeIMU - Initialize IMU hardware parameters and error models
%
% Outputs:
%   IMU - Structure with fields:
%         .rate, .dt              - Sampling configuration
%         .dcmMounting           - Body to IMU mounting misalignment
%         .gyro                   - Gyroscope parameters and error matrices
%         .accel                  - Accelerometer parameters and error matrices
%==========================================================================

    % --- General Configuration ---
    IMU.rate = 120;        % Sampling frequency [Hz]
    IMU.dt   = 1/IMU.rate; % Sampling time step [s]

    % Mounting misalignment errors (typical mechanical tolerances)
    rollErr  =  0.002; % Mounting error around X-axis [deg]
    pitchErr = -0.005; % Mounting error around Y-axis [deg]
    yawErr   =  0.003; % Mounting error around Z-axis [deg]

    % Construct misalignment DCM (small perturbation from ideal alignment)
    % This matrix is shared between gyro and accel (common mechanical mounting).
    IMU.dcmMounting = angle2dcm(deg2rad(yawErr), ...
                                 deg2rad(pitchErr), ...
                                 deg2rad(rollErr), ...
                                 'ZYX');

    % --- Gyroscope Parameters (Angular Rate) ---
        % 1. Stochastic Noise (Random processes)
            % ARW: High-frequency noise (white noise density). Determines short-term precision.
            IMU.gyro.ARW = 0.05;            % Angle Random Walk [deg/sqrt(h)]

            % Bias Instability: Long-term drift (flicker noise 1/f floor).
            IMU.gyro.biasInstability = 1.0; % [deg/h]
            IMU.gyro.biasInstabilityTau = 1000; % 1st-order GM correlation time [s]

            % RRW: Rate Random Walk. Models the "wandering" of the bias over time.
            IMU.gyro.RRW = 0.1;             % [deg/h/sqrt(h)] (bias drift rate)

        % 2. Deterministic Errors (Calibration residuals)
            % Static Bias: Constant offset per power cycle (Turn-on to turn-on repeatability).
            IMU.gyro.biasStaticLim = 10.0;  % [deg/h] (1σ)

            % Scale Factor Error: Sensitivity error (linear gain mismatch).
            IMU.gyro.SF = 300;              % [ppm]

            % 3. Geometric Errors
            % Internal Misalignment: Non-orthogonality of the IMU triad axes.
            IMU.gyro.nonortho = 0.05;       % [deg] (1σ)

    % --- Accelerometer Parameters (Specific Force) ---
        % 1. Stochastic Noise
        IMU.accel.VRW = 50;                 % Velocity Random Walk [μg/sqrt(Hz)]
        IMU.accel.biasInstability = 20;     % [μg]
        IMU.accel.biasInstabilityTau = 1000; % 1st-order GM correlation time [s]
        IMU.accel.biasRandomWalk = 30;      % Accel-bias random walk [μg/sqrt(h)]

        % 2. Deterministic Errors
        IMU.accel.biasStaticLim = 1.0;      % [mg]
        IMU.accel.SF = 300;                 % [ppm]

        % 3. Geometric Errors
        IMU.accel.nonorthogo = 0.05;        % [deg]

    % --- Derived Matrices & Pre-Allocation ---
    fprintf('\n=== Initializing IMU Model ===\n');

        % --- Gyroscope Deterministic Transform ---
            % Construct Scale Factor Matrix S = diag([sf_x, sf_y, sf_z])
            gyroSFErr = (IMU.gyro.SF * 1e-6) * randn(3,1);
            IMU.gyro.mSF = eye(3) + diag(gyroSFErr);

            fprintf(' Gyro Scale Factor Errors:  [%.1f, %.1f, %.1f] ppm\n', ...
                gyroSFErr(1)*1e6, gyroSFErr(2)*1e6, gyroSFErr(3)*1e6);

            % Construct Non-Orthogonality Matrix
            % Upper triangular approximation for small angles.
            gyroNonorthoErr = deg2rad(IMU.gyro.nonortho) * randn(3,1);
            IMU.gyro.mNonorth = [                   1, -gyroNonorthoErr(3),  gyroNonorthoErr(2);
                                  -gyroNonorthoErr(3),                    1, -gyroNonorthoErr(1);
                                   gyroNonorthoErr(2), -gyroNonorthoErr(1),                    1];

            % Total deterministic transform (Body True -> Gyro IMU Frame)
            IMU.gyro.tDeterministic = IMU.gyro.mSF * IMU.gyro.mNonorth * IMU.dcmMounting;
            IMU.gyro.tDeterministicInv = inv(IMU.gyro.tDeterministic); % cached once per hardware realization

            % Generate Static Turn-on Bias (Constant for this simulation run)
            IMU.gyro.biasStatic = deg2rad(IMU.gyro.biasStaticLim / 3600) * randn(3,1);

            fprintf(' Gyro Static Turn-on Bias:  [%.4f, %.4f, %.4f] deg/h\n', ...
                rad2deg(IMU.gyro.biasStatic(1))*3600, ...
                rad2deg(IMU.gyro.biasStatic(2))*3600, ...
                rad2deg(IMU.gyro.biasStatic(3))*3600);

        % --- Accelerometer Deterministic Transform ---
            % Construct Scale Factor Matrix
            accelSFErr = (IMU.accel.SF * 1e-6) * randn(3,1);
            IMU.accel.mSF = eye(3) + diag(accelSFErr);

            fprintf(' Accel Scale Factor Errors: [%.1f, %.1f, %.1f] ppm\n', ...
                accelSFErr(1)*1e6, accelSFErr(2)*1e6, accelSFErr(3)*1e6);

            % Construct Non-Orthogonality Matrix
            accelNonorthoErr = deg2rad(IMU.accel.nonorthogo) * randn(3,1);
            IMU.accel.mNonorth = [                    1, -accelNonorthoErr(3),  accelNonorthoErr(2);
                                   -accelNonorthoErr(3),                     1, -accelNonorthoErr(1);
                                    accelNonorthoErr(2), -accelNonorthoErr(1),                     1];

            % Total deterministic transform (Body Frame -> Accel IMU Frame)
            IMU.accel.tDeterministic = IMU.accel.mSF * IMU.accel.mNonorth * IMU.dcmMounting;
            IMU.accel.tDeterministicInv = inv(IMU.accel.tDeterministic); % cached once per hardware realization

            % Generate Static Turn-on Bias
            g0 = gideonConstants().g0MS2; % [m/s^2]
            IMU.accel.biasStatic = (IMU.accel.biasStaticLim * 1e-3 * g0) * randn(3,1); % [mg]

            fprintf(' Accel Static Turn-on Bias: [%.4f, %.4f, %.4f] mg\n', ...
                IMU.accel.biasStatic(1)/(1e-3*g0), ...
                IMU.accel.biasStatic(2)/(1e-3*g0), ...
                IMU.accel.biasStatic(3)/(1e-3*g0));

        fprintf('=== IMU Initialization Complete ===\n');
    % --- Common Modular Sensor Interface ---
    IMU.common = initializeSensorCommon("IMU","IMU",IMU.rate,[0;0;0],IMU.dcmMounting);
    IMU.common.powerW = 4.0;
    IMU.common.powerPriority = 1;
    IMU.gyro.common = initializeSensorCommon("IMU_GYRO","GYRO",IMU.rate,[0;0;0],IMU.dcmMounting);
    IMU.accel.common = initializeSensorCommon("IMU_ACCEL","ACCEL",IMU.rate,[0;0;0],IMU.dcmMounting);
    % The IMU is one scheduled/powered assembly. Gyro/accelerometer common
    % structures carry channel-specific degradation/failure metadata only; their
    % timing, enable state and mounting must remain synchronized with IMU.common.
    % Electrical load is accounted exactly once at the parent IMU level.
    IMU.gyro.common.enabled = IMU.common.enabled;
    IMU.accel.common.enabled = IMU.common.enabled;
    IMU.gyro.common.rate = IMU.common.rate;
    IMU.accel.common.rate = IMU.common.rate;
    IMU.gyro.common.dt = IMU.common.dt;
    IMU.accel.common.dt = IMU.common.dt;
    IMU.gyro.common.powerW = 0.0;
    IMU.accel.common.powerW = 0.0;
    IMU.gyro.common.powerPriority = IMU.common.powerPriority;
    IMU.accel.common.powerPriority = IMU.common.powerPriority;
    IMU.gyro.common.degradation.endOfLife.noiseMultiplier = 1.7;
    IMU.gyro.common.degradation.endOfLife.biasMultiplier = 2.0;
    IMU.accel.common.degradation.endOfLife.noiseMultiplier = 1.7;
    IMU.accel.common.degradation.endOfLife.biasMultiplier = 2.0;

end
