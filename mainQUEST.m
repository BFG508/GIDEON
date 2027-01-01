%==========================================================================
% mainQUEST.m - QUEST Algorithm for Star Tracker Attitude Determination
%==========================================================================
%
% DESCRIPTION:
%   Complete simulation and validation framework for spacecraft attitude
%   estimation using the QUEST (QUaternion ESTimator) algorithm with
%   multiple star tracker (STR) measurements.
%
% PURPOSE:
%   Demonstrates attitude determination using the Hipparcos stellar catalog,
%   epoch-propagated star directions, and magnitude/motion-dependent per-star
%   measurement uncertainty. Performance is compared with a Fisher-information
%   Cramer-Rao Lower Bound (CRLB) that preserves the actual star geometry.
%
% ALGORITHM:
%   QUEST solves Wahba's problem by minimizing the weighted vector residual:
%       L(A) = 1/2 * sum_i w_i * ||b_i - A*r_i||^2
%   where:
%       A   : Direction Cosine Matrix, ECI to Body
%       b_i : Measured unit vector in the body frame
%       r_i : Reference unit vector in the ECI frame
%       w_i : Inverse-variance observation weight
%
% WORKFLOW:
%   1. Initialize deterministic project configuration and STR parameters
%   2. Load the Hipparcos catalog and propagate proper motion to the epoch
%   3. Generate a reproducible true spacecraft attitude and angular rate
%   4. Simulate noisy STR vector observations with per-star covariance
%   5. Solve Wahba's problem with QUEST
%   6. Evaluate quaternion, Euler-angle, DCM, and Fisher-bound performance
%   7. Generate diagnostic QUEST figures
%
% KEY FEATURES:
%   - Multi-STR configuration
%   - Real Hipparcos star catalog with proper-motion epoch propagation
%   - Magnitude- and motion-dependent star-vector uncertainty
%   - Geometry-dependent Fisher-information attitude lower bound
%   - Wrapped Euler-angle reporting and scalar-first quaternion convention
%   - Reproducible random realization through setupGideon.m
%
% OUTPUTS:
%   - qEst:            Estimated attitude quaternion [qw; qx; qy; qz]
%   - DCMEst:          Estimated ECI-to-Body Direction Cosine Matrix
%   - Attitude errors: Rotation-vector, Euler-angle, and DCM diagnostics
%   - CRLB metrics:    Per-axis and equivalent 1-sigma Fisher bounds
%   - Figures:         QUEST diagnostic plots in figures/QUEST/
%
% CONFIGURATION:
%   - Sensor parameters:      Edit functions/inputs/initializeSTR.m
%   - Catalog magnitude limit: Edit initializeSTR.m
%   - Random seed:             Edit setupGideon(...) call below
%==========================================================================

clear;
close all;
clc;

%% ========================================================================
%  1. PROJECT AND STAR TRACKER CONFIGURATION
% =========================================================================

cfg = setupGideon(42);

nSTR = 2;
STR  = initializeSTR(nSTR);

epoch = datetime(2026,1,1,0,0,0,'TimeZone','UTC');

%% ========================================================================
%  2. LOAD AND PROPAGATE HIPPARCOS STELLAR CATALOG
% =========================================================================

% Load the cached catalog and propagate J2000 star directions to the
% simulation epoch using Hipparcos proper motion.
catalog = loadHipparcosStellarCatalog(STR(1).magnitudeLimit);
catalog = propagateHipparcosCatalog(catalog, epoch);

%% ========================================================================
%  3. DEFINE TRUE ATTITUDE AND ANGULAR RATE
% =========================================================================

% Generate a reproducible random true attitude in scalar-first convention.
angleTrue = rand * 2*pi;
axisTrue  = randn(3,1);
axisTrue  = axisTrue / norm(axisTrue);
qTrue     = [cos(angleTrue/2); sin(angleTrue/2) * axisTrue];

% Convert the true quaternion to the passive ECI-to-Body DCM.
DCMTrue = quat2dcm(qTrue);

% Representative low spacecraft angular velocity in the body frame [rad/s].
omegaBody = randn(3,1) * 1e-5;

%% ========================================================================
%  4. GENERATE STAR TRACKER MEASUREMENTS
% =========================================================================

% Each detected star carries its own magnitude/motion-dependent angular
% uncertainty, which is used by QUEST and the Fisher-information bound.
meas = generateSTRMeasurements(STR, nSTR, catalog, DCMTrue, omegaBody);

%% ========================================================================
%  5. EXECUTE QUEST ATTITUDE DETERMINATION
% =========================================================================

[qEst, DCMEst, questInfo] = solveQUESTAttitude(meas, nSTR);

%% ========================================================================
%  6. ATTITUDE ERROR AND CRLB ANALYSIS
% =========================================================================

% Compute the right-multiplicative attitude-error rotation vector.
errVec         = attitudeErrorVector(qEst, qTrue);
angleErrArcsec = rad2deg(norm(errVec)) * 3600;
angleErrDeg    = angleErrArcsec / 3600;

fprintf('\n=== QUEST Attitude Error Analysis ===\n');
fprintf(' qTrue: [%.6f %.6f %.6f %.6f]\n', qTrue);
fprintf(' qEst:  [%.6f %.6f %.6f %.6f]\n', qEst);
fprintf(' Total angular error: %.6f deg = %.3f arcsec\n', ...
        angleErrDeg, angleErrArcsec);

% Euler angles are returned as [yaw; pitch; roll]. Wrap the differences to
% [-180, 180] deg before reporting them in arcseconds.
eulerTrue = rad2deg(dcm2eulerZYX(DCMTrue));
eulerEst  = rad2deg(dcm2eulerZYX(DCMEst));
eulerErr  = mod(eulerEst - eulerTrue + 180, 360) - 180;
fprintf(' Wrapped Euler errors [yaw pitch roll]: [%.3f %.3f %.3f] arcsec\n', ...
        eulerErr * 3600);

% Evaluate the geometry-dependent Fisher-information lower bound using all
% observations that contribute to the QUEST solution.
crlb = computeAttitudeCRLB(meas, nSTR);
fprintf('\n--- Fisher-information CRLB ---\n');
fprintf(' Observations used: %d\n', crlb.nObs);
fprintf(' 1-sigma axes: [%.3f %.3f %.3f] arcsec\n', crlb.sigmaAxisArcsec);
fprintf(' Equivalent 1-sigma: %.3f arcsec\n', crlb.sigmaEquivalentArcsec);
fprintf(' Error / equivalent bound: %.2f\n', ...
        angleErrArcsec / max(crlb.sigmaEquivalentArcsec, eps));

fprintf('\n--- STR specification comparison ---\n');
fprintf(' Cross-boresight nominal 1-sigma: %.1f arcsec\n', ...
        STR(1).attitudeAccuracyCrossbore);
fprintf(' Roll nominal 1-sigma: %.1f arcsec\n', ...
        STR(1).attitudeAccuracyRoll);
fprintf(' QUEST measured total error: %.3f arcsec\n', angleErrArcsec);

DCMErr = DCMEst * DCMTrue';
fprintf(' DCM Frobenius error: %.3e\n', norm(DCMErr - eye(3), 'fro'));

%% ========================================================================
%  7. GENERATE DIAGNOSTIC FIGURES
% =========================================================================

saveFlag = 1;
plotQUESTResults(meas, nSTR, STR, DCMTrue, DCMEst, ...
                 qTrue, qEst, questInfo, saveFlag);

fprintf('\n=== All tasks completed successfully ===\n');
