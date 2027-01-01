%==========================================================================
% mainTRIAD.m - TRIAD Algorithm for Star Tracker Attitude Determination
%==========================================================================
%
% DESCRIPTION:
%   Complete simulation and validation framework for spacecraft attitude
%   estimation using the TRIAD (TRIaxial Attitude Determination) algorithm
%   with star tracker (STR) vector measurements.
%
% PURPOSE:
%   Demonstrates deterministic two-vector attitude determination using the
%   Hipparcos stellar catalog, realistic per-star uncertainty, and a
%   geometry-aware secondary-vector selection rule. The theoretical lower
%   bound is evaluated only with the two observations actually used by TRIAD.
%
% ALGORITHM:
%   TRIAD constructs orthonormal bases from two non-collinear reference/body
%   vector pairs and computes the ECI-to-Body DCM directly. GIDEON selects:
%     1. The most precise available observation as the primary vector
%     2. A secondary vector using inverse-variance quality multiplied by a
%        separation-conditioning term based on sin^2(angle)
%   This avoids choosing two bright but nearly collinear stars.
%
% WORKFLOW:
%   1. Initialize deterministic project configuration and STR parameters
%   2. Load the Hipparcos catalog and propagate proper motion to the epoch
%   3. Generate a reproducible true spacecraft attitude and angular rate
%   4. Simulate noisy STR vector observations with per-star covariance
%   5. Select a conditioned two-star pair and execute TRIAD
%   6. Evaluate attitude error and the two-vector Fisher-information CRLB
%   7. Generate TRIAD diagnostic figures
%
% KEY FEATURES:
%   - Multi-STR measurement pool with deterministic two-vector TRIAD solution
%   - Proper-motion propagation of Hipparcos J2000 star directions
%   - Geometry-aware primary/secondary vector selection
%   - CRLB computed from only the observations consumed by TRIAD
%   - Wrapped Euler-angle reporting and scalar-first quaternion convention
%   - Reproducible random realization through setupGideon.m
%
% OUTPUTS:
%   - qEst:            Estimated attitude quaternion [qw; qx; qy; qz]
%   - DCMEst:          Estimated ECI-to-Body Direction Cosine Matrix
%   - triadInfo:       Selected vectors and geometric-conditioning metrics
%   - Attitude errors: Rotation-vector, Euler-angle, and DCM diagnostics
%   - CRLB metrics:    Two-vector Fisher-information lower bound
%   - Figures:         TRIAD diagnostic plots in figures/TRIAD/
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

catalog = loadHipparcosStellarCatalog(STR(1).magnitudeLimit);
catalog = propagateHipparcosCatalog(catalog, epoch);

%% ========================================================================
%  3. DEFINE TRUE ATTITUDE AND ANGULAR RATE
% =========================================================================

angleTrue = rand * 2*pi;
axisTrue  = randn(3,1);
axisTrue  = axisTrue / norm(axisTrue);
qTrue     = [cos(angleTrue/2); sin(angleTrue/2) * axisTrue];

DCMTrue   = quat2dcm(qTrue);
omegaBody = randn(3,1) * 1e-5;

%% ========================================================================
%  4. GENERATE STAR TRACKER MEASUREMENTS
% =========================================================================

meas = generateSTRMeasurements(STR, nSTR, catalog, DCMTrue, omegaBody);

%% ========================================================================
%  5. EXECUTE TRIAD ATTITUDE DETERMINATION
% =========================================================================

[qEst, DCMEst, triadInfo] = solveTRIADAttitude(meas, nSTR);

%% ========================================================================
%  6. ATTITUDE ERROR AND TWO-VECTOR CRLB ANALYSIS
% =========================================================================

errVec         = attitudeErrorVector(qEst, qTrue);
angleErrArcsec = rad2deg(norm(errVec)) * 3600;
angleErrDeg    = angleErrArcsec / 3600;

fprintf('\n=== TRIAD Attitude Error Analysis ===\n');
fprintf(' qTrue: [%.6f %.6f %.6f %.6f]\n', qTrue);
fprintf(' qEst:  [%.6f %.6f %.6f %.6f]\n', qEst);
fprintf(' Total angular error: %.6f deg = %.3f arcsec\n', ...
        angleErrDeg, angleErrArcsec);

% Euler angles are returned as [yaw; pitch; roll]. Wrap the differences to
% the principal interval before converting them to arcseconds.
eulerTrue = rad2deg(dcm2eulerZYX(DCMTrue));
eulerEst  = rad2deg(dcm2eulerZYX(DCMEst));
eulerErr  = mod(eulerEst - eulerTrue + 180, 360) - 180;
fprintf(' Wrapped Euler errors [yaw pitch roll]: [%.3f %.3f %.3f] arcsec\n', ...
        eulerErr * 3600);

% Compute the Fisher bound using only the pair actually consumed by TRIAD.
selected = [triadInfo.idxPrimary, triadInfo.idxSecondary];
crlb     = computeAttitudeCRLB(meas, nSTR, selected);

fprintf('\n--- Two-vector Fisher-information CRLB ---\n');
fprintf(' Selected pair global indices: %d, %d\n', selected(1), selected(2));
fprintf(' Pair separation: %.2f deg\n', triadInfo.angleBetween);
fprintf(' 1-sigma axes: [%.3f %.3f %.3f] arcsec\n', crlb.sigmaAxisArcsec);
fprintf(' Equivalent 1-sigma: %.3f arcsec\n', crlb.sigmaEquivalentArcsec);
fprintf(' Error / equivalent bound: %.2f\n', ...
        angleErrArcsec / max(crlb.sigmaEquivalentArcsec, eps));

fprintf('\n--- STR specification comparison ---\n');
fprintf(' Cross-boresight nominal 1-sigma: %.1f arcsec\n', ...
        STR(1).attitudeAccuracyCrossbore);
fprintf(' Roll nominal 1-sigma: %.1f arcsec\n', ...
        STR(1).attitudeAccuracyRoll);
fprintf(' TRIAD measured total error: %.3f arcsec\n', angleErrArcsec);

DCMErr = DCMEst * DCMTrue';
fprintf(' DCM Frobenius error: %.3e\n', norm(DCMErr - eye(3), 'fro'));

%% ========================================================================
%  7. GENERATE DIAGNOSTIC FIGURES
% =========================================================================

saveFlag = 1;
plotTRIADResults(meas, nSTR, STR, DCMTrue, DCMEst, ...
                 qTrue, qEst, triadInfo, saveFlag);

fprintf('\n=== All tasks completed successfully ===\n');
