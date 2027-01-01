%==========================================================================
% mainMonteCarloConsistency.m - Monte Carlo EKF Consistency Validation
%==========================================================================
%
% DESCRIPTION:
%   Entry-point script for formal multi-realization statistical consistency
%   validation of the GIDEON attitude MEKF and navigation PV-EKF.
%
% PURPOSE:
%   Replaces single-run visual consistency claims with ANEES/ANIS statistics
%   averaged across independent sensor/noise realizations. This provides a
%   statistically meaningful check that estimation errors are compatible
%   with the covariance predicted by each filter.
%
% ALGORITHM:
%   - MEKF:  9-state core ANEES [attitude; gyro RW; gyro GM] and
%            12-state native-MAG-epoch ANEES including magnetic GM bias
%   - PV-EKF: full 18-state ANEES [r; v; accel RW; accel GM; GNSS rGM; GNSS vGM]
%   - GNSS:  6-DOF ANIS at valid position/velocity measurement updates
%   - Confidence limits are generated from the corresponding chi-square
%     distribution using the number of independent Monte Carlo runs.
%
% WORKFLOW:
%   1. Initialize deterministic GIDEON configuration
%   2. Execute multiple independent filter/noise realizations
%   3. Execute deterministic independent realizations serially or in parallel
%   4. Accumulate full-state NEES and GNSS NIS histories
%   5. Form ANEES/ANIS statistics and 95 percent confidence intervals
%   6. Save the validation summary figure when requested
%
% OUTPUTS:
%   - results: Structure returned by runMonteCarloConsistency.m containing
%              ANEES/ANIS histories, confidence bounds, and timing metadata
%   - Figure:  figures/Validation/montecarloFig1AneesAnis when saveFlag = true
%
% CONFIGURATION:
%   - nRuns:      Number of independent realizations
%   - tTotal:    Duration of each realization [s]
%   - saveFlag:   Enable/disable saving the consistency figure
%==========================================================================

clear;
close all;
clc;

%% ========================================================================
%  1. PROJECT CONFIGURATION
% =========================================================================

setupGideon(42);

%% ========================================================================
%  2. EXECUTE ANEES/ANIS VALIDATION
% =========================================================================

% Run 20 independent realizations, each 120 s long, and save the summary
% consistency figure. The numerical settings match the original entry point.
results = runMonteCarloConsistency(20, 120, true, true);
