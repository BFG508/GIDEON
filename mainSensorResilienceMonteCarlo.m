%==========================================================================
% mainSensorResilienceMonteCarlo.m - Sensor Resilience Monte Carlo Study
%==========================================================================
%
% DESCRIPTION:
%   Executes repeated modular GIDEON simulations across nominal, accelerated
%   aging, dropout, bias-drift, degraded-accuracy, and sensor-reconfiguration
%   cases. Run i uses the same baseline hardware/measurement seeds across
%   scenarios by default (common-random-number pairing), improving sensitivity
%   of scenario-minus-nominal comparisons without reducing model fidelity.
%
% PURPOSE:
%   Quantify how sensor degradation, injected failures, FDIR decisions, AOCS
%   mode changes, and EPS limitations affect estimator-level performance over
%   multiple stochastic realizations.
%
% WORKFLOW:
%   1. Initialize GIDEON paths and the reference RNG state
%   2. Define the number of realizations per resilience scenario
%   3. Precompute one shared physical truth and Hipparcos context
%   4. Align degradation/fault schedules to the common campaign horizon
%   5. Reuse paired run seeds between nominal and degraded scenarios
%   6. Run serially or in deterministic parallel mode when PCT is available
%   7. Aggregate RMS/P95/max error, EPS, FDIR, packet, and mode metrics
%   8. Form paired scenario-minus-nominal confidence intervals
%   9. Display the scenario summary structure
%
% OUTPUTS:
%   summary - Per-scenario run matrices plus mean/std performance statistics
%
% CONFIGURATION:
%   Change nRuns below or call runSensorResilienceMonteCarlo directly with a
%   custom scenario-name list for larger engineering campaigns.
%==========================================================================

close all;
clear;
clc;
setupGideon(42);

nRuns=10;
summary=runSensorResilienceMonteCarlo(nRuns,[],true);
disp(summary);
