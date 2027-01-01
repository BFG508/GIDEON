%==========================================================================
% mainSensorArchitectureDemo.m - Modular Sensor/AOCS Architecture Demo
%==========================================================================
%
% DESCRIPTION:
%   Demonstrates the unified GIDEON sensor interface and Sensor Manager using
%   IMU, MAG, GNSS, STR, CSS, FSS, and Earth/Horizon sensing together with
%   temporal degradation, failure injection, FDIR, AOCS mode reconfiguration,
%   reaction wheels, magnetorquers, and a lightweight EPS model.
%
% WORKFLOW:
%   1. Load a fully editable nominal LEO configuration
%   2. Generate centralized orbit/environment truth and initialize rigid-body attitude
%   3. Schedule every sensor at its native rate through Sensor Manager
%   4. Feed packetized vector measurements through generic MEKF updates
%   5. Monitor innovations with FDIR and reconfigure AOCS modes
%   6. Apply realized reaction-wheel/magnetorquer torque to the attitude plant
%   7. Report scenario-level performance and subsystem events
%
% CONFIGURATION:
%   Replace nominalLEO() with safeMode(), sensorDegradation(), or
%   sensorFailure(), or directly edit the returned config structure.
%==========================================================================

close all;
clear;
clc;

%% ========================================================================
%  1. CONFIGURE AND RUN MODULAR SCENARIO
% =========================================================================

cfg=setupGideon(42);
config=nominalLEO(42);
config.simulation.durationS=resolveMainDuration(config.simulation.durationS,cfg.quick.duration.sensorArchitectureS);
results=runModularSensorScenario(config,true);

%% ========================================================================
%  2. REPORT SUMMARY
% =========================================================================

fprintf('\n=== Modular Sensor Architecture Summary ===\n');
fprintf(' Attitude RMS error:   %.4f deg\n',results.attitudeRMSDeg);
fprintf(' Final attitude error: %.4f deg\n',results.attitudeFinalDeg);
fprintf(' Final battery SOC:    %.1f %%\n',100*results.finalEPS.SOC);
fprintf(' FDIR events:          %d\n',numel(results.FDIR.events));
fprintf(' Mode transitions:     %d\n',numel(results.modeManager.transitions));
fprintf(' Total packets:        %d\n',results.sensorManager.packetCount);
fprintf('=== Demo Complete ===\n');
