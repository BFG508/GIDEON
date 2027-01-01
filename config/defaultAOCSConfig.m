function aocs = defaultAOCSConfig()
%==========================================================================
% defaultAOCSConfig - Define AOCS mode, FDIR, controller, and actuator
%                     configuration for the modular architecture.
%
% Outputs:
%   aocs - AOCS configuration structure
%==========================================================================

    aocs.initialMode = "NORMAL";
    aocs.allowedModes = ["NORMAL","DEGRADED","SAFE","SUN_ACQUISITION", ...
                         "NADIR_ACQUISITION","ENGINEERING"];

    aocs.fdir.enabled = true;
    aocs.fdir.confidence = 0.99;
    aocs.fdir.suspectCount = 3;
    aocs.fdir.isolationCount = 5;
    aocs.fdir.recoveryCount = 10;
    aocs.fdir.vectorVoteThresholdDeg = 12;

    aocs.safeMode.lowSOC = 0.25;
    aocs.safeMode.recoverSOC = 0.40;
    aocs.safeMode.bdotGain = 2e4;

    aocs.normalPointing.Kp = 0.08;
    aocs.normalPointing.Kd = 0.20;

    aocs.sunPointing.Kp = 0.05;
    aocs.sunPointing.Kd = 0.15;
    aocs.nadirPointing.Kp = 0.08;
    aocs.nadirPointing.Kd = 0.20;
end
