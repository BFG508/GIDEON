%==========================================================================
% mainSTRHDL.m - Attitude from the Star Tracker Written in VHDL
%==========================================================================
%
% DESCRIPTION:
%   Closes the loop between the VHDL star tracker in hdl/ and the attitude
%   determination of GIDEON. The VHDL receives the image of a Hipparcos star
%   field, measures its stars and identifies the brightest ones. This script
%   solves the attitude with them and compares it with the MATLAB model.
%
% WORKFLOW:
%   1. Read the stars measured by the VHDL simulation
%   2. Solve the attitude with the identified stars, without any prior
%   3. Solve it again with every measured star
%   4. Repeat the same scene with the MATLAB measurement model
%   5. Compare the errors
%
% INPUTS:
%   hdl/tb/vectors/starFieldResult.txt - Output of the VHDL. It is included,
%       so GHDL is not needed. Update it with "make result" in hdl/.
%   hdl/tb/vectors/starField.txt       - Scene, with the true attitude
%
% NOTES:
%   The image has no frame jitter, so it is also removed from the model.
%==========================================================================

clear;
close all;
clc;

cfg = setupGideon(42);

%% ========================================================================
%  1. CONFIGURATION, CATALOG AND TRUE ATTITUDE
% =========================================================================

STR = initializeSTR(1);
STR.attitudeAccuracyCrossbore = 0;
STR.attitudeAccuracyRoll = 0;
catalog = loadHipparcosStellarCatalog(STR.magnitudeLimit);
catalog = propagateHipparcosCatalog(catalog, datetime(2026,1,1,'TimeZone','UTC'));

vectorDir = fullfile(cfg.root, 'hdl', 'tb', 'vectors');
qTrue = readSTRSceneAttitude(fullfile(vectorDir, 'starField.txt'));

%% ========================================================================
%  2. ATTITUDE FROM THE VHDL
% =========================================================================

solution = solveSTRHardwareAttitude(fullfile(vectorDir, 'starFieldResult.txt'), STR, catalog);
errorIdentified = attitudeErrorVector(solution.qIdentified, qTrue);
errorAll = attitudeErrorVector(solution.qAll, qTrue);

%% ========================================================================
%  3. SAME SCENE WITH THE MATLAB MODEL
% =========================================================================

nRuns = 200;
errorModel = zeros(3, nRuns);
for k = 1:nRuns
    meas = generateSTRMeasurements(STR, 1, catalog, quat2dcm(qTrue), zeros(3,1), false);
    [~, qModel] = evalc('solveQUESTAttitude(meas,1)');
    errorModel(:,k) = attitudeErrorVector(qModel, qTrue);
end

%% ========================================================================
%  4. COMPARISON
% =========================================================================

toArcsec = 3600*180/pi;
boresight = STR.dcmB2S.'*[0;0;1];
modelRoll = boresight.'*errorModel;
modelCross = vecnorm(errorModel - boresight*modelRoll);
report = @(label, n, e) fprintf(' %-34s %5d %14.2f %12.2f\n', label, n, ...
    toArcsec*norm(e - boresight*(boresight.'*e)), toArcsec*abs(boresight.'*e));

fprintf('\n=== Attitude Error in the Same Scene ===\n');
fprintf(' %-34s %5s %14s %12s\n', '', 'Stars', 'Across [as]', 'Roll [as]');
report('VHDL, identified stars', solution.measIdentified.nStars, errorIdentified);
report('VHDL, all its stars', solution.measAll.nStars, errorAll);
fprintf(' %-34s %5d %14.2f %12.2f\n', sprintf('MATLAB model, RMS of %d runs', nRuns), ...
        meas.nStars, toArcsec*rms(modelCross), toArcsec*rms(modelRoll));
fprintf('\n=== All tasks completed successfully ===\n');
