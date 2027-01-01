function [scParams, attParams] = initializeSpacecraft(spacecraftConfig)
%==========================================================================
% initializeSpacecraft - Convert centralized spacecraft configuration into
%                        legacy plant parameter structures.
%
% Inputs:
%   spacecraftConfig - Optional structure from defaultSpacecraftConfig.m
%
% Outputs:
%   scParams  - Translational/disturbance physical parameters
%   attParams - Inertia, residual dipole, control gains, and CP locations
%==========================================================================

    if nargin<1 || isempty(spacecraftConfig)
        spacecraftConfig=defaultSpacecraftConfig();
    end

    scParams.mass = spacecraftConfig.massKg;
    scParams.areaDrag = spacecraftConfig.aero.areaM2;
    scParams.areaSRP = spacecraftConfig.srp.areaM2;
    scParams.Cd = spacecraftConfig.aero.Cd;
    scParams.Cr = spacecraftConfig.srp.Cr;
    scParams.dragCenterOfPressureBodyM = spacecraftConfig.aero.centerOfPressureBodyM(:);
    scParams.srpCenterOfPressureBodyM = spacecraftConfig.srp.centerOfPressureBodyM(:);

    attParams.I = spacecraftConfig.inertiaKgm2;
    attParams.IInv = inv(attParams.I); % cached constant rigid-body solve
    attParams.dipole = spacecraftConfig.residualMagneticDipoleAm2(:);
    attParams.Kp = spacecraftConfig.truthController.Kp;
    attParams.Kd = spacecraftConfig.truthController.Kd;
    attParams.mode = spacecraftConfig.truthController.mode;
end
