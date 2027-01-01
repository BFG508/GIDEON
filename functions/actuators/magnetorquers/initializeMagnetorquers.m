function MTQ = initializeMagnetorquers()
%==========================================================================
% initializeMagnetorquers - Initialize a three-axis magnetorquer assembly.
%
% Outputs:
%   MTQ - Magnetorquer dipole, response, quantization, residual-dipole, and
%         power parameters
%==========================================================================

    MTQ.enabled=true;
    MTQ.maxDipoleAm2=[0.25;0.25;0.25];
    MTQ.responseTimeS=0.10;
    MTQ.quantizationAm2=5e-4;
    MTQ.residualDipoleAm2=[1e-3;-8e-4;5e-4];
    MTQ.powerPerDipoleWPerAm2=8;
end
