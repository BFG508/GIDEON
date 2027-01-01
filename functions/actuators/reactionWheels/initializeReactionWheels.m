function RW = initializeReactionWheels()
%==========================================================================
% initializeReactionWheels - Initialize a four-wheel pyramidal reaction-wheel
%                            assembly with torque/speed dynamics.
%
% Outputs:
%   RW - Reaction-wheel assembly configuration
%==========================================================================

    tilt=deg2rad(54.7356);
    az=deg2rad([45,135,225,315]);
    axes=zeros(3,4);
    for k=1:4
        axes(:,k)=[sin(tilt)*cos(az(k));sin(tilt)*sin(az(k));cos(tilt)];
    end
    RW.enabled=true;
    RW.axesBody=axes;
    RW.bodyToWheelAllocator=-pinv(axes); % cached constant least-squares allocation
    RW.inertiaKgm2=5e-4*ones(4,1);
    RW.maxSpeedRadS=6000*2*pi/60*ones(4,1);
    RW.maxTorqueNm=0.02*ones(4,1);
    RW.viscousFrictionNms=2e-6*ones(4,1);
    RW.coulombFrictionNm=2e-5*ones(4,1);
    RW.torqueNoiseSigmaNm=5e-5*ones(4,1);
    RW.imbalanceCoeffNmPerRadS2=2e-10*ones(4,1);
    RW.powerIdleW=1.0*ones(4,1);
    RW.powerPerTorqueWPerNm=40*ones(4,1);
    RW.randomSeed=300043;
end
