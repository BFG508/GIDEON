function [torqueCmd, diagnostics] = computeLVLHPointingCommand(qECI2B, omegaBody, rECI, vECI, gains)
%==========================================================================
% computeLVLHPointingCommand - PD Body torque for full LVLH tracking.
%==========================================================================
    ref=computeLVLHFrame(rECI,vECI);
    C=quat2dcm(qECI2B(:));CErr=C*ref.dcmECI2LVLH';
    thetaErr=0.5*[CErr(3,2)-CErr(2,3);CErr(1,3)-CErr(3,1);CErr(2,1)-CErr(1,2)];
    omegaRefBody=CErr*ref.omegaLVLHLVLH;
    omegaErr=omegaBody(:)-omegaRefBody;
    torqueCmd=gains.Kp*thetaErr-gains.Kd*omegaErr;
    diagnostics.thetaError=thetaErr;diagnostics.omegaError=omegaErr;
    diagnostics.dcmECI2LVLH=ref.dcmECI2LVLH;diagnostics.omegaRefBody=omegaRefBody;
    diagnostics.omegaOrbitalRadS=ref.omegaOrbitalRadS;
end
