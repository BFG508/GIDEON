function torqueCmd = computeSunPointingCommand(sunBody, targetAxisBody, omegaBody, gains)
%==========================================================================
% computeSunPointingCommand - Generate a PD body-torque command that aligns
%                             a spacecraft axis with the measured Sun vector.
%
% Inputs:
%   sunBody        - Measured Body-frame Sun unit vector                    [-]
%   targetAxisBody - Body axis to align with Sun                            [-]
%   omegaBody      - Body angular rate                                  [rad/s]
%   gains          - Structure containing Kp and Kd
%
% Outputs:
%   torqueCmd - Requested Body-frame control torque                       [N m]
%==========================================================================

    s=sunBody(:)/norm(sunBody); a=targetAxisBody(:)/norm(targetAxisBody);
    errorAxis=cross(a,s);
    torqueCmd=gains.Kp*errorAxis-gains.Kd*omegaBody(:);
end
