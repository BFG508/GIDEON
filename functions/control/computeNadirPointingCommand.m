function torqueCmd = computeNadirPointingCommand(nadirBody, targetAxisBody, omegaErrorBody, gains)
%==========================================================================
% computeNadirPointingCommand - Generate a PD torque command aligning a Body
%                               axis with a measured Earth/nadir vector.
%
% Inputs:
%   nadirBody       - Measured Body-frame nadir unit vector                 [-]
%   targetAxisBody  - Desired Body nadir axis                               [-]
%   omegaErrorBody  - Angular-rate tracking error                        [rad/s]
%   gains           - Structure containing Kp and Kd
%
% Outputs:
%   torqueCmd - Requested Body-frame control torque                       [N m]
%==========================================================================

    n=nadirBody(:)/norm(nadirBody); a=targetAxisBody(:)/norm(targetAxisBody);
    errorAxis=cross(a,n);
    torqueCmd=gains.Kp*errorAxis-gains.Kd*omegaErrorBody(:);
end
