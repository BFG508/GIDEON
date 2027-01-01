function wheelTorqueCmd = allocateReactionWheelTorque(bodyTorqueCmd, RW)
%==========================================================================
% allocateReactionWheelTorque - Allocate a requested Body torque across the
%                               reaction-wheel assembly using least squares.
%
% Inputs:
%   bodyTorqueCmd - Requested spacecraft Body torque                      [N m]
%   RW            - Reaction-wheel configuration
%
% Outputs:
%   wheelTorqueCmd - Individual wheel motor-torque commands               [N m]
%==========================================================================

    if isfield(RW,'bodyToWheelAllocator')
        wheelTorqueCmd=RW.bodyToWheelAllocator*bodyTorqueCmd(:);
    else
        wheelTorqueCmd=-pinv(RW.axesBody)*bodyTorqueCmd(:);
    end
    wheelTorqueCmd=max(min(wheelTorqueCmd,RW.maxTorqueNm),-RW.maxTorqueNm);
end
