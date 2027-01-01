function [blocked, coneName] = evaluateKeepOutCones(directionBody, cones)
%==========================================================================
% evaluateKeepOutCones - Test a Body-frame line of sight against configured
%                        self-occlusion/keep-out cones.
%
% Inputs:
%   directionBody - Unit direction in Body frame                           [-]
%   cones         - Structure array with axisBody, halfAngleDeg, and name
%
% Outputs:
%   blocked  - True when any cone contains the line of sight
%   coneName - Name of the first blocking cone
%==========================================================================

    blocked = false;
    coneName = "";
    if isempty(cones) || norm(directionBody) <= eps
        return;
    end

    u = directionBody(:)/norm(directionBody);
    for k = 1:numel(cones)
        axis = cones(k).axisBody(:);
        if norm(axis) <= eps, continue; end
        if computeAngularSeparation(u,axis) <= cones(k).halfAngleDeg
            blocked = true;
            if isfield(cones(k),'name'), coneName = string(cones(k).name); end
            return;
        end
    end
end
