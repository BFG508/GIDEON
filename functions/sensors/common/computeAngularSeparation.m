function angleDeg = computeAngularSeparation(a, b)
%==========================================================================
% computeAngularSeparation - Compute angular separation between two vectors.
%
% Inputs:
%   a - First 3-element vector                                             [-]
%   b - Second 3-element vector                                            [-]
%
% Outputs:
%   angleDeg - Separation angle                                          [deg]
%==========================================================================

    if norm(a) <= eps || norm(b) <= eps
        angleDeg = NaN;
        return;
    end
    ua = a(:)/norm(a);
    ub = b(:)/norm(b);
    % atan2 is well conditioned for nearly coincident/opposite vectors,
    % unlike acos(dot), whose derivative becomes singular near 0 and pi.
    % This preserves machine-level accuracy for deterministic reconstruction
    % tests without loosening the physical tolerance.
    angleDeg = atan2d(norm(cross(ua,ub)),dot(ua,ub));
end
