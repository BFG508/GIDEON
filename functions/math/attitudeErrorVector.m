function deltaTheta = attitudeErrorVector(qEst, qTrue)
%==========================================================================
% attitudeErrorVector - Compute the right-multiplicative attitude-error
%                       rotation vector between two quaternions.
%
% Inputs:
%   qEst       - Estimated ECI-to-Body quaternion, scalar-first            [4x1]
%   qTrue      - True ECI-to-Body quaternion, scalar-first                 [4x1]
%
% Outputs:
%   deltaTheta - Rotation-vector error satisfying the GIDEON MEKF
%                convention                                                [rad]
%
% Method:
%   The relative quaternion is formed as:
%       qErr = inv(qEst) (x) qTrue
%   so that:
%       qTrue = qEst (x) deltaQ(deltaTheta)
%   The quaternion is mapped to the principal rotation vector using atan2,
%   with a small-angle approximation near zero rotation.
%
% Notes:
%   Quaternion signs are normalized to the same hemisphere before the
%   logarithmic mapping to avoid an artificial 2*pi attitude error.
%==========================================================================

    qErr = quatmultiply(quatinv(qEst), qTrue);
    qErr = qErr / norm(qErr);
    if qErr(1) < 0
        qErr = -qErr;
    end

    s = norm(qErr(2:4));
    if s < 1e-12
        deltaTheta = 2 * qErr(2:4);
        return;
    end

    angle = 2 * atan2(s, max(qErr(1), 0));
    deltaTheta = angle * qErr(2:4) / s;
end
