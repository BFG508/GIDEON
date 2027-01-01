function P = resetMEKFCovariance(P, deltaTheta)
%==========================================================================
% resetMEKFCovariance - Transform MEKF covariance after attitude-error
%                       injection into the nominal quaternion.
%
% Inputs:
%   P          - MEKF error-state covariance before reset                  [NxN]
%   deltaTheta - Injected small-angle attitude correction                   [rad]
%
% Outputs:
%   P          - Covariance expressed about the reset attitude-error origin [NxN]
%
% Method:
%   For the right-multiplicative convention:
%       qTrue = qNom (x) deltaQ
%   the first-order attitude reset Jacobian is:
%       Gtheta = I - 0.5 * [deltaTheta]x
%   and the complete covariance is transformed as:
%       P <- G * P * G'
%
% Notes:
%   The result is explicitly symmetrized to suppress numerical asymmetry.
%==========================================================================

    G = eye(size(P,1));
    G(1:3,1:3) = eye(3) - 0.5 * skew3(deltaTheta);
    P = G * P * G';
    P = (P + P') / 2;
end
