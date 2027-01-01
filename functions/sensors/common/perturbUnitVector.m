function uMeas = perturbUnitVector(uTrue, biasTangentRad, sigmaRad)
%==========================================================================
% perturbUnitVector - Apply small tangent-plane bias and Gaussian angular
%                     noise to a unit-vector measurement.
%
% Inputs:
%   uTrue           - True 3-element unit vector                            [-]
%   biasTangentRad - Two-component tangent-plane bias                     [rad]
%   sigmaRad       - One-sigma tangent-plane noise                        [rad]
%
% Outputs:
%   uMeas - Perturbed normalized vector                                    [-]
%==========================================================================

    u = uTrue(:)/norm(uTrue);
    reference = [0;0;1];
    if abs(dot(reference,u)) > 0.9, reference = [0;1;0]; end
    e1 = cross(reference,u); e1 = e1/norm(e1);
    e2 = cross(u,e1); e2 = e2/norm(e2);

    if nargin < 2 || isempty(biasTangentRad), biasTangentRad = zeros(2,1); end
    if nargin < 3 || isempty(sigmaRad), sigmaRad = 0; end
    delta = biasTangentRad(:)+sigmaRad*randn(2,1);
    uMeas = u+e1*delta(1)+e2*delta(2);
    uMeas = uMeas/norm(uMeas);
end
