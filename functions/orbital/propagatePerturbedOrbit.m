function dy = propagatePerturbedOrbit(t, y, scParams, epoch)
%==========================================================================
% propagatePerturbedOrbit - State derivative for the authoritative GIDEON
%                           perturbed-orbit plant.
%
% Inputs:
%   t        - Seconds from epoch                                           [s]
%   y        - [rECI;vECI] state
%   scParams - Spacecraft physical parameters
%   epoch    - UTC epoch
%
% Outputs:
%   dy       - [vECI;aTotal] state derivative
%==========================================================================

    r=y(1:3); v=y(4:6);
    a=computeOrbitAccelerations(t,r,v,scParams,epoch);
    dy=[v;a.total];
end
