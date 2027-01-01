function a = gravityJ2Acceleration(rECI)
%==========================================================================
% gravityJ2Acceleration - Compute central-gravity plus J2 acceleration in ECI.
%
% Inputs:
%   rECI - ECI position vector or history                                  [m]
%          Size: 3x1 or 3xN
%
% Outputs:
%   a    - Central-gravity + J2 acceleration, same column count as rECI [m/s^2]
%
% Method:
%   Uses the WGS-84 equatorial radius, the standard Earth gravitational
%   parameter, and the J2 zonal harmonic. The implementation is vectorized
%   across trajectory columns.
%
% Notes:
%   This helper centralizes the gravity model shared by truth generation and
%   navigation-estimator calculations so both use identical equations.
%==========================================================================

    c = gideonConstants();
    mu = c.muEarthM3S2;
    Re = c.rEarthM;
    J2 = c.J2;

    r2 = sum(rECI.^2, 1);
    r = sqrt(r2);
    z2OverR2 = (rECI(3,:).^2) ./ r2;

    aCentral = -mu .* rECI ./ (r.^3);
    factor = (3/2) * J2 * mu * Re^2 ./ (r.^5);
    aJ2 = [factor .* rECI(1,:) .* (5*z2OverR2 - 1); ...
           factor .* rECI(2,:) .* (5*z2OverR2 - 1); ...
           factor .* rECI(3,:) .* (5*z2OverR2 - 3)];

    a = aCentral + aJ2;
end
