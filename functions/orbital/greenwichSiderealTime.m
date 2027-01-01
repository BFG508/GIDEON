function theta = greenwichSiderealTime(dt)
%==========================================================================
% greenwichSiderealTime - Compute Greenwich Mean Sidereal Time (GMST).
%
% Inputs:
%   dt    - UTC datetime value or array
%
% Outputs:
%   theta - Greenwich Mean Sidereal Time angle                             [rad]
%
% Method:
%   The Julian Date is evaluated for the complete UTC epoch and inserted
%   directly into the standard polynomial expression referenced to J2000.0.
%   The resulting angle is wrapped to the interval [0, 2*pi).
%
% Notes:
%   The fractional-day contribution is already contained in the full Julian
%   Date and must not be added a second time.
%==========================================================================

    jd = juliandate(dt);
    T = (jd - 2451545.0) / 36525.0;

    thetaDeg = 280.46061837 + ...
               360.98564736629 .* (jd - 2451545.0) + ...
               0.000387933 .* T.^2 - ...
               T.^3 / 38710000.0;

    theta = deg2rad(mod(thetaDeg, 360));
end
