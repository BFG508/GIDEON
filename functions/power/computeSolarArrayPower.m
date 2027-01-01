function powerW = computeSolarArrayPower(EPS, sunBody, illuminationFraction)
%==========================================================================
% computeSolarArrayPower - Compute instantaneous solar-array electrical power
%                          from Sun incidence and eclipse illumination.
%
% Inputs:
%   EPS                  - EPS configuration
%   sunBody              - Body-frame Sun unit vector                       [-]
%   illuminationFraction - Visible solar-disk fraction in [0,1]
%
% Outputs:
%   powerW - Total generated electrical power                              [W]
%==========================================================================

    s=sunBody(:)/norm(sunBody);
    cosines=max(EPS.arrayNormalsBody.'*s,0);
    powerW=illuminationFraction*EPS.solarConstantWM2*EPS.arrayEfficiency*EPS.arrayDegradationFactor*sum(EPS.arrayAreaM2.*cosines);
end
