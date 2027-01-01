function eclipse = computeEclipseState(rSatECI, rSunECI)
%==========================================================================
% computeEclipseState - Compute sunlight, penumbra, or umbra state using
%                       apparent Earth/Sun disk overlap as seen by spacecraft.
%
% Inputs:
%   rSatECI - Spacecraft geocentric ECI position                           [m]
%   rSunECI - Sun geocentric ECI position                                  [m]
%
% Outputs:
%   eclipse - Structure containing:
%       .state                - "SUNLIGHT", "PENUMBRA", or "UMBRA"
%       .illuminationFraction - Visible solar-disk fraction in [0,1]
%       .separationDeg       - Earth/Sun apparent-center separation       [deg]
%
% Method:
%   The apparent angular radii of Earth and Sun and their separation are
%   evaluated at the spacecraft. Circle-overlap geometry yields a continuous
%   illumination fraction through penumbra instead of a binary cylinder.
%==========================================================================

    c = gideonConstants();
    RE = c.rEarthM;
    RS = c.rSunM;
    toEarth = -rSatECI(:);
    toSun = rSunECI(:)-rSatECI(:);
    dE = norm(toEarth); dS = norm(toSun);
    alphaE = asin(min(RE/dE,1));
    alphaS = asin(min(RS/dS,1));
    sep = acos(max(min(dot(toEarth,toSun)/(dE*dS),1),-1));

    if sep >= alphaE+alphaS
        illumination = 1;
        state = "SUNLIGHT";
    elseif alphaE >= alphaS && sep <= alphaE-alphaS
        illumination = 0;
        state = "UMBRA";
    else
        overlap = circleOverlap(alphaS,alphaE,sep);
        illumination = min(max(1-overlap/(pi*alphaS^2),0),1);
        state = "PENUMBRA";
    end

    eclipse.state = state;
    eclipse.illuminationFraction = illumination;
    eclipse.separationDeg = rad2deg(sep);
end

function area = circleOverlap(r1,r2,d)
    if d >= r1+r2, area=0; return; end
    if d <= abs(r1-r2), area=pi*min(r1,r2)^2; return; end
    c1=max(min((d^2+r1^2-r2^2)/(2*d*r1),1),-1);
    c2=max(min((d^2+r2^2-r1^2)/(2*d*r2),1),-1);
    area=r1^2*acos(c1)+r2^2*acos(c2)-0.5*sqrt(max((-d+r1+r2)*(d+r1-r2)*(d-r1+r2)*(d+r1+r2),0));
end
