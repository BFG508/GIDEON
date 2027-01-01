function visible = evaluateStarEarthVisibility(starDirectionsECI, rSatECI, limbExclusionDeg)
%==========================================================================
% evaluateStarEarthVisibility - Reject inertial star rays occulted by Earth
%                               or lying inside a configured limb margin.
%
% Inputs:
%   starDirectionsECI - 3xN unit directions toward catalog stars
%   rSatECI           - spacecraft geocentric position [m]
%   limbExclusionDeg - additional angular margin above the geometric limb
%==========================================================================
    if nargin<3||isempty(limbExclusionDeg),limbExclusionDeg=0;end
    RE=gideonConstants().rEarthM;
    r=rSatECI(:);rn=norm(r);
    if rn<=RE,error('GIDEON:StarVisibility','Spacecraft position must be outside Earth.');end
    u=starDirectionsECI./vecnorm(starDirectionsECI);
    earthDir=-r/rn;
    sep=acosd(max(min(earthDir.'*u,1),-1));
    earthRadius=asind(RE/rn);
    visible=sep>(earthRadius+limbExclusionDeg);
end
