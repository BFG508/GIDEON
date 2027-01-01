function exclusion = evaluateBrightBodyExclusion(boresightBody, truth, limits)
%==========================================================================
% evaluateBrightBodyExclusion - Evaluate Sun, Moon, and Earth-limb keep-out
%                               angles for optical attitude sensors.
%
% Inputs:
%   boresightBody - Optical boresight expressed in Body frame              [-]
%   truth         - Instantaneous truth containing qTrue, rECI, sunPosECI,
%                   and epoch
%   limits        - Structure with sunDeg, moonDeg, and earthLimbDeg
%
% Outputs:
%   exclusion - Structure containing .blocked, .status, and angular margins
%==========================================================================

    if ~isfield(limits,'sunDeg'),limits.sunDeg=0;end
    if ~isfield(limits,'moonDeg'),limits.moonDeg=0;end
    if ~isfield(limits,'earthLimbDeg'),limits.earthLimbDeg=0;end

    C=quat2dcm(truth.qTrue(:));
    sunECI=truth.sunPosECI(:)-truth.rECI(:);sunECI=sunECI/norm(sunECI);
    moonGeo=moonPosition(truth.epoch);moonECI=moonGeo(:)-truth.rECI(:);moonECI=moonECI/norm(moonECI);
    earthECI=-truth.rECI(:)/norm(truth.rECI(:));
    sunBody=C*sunECI;moonBody=C*moonECI;earthBody=C*earthECI;
    b=boresightBody(:)/norm(boresightBody);

    exclusion.sunSeparationDeg=computeAngularSeparation(b,sunBody);
    exclusion.moonSeparationDeg=computeAngularSeparation(b,moonBody);
    exclusion.earthCenterSeparationDeg=computeAngularSeparation(b,earthBody);
    earthAngularRadiusDeg=asind(min(gideonConstants().rEarthM/norm(truth.rECI(:)),1));
    exclusion.earthLimbMarginDeg=exclusion.earthCenterSeparationDeg-earthAngularRadiusDeg;
    exclusion.blocked=false;exclusion.status="VALID";
    if exclusion.sunSeparationDeg<limits.sunDeg
        exclusion.blocked=true;exclusion.status="SUN_EXCLUSION";
    elseif exclusion.moonSeparationDeg<limits.moonDeg
        exclusion.blocked=true;exclusion.status="MOON_EXCLUSION";
    elseif exclusion.earthLimbMarginDeg<limits.earthLimbDeg
        exclusion.blocked=true;exclusion.status="EARTH_LIMB_EXCLUSION";
    end
end
