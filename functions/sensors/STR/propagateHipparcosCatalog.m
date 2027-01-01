function catalogOut = propagateHipparcosCatalog(catalogIn, observationTime)
%==========================================================================
% propagateHipparcosCatalog - Propagate Hipparcos J2000 star directions to
%                             the simulation observation epoch.
%
% Inputs:
%   catalogIn       - Hipparcos catalog structure containing J2000 RA/DEC
%                     and proper-motion terms pmRA and pmDEC
%   observationTime - UTC datetime at which catalog vectors are required
%
% Outputs:
%   catalogOut - Updated catalog structure containing epoch-corrected RA,
%                DEC, reference epoch, and ECI unit vectors
%
% Method:
%   Hipparcos proper motion is propagated linearly from J2000.0. pmRA is
%   interpreted as mu_alpha*cos(delta) [mas/yr], while pmDEC is [mas/yr].
%   Updated spherical coordinates are converted to inertial unit vectors.
%
% Notes:
%   Parallax, radial-velocity perspective acceleration, aberration, and
%   relativistic apparent-place corrections are intentionally outside the
%   current star-tracker fidelity scope.
%==========================================================================

    if isempty(observationTime.TimeZone)
        observationTime.TimeZone = 'UTC';
    end
    j2000 = datetime(2000,1,1,12,0,0,'TimeZone','UTC');
    yearsElapsed = days(observationTime - j2000) / 365.25;

    dec0 = catalogIn.DEC(:);
    ra0  = catalogIn.RA(:);
    pmRA = catalogIn.pmRA(:);
    pmDE = catalogIn.pmDEC(:);

    cosDec = cosd(dec0);
    cosDec(abs(cosDec) < 1e-8) = 1e-8;

    dRaDeg  = (pmRA ./ cosDec) * yearsElapsed / (1000 * 3600);
    dDecDeg = pmDE * yearsElapsed / (1000 * 3600);

    ra  = mod(ra0 + dRaDeg, 360);
    dec = max(min(dec0 + dDecDeg, 90), -90);

    catalogOut = catalogIn;
    catalogOut.raEpoch = ra;
    catalogOut.decEpoch = dec;
    catalogOut.referenceEpoch = observationTime;
    catalogOut.rECI = [cosd(dec).*cosd(ra), cosd(dec).*sind(ra), sind(dec)]';
end
