function c = gideonConstants()
%==========================================================================
% gideonConstants - Single source of the physical constants used by GIDEON.
%
% Outputs:
%   c - Constant structure:
%       .muEarthM3S2      Earth gravitational parameter (EGM96/WGS-84) [m^3/s^2]
%       .rEarthM           WGS-84 equatorial radius                       [m]
%       .flatteningEarth    WGS-84 flattening                              [-]
%       .J2                 Unnormalized J2 zonal harmonic (EGM96)         [-]
%       .omegaEarthRadS   Earth rotation rate (IERS)                     [rad/s]
%       .auM               Astronomical unit (IAU 2012)                   [m]
%       .rSunM             Nominal solar radius (IAU 2015 B3)             [m]
%       .solarConstantWM2 Total solar irradiance at 1 AU (TSIS/IAU)     [W/m^2]
%       .speedOfLightMS   Speed of light in vacuum                       [m/s]
%       .solarPressureNM2 Solar radiation pressure at 1 AU, S/c          [N/m^2]
%       .g0MS2            Standard gravity                               [m/s^2]
%       .secondsPerDay      Seconds per day                                [s]
%       .daysPerJulianYear  Days per Julian year                           [day]
%==========================================================================

    persistent cached
    if isempty(cached)
        cached.muEarthM3S2 = 3.986004418e14;
        cached.rEarthM = 6378137.0;
        cached.flatteningEarth = 1/298.257223563;
        cached.J2 = 1.08262668e-3;
        cached.omegaEarthRadS = 7.2921150e-5;
        cached.auM = 149597870700;
        cached.rSunM = 695700e3;
        cached.solarConstantWM2 = 1361;
        cached.speedOfLightMS = 299792458;
        cached.solarPressureNM2 = cached.solarConstantWM2 / cached.speedOfLightMS;
        cached.g0MS2 = 9.80665;
        cached.secondsPerDay = 86400;
        cached.daysPerJulianYear = 365.25;
    end
    c = cached;
end
