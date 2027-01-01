function rMoon = moonPosition(dt)
%==========================================================================
% moonPosition - Compute a low-precision geocentric Moon position in the ECI
%                equatorial frame for sensor exclusion-angle studies.
%
% Inputs:
%   dt - UTC datetime object
%
% Outputs:
%   rMoon - Approximate geocentric Moon position in ECI                    [m]
%
% Method:
%   Uses slowly varying lunar orbital elements referred to the ecliptic
%   and equinox of date (Schlyter), solves Kepler's equation, rotates the
%   ecliptic coordinates to the mean equator of date and precesses them to
%   J2000 (IAU 1976). Periodic lunar perturbations are neglected (~1 deg).
%   Accuracy is intended for Sun/Moon keep-out geometry rather than precision optical navigation.
%==========================================================================

    d=juliandate(dt)-2451543.5;
    N=deg2rad(mod(125.1228-0.0529538083*d,360));
    inc=deg2rad(5.1454);
    w=deg2rad(mod(318.0634+0.1643573223*d,360));
    a=60.2666*gideonConstants().rEarthM; % mean distance in Earth radii
    e=0.054900;
    M=deg2rad(mod(115.3654+13.0649929509*d,360));

    E=M;
    for k=1:8
        E=E-(E-e*sin(E)-M)/(1-e*cos(E));
    end
    xv=a*(cos(E)-e);
    yv=a*sqrt(1-e^2)*sin(E);
    v=atan2(yv,xv);
    r=sqrt(xv^2+yv^2);

    xecl=r*(cos(N)*cos(v+w)-sin(N)*sin(v+w)*cos(inc));
    yecl=r*(sin(N)*cos(v+w)+cos(N)*sin(v+w)*cos(inc));
    zecl=r*(sin(v+w)*sin(inc));
    obliquity=deg2rad(23.4393-3.563e-7*d);
    rMOD=[xecl; yecl*cos(obliquity)-zecl*sin(obliquity); yecl*sin(obliquity)+zecl*cos(obliquity)];
    rMoon=precessionMatrixIAU76(dt).'*rMOD;
end
