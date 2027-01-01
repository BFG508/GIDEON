function P = precessionMatrixIAU76(dt)
%==========================================================================
% precessionMatrixIAU76 - IAU 1976 (Lieske) precession from the J2000 mean
%                         equator/equinox (GCRF approximation) to the mean
%                         equator/equinox of date.
%
% Inputs:
%   dt - UTC datetime scalar or array (UTC is used as a TT approximation;
%        the 69 s TT-UTC offset changes the matrix by < 1e-8 rad)
%
% Outputs:
%   P  - Rotation matrices, r_MOD = P * r_J2000                 [3x3xN]
%
% Method:
%   P = R3(-z) * R2(theta) * R3(-zeta), with the Lieske et al. (1977)
%   angles (Vallado, Fundamentals of Astrodynamics, eq. 3-88/3-89).
%==========================================================================

    T = (juliandate(dt(:)) - 2451545.0) / 36525.0;
    arcsec = pi/(180*3600);
    zeta  = (2306.2181*T + 0.30188*T.^2 + 0.017998*T.^3) * arcsec;
    z     = (2306.2181*T + 1.09468*T.^2 + 0.018203*T.^3) * arcsec;
    theta = (2004.3109*T - 0.42665*T.^2 - 0.041833*T.^3) * arcsec;

    cz = cos(zeta); sz = sin(zeta);
    cZ = cos(z);    sZ = sin(z);
    ct = cos(theta); st = sin(theta);

    N = numel(T);
    P = zeros(3,3,N);
    P(1,1,:) =  cZ.*ct.*cz - sZ.*sz;
    P(1,2,:) = -cZ.*ct.*sz - sZ.*cz;
    P(1,3,:) = -cZ.*st;
    P(2,1,:) =  sZ.*ct.*cz + cZ.*sz;
    P(2,2,:) = -sZ.*ct.*sz + cZ.*cz;
    P(2,3,:) = -sZ.*st;
    P(3,1,:) =  st.*cz;
    P(3,2,:) = -st.*sz;
    P(3,3,:) =  ct;
end
