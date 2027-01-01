function fieldNED = evaluateIGRF14(altM, latDeg, lonDeg, decYear)
%==========================================================================
% evaluateIGRF14 - Evaluate the IGRF-14 geomagnetic main field.
%
% Inputs (identical sizes, N elements):
%   altM     - Height above the WGS-84 ellipsoid                         [m]
%   latDeg   - Geodetic latitude                                       [deg]
%   lonDeg   - Longitude                                               [deg]
%   decYear  - Decimal year, 1900.0-2030.0
%
% Outputs:
%   fieldNED - [North, East, Down] in the local geodetic frame, Nx3     [nT]
%
% Method:
%   Degree-13 Schmidt semi-normalized synthesis with linear interpolation
%   between five-year epochs and the predictive secular variation after
%   2025.0. The model is self-contained: it does not depend on the IGRF
%   generation shipped with the installed Aerospace Toolbox.
%
% Reference:
%   Alken et al., "International Geomagnetic Reference Field".
%==========================================================================

    if ~isequal(size(altM), size(latDeg), size(lonDeg), size(decYear))
        error('GIDEON:IGRFInputSize', ...
              'altM, latDeg, lonDeg and decYear must have identical sizes.');
    end
    altM = altM(:); latDeg = latDeg(:); lonDeg = lonDeg(:); decYear = decYear(:);
    if any(~isfinite([altM; latDeg; lonDeg]))
        error('GIDEON:IGRFInput','Position inputs must be finite.');
    end
    if ~all(decYear >= 1900 & decYear <= 2030)
        error('GIDEON:IGRFDateRange', ...
              'Geomagnetic-field requests must lie within 1900.0-2030.0.');
    end

    [epochs, degree, order, isSine, mainField, secularVariation] = igrf14Coefficients();
    slopes = [diff(mainField,1,2)/5, secularVariation];

    fieldNED = zeros(numel(decYear),3);
    segment = min(floor((decYear-epochs(1))/5)+1, numel(epochs));
    for s = reshape(unique(segment),1,[])
        rows = segment == s;
        gauss0 = zeros(14,14,2); gauss1 = gauss0;
        idx = sub2ind([14,14,2], degree+1, order+1, isSine+1);
        gauss0(idx) = mainField(:,s);
        gauss1(idx) = slopes(:,s);
        fieldNED(rows,:) = synthesizeField(altM(rows), deg2rad(latDeg(rows)), ...
            deg2rad(lonDeg(rows)), decYear(rows)-epochs(s), gauss0, gauss1);
    end
end

function fieldNED = synthesizeField(alt, lat, lon, elapsed, gauss0, gauss1)
    referenceRadius = 6371200; % IGRF reference sphere [m]
    phys = gideonConstants();
    ecc2 = phys.flatteningEarth*(2-phys.flatteningEarth);

    % Geodetic -> geocentric spherical coordinates.
    primeVertical = phys.rEarthM ./ sqrt(1-ecc2*sin(lat).^2);
    rhoAxis = (primeVertical+alt).*cos(lat);
    zAxis = (primeVertical*(1-ecc2)+alt).*sin(lat);
    radius = hypot(rhoAxis, zAxis);
    cosColat = zAxis./radius;
    sinColat = max(rhoAxis./radius, 1e-10); % finite east field at the poles

    nPoints = numel(alt);
    legendreP = zeros(nPoints,14); legendreD = legendreP; % degree n-1, order m
    legendreP(:,1) = 1;
    prevP = zeros(nPoints,14); prevD = prevP;             % degree n-2
    up = zeros(nPoints,1); south = up; east = up;
    ratio = referenceRadius./radius;
    radial = ratio.^2;

    for n = 1:13
        newP = zeros(nPoints,14); newD = newP;
        radial = radial.*ratio;
        for m = 0:n
            if m == n
                scale = sqrt(1-(n>1)/(2*n));
                newP(:,m+1) = scale*sinColat.*legendreP(:,n);
                newD(:,m+1) = scale*(sinColat.*legendreD(:,n)+cosColat.*legendreP(:,n));
            else
                back = sqrt((n-1)^2-m^2); % zero for m = n-1
                norm0 = sqrt(n^2-m^2);
                newP(:,m+1) = ((2*n-1)*cosColat.*legendreP(:,m+1)-back*prevP(:,m+1))/norm0;
                newD(:,m+1) = ((2*n-1)*(cosColat.*legendreD(:,m+1)-sinColat.*legendreP(:,m+1)) ...
                               -back*prevD(:,m+1))/norm0;
            end
            g = gauss0(n+1,m+1,1)+gauss1(n+1,m+1,1)*elapsed;
            h = gauss0(n+1,m+1,2)+gauss1(n+1,m+1,2)*elapsed;
            cosM = cos(m*lon); sinM = sin(m*lon);
            harmonic = radial.*(g.*cosM+h.*sinM);
            up = up+(n+1)*harmonic.*newP(:,m+1);
            south = south-harmonic.*newD(:,m+1);
            east = east+m*radial.*(g.*sinM-h.*cosM).*newP(:,m+1)./sinColat;
        end
        prevP = legendreP; prevD = legendreD;
        legendreP = newP; legendreD = newD;
    end

    % Geocentric -> geodetic vertical.
    tilt = lat-atan2(zAxis, rhoAxis);
    north = -south; down = -up;
    fieldNED = [cos(tilt).*north+sin(tilt).*down, east, cos(tilt).*down-sin(tilt).*north];
end
