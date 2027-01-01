function [lat, lon, alt] = eci2llaHistory(rECI, t, epoch)
%==========================================================================
% eci2llaHistory - Convert an ECI trajectory to geodetic WGS84 coordinates.
%
% Inputs:
%   rECI  - Position history in Earth-Centered Inertial coordinates        [m]
%           Size: 3xN
%   t     - Elapsed simulation-time vector                                 [s]
%           Size: 1xN or Nx1
%   epoch - UTC datetime corresponding to t = 0
%
% Outputs:
%   lat   - Geodetic latitude history                                    [deg]
%   lon   - Geodetic longitude history                                   [deg]
%   alt   - WGS84 ellipsoidal altitude history                             [m]
%
% Method:
%   1. Build the time-dependent IAU-2000/2006 ECI-to-ECEF transformation.
%   2. Rotate every inertial position into the Earth-fixed frame.
%   3. Convert ECEF coordinates to WGS84 geodetic latitude, longitude,
%      and altitude.
%==========================================================================

    t = t(:)';
    N = numel(t);
    if size(rECI,1) ~= 3 || size(rECI,2) ~= N
        error('eci2llaHistory: rECI must be 3xN with N = numel(t).');
    end

    datesToolbox = utcDatetimeForToolbox(epoch + seconds(t'));
    DCM = dcmeci2ecef('IAU-2000/2006', datesToolbox);
    rECEF = zeros(3,N);
    for k = 1:N
        rECEF(:,k) = squeeze(DCM(:,:,k)) * rECI(:,k);
    end
    lla = ecef2lla(rECEF', 'WGS84');
    lat = lla(:,1)';
    lon = lla(:,2)';
    alt = lla(:,3)';
end
