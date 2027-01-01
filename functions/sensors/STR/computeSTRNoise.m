function rSTR = computeSTRNoise(STR)
%==========================================================================
% computeSTRNoise - Compute a nominal single-star angular covariance from
%                   star-tracker centroiding geometry.
%
% Inputs:
%   STR   - Star-tracker structure or structure array containing pixel size,
%           focal length, centroiding accuracy, and nominal roll accuracy
%
% Outputs:
%   rSTR - Nominal single-observation angular covariance                  [3x3]
%
% Method:
%   Pixel centroiding uncertainty is converted to an angular standard
%   deviation through focal-plane geometry. The covariance represents one
%   observation; multi-star improvement is intentionally not applied here.
%
% Notes:
%   The MEKF update uses per-star sigmaAngleRad values generated from each
%   star magnitude and motion condition. This helper therefore provides only
%   a nominal sensor-level reference covariance and avoids double sqrt(N)
%   averaging.
%
% Reference:
%   Liebe, C. C. (2002), Accuracy Performance of Star Trackers - A Tutorial,
%   IEEE Transactions on Aerospace and Electronic Systems, 38(2), 587-599.
%==========================================================================

    sigmaPix = STR(1).centroidAccuracy;
    sigmaRad = sigmaPix*STR(1).pixelSize/STR(1).focalLength;
    rSTR = sigmaRad^2*eye(3);
end
