function dcmB2S = dcmFromBoresight(boresightBody, rollDeg)
%==========================================================================
% dcmFromBoresight - Construct a Body-to-Sensor DCM whose +Z sensor axis is
%                    aligned with a requested Body-frame boresight.
%
% Inputs:
%   boresightBody - Desired +Z sensor axis expressed in Body coordinates    [-]
%   rollDeg      - Rotation of sensor X/Y axes about the boresight         [deg]
%
% Outputs:
%   dcmB2S - Body-to-Sensor direction cosine matrix                       [-]
%==========================================================================

    if nargin < 2 || isempty(rollDeg), rollDeg = 0; end
    zB = boresightBody(:)/norm(boresightBody);
    reference = [0;0;1];
    if abs(dot(reference,zB)) > 0.9, reference = [0;1;0]; end
    xB = cross(reference,zB); xB = xB/norm(xB);
    yB = cross(zB,xB); yB = yB/norm(yB);

    c = cosd(rollDeg); s = sind(rollDeg);
    xR = c*xB+s*yB;
    yR = -s*xB+c*yB;
    dcmS2B = [xR,yR,zB];
    dcmB2S = dcmS2B.';
end
