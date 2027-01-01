function packet = buildMeasurementPacket(common, t, value, R, frame, valid, status, quality, metadata)
%==========================================================================
% buildMeasurementPacket - Build the standard GIDEON sensor-measurement
%                          packet consumed by estimators, FDIR, and logging.
%
% Inputs:
%   common   - Common sensor configuration
%   t        - Measurement timestamp                                       [s]
%   value    - Numeric measurement payload
%   R        - Measurement covariance
%   frame    - Coordinate/reference frame identifier
%   valid    - Measurement-valid flag
%   status   - Sensor status string
%   quality  - Normalized quality in [0,1]
%   metadata - Sensor-specific metadata structure
%
% Outputs:
%   packet - Standard measurement packet with time, sensor, type, value,
%            frame, R, valid, quality, status, and metadata fields
%==========================================================================

    if nargin < 6 || isempty(valid), valid = true; end
    if nargin < 7 || isempty(status), status = "VALID"; end
    if nargin < 8 || isempty(quality), quality = 1; end
    if nargin < 9 || isempty(metadata), metadata = struct(); end

    packet.time = t;
    packet.sensor = common.name;
    packet.type = common.type;
    packet.value = value;
    packet.frame = string(frame);
    packet.R = R;
    packet.valid = logical(valid);
    packet.quality = min(max(quality,0),1);
    packet.status = string(status);
    packet.metadata = metadata;
end
