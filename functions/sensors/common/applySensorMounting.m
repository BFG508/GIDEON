function vectorOut = applySensorMounting(vectorIn, common, direction)
%==========================================================================
% applySensorMounting - Transform vectors between Body and Sensor frames.
%
% Inputs:
%   vectorIn  - 3xN vector history                                         [-]
%   common    - Common sensor configuration
%   direction - "B2S" or "S2B"
%
% Outputs:
%   vectorOut - Transformed vector history                                 [-]
%==========================================================================

    direction = upper(string(direction));
    switch direction
        case "B2S"
            vectorOut = common.mount.dcmB2S*vectorIn;
        case "S2B"
            vectorOut = common.mount.dcmS2B*vectorIn;
        otherwise
            error('GIDEON:SensorMount','direction must be B2S or S2B.');
    end
end
