function packet = getSensorPacket(packets, type, sensorName)
%==========================================================================
% getSensorPacket - Retrieve the first valid packet matching type/name from a
%                   Sensor Manager output cell array.
%
% Inputs:
%   packets    - Cell array of standard measurement packets
%   type       - Requested packet type; empty disables type filtering
%   sensorName - Requested sensor name; optional
%
% Outputs:
%   packet - Matching packet or [] when no packet is available
%==========================================================================

    if nargin < 3, sensorName=""; end
    packet=[];
    for k=1:numel(packets)
        p=packets{k};
        typeMatch=strlength(string(type))==0 || upper(p.type)==upper(string(type));
        nameMatch=strlength(string(sensorName))==0 || upper(p.sensor)==upper(string(sensorName));
        if typeMatch && nameMatch && p.valid
            packet=p; return;
        end
    end
end
