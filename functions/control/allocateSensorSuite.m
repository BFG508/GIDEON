function active = allocateSensorSuite(mode, sensors)
%==========================================================================
% allocateSensorSuite - Define the desired sensor suite for each AOCS mode.
%
% Inputs:
%   mode    - Current AOCS mode
%   sensors - Sensor configuration structure
%
% Outputs:
%   active - Logical structure keyed by IMU, MAG, GNSS, STR, CSS, FSS, and
%            HORIZON
%==========================================================================

    names={'IMU','MAG','GNSS','STR','CSS','FSS','HORIZON'};
    for k=1:numel(names),active.(names{k})=false;end
    switch upper(string(mode))
        case "NORMAL"
            active.IMU=true; active.MAG=true; active.GNSS=true; active.STR=true;
            active.CSS=true; active.FSS=enabled(sensors,'FSS'); active.HORIZON=enabled(sensors,'Horizon');
        case "DEGRADED"
            active.IMU=true; active.MAG=true; active.GNSS=true; active.CSS=true;
            active.FSS=enabled(sensors,'FSS'); active.HORIZON=enabled(sensors,'Horizon');
        case "SAFE"
            active.IMU=true; active.MAG=true; active.CSS=true;
        case "SUN_ACQUISITION"
            active.IMU=true; active.MAG=true; active.CSS=true; active.FSS=enabled(sensors,'FSS');
        case "NADIR_ACQUISITION"
            active.IMU=true; active.MAG=true; active.CSS=true; active.HORIZON=enabled(sensors,'Horizon');
        case "ENGINEERING"
            for k=1:numel(names),active.(names{k})=true;end
    end
end

function tf=enabled(sensors,name)
    tf=false;
    if isfield(sensors,name)
        item=sensors.(name);
        if isstruct(item) && isfield(item(1),'common'),tf=item(1).common.enabled;end
    end
end
