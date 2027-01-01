function health = initializeSensorHealth(sensors)
%==========================================================================
% initializeSensorHealth - Initialize aggregate and per-instance sensor-health
%                          flags from installed configurations.
%
% Inputs:
%   sensors - Sensor configuration structure
%
% Outputs:
%   health - Aggregate IMU/MAG/GNSS/STR/CSS/FSS/HORIZON flags plus
%            .instances and .familyMap registries for redundant hardware
%==========================================================================

    health.instances=struct();
    health.familyMap=struct();
    health.minimumHealthy=struct('IMU',1,'MAG',1,'GNSS',1,'STR',1,'CSS',sensors.CSS.reconstruction.minHeads,'FSS',1,'HORIZON',1);
    health=addInstance(health,"IMU_GYRO","IMU",sensors.IMU.gyro.common.enabled);
    health=addInstance(health,"IMU_ACCEL","IMU",sensors.IMU.accel.common.enabled);
    health=addInstance(health,sensors.MAG.common.name,"MAG",sensors.MAG.common.enabled);
    health=addInstance(health,sensors.GNSS.common.name,"GNSS",sensors.GNSS.common.enabled);
    for k=1:numel(sensors.STR)
        health=addInstance(health,sensors.STR(k).common.name,"STR",sensors.STR(k).common.enabled);
    end
    for k=1:numel(sensors.CSS.heads)
        enabled=sensors.CSS.common.enabled && sensors.CSS.heads(k).common.enabled;
        health=addInstance(health,sensors.CSS.heads(k).common.name,"CSS",enabled);
    end
    health=addInstance(health,sensors.FSS.common.name,"FSS",sensors.FSS.common.enabled);
    health=addInstance(health,sensors.Horizon.common.name,"HORIZON",sensors.Horizon.common.enabled);
    health=recomputeAggregates(health);
end

function health=addInstance(health,name,family,value)
    key=matlab.lang.makeValidName(char(name));
    health.instances.(key)=logical(value);
    health.familyMap.(key)=string(family);
end

function health=recomputeAggregates(health)
    families=["IMU","MAG","GNSS","STR","CSS","FSS","HORIZON"];
    names=fieldnames(health.instances);
    for i=1:numel(families)
        values=[];
        for k=1:numel(names)
            if health.familyMap.(names{k})==families(i)
                values(end+1)=health.instances.(names{k}); %#ok<AGROW>
            end
        end
        required=1;
        if isfield(health,'minimumHealthy')&&isfield(health.minimumHealthy,char(families(i)))
            required=health.minimumHealthy.(char(families(i)));
        end
        health.(char(families(i)))=sum(values)>=required;
    end
end
