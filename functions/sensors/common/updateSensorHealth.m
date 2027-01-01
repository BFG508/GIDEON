function health = updateSensorHealth(health, packets, FDIR)
%==========================================================================
% updateSensorHealth - Update per-instance sensor health from actual packets
%                      and FDIR decisions, then recompute redundant families.
%
% Inputs:
%   health  - Previous health structure from initializeSensorHealth.m
%   packets - Packets generated at the current epoch
%   FDIR    - FDIR state registry; optional
%
% Outputs:
%   health - Updated per-instance and aggregate sensor-health flags
%
% Notes:
%   Missing native samples, power-off periods, eclipse, and FOV exclusions do
%   not permanently mark hardware unhealthy. Redundant families such as STR
%   remain available while at least one non-isolated instance is healthy.
%==========================================================================

    if nargin<3,FDIR=[];end
    for k=1:numel(packets)
        p=packets{k};
        family=familyName(p.type,p.sensor);
        if strlength(family)==0,continue;end
        key=matlab.lang.makeValidName(char(p.sensor));
        if ~isfield(health.instances,key)
            health.instances.(key)=true;
            health.familyMap.(key)=family;
        end
        fatal=any(upper(p.status)==["FAILED","STUCK"]);
        if fatal
            health.instances.(key)=false;
        elseif p.valid
            health.instances.(key)=true;
        end

        % CSS reports one reconstructed Sun-vector packet but retains per-head
        % statuses in metadata. Update physical head health without treating
        % eclipse/FOV/power dropouts as permanent hardware failures.
        if upper(string(p.sensor))=="CSS" && isfield(p.metadata,'headStatus') && isfield(p.metadata,'headNames')
            for h=1:numel(p.metadata.headStatus)
                hKey=matlab.lang.makeValidName(char(p.metadata.headNames(h)));
                if ~isfield(health.instances,hKey),continue;end
                hStatus=upper(string(p.metadata.headStatus(h)));
                if any(hStatus==["FAILED","STUCK"])
                    health.instances.(hKey)=false;
                elseif any(hStatus==["VALID","DEGRADED","BIAS_JUMP","NOISE_INCREASE","SCALE_FACTOR"])
                    health.instances.(hKey)=true;
                end
            end
        end
    end

    if isstruct(FDIR)&&isfield(FDIR,'sensors')
        names=fieldnames(FDIR.sensors);
        for k=1:numel(names)
            if FDIR.sensors.(names{k}).state=="ISOLATED"
                if isfield(health.instances,names{k})
                    health.instances.(names{k})=false;
                end
            end
        end
    end
    health=recomputeAggregates(health);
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

function fam=familyName(type,name)
    token=upper(string(type)+" "+string(name));fam="";
    if contains(token,"IMU")||contains(token,"GYRO")||contains(token,"ACCEL"),fam="IMU";
    elseif contains(token,"MAG"),fam="MAG";
    elseif contains(token,"GNSS"),fam="GNSS";
    elseif contains(token,"STR")||contains(token,"STAR"),fam="STR";
    elseif contains(token,"CSS"),fam="CSS";
    elseif contains(token,"FSS"),fam="FSS";
    elseif contains(token,"HORIZON")||contains(token,"NADIR"),fam="HORIZON";
    end
end
