function [powerGate, loadW] = allocateSensorPower(sensors, activeSuite, availablePowerW)
%==========================================================================
% allocateSensorPower - Allocate limited electrical power to sensor groups,
%                       individual STR units, and individual CSS heads.
%
% Inputs:
%   sensors          - Sensor configuration structure
%   activeSuite      - Desired mode-dependent sensor enable structure
%   availablePowerW - Power budget available to sensors                    [W]
%
% Outputs:
%   powerGate - Logical structure keyed by Sensor Manager groups and physical
%               sensor/head names
%   loadW    - Allocated sensor electrical load                             [W]
%
% Method:
%   Items are sorted by configured power priority. STR units and CSS heads are
%   allocated individually so limited power can reduce redundancy/coverage
%   rather than forcing the complete sensor family offline. Aggregate STR/CSS
%   gates are asserted when enough powered units exist to produce a useful
%   measurement.
%
% Notes:
%   Power denial is operational unavailability, not a hardware failure.
%==========================================================================

    items={};
    items{end+1}=entry(sensors.IMU.common.name,sensors.IMU.common.powerW,sensors.IMU.common.powerPriority,sensors.IMU.common.enabled,activeSuite.IMU,"IMU");
    items{end+1}=entry(sensors.MAG.common.name,sensors.MAG.common.powerW,sensors.MAG.common.powerPriority,sensors.MAG.common.enabled,activeSuite.MAG,"MAG");
    items{end+1}=entry(sensors.GNSS.common.name,sensors.GNSS.common.powerW,sensors.GNSS.common.powerPriority,sensors.GNSS.common.enabled,activeSuite.GNSS,"GNSS");
    for k=1:numel(sensors.STR)
        c=sensors.STR(k).common;
        items{end+1}=entry(c.name,c.powerW,c.powerPriority,c.enabled,activeSuite.STR,"STR"); %#ok<AGROW>
    end
    for k=1:numel(sensors.CSS.heads)
        c=sensors.CSS.heads(k).common;
        items{end+1}=entry(c.name,c.powerW,c.powerPriority,c.enabled,activeSuite.CSS,"CSS"); %#ok<AGROW>
    end
    items{end+1}=entry(sensors.FSS.common.name,sensors.FSS.common.powerW,sensors.FSS.common.powerPriority,sensors.FSS.common.enabled,activeSuite.FSS,"FSS");
    items{end+1}=entry(sensors.Horizon.common.name,sensors.Horizon.common.powerW,sensors.Horizon.common.powerPriority,sensors.Horizon.common.enabled,activeSuite.HORIZON,"HORIZON");

    priorities=cellfun(@(x)x.priority,items);
    [~,order]=sort(priorities,'ascend');
    remaining=max(availablePowerW,0);loadW=0;powerGate=struct();
    strPowered=0;cssPowered=0;
    for kk=1:numel(order)
        it=items{order(kk)};
        key=matlab.lang.makeValidName(char(it.name));
        grant=it.active&&it.enabled&&it.power<=remaining+eps;
        powerGate.(key)=grant;
        if grant
            remaining=remaining-it.power;loadW=loadW+it.power;
            if it.family=="STR",strPowered=strPowered+1;end
            if it.family=="CSS",cssPowered=cssPowered+1;end
        end
    end

    powerGate.STR=strPowered>=1;
    powerGate.CSS=cssPowered>=sensors.CSS.reconstruction.minHeads;
end

function it=entry(name,power,priority,enabled,active,family)
    it.name=string(name);it.power=power;it.priority=priority;it.enabled=enabled;it.active=active;it.family=string(family);
end
