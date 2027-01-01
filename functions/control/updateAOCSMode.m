function manager = updateAOCSMode(manager, t, health, epsState)
%==========================================================================
% updateAOCSMode - Select NORMAL/DEGRADED/SAFE/acquisition modes from sensor
%                  health, power state, and optional operator requests.
%
% Inputs:
%   manager  - Current AOCS mode manager
%   t        - Current simulation time                                      [s]
%   health   - Structure of logical sensor-health flags
%   epsState - EPS state containing battery SOC
%
% Outputs:
%   manager - Updated mode and transition log
%==========================================================================

    old=manager.mode;
    cfg=manager.config;
    soc=1; if isstruct(epsState)&&isfield(epsState,'SOC'),soc=epsState.SOC;end
    hasSTR=flag(health,'STR'); hasCSS=flag(health,'CSS'); hasFSS=flag(health,'FSS');
    hasMAG=flag(health,'MAG'); hasHorizon=flag(health,'HORIZON');

    if strlength(manager.requestedMode)>0
        candidate=upper(manager.requestedMode);
        manager.requestedMode="";
    elseif soc<cfg.safeMode.lowSOC
        candidate="SAFE";
    elseif manager.mode=="SAFE" && soc<cfg.safeMode.recoverSOC
        candidate="SAFE";
    elseif hasSTR
        candidate="NORMAL";
    elseif hasFSS && hasMAG
        candidate="SUN_ACQUISITION";
    elseif hasHorizon && hasMAG
        candidate="NADIR_ACQUISITION";
    elseif hasCSS && hasMAG
        candidate="DEGRADED";
    else
        candidate="SAFE";
    end

    if ~any(candidate==cfg.allowedModes), candidate="SAFE"; end
    if candidate~=old
        tr.time=t; tr.from=old; tr.to=candidate; tr.reason="Health/power reconfiguration";
        manager.transitions(end+1)=tr;
        manager.mode=candidate;
        manager.lastTransitionTime=t;
    end
end

function value=flag(s,name)
    value=isstruct(s)&&isfield(s,name)&&logical(s.(name));
end
