function config = safeMode(seed)
%==========================================================================
% safeMode - Configure a low-power safe-mode scenario using IMU, MAG, and
%            coarse Sun sensing with B-dot magnetic control.
%
% Outputs:
%   config - Complete modular GIDEON configuration
%==========================================================================

    if nargin<1||isempty(seed),seed=42;end
    config=createDefaultGideonConfig(seed);
    config.simulation.durationS=300;
    config.aocs.initialMode="SAFE";
    config.sensors.FSS.common.enabled=false;
    config.sensors.Horizon.common.enabled=false;
    for k=1:numel(config.sensors.STR),config.sensors.STR(k).common.enabled=false;end
    config.sensors.GNSS.common.enabled=false;
end
