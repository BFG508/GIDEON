function config = nominalLEO(seed)
%==========================================================================
% nominalLEO - Configure a nominal LEO architecture demonstration with all
%              attitude sensors installed and healthy.
%
% Outputs:
%   config - Complete modular GIDEON configuration
%==========================================================================

    if nargin<1||isempty(seed),seed=42;end
    config=createDefaultGideonConfig(seed);
    config.simulation.durationS=300;
    config.sensors.FSS.common.enabled=true;
    config.sensors.Horizon.common.enabled=true;
end
