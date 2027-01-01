function [state, telemetry] = updateSimpleEPS(EPS, state, generationW, loadW, dt)
%==========================================================================
% updateSimpleEPS - Propagate battery state of charge from generation/load.
%
% Inputs:
%   EPS          - EPS configuration
%   state        - Current EPS state
%   generationW - Solar generation                                        [W]
%   loadW       - Total electrical load                                   [W]
%   dt           - Integration step                                        [s]
%
% Outputs:
%   state     - Updated SOC and energy
%   telemetry - Net power, curtailed power, and load-shed indication
%==========================================================================

    if nargin<2||isempty(state)
        state.energyWh=EPS.initialSOC*EPS.batteryCapacityWh;
        state.SOC=EPS.initialSOC;
    end
    net=generationW-loadW;
    if net>=0,net=min(net,EPS.maxChargePowerW);else,net=max(net,-EPS.maxDischargePowerW);end
    state.energyWh=min(max(state.energyWh+net*dt/3600,0),EPS.batteryCapacityWh);
    state.SOC=state.energyWh/EPS.batteryCapacityWh;
    telemetry.netPowerW=net;
    telemetry.generationW=generationW;
    telemetry.loadW=loadW;
    telemetry.lowSOC=state.SOC<=EPS.minSOC;
end
