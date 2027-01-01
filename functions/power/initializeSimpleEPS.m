function EPS = initializeSimpleEPS()
%==========================================================================
% initializeSimpleEPS - Initialize a lightweight solar-array/battery model for
%                       AOCS sensor and actuator availability studies.
%
% Outputs:
%   EPS - Solar-array geometry, efficiency, battery, and housekeeping loads
%==========================================================================

    EPS.enabled=true;
    EPS.solarConstantWM2=gideonConstants().solarConstantWM2;
    EPS.arrayNormalsBody=[1,-1,0,0,0,0;0,0,1,-1,0,0;0,0,0,0,1,-1];
    EPS.arrayAreaM2=0.30*ones(6,1);
    EPS.arrayEfficiency=0.29;
    EPS.arrayDegradationFactor=1.0;
    EPS.batteryCapacityWh=600;
    EPS.initialSOC=0.80;
    EPS.minSOC=0.15;
    EPS.maxChargePowerW=150;
    EPS.maxDischargePowerW=200;
    EPS.housekeepingLoadW=18;
end
