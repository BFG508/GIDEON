function manager = initializeAOCSModeManager(aocsConfig)
%==========================================================================
% initializeAOCSModeManager - Initialize the spacecraft AOCS operating-mode
%                             state machine and transition log.
%
% Inputs:
%   aocsConfig - AOCS configuration
%
% Outputs:
%   manager - Current mode, requested mode, transition time, and log
%==========================================================================

    manager.config=aocsConfig;
    manager.mode=string(aocsConfig.initialMode);
    manager.requestedMode="";
    manager.lastTransitionTime=0;
    manager.transitions=struct('time',{},'from',{},'to',{},'reason',{});
end
