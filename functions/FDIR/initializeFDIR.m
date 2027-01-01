function FDIR = initializeFDIR(aocsConfig)
%==========================================================================
% initializeFDIR - Initialize per-sensor innovation monitoring, isolation,
%                  and recovery state.
%
% Inputs:
%   aocsConfig - AOCS configuration containing .fdir settings; optional
%
% Outputs:
%   FDIR - FDIR thresholds, state registry, and event log
%==========================================================================

    if nargin < 1 || isempty(aocsConfig), aocsConfig = defaultAOCSConfig(); end
    FDIR.config = aocsConfig.fdir;
    FDIR.sensors = struct();
    FDIR.events = struct('time',{},'sensor',{},'from',{},'to',{},'reason',{});
end
