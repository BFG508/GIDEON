function [state, torqueBody, telemetry] = updateMagnetorquers(MTQ, state, dipoleCmdAm2, BBodyT, dt)
%==========================================================================
% updateMagnetorquers - Propagate first-order magnetic-dipole response and
%                       compute m x B control torque.
%
% Inputs:
%   MTQ            - Magnetorquer configuration
%   state          - Current dipole state
%   dipoleCmdAm2  - Commanded Body-frame dipole                          [A m^2]
%   BBodyT        - Body-frame magnetic field                              [T]
%   dt             - Integration step                                      [s]
%
% Outputs:
%   state      - Updated actual dipole state
%   torqueBody - Generated Body torque                                     [N m]
%   telemetry  - Saturation and power data
%==========================================================================

    if nargin<2||isempty(state),state.dipoleAm2=zeros(3,1);end
    cmd=max(min(dipoleCmdAm2(:),MTQ.maxDipoleAm2),-MTQ.maxDipoleAm2);
    cmd=applySensorQuantization(cmd,MTQ.quantizationAm2,-MTQ.maxDipoleAm2,MTQ.maxDipoleAm2);
    alpha=1-exp(-dt/max(MTQ.responseTimeS,eps));
    state.dipoleAm2=state.dipoleAm2+alpha*(cmd-state.dipoleAm2);
    totalDipole=state.dipoleAm2+MTQ.residualDipoleAm2;
    torqueBody=cross(totalDipole,BBodyT(:));
    telemetry.commandAm2=cmd;
    telemetry.actualAm2=state.dipoleAm2;
    telemetry.saturated=abs(cmd)>=MTQ.maxDipoleAm2-eps;
    telemetry.powerW=sum(MTQ.powerPerDipoleWPerAm2.*abs(state.dipoleAm2));
end
