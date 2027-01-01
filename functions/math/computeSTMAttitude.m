function [Phi, F] = computeSTMAttitude(omega, dt, gyroBiasGMTau, magBiasGMTau, computePhi)
%==========================================================================
% computeSTMAttitude - State transition matrix for the 12-state MEKF.
%
% State: [deltaTheta; gyroBiasRW; gyroBiasGM; magBiasGM]
%   thetaDot = -[omega]x theta - bGyroRW - bGyroGM + n_g
%   bRWDot   = n_bRW
%   bGyroGM  = -(1/tau_g) bGyroGM + n_bGM
%   bMagGM   = -(1/tau_m) bMagGM + n_mGM
%
% The magnetometer-bias state is expressed in calibrated Body-frame nT.
%==========================================================================

    if nargin<3||isempty(gyroBiasGMTau),gyroBiasGMTau=inf;end
    if nargin<4||isempty(magBiasGMTau),magBiasGMTau=inf;end
    if nargin<5||isempty(computePhi),computePhi=true;end
    W=skew3(omega(:)); O=zeros(3); I=eye(3);
    Ag=gmMatrix(gyroBiasGMTau,I,O);
    Am=gmMatrix(magBiasGMTau,I,O);
    F=[-W,-I,-I,O; ...
       O,O,O,O; ...
       O,O,Ag,O; ...
       O,O,O,Am];
    if computePhi,Phi=smallStepStateTransition(F,dt);else,Phi=[];end
end

function A=gmMatrix(tau,I,O)
    if isfinite(tau)&&tau>0,A=-I/tau;else,A=O;end
end
