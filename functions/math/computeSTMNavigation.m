function [Phi, F] = computeSTMNavigation(rECI, qECI2B, dt, GNSS, accelBiasGMTau, Cb2i, computePhi)
%==========================================================================
% computeSTMNavigation - State transition matrix for the 18-state PV-EKF.
%
% State: [r;v;bAccelRW;bAccelGM;rGM;vGM]
% The gravity Jacobian contains central gravity and J2 from the same shared
% acceleration model used by state propagation.
%==========================================================================

    if nargin<5||isempty(accelBiasGMTau),accelBiasGMTau=inf;end
    if nargin<6||isempty(Cb2i),Cb2i=quat2dcm(qECI2B)';end
    if nargin<7||isempty(computePhi),computePhi=true;end
    I=eye(3); O=zeros(3);
    G=computeGravityJacobian(rECI);
    Aacc=O;
    if isfinite(accelBiasGMTau)&&accelBiasGMTau>0,Aacc=-I/accelBiasGMTau;end
    F=[O,I,O,O,O,O; ...
       G,O,-Cb2i,-Cb2i,O,O; ...
       O,O,O,O,O,O; ...
       O,O,O,Aacc,O,O; ...
       O,O,O,O,-I/GNSS.tauPos,O; ...
       O,O,O,O,O,-I/GNSS.tauVel];
    if computePhi,Phi=smallStepStateTransition(F,dt);else,Phi=[];end
end
