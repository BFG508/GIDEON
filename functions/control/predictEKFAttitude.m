function EKF = predictEKFAttitude(EKF, omegaMeas, dt)
%==========================================================================
% predictEKFAttitude - Propagate nominal attitude and the 12-state MEKF.
%
% Continuous process noise is discretized using the same linearized dynamics
% as the STM, preserving attitude/gyro-bias cross terms. Both bounded
% Gauss-Markov states decay with their physical correlation time constants.
%==========================================================================

    biasTotal=EKF.x(EKF.idx.gyroRW)+EKF.x(EKF.idx.gyroGM);
    omegaCorrected=omegaMeas(:)-biasTotal;
    EKF.qNom=quatint(EKF.qNom,omegaCorrected,dt);

    ag=exp(-dt/max(EKF.gyroBiasGMTau,eps));
    am=exp(-dt/max(EKF.magBiasGMTau,eps));
    EKF.x(EKF.idx.gyroGM)=ag*EKF.x(EKF.idx.gyroGM);
    EKF.x(EKF.idx.magGM)=am*EKF.x(EKF.idx.magGM);

    [~,F]=computeSTMAttitude(omegaCorrected,dt,EKF.gyroBiasGMTau,EKF.magBiasGMTau,false);
    [Phi,Qd]=discretizeLinearSystemShared(F,EKF.Q,dt,[],6,4,6,0.05);
    PhiP=Phi*EKF.P;
    EKF.P=PhiP*Phi'+Qd;
    EKF.P=symmetricPSD(EKF.P);
end
