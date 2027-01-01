function Qc = computeProcessNoiseDensityNav(EKF,Cb2i,GNSS)
%==========================================================================
% computeProcessNoiseDensityNav - Continuous driving-noise PSD for PV-EKF.
%
% Cb2i is supplied by the caller so high-rate navigation propagation does not
% rebuild the same quaternion DCM in multiple helper functions.
%==========================================================================
    Qc=zeros(18);
    Qc(4:6,4:6)=Cb2i*EKF.noise.qvBody*Cb2i';
    Qc(7:9,7:9)=EKF.noise.qrwBody;
    Qc(10:12,10:12)=EKF.noise.qgmBody;
    if GNSS.tauPos>0
        Qc(13:15,13:15)=(2*EKF.noise.sigmaPosGM^2/GNSS.tauPos)*eye(3);
    end
    if GNSS.tauVel>0
        Qc(16:18,16:18)=(2*EKF.noise.sigmaVelGM^2/GNSS.tauVel)*eye(3);
    end
end
