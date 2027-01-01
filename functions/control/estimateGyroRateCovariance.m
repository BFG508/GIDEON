function Pomega = estimateGyroRateCovariance(IMU, attitudeEKF, dt)
%==========================================================================
% estimateGyroRateCovariance - Approximate calibrated body-rate covariance
%                              for loose-coupled lever-arm propagation.
%
% Inputs:
%   IMU         - IMU configuration
%   attitudeEKF - 12-state MEKF containing RW/GM gyro and MAG-bias covariance
%   dt          - Gyro sample interval; optional, defaults to IMU.dt
%==========================================================================
    if nargin<3 || isempty(dt), dt=IMU.dt; end
    if isfield(IMU.gyro,'tDeterministicInv'),J=IMU.gyro.tDeterministicInv;else,J=inv(IMU.gyro.tDeterministic);end
    sigmaARW=deg2rad(IMU.gyro.ARW)/sqrt(3600);
    Rgyro=J*(sigmaARW^2/max(dt,eps)*eye(3))*J';
    Pbias=attitudeEKF.P(4:6,4:6)+attitudeEKF.P(7:9,7:9)+ ...
          attitudeEKF.P(4:6,7:9)+attitudeEKF.P(7:9,4:6);
    Pomega=Rgyro+Pbias;
    Pomega=(Pomega+Pomega')/2;
end
