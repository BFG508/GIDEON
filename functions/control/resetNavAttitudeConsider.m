function EKF = resetNavAttitudeConsider(EKF, attitudeCov)
%==========================================================================
% resetNavAttitudeConsider - Start a new external-attitude consider epoch.
%
% The loosely coupled navigation filter does not estimate attitude itself.
% After an external MEKF measurement correction, the updated attitude error
% is treated as a new zero-mean consider parameter. Cross-covariance with
% navigation is reset because the separate attitude update is approximated as
% independent of navigation measurements. Between these epochs the cross
% covariance is propagated explicitly by predictEKFNavigation.
%==========================================================================
    if nargin<2||isempty(attitudeCov),attitudeCov=zeros(3);end
    EKF.PThetaConsider=symmetricPSD(attitudeCov(1:3,1:3));
    EKF.PxTheta=zeros(18,3);
    EKF.attitudeConsiderInitialized=true;
end
