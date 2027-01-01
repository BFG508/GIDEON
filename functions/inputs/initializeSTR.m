function STR = initializeSTR(nSTR)
%==========================================================================
% initializeSTR - Initialize star-tracker optical/mounting parameters.
%
% Optical geometry is self-consistent: the configured focal length is derived
% from detector size and the desired rectangular FOV, so the geometric cone
% and physical focal plane cannot silently disagree.
%==========================================================================

    if nargin<1,nSTR=2;end
    if nSTR<1||nSTR>2,error('GIDEON:STRCount','initializeSTR supports one or two trackers.');end
    fprintf('\n=== Initializing Star Tracker Configuration (%d STRs) ===\n',nSTR);

    base.resolution=[2048,2048];
    base.pixelSize=5.5e-6;
    base.desiredFOVDeg=[20,20];
    halfWidthM=0.5*base.resolution(1)*base.pixelSize;
    base.focalLength=halfWidthM/tand(base.desiredFOVDeg(1)/2);
    base.centroidAccuracy=0.15;
    base.centroidFloor=0.02;
    base.magnitudeLimit=6.5;
    base.rate=4;
    % Tracker-level per-exposure frame jitter [arcsec, 1 sigma]. These terms
    % are sampled once per image and are therefore common to every star in
    % that exposure. The MEKF carries their full cross-star covariance, so
    % adding stars cannot spuriously average this floor toward zero.
    base.attitudeAccuracyCrossbore=5;
    base.attitudeAccuracyRoll=20;
    base.maxAngularRate=1.0;
    base.exposureTimeS=0.05;
    base.activeAreaFraction=1.0;

    % With +Z Body defined as nadir in the LVLH convention, nadir-facing STRs
    % are unusable. Two 45-deg zenith/tangential boresights remain well clear
    % of the Earth limb throughout the default 400-800 km LEO envelope and
    % provide non-collinear sky coverage.
    boresights=[unit([1;0;-1]),unit([0;1;-1])];
    positions=[0.40,0;0,0.40;-0.50,-0.50];
    rolls=[0,90];

    STR=repmat(base,1,nSTR);
    for k=1:nSTR
        Cnom=dcmFromBoresight(boresights(:,k),rolls(k));
        STR(k).dcmB2S=Cnom;
        STR(k).common=initializeSensorCommon("STR"+string(k),"STR",base.rate,positions(:,k),Cnom);
        STR(k).common.powerW=6.0;
        STR(k).common.powerPriority=1;
        STR(k).common.degradation.endOfLife.sensitivity=0.80;
        STR(k).common.degradation.endOfLife.noiseMultiplier=2.0;
        STR(k).common.degradation.endOfLife.fovMultiplier=0.95;
        STR(k).common.degradation.endOfLife.dropoutProbability=0.08;
        STR(k).sunExclusionDeg=30;
        STR(k).moonExclusionDeg=15;
        STR(k).earthLimbExclusionDeg=20;
        fov=computeSTRFieldOfView(STR(k));
        STR(k).fovXyDeg=[fov.xDeg,fov.yDeg];
        fprintf(' STR%d: boresight Body [%+.3f %+.3f %+.3f], FOV %.2f x %.2f deg\n', ...
            k,boresights(1,k),boresights(2,k),boresights(3,k),fov.xDeg,fov.yDeg);
    end
    fprintf(' Optical focal length: %.3f mm\n',1e3*base.focalLength);
    fprintf('=== Star Tracker Initialization Complete ===\n');
end

function u=unit(v),u=v(:)/norm(v);end
