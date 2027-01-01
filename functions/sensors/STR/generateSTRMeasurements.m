function meas = generateSTRMeasurements(STR, nSTR, catalog, DCMTrue, omegaBody, verbose, context)
%==========================================================================
% generateSTRMeasurements - Simulate matched star-centroid observations.
%
% Optional context fields:
%   .rECI                   spacecraft ECI position [m]
%   .earthLimbExclusionDeg additional per-star Earth-limb margin [deg]
%
% Modeling notes:
%   - Physical focal-plane dimensions define the authoritative rectangular FOV.
%   - Earth occultation is evaluated for each catalog ray.
%   - Motion smear follows the pinhole projection derivative for
%       ds/dt = -omega x s.
%   - Independent centroid noise is propagated through the exact pinhole
%     normalization Jacobian.
%   - A tracker-level frame-jitter rotation is sampled once per exposure and
%     applied to every star. Its covariance is returned separately so batch
%     estimators can retain cross-star correlations rather than obtaining a
%     false 1/sqrt(N) improvement below the tracker solution floor.
%==========================================================================

    if nargin<6||isempty(verbose),verbose=true;end
    if nargin<7||isempty(context),context=struct();end
    if verbose,fprintf('\n=== Simulating Star Tracker Measurements ===\n');end
    meas(nSTR)=emptyMeasurement();

    for iSTR=1:nSTR
        S=STR(iSTR);
        if ~isfield(S,'activeAreaFraction'),S.activeAreaFraction=1;end
        if rad2deg(norm(omegaBody(:)))>S.maxAngularRate
            if verbose,fprintf(' STR%d: RATE_LIMIT\n',iSTR);end
            continue;
        end

        cECI2S=S.dcmB2S*DCMTrue;
        rSAll=cECI2S*catalog.rECI;
        magMask=catalog.magnitude(:).'<=S.magnitudeLimit;
        candidates=(rSAll(3,:)>0)&magMask;
        if isfield(context,'rECI')&&~isempty(context.rECI)
            limb=0;if isfield(context,'earthLimbExclusionDeg'),limb=context.earthLimbExclusionDeg;end
            candidates=candidates&evaluateStarEarthVisibility(catalog.rECI,context.rECI,limb);
        end
        idx=find(candidates);if isempty(idx),continue;end

        rS=rSAll(:,idx);
        xM=S.focalLength*rS(1,:)./rS(3,:);
        yM=S.focalLength*rS(2,:)./rS(3,:);
        px=xM/S.pixelSize;py=yM/S.pixelSize;
        halfW=0.5*S.resolution(1)*min(max(S.activeAreaFraction,0),1);
        halfH=0.5*S.resolution(2)*min(max(S.activeAreaFraction,0),1);
        on=abs(px)<=halfW & abs(py)<=halfH;
        idx=idx(on);rS=rS(:,on);px=px(on);py=py(on);
        n=numel(idx);if n<1,continue;end

        mags=catalog.magnitude(idx).';
        scale=10.^(0.2*(mags-S.magnitudeLimit));
        sigmaCentroid=max(S.centroidFloor,S.centroidAccuracy*scale);

        omegaS=S.dcmB2S*omegaBody(:);
        omegaPages=repmat(omegaS,1,n);
        sdot=-cross(omegaPages,rS,1);
        z=max(rS(3,:),eps);
        xdot=S.focalLength.*(sdot(1,:).*z-rS(1,:).*sdot(3,:))./(z.^2);
        ydot=S.focalLength.*(sdot(2,:).*z-rS(2,:).*sdot(3,:))./(z.^2);
        trackPix=hypot(xdot,ydot).*S.exposureTimeS./S.pixelSize;
        % Uniform integration over the exposure gives smear/sqrt(12).
        sigmaSmear=trackPix/sqrt(12);
        sigmaPix=hypot(sigmaCentroid,sigmaSmear);
        pxN=px+sigmaPix.*randn(1,n);pyN=py+sigmaPix.*randn(1,n);

        rayRaw=[pxN*S.pixelSize;pyN*S.pixelSize;S.focalLength*ones(1,n)];
        raysIndependent=rayRaw./vecnorm(rayRaw);
        cS2B=S.dcmB2S';

        % Common per-frame tracker attitude jitter. X/Y are cross-boresight
        % rotations and Z is roll about the sensor boresight.
        sigFrameS=deg2rad([S.attitudeAccuracyCrossbore; ...
                           S.attitudeAccuracyCrossbore; ...
                           S.attitudeAccuracyRoll]/3600);
        PFrameS=diag(sigFrameS.^2);
        frameErrS=sigFrameS.*randn(3,1); % exact square root of diagonal PFrameS
        Cframe=rotationMatrixFromRotationVector(frameErrS);
        rays=Cframe*raysIndependent;
        bodyMeasured=cS2B*rays;
        bodyMeasured=bodyMeasured./vecnorm(bodyMeasured);
        frameErrB=cS2B*frameErrS;
        PFrameB=cS2B*PFrameS*cS2B';PFrameB=(PFrameB+PFrameB')/2;

        % Independent centroid/smear covariance only. The common frame term is
        % deliberately kept separate and is added with cross-star blocks by
        % the batch filter model.
        RBody=zeros(3,3,n);sigmaAngle=zeros(1,n);w=zeros(1,n);
        Dpix=[S.pixelSize,0;0,S.pixelSize;0,0];
        for j=1:n
            vr=rayRaw(:,j);ur=raysIndependent(:,j);rho=norm(vr);
            Jnorm=(eye(3)-ur*ur.')/max(rho,eps);
            Jpix=Jnorm*Dpix;
            Rs=Jpix*(sigmaPix(j)^2*eye(2))*Jpix.';

            % The common frame jitter rotates both the measured ray and the
            % independent centroid/smear uncertainty. Rotate the latter into
            % the realized frame before projecting it onto the tangent plane.
            % The *uncertainty of the common frame rotation itself* remains
            % separate in PFrameB so batch estimators can retain cross-star
            % correlations without double-counting it in RBody.
            Rb=cS2B*Cframe*Rs*Cframe.'*S.dcmB2S;
            ub=bodyMeasured(:,j);
            T=eye(3)-ub*ub.';
            Rb=T*Rb*T.';
            % Enforce symmetry/PSD without injecting artificial radial
            % variance.  A unit-direction observation has only two physical
            % degrees of freedom, so its covariance must remain exactly in
            % the tangent plane.  Eigenvalue clipping removes only numerical
            % round-off and the final projection restores the tangent null.
            Rb=(Rb+Rb.')/2;
            [V,D]=eig(Rb);
            d=max(real(diag(D)),0);
            Rb=V*diag(d)*V.';
            Rb=T*((Rb+Rb.')/2)*T.';
            Rb=(Rb+Rb.')/2;
            RBody(:,:,j)=Rb;
            sigmaAngle(j)=sqrt(max(trace(Rb)/2,eps));
            w(j)=1/max(sigmaAngle(j)^2,eps);
        end

        meas(iSTR).nStars=n;
        meas(iSTR).starID=idx;
        meas(iSTR).rBody=bodyMeasured;
        meas(iSTR).rECIRef=catalog.rECI(:,idx);
        meas(iSTR).magnitude=catalog.magnitude(idx);
        meas(iSTR).weights=w(:);
        meas(iSTR).sigmaAngleRad=sigmaAngle(:);
        meas(iSTR).RBody=RBody;
        meas(iSTR).commonFrameCovBody=PFrameB;
        meas(iSTR).commonFrameErrorBody=frameErrB;
        meas(iSTR).pixelXNoisy=pxN;
        meas(iSTR).pixelYNoisy=pyN;
        meas(iSTR).sigmaCentroidPix=sigmaCentroid(:);
        meas(iSTR).sigmaSmearPix=sigmaSmear(:);
        if verbose,fprintf(' STR%d: %d stars on active detector\n',iSTR,n);end
    end
end

function m=emptyMeasurement()
    m.nStars=0;m.starID=[];m.rBody=[];m.rECIRef=[];m.magnitude=[];m.weights=[];
    m.sigmaAngleRad=[];m.RBody=[];m.commonFrameCovBody=[];m.commonFrameErrorBody=[];
    m.pixelXNoisy=[];m.pixelYNoisy=[];m.sigmaCentroidPix=[];m.sigmaSmearPix=[];
end
