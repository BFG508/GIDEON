function [packet, runtime] = generateFSSMeasurement(FSS, t, truth, env, runtime)
%==========================================================================
% generateFSSMeasurement - Generate one Fine Sun Sensor vector measurement.
%
% Noise is propagated from independent focal-plane angular coordinates into
% the Body-frame unit vector with its local Jacobian, preserving anisotropy
% and quantization instead of collapsing both axes to one isotropic sigma.
%==========================================================================

    if nargin<5||isempty(runtime),runtime=struct();end
    perf=computeSensorDegradation(FSS.common,t,env);
    C=quat2dcm(truth.qTrue(:));sunECI=truth.sunPosECI(:)-truth.rECI(:);
    sunBody=C*(sunECI/norm(sunECI));sunSensor=applySensorMounting(sunBody,FSS.common,"B2S");
    illumination=1;if isfield(env,'illuminationFraction'),illumination=env.illuminationFraction;end
    incidenceDeg=acosd(max(min(sunSensor(3),1),-1));
    [blocked,~]=evaluateSensorOcclusion(sunBody,FSS.common);
    geometry.valid=illumination>1e-4&&incidenceDeg<=0.5*FSS.fovDeg*perf.fovMultiplier&&~blocked;
    if illumination<=1e-4,geometry.status="ECLIPSE";elseif blocked,geometry.status="OCCLUDED";else,geometry.status="OUT_OF_FOV";end
    availability=evaluateSensorAvailability(FSS.common,t,env,geometry);

    metadata.trueSunVectorBody=sunBody;metadata.referenceECI=sunECI/norm(sunECI);metadata.incidenceDeg=incidenceDeg;
    if ~availability.available
        packet=buildMeasurementPacket(FSS.common,t,nan(3,1),nan(3),"BODY",false,availability.status,availability.quality,metadata);return;
    end

    alpha0=atan2d(sunSensor(1),sunSensor(3));beta0=atan2d(sunSensor(2),sunSensor(3));
    omegaSensor=FSS.common.mount.dcmB2S*truth.omegaTrue(:);
    losRateDegS=rad2deg(norm(cross(omegaSensor,sunSensor)));
    totalRateDegS=rad2deg(norm(truth.omegaTrue(:)));
    if losRateDegS>FSS.maxAngularRateDegS
        packet=buildMeasurementPacket(FSS.common,t,nan(3,1),nan(3),"BODY",false,"RATE_LIMIT",0.1,metadata);return;
    end
    penalty=FSS.rateNoiseCoeffDegPerDegS*losRateDegS;
    sigmaAlpha=hypot(FSS.accuracyCrossDeg*perf.noiseMultiplier,penalty);
    sigmaBeta=hypot(FSS.accuracyAlongDeg*perf.noiseMultiplier,penalty);
    alphaRaw=alpha0+FSS.biasAlphaDeg*perf.biasMultiplier+sigmaAlpha*randn();
    betaRaw=beta0+FSS.biasBetaDeg*perf.biasMultiplier+sigmaBeta*randn();

    angleStep=FSS.fovDeg/max(2^FSS.quantizationBits-1,1);limit=0.5*FSS.fovDeg*perf.fovMultiplier;
    alphaRaw=applySensorQuantization(alphaRaw,angleStep,-limit,limit);
    betaRaw=applySensorQuantization(betaRaw,angleStep,-limit,limit);
    % Nominal ground-calibrated zero offsets are removed onboard. A degraded
    % biasMultiplier intentionally leaves the residual (multiplier-1)*bias.
    alpha=alphaRaw-FSS.biasAlphaDeg;
    beta=betaRaw-FSS.biasBetaDeg;
    sSensor=anglesToUnit(alpha,beta);sBody=applySensorMounting(sSensor,FSS.common,"S2B");sBody=sBody/norm(sBody);

    % Numerical 3x2 Jacobian in radian angular coordinates. This is tiny and
    % robust for the bounded 60-deg FOV while keeping the covariance geometry
    % exact through normalization/mounting.
    h=1e-6;
    sp=applySensorMounting(anglesToUnit(alpha+rad2deg(h),beta),FSS.common,"S2B");
    sm=applySensorMounting(anglesToUnit(alpha-rad2deg(h),beta),FSS.common,"S2B");
    J1=(sp/norm(sp)-sm/norm(sm))/(2*h);
    sp=applySensorMounting(anglesToUnit(alpha,beta+rad2deg(h)),FSS.common,"S2B");
    sm=applySensorMounting(anglesToUnit(alpha,beta-rad2deg(h)),FSS.common,"S2B");
    J2=(sp/norm(sp)-sm/norm(sm))/(2*h);
    J=[J1,J2];
    qVar=deg2rad(angleStep)^2/12;
    Rang=diag([deg2rad(sigmaAlpha)^2+qVar,deg2rad(sigmaBeta)^2+qVar]);
    R=J*Rang*J';R=(R+R')/2+1e-15*(sBody*sBody');

    metadata.alphaDeg=alpha;metadata.betaDeg=beta;
    metadata.rawAlphaDeg=alphaRaw;metadata.rawBetaDeg=betaRaw;
    metadata.residualCalibrationBiasDeg=[FSS.biasAlphaDeg;FSS.biasBetaDeg]*(perf.biasMultiplier-1);
    metadata.losAngularRateDegS=losRateDegS;
    metadata.totalAngularRateDegS=totalRateDegS;
    packet=buildMeasurementPacket(FSS.common,t,sBody,R,"BODY",true,availability.status,availability.quality,metadata);
    [packet,runtime]=applySensorFailures(packet,FSS.common,t,runtime);
    if packet.valid&&norm(packet.value)>eps,packet.value=packet.value/norm(packet.value);end
end

function s=anglesToUnit(alphaDeg,betaDeg)
    s=[tand(alphaDeg);tand(betaDeg);1];s=s/norm(s);
end
