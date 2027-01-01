function [packet, runtime] = generateHorizonMeasurement(Horizon, t, truth, env, runtime)
%==========================================================================
% generateHorizonMeasurement - Generate an Earth/Horizon Sensor nadir-vector
%                              measurement in the Body frame.
%
% Inputs:
%   Horizon - Horizon Sensor configuration
%   t       - Measurement time                                             [s]
%   truth   - Instantaneous spacecraft truth
%   env     - Environment state
%   runtime - Persistent failure runtime
%
% Outputs:
%   packet  - Standard NADIR_VECTOR packet in Body frame
%   runtime - Updated failure runtime
%
% Error Model:
%   Includes mounting/FOV geometry, altitude-dependent limb accuracy,
%   angular-rate limits, Sun intrusion, tangent-plane bias/noise, temporal
%   degradation, and fault injection.
%==========================================================================

    if nargin < 5 || isempty(runtime), runtime = struct(); end
    perf = computeSensorDegradation(Horizon.common,t,env);
    rECI = truth.rECI(:);
    altitude = norm(rECI)-gideonConstants().rEarthM;
    nadirECI = -rECI/norm(rECI);
    dcmECI2B = quat2dcm(truth.qTrue(:));
    nadirBody = dcmECI2B*nadirECI;
    nadirSensor = applySensorMounting(nadirBody,Horizon.common,"B2S");
    incidenceDeg = acosd(max(min(nadirSensor(3),1),-1));

    sunECI = truth.sunPosECI(:)-rECI;
    sunBody = dcmECI2B*(sunECI/norm(sunECI));
    sunSep = computeAngularSeparation(nadirBody,sunBody);
    moonGeo=moonPosition(truth.epoch);
    moonECI=moonGeo(:)-rECI;moonBody=dcmECI2B*(moonECI/norm(moonECI));
    moonSep=computeAngularSeparation(nadirBody,moonBody);
    rateDegS = rad2deg(norm(truth.omegaTrue(:)));
    [blocked,~] = evaluateSensorOcclusion(nadirBody,Horizon.common);

    geometry.valid = incidenceDeg <= 0.5*Horizon.fovDeg*perf.fovMultiplier && ...
                     altitude >= Horizon.minAltitudeM && altitude <= Horizon.maxAltitudeM && ...
                     sunSep >= Horizon.sunExclusionDeg && moonSep >= Horizon.moonExclusionDeg && ...
                     rateDegS <= Horizon.maxRateDegS && ~blocked;
    if altitude < Horizon.minAltitudeM || altitude > Horizon.maxAltitudeM
        geometry.status="ALTITUDE_LIMIT";
    elseif sunSep < Horizon.sunExclusionDeg
        geometry.status="SUN_INTRUSION";
    elseif moonSep < Horizon.moonExclusionDeg
        geometry.status="MOON_INTRUSION";
    elseif rateDegS > Horizon.maxRateDegS
        geometry.status="RATE_LIMIT";
    elseif blocked
        geometry.status="OCCLUDED";
    else
        geometry.status="OUT_OF_FOV";
    end
    availability = evaluateSensorAvailability(Horizon.common,t,env,geometry);

    metadata.trueNadirVectorBody = nadirBody;
    metadata.altitudeM = altitude;
    metadata.sunSeparationDeg = sunSep;
    metadata.moonSeparationDeg = moonSep;
    metadata.angularRateDegS = rateDegS;
    if ~availability.available
        packet = buildMeasurementPacket(Horizon.common,t,nan(3,1),nan(3),"BODY",false,availability.status,availability.quality,metadata);
        return;
    end

    altitudeFactor = 1+Horizon.altitudeNoiseSensitivity*abs(altitude-Horizon.referenceAltitudeM)/max(Horizon.referenceAltitudeM,eps);
    sigmaRad = deg2rad(Horizon.accuracyDeg)*perf.noiseMultiplier*altitudeFactor;
    nominalBiasRad = deg2rad(Horizon.biasTangentDeg(:));
    biasRad = nominalBiasRad*perf.biasMultiplier;
    nadirRaw = perturbUnitVector(nadirBody,biasRad,sigmaRad);
    % Remove the deterministic ground-calibrated bias. For the very small
    % angles involved, the inverse tangent perturbation is accurate to second
    % order; degradation intentionally leaves a residual bias.
    nadirMeas = perturbUnitVector(nadirRaw,-nominalBiasRad,0);
    metadata.rawNadirVectorBody=nadirRaw;
    metadata.residualCalibrationBiasDeg=Horizon.biasTangentDeg(:)*(perf.biasMultiplier-1);

    switch lower(string(Horizon.mode))
        case "earth_vector"
            metadata.referenceECI = nadirECI;
            R = sigmaRad^2*(eye(3)-nadirMeas*nadirMeas.')+1e-12*(nadirMeas*nadirMeas.');
            packet = buildMeasurementPacket(Horizon.common,t,nadirMeas,R,"BODY",true,availability.status,availability.quality,metadata);
        case "limb_angles"
            nadirMeasSensor=applySensorMounting(nadirMeas,Horizon.common,"B2S");
            alpha=atan2d(nadirMeasSensor(1),nadirMeasSensor(3));
            beta=atan2d(nadirMeasSensor(2),nadirMeasSensor(3));
            earthAngularRadius=asind(min(gideonConstants().rEarthM/norm(rECI),1));
            value=[alpha;beta;earthAngularRadius];
            common=Horizon.common;common.type="HORIZON_LIMB";
            sigmaDeg=rad2deg(sigmaRad);
            R=diag([sigmaDeg^2,sigmaDeg^2,(0.25*sigmaDeg)^2]);
            packet=buildMeasurementPacket(common,t,value,R,"SENSOR_ANGLES_DEG",true,availability.status,availability.quality,metadata);
        otherwise
            error('GIDEON:HorizonMode','Unsupported Horizon.mode: %s',Horizon.mode);
    end
    [packet,runtime] = applySensorFailures(packet,Horizon.common,t,runtime);
    if packet.valid && packet.type=="HORIZON" && isnumeric(packet.value) && numel(packet.value)==3 && norm(packet.value)>eps, packet.value=packet.value/norm(packet.value); end
end
