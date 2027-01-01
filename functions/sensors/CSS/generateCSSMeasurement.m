function [packet, runtime] = generateCSSMeasurement(CSS, t, truth, env, runtime)
%==========================================================================
% generateCSSMeasurement - Generate one modular multi-head Coarse Sun Sensor
%                          measurement packet.
%
% Inputs:
%   CSS     - CSS configuration
%   t       - Measurement time                                             [s]
%   truth   - Instantaneous truth structure with qTrue, rECI, and sunPosECI
%   env     - Environment state including illuminationFraction
%   runtime - Persistent CSS runtime state
%
% Outputs:
%   packet  - Standard SUN_VECTOR measurement packet in Body frame
%   runtime - Updated head/failure runtime state
%
% Error Model:
%   Includes cosine response, FOV, mounting, self-occlusion, responsivity,
%   dark current, bias, white noise, saturation, quantization, degradation,
%   eclipse illumination, and per-head fault injection.
%==========================================================================

    if nargin < 5 || isempty(runtime), runtime = struct(); end
    if ~isfield(runtime,'heads'), runtime.heads = cell(1,numel(CSS.heads)); end
    if ~isfield(runtime,'aggregate'), runtime.aggregate = struct(); end

    dcmECI2B = quat2dcm(truth.qTrue(:));
    sunECI = truth.sunPosECI(:)-truth.rECI(:);
    sunBody = dcmECI2B*(sunECI/norm(sunECI));
    illumination = 1;
    if isfield(env,'illuminationFraction'), illumination = env.illuminationFraction; end

    n = numel(CSS.heads);
    currents = nan(n,1);
    validHeads = false(n,1);
    statuses = strings(n,1);
    qualities = zeros(n,1);
    perfHeads = repmat(computeSensorDegradation(CSS.heads(1).common,t,env),n,1);

    for k = 1:n
        head = CSS.heads(k);
        perf = computeSensorDegradation(head.common,t,env);
        perfHeads(k) = perf;
        sunSensor = applySensorMounting(sunBody,head.common,"B2S");
        incidenceDeg = acosd(max(min(sunSensor(3),1),-1));
        [blocked,~] = evaluateSensorOcclusion(sunBody,head.common);
        geometry.valid = illumination > 1e-4 && incidenceDeg <= 0.5*head.fovDeg*perf.fovMultiplier && ~blocked;
        if illumination <= 1e-4
            geometry.status = "ECLIPSE";
        elseif blocked
            geometry.status = "OCCLUDED";
        else
            geometry.status = "OUT_OF_FOV";
        end
        availability = evaluateSensorAvailability(head.common,t,env,geometry);

        if availability.available
            c = max(sunSensor(3),0);
            cEff = c*(1+head.cosineErrorCoeff*(1-c));
            signal = illumination*head.solarIrradianceWM2*head.areaM2*head.responsivityAW*perf.sensitivity*cEff;
            current = signal+head.darkCurrentA+head.biasA*perf.biasMultiplier+head.noiseSigmaA*perf.noiseMultiplier*randn();
            qStep = head.maxCurrentA/max(2^head.quantizationBits-1,1);
            current = applySensorQuantization(current,qStep,0,head.maxCurrentA);
            rawPacket = buildMeasurementPacket(head.common,t,current,(head.noiseSigmaA*perf.noiseMultiplier)^2,"CURRENT",true,availability.status,availability.quality,struct());
            [rawPacket,runtime.heads{k}] = applySensorFailures(rawPacket,head.common,t,runtime.heads{k});
            currents(k)=rawPacket.value;
            validHeads(k)=rawPacket.valid;
            statuses(k)=rawPacket.status;
            qualities(k)=rawPacket.quality;
        else
            statuses(k)=availability.status;
        end
    end

    estimate = estimateSunVectorFromCSS(CSS,currents,validHeads,perfHeads);
    metadata.currentsA = currents;
    metadata.validHeads = validHeads;
    metadata.headStatus = statuses;
    metadata.headNames = string(arrayfun(@(h)h.common.name,CSS.heads,'UniformOutput',false));
    metadata.headQuality = qualities;
    metadata.usedHeads = estimate.usedHeads;
    metadata.trueSunVectorBody = sunBody;
    metadata.referenceECI = sunECI/norm(sunECI);

    if estimate.valid
        packet = buildMeasurementPacket(CSS.common,t,estimate.sunVectorBody,estimate.R,"BODY",true,"VALID",estimate.quality,metadata);
    else
        packet = buildMeasurementPacket(CSS.common,t,nan(3,1),nan(3),"BODY",false,"INSUFFICIENT_HEADS",0,metadata);
    end
    [packet,runtime.aggregate] = applySensorFailures(packet,CSS.common,t,runtime.aggregate);
    if packet.valid && isnumeric(packet.value) && numel(packet.value)==3 && norm(packet.value)>eps, packet.value=packet.value/norm(packet.value); end
end
