function [packets, runtime] = sampleSTRMeasurement(STR, t, truth, env, catalog, runtime)
%==========================================================================
% sampleSTRMeasurement - Generate packetized per-star vector observations
%                        from one or more migrated Star Tracker models.
%
% Inputs:
%   STR     - Star Tracker configuration array
%   t       - Measurement time                                             [s]
%   truth   - Instantaneous qTrue and omegaTrue
%   env     - Environment/degradation state
%   catalog - Propagated Hipparcos catalog
%   runtime - Persistent per-tracker failure state
%
% Outputs:
%   packets - Cell array of STAR_VECTOR packets, one per detected star
%   runtime - Updated failure state
%
% Notes:
%   Each packet carries the matching inertial reference vector and star ID in
%   metadata, allowing a generic vector-measurement MEKF update.
%==========================================================================

    if nargin < 6 || isempty(runtime), runtime=struct(); end
    if ~isfield(runtime,'failure') || numel(runtime.failure)~=numel(STR)
        runtime.failure=cell(1,numel(STR));
    end
    for ii=1:numel(STR)
        if isempty(runtime.failure{ii}) || ~iscell(runtime.failure{ii})
            runtime.failure{ii}=cell(1,0);
        end
    end
    packets={};

    DCMTrue=quat2dcm(truth.qTrue(:));
    for i=1:numel(STR)
        perf=computeSensorDegradation(STR(i).common,t,env);
        local=STR(i);
        local.dcmB2S=local.common.mount.dcmB2S;
        local.activeAreaFraction=perf.fovMultiplier;
        local.centroidAccuracy=STR(i).centroidAccuracy*perf.noiseMultiplier/max(perf.sensitivity,eps);
        local.attitudeAccuracyCrossbore=STR(i).attitudeAccuracyCrossbore*perf.noiseMultiplier;
        local.attitudeAccuracyRoll=STR(i).attitudeAccuracyRoll*perf.noiseMultiplier;
        local.magnitudeLimit=STR(i).magnitudeLimit-0.75*perf.progress;

        boresightBody=local.common.mount.dcmS2B*[0;0;1];
        [blocked,~]=evaluateSensorOcclusion(boresightBody,local.common);
        limits.sunDeg=local.sunExclusionDeg;
        limits.moonDeg=local.moonExclusionDeg;
        limits.earthLimbDeg=local.earthLimbExclusionDeg;
        bright=evaluateBrightBodyExclusion(boresightBody,truth,limits);
        geometry.valid=~blocked && ~bright.blocked;
        if blocked, geometry.status="OCCLUDED"; elseif bright.blocked, geometry.status=bright.status; else, geometry.status="VALID"; end
        availability=evaluateSensorAvailability(local.common,t,env,geometry);
        if ~availability.available, continue; end
        if rad2deg(norm(truth.omegaTrue(:)))>local.maxAngularRate
            runtime.lastStatus="RATE_LIMIT";
            continue;
        end

        context.rECI=truth.rECI(:);
        context.earthLimbExclusionDeg=local.earthLimbExclusionDeg;
        meas=generateSTRMeasurements(local,1,catalog,DCMTrue,truth.omegaTrue(:),false,context);
        for j=1:meas.nStars
            % generateSTRMeasurements already uses the degraded centroid accuracy
            % configured in local.centroidAccuracy; reuse its returned sigma
            % directly so aging is represented exactly once in both z and R.
            u=meas.rBody(:,j);
            if isfield(meas,'RBody') && ~isempty(meas.RBody)
                R=meas.RBody(:,:,j);
            else
                sigma=meas.sigmaAngleRad(j);
                R=sigma^2*(eye(3)-u*u.')+1e-18*(u*u.');
            end
            meta.referenceECI=meas.rECIRef(:,j);
            meta.starID=meas.starID(j);
            meta.magnitude=meas.magnitude(j);
            meta.trackerIndex=i;
            meta.commonFrameID=local.common.name+"@"+string(sprintf('%.9f',t));
            meta.commonFrameCovBody=meas.commonFrameCovBody;
            meta.commonFrameErrorBody=meas.commonFrameErrorBody;
            status="VALID"; if perf.progress>0,status="DEGRADED";end
            p=buildMeasurementPacket(local.common,t,u,R,"BODY",true,status,availability.quality,meta);
            key=j;
            if numel(runtime.failure{i})<key || isempty(runtime.failure{i}{key})
                runtime.failure{i}{key}=struct();
            end
            [p,runtime.failure{i}{key}]=applySensorFailures(p,local.common,t,runtime.failure{i}{key});
            if p.valid && norm(p.value)>eps,p.value=p.value/norm(p.value);end
            packets{end+1}=p; %#ok<AGROW>
        end
    end
end
