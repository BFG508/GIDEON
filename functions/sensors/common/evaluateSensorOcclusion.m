function [blocked, reason] = evaluateSensorOcclusion(directionBody, common)
%==========================================================================
% evaluateSensorOcclusion - Evaluate configured keep-out cones and optional
%                           spacecraft-body box self-occlusion.
%
% Inputs:
%   directionBody - Sensor line of sight expressed in Body frame            [-]
%   common        - Common sensor configuration containing mounting/occlusion
%
% Outputs:
%   blocked - True when the line of sight is obstructed
%   reason  - Blocking mechanism identifier
%
% Method:
%   Keep-out cones represent known appendage/baffle exclusions. The optional
%   axis-aligned spacecraft box tests a ray launched from the sensor mounting
%   position and detects lines of sight passing back through the spacecraft.
%==========================================================================

    blocked=false;reason="";
    if ~common.occlusion.enabled||norm(directionBody)<=eps,return;end
    [blocked,cone]=evaluateKeepOutCones(directionBody,common.occlusion.keepOutCones);
    if blocked,reason="KEEP_OUT:"+cone;return;end
    if isfield(common.occlusion,'bodyBox')&&common.occlusion.bodyBox.enabled
        if rayIntersectsBox(common.mount.positionBodyM,directionBody,common.occlusion.bodyBox.dimensionsM)
            blocked=true;reason="SPACECRAFT_BODY";
        end
    end
end

function hit=rayIntersectsBox(origin,direction,dimensions)
    o=origin(:);d=direction(:)/norm(direction);half=dimensions(:)/2;
    tMin=-inf;tMax=inf;
    for i=1:3
        if abs(d(i))<1e-12
            if o(i)<-half(i)||o(i)>half(i),hit=false;return;end
        else
            t1=(-half(i)-o(i))/d(i);t2=(half(i)-o(i))/d(i);
            near=min(t1,t2);far=max(t1,t2);
            tMin=max(tMin,near);tMax=min(tMax,far);
            if tMin>tMax,hit=false;return;end
        end
    end
    hit=tMax>1e-8;
end
