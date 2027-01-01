function [packet, runtime] = applySensorFailures(packet, common, t, runtime)
%==========================================================================
% applySensorFailures - Inject configured faults using a sensor-local RNG.
%
% A persistent RandStream avoids swapping/serializing MATLAB's global RNG for
% each failure check. Legacy rng-state operation remains as fallback. Nominal
% sensor noise and failure randomness therefore remain isolated.
%==========================================================================
    if nargin<4||isempty(runtime),runtime=struct();end
    if ~isfield(runtime,'lastValue'),runtime.lastValue=[];end
    if ~isfield(runtime,'stuckValue'),runtime.stuckValue=[];end
    seed=1;if isfield(common.failure,'seed'),seed=common.failure.seed;end
    if ~isfield(runtime,'failureStream')&&~isfield(runtime,'rngState')
        if exist('RandStream','class')~=0
            runtime.failureStream=RandStream('mt19937ar','Seed',double(seed),'NormalTransform','Ziggurat');
        else
            previous=rng;rng(double(seed),'twister');runtime.rngState=rng;rng(previous);
        end
    end

    f=common.failure;active=f.enabled&&t>=f.startTimeS&&t<=f.startTimeS+f.durationS;
    if ~active
        if packet.valid,runtime.lastValue=packet.value;end
        return;
    end

    useStream=isfield(runtime,'failureStream')&&isa(runtime.failureStream,'RandStream');
    if ~useStream
        outer=rng;rng(runtime.rngState);cleanup=onCleanup(@()rng(outer));
    end
    mode=lower(string(f.mode));
    switch mode
        case "none"
        case "hard"
            packet.valid=false;packet.status="FAILED";
        case "stuck"
            if isempty(runtime.stuckValue)
                if ~isempty(runtime.lastValue),runtime.stuckValue=runtime.lastValue;else,runtime.stuckValue=packet.value;end
            end
            packet.value=runtime.stuckValue;packet.status="STUCK";packet.quality=min(packet.quality,0.1);
        case "bias_jump"
            packet.value=packet.value+expandValue(f.value,size(packet.value));packet.status="BIAS_JUMP";packet.quality=min(packet.quality,0.3);
        case "noise_increase"
            factor=max(double(f.value),1);
            if isnumeric(packet.R)&&~isempty(packet.R)&&ismatrix(packet.R)&&size(packet.R,1)==size(packet.R,2)&&numel(packet.value)==size(packet.R,1)
                R0=(packet.R+packet.R')/2;extra=max(factor^2-1,0)*R0;
                [L,p]=chol(extra+1e-15*eye(size(extra)),'lower');if p~=0,L=diag(sqrt(max(diag(extra),0)));end
                if useStream,z=randn(runtime.failureStream,size(extra,1),1);else,z=randn(size(extra,1),1);end
                packet.value=packet.value(:)+L*z;packet.R=R0*factor^2;
            elseif isnumeric(packet.R)&&~isempty(packet.R)
                packet.R=packet.R*factor^2;
            end
            packet.status="NOISE_INCREASE";packet.quality=packet.quality/factor;
        case "scale_factor"
            packet.value=packet.value.*expandValue(f.value,size(packet.value));packet.status="SCALE_FACTOR";packet.quality=min(packet.quality,0.5);
        case "intermittent"
            phase=mod(max(t-f.startTimeS,0),max(f.periodS,eps))/max(f.periodS,eps);
            if phase>f.dutyCycle,packet.valid=false;packet.status="INTERMITTENT";end
        case "dropout"
            if useStream,u=rand(runtime.failureStream);else,u=rand();end
            if u<min(max(f.probability,0),1),packet.valid=false;packet.status="DROPOUT";end
        otherwise
            error('GIDEON:SensorFailure','Unsupported failure mode: %s',mode);
    end
    if ~useStream,runtime.rngState=rng;clear cleanup;end
    packet.quality=min(max(packet.quality,0),1);
    if packet.valid,runtime.lastValue=packet.value;end
end

function value=expandValue(x,targetSize)
    if isscalar(x)
        value=repmat(x,targetSize);
    elseif isequal(size(x),targetSize)
        value=x;
    elseif isvector(x)&&numel(x)==targetSize(1)
        value=repmat(x(:),1,max(1,targetSize(2)));
    else
        error('GIDEON:SensorFailure','Failure value has incompatible dimensions.');
    end
end
