function meas = generateMAGMeasurements(t, BTrueBody, MAG)
%==========================================================================
% generateMAGMeasurements - Native-clock magnetometer simulation.
%
% The deterministic field transform is vectorized. The Gauss-Markov process
% and measurement noise advance only at native MAG epochs, and full-grid bias
% histories are filled as the exact piecewise-constant state trajectory.
%==========================================================================

    fprintf('\n=== Simulating MAG Measurements ===\n');
    t=t(:)';N=numel(t);
    if ~isequal(size(BTrueBody),[3,N]),error('generateMAGMeasurements: BTrueBody must be 3xN.');end
    if N>1&&any(diff(t)<=0),error('generateMAGMeasurements: t must be strictly increasing.');end
    valid=sensorSampleMask(t,MAG.dt); sampleIdx=find(valid);
    if isfield(MAG,'mDeterministicInv'),invCal=MAG.mDeterministicInv;else,invCal=inv(MAG.mDeterministic);end

    meas.B=nan(3,N); meas.BCal=nan(3,N); meas.BClean=nan(3,N);
    meas.BDet=MAG.mDeterministic*BTrueBody;
    meas.biasDyn=zeros(3,N); meas.biasDynCalibrated=zeros(3,N);
    meas.biasTotal=zeros(3,N); meas.valid=valid; meas.sampleIndex=sampleIdx;

    biasDyn=MAG.biasInstability*randn(3,1);
    if isempty(sampleIdx)
        meas.biasDyn=repmat(biasDyn,1,N);
        meas.biasDynCalibrated=invCal*meas.biasDyn;
        meas.biasTotal=MAG.biasHardIron+meas.biasDyn;
        meas.native=struct('time',zeros(1,0),'sampleIndex',zeros(1,0),'B',zeros(3,0), ...
                           'BCal',zeros(3,0),'BClean',zeros(3,0),'biasDyn',zeros(3,0), ...
                           'biasDynCalibrated',zeros(3,0));
        return;
    end

    if sampleIdx(1)>1
        meas.biasDyn(:,1:sampleIdx(1)-1)=repmat(biasDyn,1,sampleIdx(1)-1);
    end
    for j=1:numel(sampleIdx)
        k=sampleIdx(j);
        if j>1
            prev=sampleIdx(j-1);
            meas.biasDyn(:,prev:k-1)=repmat(biasDyn,1,k-prev);
            dtNative=t(k)-t(prev);
            if MAG.biasTau>0
                a=exp(-dtNative/MAG.biasTau);
                biasDyn=a*biasDyn+MAG.biasInstability*sqrt(max(1-a^2,0))*randn(3,1);
            else
                biasDyn=MAG.biasInstability*randn(3,1);
            end
        end
        BDet=meas.BDet(:,k);
        noise=MAG.sigmaWhite*randn(3,1);
        analog=BDet+MAG.biasHardIron+biasDyn+noise;
        meas.BClean(:,k)=analog;
        clip=max(min(analog,MAG.range),-MAG.range);
        if MAG.resolution>0,digital=round(clip/MAG.resolution)*MAG.resolution;else,digital=clip;end
        meas.B(:,k)=digital;
        meas.BCal(:,k)=invCal*(digital-MAG.biasHardIron);
    end
    last=sampleIdx(end);
    meas.biasDyn(:,last:N)=repmat(biasDyn,1,N-last+1);
    meas.biasDynCalibrated=invCal*meas.biasDyn;
    meas.biasTotal=MAG.biasHardIron+meas.biasDyn;
    % Compact native-rate representation; full-grid histories remain for
    % backwards compatibility with plotting and existing validation code.
    meas.native.time=t(sampleIdx);
    meas.native.sampleIndex=sampleIdx;
    meas.native.B=meas.B(:,sampleIdx);
    meas.native.BCal=meas.BCal(:,sampleIdx);
    meas.native.BClean=meas.BClean(:,sampleIdx);
    meas.native.biasDyn=meas.biasDyn(:,sampleIdx);
    meas.native.biasDynCalibrated=meas.biasDynCalibrated(:,sampleIdx);
end
