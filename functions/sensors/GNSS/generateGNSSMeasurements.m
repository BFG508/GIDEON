function meas = generateGNSSMeasurements(t, rECITrue, vECITrue, qTrue, omegaTrue, GNSS)
%==========================================================================
% generateGNSSMeasurements - Native-clock GNSS antenna PVT simulation.
%
% Correlated GM errors advance only at receiver epochs. Deterministic lever-arm
% truth is vectorized over the full history, while stochastic work loops only
% over native GNSS samples. Full-grid bias histories are reconstructed exactly
% as the same piecewise-constant states used by the original implementation.
%==========================================================================

    fprintf('\n=== Simulating GNSS Measurements ===\n');
    t=t(:)';N=numel(t);
    if size(rECITrue,2)~=N||size(vECITrue,2)~=N||size(qTrue,2)~=N||size(omegaTrue,2)~=N
        error('generateGNSSMeasurements: truth arrays must have N columns.');
    end
    if N>1&&any(diff(t)<=0),error('generateGNSSMeasurements: t must be strictly increasing.');end
    valid=sensorSampleMask(t,GNSS.dt); sampleIdx=find(valid);

    % Vectorized antenna lever-arm truth. qTrue maps ECI->Body, therefore the
    % transpose action (Body->ECI) is requested from the quaternion kernel.
    rLever=rotateVectorsByQuaternion(qTrue,GNSS.leverArm,"B2R");
    omegaCrossLever=cross(omegaTrue,repmat(GNSS.leverArm,1,N),1);
    vLever=rotateVectorsByQuaternion(qTrue,omegaCrossLever,"B2R");

    meas.rECI=nan(3,N); meas.vECI=nan(3,N);
    meas.rClean=rECITrue+rLever; meas.vClean=vECITrue+vLever;
    meas.posBiasDyn=zeros(3,N); meas.velBiasDyn=zeros(3,N);
    meas.nSats=nan(1,N); meas.valid=valid; meas.sampleIndex=sampleIdx;

    posBias=GNSS.sigmaPosGM*randn(3,1);
    velBias=GNSS.sigmaVelGM*randn(3,1);
    nSats=9;

    if isempty(sampleIdx)
        meas.posBiasDyn=repmat(posBias,1,N);
        meas.velBiasDyn=repmat(velBias,1,N);
        meas.native=struct('time',zeros(1,0),'sampleIndex',zeros(1,0),'rECI',zeros(3,0), ...
                           'vECI',zeros(3,0),'posBiasDyn',zeros(3,0),'velBiasDyn',zeros(3,0),'nSats',zeros(1,0));
        fprintf('  Native update period: %.3f s (%.2f Hz)\n',GNSS.dt,1/GNSS.dt);
        return;
    end

    % Before the first receiver epoch the initialized stationary state is held.
    if sampleIdx(1)>1
        meas.posBiasDyn(:,1:sampleIdx(1)-1)=repmat(posBias,1,sampleIdx(1)-1);
        meas.velBiasDyn(:,1:sampleIdx(1)-1)=repmat(velBias,1,sampleIdx(1)-1);
    end

    for j=1:numel(sampleIdx)
        k=sampleIdx(j);
        if j>1
            prev=sampleIdx(j-1);
            % State from previous native epoch persists on intervening grid points.
            meas.posBiasDyn(:,prev:k-1)=repmat(posBias,1,k-prev);
            meas.velBiasDyn(:,prev:k-1)=repmat(velBias,1,k-prev);
            dtNative=t(k)-t(prev);
            if GNSS.tauPos>0
                a=exp(-dtNative/GNSS.tauPos);
                posBias=a*posBias+GNSS.sigmaPosGM*sqrt(max(1-a^2,0))*randn(3,1);
            else
                posBias=GNSS.sigmaPosGM*randn(3,1);
            end
            if GNSS.tauVel>0
                a=exp(-dtNative/GNSS.tauVel);
                velBias=a*velBias+GNSS.sigmaVelGM*sqrt(max(1-a^2,0))*randn(3,1);
            else
                velBias=GNSS.sigmaVelGM*randn(3,1);
            end
            nSats=max(min(nSats+0.1*randn(),12),6);
        end
        meas.rECI(:,k)=meas.rClean(:,k)+posBias+GNSS.sigmaPosWhite*randn(3,1);
        meas.vECI(:,k)=meas.vClean(:,k)+velBias+GNSS.sigmaVelWhite*randn(3,1);
        meas.nSats(k)=round(nSats);
    end

    last=sampleIdx(end);
    meas.posBiasDyn(:,last:N)=repmat(posBias,1,N-last+1);
    meas.velBiasDyn(:,last:N)=repmat(velBias,1,N-last+1);
    % Compact native-rate representation for performance-sensitive consumers.
    % Legacy full-grid fields above are retained for API compatibility.
    meas.native.time=t(sampleIdx);
    meas.native.sampleIndex=sampleIdx;
    meas.native.rECI=meas.rECI(:,sampleIdx);
    meas.native.vECI=meas.vECI(:,sampleIdx);
    meas.native.posBiasDyn=meas.posBiasDyn(:,sampleIdx);
    meas.native.velBiasDyn=meas.velBiasDyn(:,sampleIdx);
    meas.native.nSats=meas.nSats(sampleIdx);
    fprintf('  Native update period: %.3f s (%.2f Hz)\n',GNSS.dt,1/GNSS.dt);
end
