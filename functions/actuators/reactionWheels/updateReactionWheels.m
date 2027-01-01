function [state, bodyTorque, telemetry] = updateReactionWheels(RW, state, wheelTorqueCmd, dt)
%==========================================================================
% updateReactionWheels - Propagate reaction-wheel dynamics with local RNG.
%
% Modern MATLAB uses a persistent Mersenne-Twister RandStream so wheel-noise
% generation never serializes/swaps the global RNG. A legacy state fallback is
% retained and the stochastic model itself is unchanged.
%==========================================================================
    n=numel(RW.inertiaKgm2);
    if nargin<2||isempty(state),state.omegaRadS=zeros(n,1);end
    seed=300043;if isfield(RW,'randomSeed'),seed=RW.randomSeed;end
    if ~isfield(state,'rngStream')&&~isfield(state,'rngState')
        if exist('RandStream','class')~=0
            state.rngStream=RandStream('mt19937ar','Seed',double(seed),'NormalTransform','Ziggurat');
        else
            previous=rng;rng(double(seed),'twister');state.rngState=rng;rng(previous);
        end
    end
    if isfield(state,'rngStream')&&isa(state.rngStream,'RandStream')
        noise=RW.torqueNoiseSigmaNm.*randn(state.rngStream,n,1);
    else
        outer=rng;rng(state.rngState);noise=RW.torqueNoiseSigmaNm.*randn(n,1);state.rngState=rng;rng(outer);
    end

    cmd=max(min(wheelTorqueCmd(:),RW.maxTorqueNm),-RW.maxTorqueNm);
    friction=RW.viscousFrictionNms.*state.omegaRadS+RW.coulombFrictionNm.*sign(state.omegaRadS);
    requestedNet=cmd-friction+noise;
    omegaCandidate=state.omegaRadS+(requestedNet./RW.inertiaKgm2)*dt;
    saturated=abs(omegaCandidate)>RW.maxSpeedRadS;
    omegaNew=max(min(omegaCandidate,RW.maxSpeedRadS),-RW.maxSpeedRadS);
    actual=RW.inertiaKgm2.*(omegaNew-state.omegaRadS)/max(dt,eps);
    imbalance=RW.imbalanceCoeffNmPerRadS2.*omegaNew.^2;
    bodyTorque=-RW.axesBody*actual+RW.axesBody*imbalance;
    state.omegaRadS=omegaNew;
    telemetry.actualTorqueNm=actual;telemetry.frictionTorqueNm=friction;
    telemetry.saturated=saturated;telemetry.imbalanceTorqueNm=imbalance;
    telemetry.powerW=sum(RW.powerIdleW+RW.powerPerTorqueWPerNm.*abs(actual));
end
