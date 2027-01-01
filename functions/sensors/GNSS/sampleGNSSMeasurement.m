function [packets, runtime] = sampleGNSSMeasurement(GNSS, t, truth, env, runtime, dt)
%==========================================================================
% sampleGNSSMeasurement - Generate native-rate packetized GNSS position and
%                         velocity measurements for Sensor Manager.
%
% Inputs:
%   GNSS    - GNSS receiver configuration
%   t       - Measurement time                                             [s]
%   truth   - Instantaneous rECI, vECI, qTrue, and omegaTrue
%   env     - Environment/degradation state
%   runtime - Persistent GNSS Gauss-Markov/failure state
%   dt      - Elapsed time since previous GNSS sample                      [s]
%
% Outputs:
%   packets - Cell array containing GNSS_POSITION and GNSS_VELOCITY packets
%   runtime - Updated correlated-error/failure state
%==========================================================================

    if nargin < 5 || isempty(runtime), runtime=struct(); end
    if nargin < 6 || isempty(dt), dt=GNSS.dt; end
    if ~isfield(runtime,'posBias'), runtime.posBias=zeros(3,1); end
    if ~isfield(runtime,'velBias'), runtime.velBias=zeros(3,1); end
    if ~isfield(runtime,'posFailure'), runtime.posFailure=struct(); end
    if ~isfield(runtime,'velFailure'), runtime.velFailure=struct(); end
    if ~isfield(runtime,'initialized'), runtime.initialized=false; end

    perf=computeSensorDegradation(GNSS.common,t,env);
    if runtime.initialized
        aP=exp(-max(dt,eps)/GNSS.tauPos); aV=exp(-max(dt,eps)/GNSS.tauVel);
        runtime.posBias=aP*runtime.posBias+GNSS.sigmaPosGM*sqrt(max(1-aP^2,0))*randn(3,1);
        runtime.velBias=aV*runtime.velBias+GNSS.sigmaVelGM*sqrt(max(1-aV^2,0))*randn(3,1);
    else
        runtime.posBias=GNSS.sigmaPosGM*randn(3,1);
        runtime.velBias=GNSS.sigmaVelGM*randn(3,1);
        runtime.initialized=true;
    end

    Cb2i=quat2dcm(truth.qTrue(:)).';
    leverArmBody=GNSS.common.mount.positionBodyM(:);
    rLever=Cb2i*leverArmBody;
    vLever=Cb2i*cross(truth.omegaTrue(:),leverArmBody);
    rClean=truth.rECI(:)+rLever;
    vClean=truth.vECI(:)+vLever;
    sigmaP=GNSS.sigmaPosWhite*perf.noiseMultiplier;
    sigmaV=GNSS.sigmaVelWhite*perf.noiseMultiplier;
    posBias=runtime.posBias*perf.biasMultiplier;
    velBias=runtime.velBias*perf.biasMultiplier;
    rMeas=rClean+posBias+sigmaP*randn(3,1);
    vMeas=vClean+velBias+sigmaV*randn(3,1);

    cPos=GNSS.common; cPos.name="GNSS_POSITION"; cPos.type="GNSS_POSITION";
    cVel=GNSS.common; cVel.name="GNSS_VELOCITY"; cVel.type="GNSS_VELOCITY";
    metaP.biasTruth=posBias; metaP.leverArmBodyM=leverArmBody;
    metaV.biasTruth=velBias; metaV.leverArmBodyM=leverArmBody;
    status="VALID"; if perf.progress>0, status="DEGRADED"; end
    pP=buildMeasurementPacket(cPos,t,rMeas,sigmaP^2*eye(3),"ECI",true,status,perf.quality,metaP);
    pV=buildMeasurementPacket(cVel,t,vMeas,sigmaV^2*eye(3),"ECI",true,status,perf.quality,metaV);
    [pP,runtime.posFailure]=applySensorFailures(pP,cPos,t,runtime.posFailure);
    [pV,runtime.velFailure]=applySensorFailures(pV,cVel,t,runtime.velFailure);
    packets={pP,pV};
end
