function results = runModularSensorScenario(config, verbose, sharedContext, progressLabel, runtimeOptions)
%==========================================================================
% runModularSensorScenario - Closed-loop modular Sensor/MEKF/FDIR/AOCS/
%                            actuator/EPS simulation.
%
% Unlike the original architecture demo, realized reaction-wheel and
% magnetorquer torques are fed back into the rigid-body plant. Sensor faults,
% saturation and mode reconfiguration can therefore change the true attitude.
%==========================================================================

    if nargin<2||isempty(verbose),verbose=true;end
    if nargin<3,sharedContext=[];end
    if nargin<4||isempty(progressLabel),progressLabel="Modular scenario";end
    if nargin<5||isempty(runtimeOptions),runtimeOptions=struct();end
    if ~isfield(runtimeOptions,'setupVerbose'),runtimeOptions.setupVerbose=verbose;end
    if ~isfield(runtimeOptions,'storeModeHistory'),runtimeOptions.storeModeHistory=true;end
    if ~isfield(runtimeOptions,'includeSensorManager'),runtimeOptions.includeSensorManager=true;end

    epoch=config.simulation.epoch;
    rates=enabledSensorRates(config.sensors);
    if ~isempty(rates)&&config.simulation.baseRateHz+eps<max(rates)
        error('GIDEON:BaseRate','simulation.baseRateHz must be >= the fastest enabled sensor rate.');
    end
    dt=1/config.simulation.baseRateHz;
    t=0:dt:config.simulation.durationS;N=numel(t);

    if isempty(sharedContext)
        truthSeed=config.simulation.truthSeed;
        setupGideon(truthSeed,false);
        orbitalElems=initializeOrbit(epoch,config.orbit);
        [scParams,attParams]=initializeSpacecraft(config.spacecraft);
        truth=generateGroundTruth(t,epoch,orbitalElems,scParams,attParams,config.simulation.truthRateHz);
        catalog=[];
        if any(arrayfun(@(x)x.common.enabled,config.sensors.STR))
            magLimit=max(arrayfun(@(x)x.magnitudeLimit,config.sensors.STR));
            catalog=loadHipparcosStellarCatalog(magLimit);
            catalog=propagateHipparcosCatalog(catalog,epoch);
        end
        usedSharedContext=false;
    else
        validateSharedContext(sharedContext,config,t,epoch);
        truth=sharedContext.truth;catalog=sharedContext.catalog;
        scParams=sharedContext.scParams;attParams=sharedContext.attParams;
        if any(arrayfun(@(x)x.common.enabled,config.sensors.STR))
            magLimit=max(arrayfun(@(x)x.magnitudeLimit,config.sensors.STR));
            if isempty(catalog)||~isfield(sharedContext,'catalogMagLimit')||sharedContext.catalogMagLimit+eps<magLimit
                catalog=loadHipparcosStellarCatalog(magLimit);catalog=propagateHipparcosCatalog(catalog,epoch);
            end
        end
        usedSharedContext=true;
    end

    % Measurement/runtime randomness begins only after physical truth exists.
    setupGideon(config.simulation.measurementSeed,runtimeOptions.setupVerbose);
    manager=initializeSensorManager(config.sensors,catalog,config.simulation.measurementSeed);
    EKF=initializeEKFAttitude(config.sensors.IMU,config.sensors.MAG,config.sensors.STR);
    NavEKF=initializeEKFNavigation(config.sensors.IMU,config.sensors.GNSS);

    % Navigation starts from a noisy estimate sampled from its stated prior.
    % A dedicated RNG stream is restored immediately afterwards so estimator
    % initialization cannot perturb the measurement-noise realization.
    rngBeforeNavigation=rng;
    rng(config.simulation.navigationSeed,'twister');
    NavEKF.x(1:3)=truth.rECI(:,1)+covarianceSquareRootPSD(NavEKF.P(1:3,1:3))*randn(3,1);
    NavEKF.x(4:6)=truth.vECI(:,1)+covarianceSquareRootPSD(NavEKF.P(4:6,4:6))*randn(3,1);
    rng(rngBeforeNavigation);

    plantQ=truth.qTrue(:,1);
    [~,ref0]=computeLVLHPointingCommand(plantQ,zeros(3,1),truth.rECI(:,1),truth.vECI(:,1),config.aocs.normalPointing);
    plantOmega=ref0.omegaRefBody;
    EKF.qNom=quatmultiply(plantQ,smallAng2quat(deg2rad([0.5;-0.3;0.4])));
    NavEKF=resetNavAttitudeConsider(NavEKF,EKF.P(1:3,1:3));

    FDIR=initializeFDIR(config.aocs);modeManager=initializeAOCSModeManager(config.aocs);
    health=initializeSensorHealth(config.sensors);
    epsState=[];rwState=[];mtqState=[];bdotState=[];
    lastGyro=zeros(3,1);lastGyroTime=NaN;lastAccelTime=NaN;lastMagTime=NaN;
    lastVector.CSS=[];lastVector.FSS=[];lastVector.HORIZON=[];lastVector.MAG=[];

    packetCounts=struct();packetStatusCounts=struct();totalPackets=0;validPackets=0;invalidPackets=0;
    degradedOrFaultPackets=0;packetQualitySum=0;packetQualityCount=0;
    attitudeErrorDeg=zeros(1,N);plantQHist=zeros(4,N);plantWHist=zeros(3,N);
    navRHist=zeros(3,N);navVHist=zeros(3,N);navPosErrorM=zeros(1,N);navVelErrorMS=zeros(1,N);
    actuatorTorqueHist=zeros(3,N);commandTorqueHist=zeros(3,N);
    if runtimeOptions.storeModeHistory,modeHistory=strings(1,N);else,modeHistory=strings(1,0);end
    progressStep=max(1,round(N/10));minSOC=1;sumGenerationW=0;sumLoadW=0;sumNetPowerW=0;

    for k=1:N
        plantQHist(:,k)=plantQ;plantWHist(:,k)=plantOmega;
        inst=extractTruthSample(truth,k);
        inst.qTrue=plantQ;inst.omegaTrue=plantOmega;
        if isfield(inst,'aNonGravECI'),inst.forceTrueBody=quat2dcm(plantQ)*inst.aNonGravECI;end
        env=buildEnvironmentState(config,t(k),inst);
        Ctrue=quat2dcm(plantQ);sunBody=Ctrue*env.sunDirectionECI;
        generation=computeSolarArrayPower(config.eps,sunBody,env.illuminationFraction);

        activeSuite=allocateSensorSuite(modeManager.mode,config.sensors);
        availableSensorPower=generation;
        if isempty(epsState)||epsState.SOC>config.eps.minSOC,availableSensorPower=availableSensorPower+config.eps.maxDischargePowerW;end
        [env.powerGate,sensorLoad]=allocateSensorPower(config.sensors,activeSuite,availableSensorPower);
        [manager,packets]=updateSensors(manager,t(k),inst,env);

        [packetCounts,packetStatusCounts,totalPackets,validPackets,invalidPackets,degradedOrFaultPackets,packetQualitySum,packetQualityCount]= ...
            accumulatePacketStats(packets,packetCounts,packetStatusCounts,totalPackets,validPackets,invalidPackets,degradedOrFaultPackets,packetQualitySum,packetQualityCount);

        % Causal predict phase: propagate attitude and navigation to t_k
        % before applying any vector/GNSS measurements stamped at t_k.
        gyroPacket=getSensorPacket(packets,"GYRO","");
        accelPacket=getSensorPacket(packets,"ACCEL","");
        qNav=EKF.qNom;
        if ~isempty(gyroPacket)&&gyroPacket.valid
            qStart=EKF.qNom;
            biasStart=EKF.x(4:6)+EKF.x(7:9);
            if ~isnan(lastGyroTime)
                dtGyro=gyroPacket.time-lastGyroTime;
                if dtGyro>0
                    omegaInterval=gyroPacket.value(:)-biasStart;
                    qNav=quatint(qStart,omegaInterval,0.5*dtGyro);
                    EKF=predictEKFAttitude(EKF,gyroPacket.value(:),dtGyro);
                end
            end
            lastGyro=gyroPacket.value(:);lastGyroTime=gyroPacket.time;
        end
        if ~isempty(accelPacket)&&accelPacket.valid
            if ~isnan(lastAccelTime)
                dtAccel=accelPacket.time-lastAccelTime;
                if dtAccel>0
                    NavEKF=predictEKFNavigation(NavEKF,accelPacket.value(:),qNav,dtAccel,config.sensors.GNSS,EKF.P(1:3,1:3));
                end
            end
            lastAccelTime=accelPacket.time;
        end

        % Build estimator-side inertial references from the current navigation
        % estimate rather than leaking true position into MAG/Horizon/Sun
        % updates. Sensor packet values themselves remain truth-generated.
        packets=updateVectorReferencesFromNavigation(packets,NavEKF.x(1:3),epoch,t(k));

        % Apply redundant Sun-vector voting before estimator fusion.
        sunPackets={};
        for pidx=1:numel(packets)
            p=packets{pidx};
            if isVectorPacket(p)&&(contains(upper(p.type),"CSS")||contains(upper(p.type),"FSS"))
                sunPackets{end+1}=p; %#ok<AGROW>
            end
        end
        rejected=strings(0,1);
        if numel(sunPackets)>=2
            vote=voteVectorMeasurements(sunPackets,config.aocs.fdir.vectorVoteThresholdDeg);
            rejected=vote.rejected;
            for ri=1:numel(rejected)
                dof=2;interval=chiSquareInterval(1-config.aocs.fdir.confidence,dof);
                [FDIR,~]=updateFDIR(FDIR,rejected(ri),t(k),2*interval(2),dof,true);
            end
        end

        % Batch all directional observations by physical sensor/epoch. One STR
        % exposure therefore advances FDIR persistence only once.
        sensorNames=strings(0,1);
        for pidx=1:numel(packets)
            p=packets{pidx};
            if isVectorPacket(p)&&~ismember(string(p.sensor),rejected)
                sensorNames(end+1,1)=string(p.sensor); %#ok<AGROW>
            end
        end
        sensorNames=unique(sensorNames,'stable');
        usedSensors=strings(0,1);
        attitudeCorrected=false;
        for si=1:numel(sensorNames)
            name=sensorNames(si);idx=[];sensorPackets={};
            for pidx=1:numel(packets)
                p=packets{pidx};
                if isVectorPacket(p)&&string(p.sensor)==name
                    idx(end+1)=pidx; %#ok<AGROW>
                    sensorPackets{end+1}=p; %#ok<AGROW>
                end
            end
            [nisBatch,dofBatch]=computeVectorBatchNIS(EKF,sensorPackets);
            [FDIR,decision]=updateFDIR(FDIR,name,t(k),nisBatch,dofBatch,dofBatch>0);
            if decision.useMeasurement && dofBatch>0
                [EKF,~]=updateVectorMeasurementBatchMEKF(EKF,sensorPackets);
                attitudeCorrected=true;
                usedSensors(end+1,1)=name; %#ok<AGROW>
            end
        end

        newMagPacket=[];
        for pidx=1:numel(packets)
            p=packets{pidx};
            if ~p.valid||~ismember(string(p.sensor),usedSensors),continue;end
            typ=upper(string(p.type));
            if contains(typ,"MAG"),lastVector.MAG=p;newMagPacket=p;end
            if contains(typ,"CSS"),lastVector.CSS=p;end
            if contains(typ,"FSS"),lastVector.FSS=p;end
            if contains(typ,"HORIZON"),lastVector.HORIZON=p;end
        end

        if attitudeCorrected
            NavEKF=resetNavAttitudeConsider(NavEKF,EKF.P(1:3,1:3));
        end

        % GNSS correction is applied after the attitude correction at the same
        % timestamp, so its antenna lever-arm model uses the best causal qHat.
        pPos=getSensorPacket(packets,"GNSS_POSITION","");
        pVel=getSensorPacket(packets,"GNSS_VELOCITY","");
        biasHat=EKF.x(4:6)+EKF.x(7:9);
        omegaHat=lastGyro-biasHat;
        if ~isempty(pPos)&&~isempty(pVel)&&pPos.valid&&pVel.valid
            Pomega=estimateGyroRateCovariance(config.sensors.IMU,EKF,config.sensors.IMU.dt);
            Rgnss=blkdiag(pPos.R,pVel.R);
            [NavEKF,~]=updateGNSS(NavEKF,pPos.value(:),pVel.value(:), ...
                config.sensors.GNSS.common.mount.positionBodyM,EKF.qNom,omegaHat, ...
                EKF.P(1:3,1:3),Pomega,Rgnss);
        end

        health=updateSensorHealth(health,packets,FDIR);
        modeManager=updateAOCSMode(modeManager,t(k),health,epsState);
        if runtimeOptions.storeModeHistory,modeHistory(k)=modeManager.mode;end

        rHat=NavEKF.x(1:3);vHat=NavEKF.x(4:6);
        torqueCmd=zeros(3,1);dipoleCmd=zeros(3,1);
        if modeManager.mode=="NORMAL"
            torqueCmd=computeLVLHPointingCommand(EKF.qNom,omegaHat,rHat,vHat,config.aocs.normalPointing);
        elseif modeManager.mode=="SAFE"&&health.MAG&&~isempty(newMagPacket)
            bT=newMagPacket.metadata.calibratedMeasurementNT*1e-9;
            if isnan(lastMagTime),dtMag=config.sensors.MAG.common.dt;else,dtMag=max(newMagPacket.time-lastMagTime,eps);end
            [dipoleCmd,bdotState]=computeBdotCommand(bT,bdotState,dtMag,config.aocs.safeMode.bdotGain,max(config.actuators.magnetorquers.maxDipoleAm2));
            lastMagTime=newMagPacket.time;
        elseif modeManager.mode=="SUN_ACQUISITION"||modeManager.mode=="DEGRADED"
            pSun=lastVector.FSS;if isempty(pSun),pSun=lastVector.CSS;end
            if ~isempty(pSun)&&pSun.valid,torqueCmd=computeSunPointingCommand(pSun.value,config.spacecraft.referenceAxis.sunBody,omegaHat,config.aocs.sunPointing);end
        elseif modeManager.mode=="NADIR_ACQUISITION"&&~isempty(lastVector.HORIZON)&&lastVector.HORIZON.valid
            omegaRefBody=computeLVLHReferenceRateBody(EKF.qNom,rHat,vHat);
            omegaErrBody=omegaHat-omegaRefBody;
            torqueCmd=computeNadirPointingCommand(lastVector.HORIZON.value,config.spacecraft.referenceAxis.nadirBody,omegaErrBody,config.aocs.nadirPointing);
        end
        commandTorqueHist(:,k)=torqueCmd;

        if config.actuators.reactionWheels.enabled
            wheelCmd=allocateReactionWheelTorque(torqueCmd,config.actuators.reactionWheels);
            [rwState,rwTorque,rwTelem]=updateReactionWheels(config.actuators.reactionWheels,rwState,wheelCmd,dt);
        else
            rwTorque=zeros(3,1);rwTelem.powerW=0;
        end
        BBodyT=Ctrue*inst.bECI*1e-9;
        if config.actuators.magnetorquers.enabled
            [mtqState,mtqTorque,mtqTelem]=updateMagnetorquers(config.actuators.magnetorquers,mtqState,dipoleCmd,BBodyT,dt);
        else
            mtqTorque=zeros(3,1);mtqTelem.powerW=0;
        end
        actuatorTorque=rwTorque+mtqTorque;actuatorTorqueHist(:,k)=actuatorTorque;

        totalLoad=config.eps.housekeepingLoadW+sensorLoad+rwTelem.powerW+mtqTelem.powerW;
        [epsState,epsTelem]=updateSimpleEPS(config.eps,epsState,generation,totalLoad,dt);
        minSOC=min(minSOC,epsState.SOC);sumGenerationW=sumGenerationW+epsTelem.generationW;
        sumLoadW=sumLoadW+epsTelem.loadW;sumNetPowerW=sumNetPowerW+epsTelem.netPowerW;

        navRHist(:,k)=NavEKF.x(1:3);navVHist(:,k)=NavEKF.x(4:6);
        navPosErrorM(k)=norm(NavEKF.x(1:3)-inst.rECI);
        navVelErrorMS(k)=norm(NavEKF.x(4:6)-inst.vECI);
        attitudeErrorDeg(k)=rad2deg(norm(attitudeErrorVector(EKF.qNom,plantQ)));
        if k<N
            plantEnv.rECI=inst.rECI;plantEnv.bECI=inst.bECI;plantEnv.sunPosECI=inst.sunPosECI;
            plantEnv.vRelECIMS=inst.vRelECIMS;plantEnv.rhoKgM3=inst.rhoKgM3;
            plantEnv.illuminationFraction=env.illuminationFraction;
            [plantQ,plantOmega]=propagateAttitudeStep(plantQ,plantOmega,plantEnv,attParams,scParams,actuatorTorque,dt);
        end
        if verbose&&(mod(k,progressStep)==0||k==N),fprintf('   %s: %3.0f%% (%d/%d steps)\n',char(progressLabel),100*k/N,k,N);end
    end

    results.t=t;results.attitudeErrorDeg=attitudeErrorDeg;results.attitudeRMSDeg=sqrt(mean(attitudeErrorDeg.^2));
    results.attitudeFinalDeg=attitudeErrorDeg(end);results.packetCounts=packetCounts;results.packetStatusCounts=packetStatusCounts;
    results.totalPackets=totalPackets;results.validPackets=validPackets;results.invalidPackets=invalidPackets;
    results.degradedOrFaultPackets=degradedOrFaultPackets;results.meanPacketQuality=packetQualitySum/max(packetQualityCount,1);
    results.minEPSSOC=minSOC;results.meanGenerationW=sumGenerationW/N;results.meanLoadW=sumLoadW/N;results.meanNetPowerW=sumNetPowerW/N;
    results.FDIR=FDIR;results.modeManager=modeManager;results.modeHistory=modeHistory;results.finalEPS=epsState;
    results.closedLoopTruth.qTrue=plantQHist;results.closedLoopTruth.omegaTrue=plantWHist;
    results.navigation.rEstECIM=navRHist;results.navigation.vEstECIMS=navVHist;
    results.navigation.positionErrorM=navPosErrorM;results.navigation.velocityErrorMS=navVelErrorMS;
    results.navigation.positionRMSM=sqrt(mean(navPosErrorM.^2));
    results.navigation.velocityRMSMS=sqrt(mean(navVelErrorMS.^2));
    results.navigation.finalFilter=NavEKF;
    results.actuatorTorqueBodyNm=actuatorTorqueHist;results.commandTorqueBodyNm=commandTorqueHist;
    if runtimeOptions.includeSensorManager,results.sensorManager=manager;else,results.sensorManager=[];end
    results.usedSharedContext=usedSharedContext;
end

function tf=isVectorPacket(p)
    tf=~isempty(p)&&p.valid&&isfield(p,'metadata')&&isfield(p.metadata,'referenceECI')&&isnumeric(p.value)&&numel(p.value)==3;
end

function rates=enabledSensorRates(s)
    rates=[];
    if s.IMU.common.enabled, rates(end+1)=s.IMU.common.rate; end
    if s.MAG.common.enabled, rates(end+1)=s.MAG.common.rate; end
    if s.GNSS.common.enabled, rates(end+1)=s.GNSS.common.rate; end
    for k=1:numel(s.STR)
        if s.STR(k).common.enabled
            rates(end+1)=s.STR(k).common.rate; %#ok<AGROW>
        end
    end
    if s.CSS.common.enabled, rates(end+1)=s.CSS.common.rate; end
    if s.FSS.common.enabled, rates(end+1)=s.FSS.common.rate; end
    if s.Horizon.common.enabled, rates(end+1)=s.Horizon.common.rate; end
end

function [pc,psc,tp,vp,ip,df,qs,qc]=accumulatePacketStats(packets,pc,psc,tp,vp,ip,df,qs,qc)
    for i=1:numel(packets)
        p=packets{i};key=matlab.lang.makeValidName(char(p.type));if ~isfield(pc,key),pc.(key)=0;end;pc.(key)=pc.(key)+1;tp=tp+1;
        if p.valid,vp=vp+1;else,ip=ip+1;end
        if isnumeric(p.quality)&&isscalar(p.quality)&&isfinite(p.quality),qs=qs+p.quality;qc=qc+1;end
        sk=matlab.lang.makeValidName(char(upper(string(p.status))));if ~isfield(psc,sk),psc.(sk)=0;end;psc.(sk)=psc.(sk)+1;
        if isFaultOrDegradationStatus(p.status),df=df+1;end
    end
end

function tf=isFaultOrDegradationStatus(status)
    status=upper(string(status));fault=["FAILED","STUCK","BIAS_JUMP","NOISE_INCREASE","SCALE_FACTOR","INTERMITTENT","DROPOUT"];
    tf=ismember(status,fault)||startsWith(status,"DEGRADED");
end

function validateSharedContext(sharedContext,config,t,epoch)
    required={'t','epoch','truth','baseRateHz','truthRateHz','durationS','scParams','attParams'};
    for k=1:numel(required),if ~isfield(sharedContext,required{k}),error('GIDEON:SharedContext','Shared context is missing field %s.',required{k});end,end
    if numel(sharedContext.t)~=numel(t)||max(abs(sharedContext.t(:)-t(:)))>1e-9,error('GIDEON:SharedContext','Shared context time grid does not match the requested scenario.');end
    if sharedContext.epoch~=epoch,error('GIDEON:SharedContext','Shared context epoch does not match the requested scenario.');end
    if abs(sharedContext.baseRateHz-config.simulation.baseRateHz)>eps||abs(sharedContext.truthRateHz-config.simulation.truthRateHz)>eps,error('GIDEON:SharedContext','Shared context rate configuration does not match the scenario.');end
    if isfield(sharedContext,'spacecraftConfig')&&~isequaln(sharedContext.spacecraftConfig,config.spacecraft),error('GIDEON:SharedContext','Shared context spacecraft plant differs from requested configuration.');end
end
