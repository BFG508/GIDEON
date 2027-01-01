function results = runMonteCarloConsistency(nRuns, tTotal, saveFlag, progressFlag, options)
%==========================================================================
% runMonteCarloConsistency - Multi-realization ANEES/ANIS validation of the
%                            attitude and navigation filters.
%
% Inputs:
%   nRuns        - Number of independent realizations; default = 20
%   tTotal      - Duration of each realization [s]; default = 120
%   saveFlag     - Save the summary figure; default = true
%   progressFlag - Print progress; default = true
%   options      - Optional struct:
%       .useParallel       - true/false/"auto" (default "auto")
%       .parallelThreshold - Minimum runs before auto parallelization (4)
%       .startPool         - Start a pool automatically when useful (true)
%
% Outputs:
%   results - ANEES/ANIS histories, confidence bounds, run-level statistics,
%             execution-mode metadata, and elapsed time.
%
% Precision/reproducibility:
%   - The physical truth, propagated Hipparcos catalog, Body-frame magnetic
%     truth, and sampling masks are constructed once and shared by all runs.
%   - Every realization owns a deterministic seed (10000+run), so serial and
%     parallel execution evaluate the same Monte Carlo population.
%   - Parallelism changes execution order only; it does not reduce sample
%     count, truth rate, filter rate, model fidelity, or double precision.
%==========================================================================

    if nargin<1 || isempty(nRuns), nRuns=20; end
    if nargin<2 || isempty(tTotal), tTotal=120; end
    if nargin<3 || isempty(saveFlag), saveFlag=true; end
    if nargin<4 || isempty(progressFlag), progressFlag=true; end
    if nargin<5 || isempty(options), options=struct(); end
    options=normalizeOptions(options);

    cfg=setupGideon(1000,progressFlag);
    baseConfig=createDefaultGideonConfig(1000);

    % Fixed physical scenario for all independent hardware/noise realizations.
    rng(baseConfig.simulation.hardwareSeed,'twister');
    baseIMU=initializeIMU();
    baseGNSS=initializeGNSS();
    epoch=datetime(2026,1,1,0,0,0,'TimeZone','UTC');
    t=0:baseIMU.dt:tTotal;
    N=numel(t);
    rng(baseConfig.simulation.truthSeed,'twister');
    orbitalElems=initializeOrbit(epoch,baseConfig.orbit);
    [scParams,attParams]=initializeSpacecraft(baseConfig.spacecraft);
    truth=generateGroundTruth(t,epoch,orbitalElems,scParams,attParams,cfg.truthRate);

    % Reuse deterministic geometry/catalog work across every realization.
    baseSTR=initializeSTR(2);
    catalog=loadHipparcosStellarCatalog(baseSTR(1).magnitudeLimit);
    catalog=propagateHipparcosCatalog(catalog,epoch);
    strMask=sensorSampleMask(t,1/baseSTR(1).rate);
    BBody=rotateVectorsByQuaternion(truth.qTrue,truth.bECI,"R2B");

    gnssUpdateIdx=find(sensorSampleMask(t,baseGNSS.dt));
    gnssUpdateIdx=gnssUpdateIdx(gnssUpdateIdx>1);
    gnssUpdateTimes=t(gnssUpdateIdx);

    attCoreNEES=nan(nRuns,N);
    attFullNEES=nan(nRuns,N);
    navNEES=nan(nRuns,N);
    gnssNIS=nan(nRuns,numel(gnssUpdateIdx));
    runElapsed=zeros(nRuns,1);

    [useParallel,poolInfo]=resolveParallel(options,nRuns);
    campaignTimer=tic;

    if useParallel
        if progressFlag
            fprintf('\n[Consistency MC] Parallel mode: %d workers, %d deterministic runs.\n', ...
                    poolInfo.workers,nRuns);
        end
        parfor run=1:nRuns
            runTimer=tic;
            [attCoreRow,attFullRow,navRow,nisRow]=runConsistencyRealization( ...
                run,t,truth,BBody,catalog,strMask,gnssUpdateIdx,baseSTR,false);
            attCoreNEES(run,:)=attCoreRow;
            attFullNEES(run,:)=attFullRow;
            navNEES(run,:)=navRow;
            gnssNIS(run,:)=nisRow;
            runElapsed(run)=toc(runTimer);
        end
    else
        for run=1:nRuns
            runTimer=tic;
            if progressFlag
                fprintf('\n[Consistency MC] Run %d/%d START\n',run,nRuns);
            end
            [attCoreNEES(run,:),attFullNEES(run,:),navNEES(run,:),gnssNIS(run,:)]=runConsistencyRealization( ...
                run,t,truth,BBody,catalog,strMask,gnssUpdateIdx,baseSTR,progressFlag);
            runElapsed(run)=toc(runTimer);
            if progressFlag
                fprintf('[Consistency MC] Run %d/%d PASS (%.2f s)\n',run,nRuns,runElapsed(run));
            end
        end
    end

    results.t=t;
    results.gnssTime=gnssUpdateTimes;
    results.attCoreANEES=mean(attCoreNEES,1,'omitnan');
    results.attFullANEES=mean(attFullNEES,1,'omitnan');
    results.navANEES=mean(navNEES,1,'omitnan');
    results.gnssANIS=mean(gnssNIS,1,'omitnan');
    results.att95=chiSquareInterval(0.05,9,nRuns);
    results.attFull95=chiSquareInterval(0.05,12,nRuns);
    results.nav95=chiSquareInterval(0.05,18,nRuns);
    results.gnss95=chiSquareInterval(0.05,6,nRuns);
    results.nRuns=nRuns;
    results.hardwareSeeds=(10001:10000+nRuns).';
    results.measurementSeeds=(110001:110000+nRuns).';
    results.runElapsedS=runElapsed;
    results.totalElapsedS=toc(campaignTimer);
    results.parallelUsed=useParallel;
    results.parallelWorkers=poolInfo.workers;
    results.attRunMean=mean(attCoreNEES,2,'omitnan');
    results.attFullRunMean=mean(attFullNEES,2,'omitnan');
    results.navRunMean=mean(navNEES,2,'omitnan');
    results.gnssRunMean=mean(gnssNIS,2,'omitnan');
    results.attInside95Fraction=mean(results.attCoreANEES>=results.att95(1) & results.attCoreANEES<=results.att95(2),'omitnan');
    fullMask=isfinite(results.attFullANEES);
    results.attFullInside95Fraction=mean(results.attFullANEES(fullMask)>=results.attFull95(1) & results.attFullANEES(fullMask)<=results.attFull95(2),'omitnan');
    results.navInside95Fraction=mean(results.navANEES>=results.nav95(1) & results.navANEES<=results.nav95(2),'omitnan');
    results.gnssInside95Fraction=mean(results.gnssANIS>=results.gnss95(1) & results.gnssANIS<=results.gnss95(2),'omitnan');

    fprintf('\n=== Monte Carlo consistency summary ===\n');
    fprintf('MEKF core ANEES time-average: %.3f (expected 9)\n',mean(results.attCoreANEES,'omitnan'));
    fprintf('MEKF full MAG-epoch ANEES time-average: %.3f (expected 12)\n',mean(results.attFullANEES,'omitnan'));
    fprintf('PV-EKF ANEES time-average: %.3f (expected 18)\n',mean(results.navANEES,'omitnan'));
    fprintf('GNSS ANIS time-average: %.3f (expected 6), per-update 95%% interval [%.3f, %.3f]\n', ...
            mean(results.gnssANIS,'omitnan'),results.gnss95(1),results.gnss95(2));
    fprintf('ANEES/ANIS samples inside 95%% bounds: attitude-core %.1f%% | attitude-full %.1f%% | navigation %.1f%% | GNSS %.1f%%\n', ...
            100*results.attInside95Fraction,100*results.attFullInside95Fraction,100*results.navInside95Fraction,100*results.gnssInside95Fraction);
    fprintf('Execution: %s | workers: %d | elapsed: %.2f s\n', ...
            ternary(useParallel,'parallel','serial'),poolInfo.workers,results.totalElapsedS);

    if saveFlag
        figDir=fullfile(gideonRoot(),'figures','Validation');
        if ~exist(figDir,'dir'), mkdir(figDir); end
        f=figure('Name','Monte Carlo consistency','Color','w');
        subplot(4,1,1); hold on; grid on;
        plot(t,results.attCoreANEES,'LineWidth',1);
        yline(9,'--'); yline(results.att95(1),':'); yline(results.att95(2),':');
        ylabel('Attitude ANEES');
        title(sprintf('%d-run Monte Carlo consistency',nRuns));

        subplot(4,1,2); hold on; grid on;
        plot(t,results.attFullANEES,'LineWidth',1);
        yline(12,'--'); yline(results.attFull95(1),':'); yline(results.attFull95(2),':');
        ylabel('Attitude full ANEES');

        subplot(4,1,3); hold on; grid on;
        plot(t,results.navANEES,'LineWidth',1);
        yline(18,'--'); yline(results.nav95(1),':'); yline(results.nav95(2),':');
        ylabel('Navigation ANEES');

        subplot(4,1,4); hold on; grid on;
        plot(gnssUpdateTimes,results.gnssANIS,'LineWidth',1);
        yline(6,'--'); yline(results.gnss95(1),':'); yline(results.gnss95(2),':');
        ylabel('GNSS ANIS'); xlabel('Time [s]');
        saveFigure(f,figDir,'montecarloFig1AneesAnis');
    end
end

function [attCoreRow,attFullRow,navRow,nisRow]=runConsistencyRealization(run,t,truth,BBody,catalog,strMask,gnssUpdateIdx,baseSTR,progressFlag)
    hardwareSeed=10000+run;
    measurementSeed=110000+run;
    rng(hardwareSeed,'twister');
    IMU=initializeIMU();
    GNSS=initializeGNSS();
    MAG=initializeMAG();
    nSTR=2;
    STR=initializeSTR(nSTR);
    rng(measurementSeed,'twister');
    if abs(STR(1).magnitudeLimit-baseSTR(1).magnitudeLimit)>eps || ...
       abs(STR(1).rate-baseSTR(1).rate)>eps
        error('GIDEON:MonteCarloInvariant', ...
              'STR magnitude limit/rate changed across consistency realizations.');
    end

    N=numel(t);
    attCoreRow=nan(1,N);
    attFullRow=nan(1,N);
    navRow=nan(1,N);
    nisRow=nan(1,numel(gnssUpdateIdx));
    nisMap=zeros(1,N);
    nisMap(gnssUpdateIdx)=1:numel(gnssUpdateIdx);

    imu=generateIMUMeasurements(t,truth.omegaMeanInterval,truth.forceTrueBody,IMU);
    mag=generateMAGMeasurements(t,BBody,MAG);
    gnss=generateGNSSMeasurements(t,truth.rECI,truth.vECI,truth.qTrue,truth.omegaTrue,GNSS);

    A=initializeEKFAttitude(IMU,MAG,STR);
    ctx.rECI=truth.rECI(:,1);ctx.earthLimbExclusionDeg=STR(1).earthLimbExclusionDeg;
    m0=generateSTRMeasurements(STR,nSTR,catalog,quat2dcm(truth.qTrue(:,1)),truth.omegaTrue(:,1),false,ctx);
    if sum([m0.nStars])>=2
        [A.qNom,~,~]=solveTRIADAttitude(m0,nSTR);
    end

    Nf=initializeEKFNavigation(IMU,GNSS);
    qh=A.qNom;
    wh=imu.gyro.omegaBodyCalibrated(:,1)-A.x(4:6)-A.x(7:9);
    Cbi=quat2dcm(qh)';
    Nf.x(1:3)=gnss.rECI(:,1)-Cbi*GNSS.leverArm;
    Nf.x(4:6)=gnss.vECI(:,1)-Cbi*cross(wh,GNSS.leverArm);
    Nf=resetNavAttitudeConsider(Nf,A.P(1:3,1:3));

    eaFull=computeMEKFErrorState(A.qNom,A.x,truth.qTrue(:,1), ...
        imu.gyro.biasRWCalibrated(:,1),imu.gyro.biasGMCalibrated(:,1),mag.biasDynCalibrated(:,1));
    en=[Nf.x(1:3)-truth.rECI(:,1); ...
        Nf.x(4:6)-truth.vECI(:,1); ...
        Nf.x(7:9)-imu.accel.biasRWCalibrated(:,1); ...
        Nf.x(10:12)-imu.accel.biasGMCalibrated(:,1); ...
        Nf.x(13:15)-gnss.posBiasDyn(:,1); ...
        Nf.x(16:18)-gnss.velBiasDyn(:,1)];
    attCoreRow(1)=computeNEES(eaFull(1:9),A.P(1:9,1:9));
    if mag.valid(1),attFullRow(1)=computeNEES(eaFull,A.P);end
    navRow(1)=computeNEES(en,Nf.P);

    progressStep=max(1,round(N/4));
    for k=2:N
        qStart=A.qNom;
        biasStart=A.x(4:6)+A.x(7:9);
        omegaCorr=imu.gyro.omegaBodyCalibrated(:,k)-biasStart;
        qMid=quatint(qStart,omegaCorr,0.5*IMU.dt);
        A=predictEKFAttitude(A,imu.gyro.omegaBodyCalibrated(:,k),IMU.dt);
        Nf=predictEKFNavigation(Nf,imu.accel.forceBodyCalibrated(:,k),qMid,IMU.dt,GNSS,A.P(1:3,1:3));

        attitudeCorrected=false;
        if mag.valid(k)
            BRefEst=simulateGeomagneticField(0,Nf.x(1:3),truth.epoch+seconds(t(k)));
            A=updateMAG(A,mag.BCal(:,k),BRefEst);
            attitudeCorrected=true;
        end
        if strMask(k)
            ctx.rECI=truth.rECI(:,k);
            ms=generateSTRMeasurements(STR,nSTR,catalog,quat2dcm(truth.qTrue(:,k)),truth.omegaTrue(:,k),false,ctx);
            if sum([ms.nStars])>=1
                A=updateSTR(A,ms,nSTR);
                attitudeCorrected=true;
            end
        end
        if attitudeCorrected
            Nf=resetNavAttitudeConsider(Nf,A.P(1:3,1:3));
        end

        qh=A.qNom;
        wh=imu.gyro.omegaBodyCalibrated(:,k)-A.x(4:6)-A.x(7:9);
        if gnss.valid(k)
            [Nf,st]=updateGNSS(Nf,gnss.rECI(:,k),gnss.vECI(:,k),GNSS.leverArm,qh,wh, ...
                A.P(1:3,1:3),estimateGyroRateCovariance(IMU,A,IMU.dt));
            j=nisMap(k);if j>0,nisRow(j)=st.NIS;end
        end

        eaFull=computeMEKFErrorState(A.qNom,A.x,truth.qTrue(:,k), ...
            imu.gyro.biasRWCalibrated(:,k),imu.gyro.biasGMCalibrated(:,k),mag.biasDynCalibrated(:,k));
        en=[Nf.x(1:3)-truth.rECI(:,k); ...
            Nf.x(4:6)-truth.vECI(:,k); ...
            Nf.x(7:9)-imu.accel.biasRWCalibrated(:,k); ...
            Nf.x(10:12)-imu.accel.biasGMCalibrated(:,k); ...
            Nf.x(13:15)-gnss.posBiasDyn(:,k); ...
            Nf.x(16:18)-gnss.velBiasDyn(:,k)];
        attCoreRow(k)=computeNEES(eaFull(1:9),A.P(1:9,1:9));
        if mag.valid(k),attFullRow(k)=computeNEES(eaFull,A.P);end
        navRow(k)=computeNEES(en,Nf.P);

        if progressFlag&&(mod(k,progressStep)==0||k==N)
            fprintf('  Run %d: %3.0f%% (%d/%d filter steps)\n',run,100*k/N,k,N);
        end
    end
end

function options=normalizeOptions(options)
    if ~isfield(options,'useParallel'), options.useParallel="auto"; end
    if ~isfield(options,'parallelThreshold'), options.parallelThreshold=4; end
    if ~isfield(options,'startPool'), options.startPool=true; end
end

function [useParallel,info]=resolveParallel(options,nRuns)
    info.workers=1;
    requested=options.useParallel;
    if islogical(requested)
        want=requested;
    else
        requested=lower(string(requested));
        if requested=="auto"
            want=nRuns>=options.parallelThreshold;
        elseif requested=="true" || requested=="on"
            want=true;
        else
            want=false;
        end
    end
    if ~want, useParallel=false; return; end

    try
        available=license('test','Distrib_Computing_Toolbox') && ~isempty(ver('parallel'));
    catch
        available=false;
    end
    if ~available
        useParallel=false;
        return;
    end

    try
        pool=gcp('nocreate');
        if isempty(pool) && options.startPool
            pool=parpool;
        end
        if isempty(pool)
            useParallel=false;
        else
            useParallel=true;
            info.workers=pool.NumWorkers;
        end
    catch ME
        warning('GIDEON:ParallelFallback', ...
                'Parallel pool unavailable (%s). Falling back to deterministic serial execution.',ME.message);
        useParallel=false;
        info.workers=1;
    end
end

function out=ternary(condition,a,b)
    if condition, out=a; else, out=b; end
end
