function summary = runSensorResilienceMonteCarlo(nRuns, scenarioNames, progressFlag, options)
%==========================================================================
% runSensorResilienceMonteCarlo - Paired, reproducible resilience Monte Carlo
%                                 for nominal and degraded sensor scenarios.
%
% Inputs:
%   nRuns         - Random realizations per scenario; default = 10
%   scenarioNames - Scenario identifiers; optional
%   progressFlag  - Print progress; default = true
%   options       - Optional struct:
%       .useParallel       - true/false/"auto" (default "auto")
%       .parallelThreshold - Runs required before auto parallelization (4)
%       .startPool         - Start a pool automatically when useful (true)
%       .pairedSeeds       - Reuse run seeds across scenarios (true)
%       .baseSeed          - Paired hardware seed base (1000)
%       .campaignDurationS- Common engineering campaign duration (180)
%
% Outputs:
%   summary - Per-scenario metrics, paired nominal deltas, confidence bounds,
%             timing, execution mode, and scenario-effect diagnostics.
%
% Precision/reproducibility design:
%   - Truth remains generated at the configured 20 Hz truth rate and the
%     architecture remains integrated at its configured 120 Hz base rate.
%   - All calculations remain double precision.
%   - Parallel execution only reorders independent runs. Each run owns an
%     explicit deterministic hardware/measurement seed, so serial and parallel
%     modes sample the same Monte Carlo population.
%   - With pairedSeeds=true, run i in every scenario uses the same baseline
%     hardware and measurement seeds. This common-random-number design reduces
%     variance in scenario-minus-nominal comparisons. Once a fault changes the
%     execution path, later RNG consumption can diverge; the common seed still
%     preserves the strongest practical pairing without changing sensor models.
%==========================================================================

    if nargin<1||isempty(nRuns),nRuns=10;end
    if nargin<2||isempty(scenarioNames)
        scenarioNames=["nominal","aging","dropout","bias_drift","degraded_accuracy","reconfiguration"];
    end
    if nargin<3||isempty(progressFlag),progressFlag=true;end
    if nargin<4||isempty(options),options=struct();end
    options=normalizeOptions(options);

    scenarioNames=string(scenarioNames);
    campaignTimer=tic;

    % Build the physical truth/catalog once. No fidelity reduction is applied.
    cacheConfig=nominalLEO(4242);
    cacheConfig.simulation.durationS=options.campaignDurationS;
    sharedContext=prepareModularScenarioCache(cacheConfig,424242,progressFlag);

    [useParallel,poolInfo]=resolveParallel(options,nRuns);

    summary=struct();
    summary.metadata.nRuns=nRuns;
    summary.metadata.scenarioNames=scenarioNames;
    summary.metadata.sharedTruth=true;
    summary.metadata.truthSeed=sharedContext.truthSeed;
    summary.metadata.sharedContextPreparationS=sharedContext.elapsedS;
    summary.metadata.pairedRandomization=logical(options.pairedSeeds);
    summary.metadata.baseSeed=options.baseSeed;
    summary.metadata.campaignDurationS=options.campaignDurationS;
    summary.metadata.parallelUsed=useParallel;
    summary.metadata.parallelWorkers=poolInfo.workers;
    summary.metadata.truthRateHz=sharedContext.truthRateHz;
    summary.metadata.baseRateHz=sharedContext.baseRateHz;

    columns=["attitudeRMSDeg","attitudeFinalDeg","finalSOC","FDIREvents","modeTransitions", ...
             "attitudeP95Deg","attitudeMaxDeg","minSOC","meanLoadW","meanGenerationW", ...
             "invalidPackets","degradedOrFaultPackets"];

    nScenarios=numel(scenarioNames);
    for sidx=1:nScenarios
        name=scenarioNames(sidx);
        scenarioTimer=tic;
        data=zeros(nRuns,numel(columns));
        runElapsed=zeros(nRuns,1);
        effectDetected=false(nRuns,1);
        runSeeds=zeros(nRuns,1);

        if progressFlag
            fprintf('\n============================================================\n');
            fprintf(' Scenario %d/%d: %s\n',sidx,nScenarios,upper(char(name)));
            fprintf('============================================================\n');
            if useParallel
                fprintf(' Parallel mode: %d workers | %d deterministic runs\n',poolInfo.workers,nRuns);
            end
        end

        pairedSeeds=options.pairedSeeds;baseSeed=options.baseSeed;
        if useParallel
            parfor run=1:nRuns
                if pairedSeeds
                    seed=baseSeed+run;
                else
                    seed=1000*sidx+run;
                end
                runTimer=tic;
                config=configureResilienceScenario(name,seed,sharedContext.durationS); %#ok<PFBNS> every worker needs the full context
                r=runModularSensorScenario(config,false,sharedContext,"",struct('setupVerbose',false,'storeModeHistory',false,'includeSensorManager',false));
                data(run,:)=compactMetrics(r);
                effectDetected(run)=detectScenarioEffect(name,r);
                runSeeds(run)=seed;
                runElapsed(run)=toc(runTimer);
            end
        else
            for run=1:nRuns
                runTimer=tic;
                if options.pairedSeeds
                    seed=options.baseSeed+run;
                else
                    seed=1000*sidx+run;
                end
                runSeeds(run)=seed;
                config=configureResilienceScenario(name,seed,sharedContext.durationS);

                if progressFlag
                    fprintf('[Scenario %d/%d: %s] Run %d/%d START (seed %d)\n', ...
                        sidx,nScenarios,char(name),run,nRuns,seed);
                end

                label=sprintf('%s run %d/%d',char(name),run,nRuns);
                r=runModularSensorScenario(config,progressFlag,sharedContext,label,struct('setupVerbose',false,'storeModeHistory',false,'includeSensorManager',false));
                data(run,:)=compactMetrics(r);
                effectDetected(run)=detectScenarioEffect(name,r);
                runElapsed(run)=toc(runTimer);

                if progressFlag
                    fprintf('[Scenario %d/%d: %s] Run %d/%d PASS (%.2f s) | RMS %.4f deg | P95 %.4f deg | SOC %.6f\n', ...
                        sidx,nScenarios,char(name),run,nRuns,runElapsed(run), ...
                        data(run,1),data(run,6),data(run,3));
                end
            end
        end

        key=matlab.lang.makeValidName(char(name));
        summary.(key).columns=columns;
        summary.(key).runs=data;
        summary.(key).mean=mean(data,1);
        summary.(key).std=std(data,0,1);
        summary.(key).mean95=meanConfidenceInterval(data,0.95);
        summary.(key).runElapsedS=runElapsed;
        summary.(key).runSeeds=runSeeds;
        summary.(key).scenarioEffectDetected=effectDetected;
        summary.(key).scenarioEffectDetectionFraction=mean(effectDetected);
        summary.(key).elapsedS=toc(scenarioTimer);

        if lower(name)~="nominal" && ~any(effectDetected)
            error('GIDEON:ScenarioNotExercised', ...
                  'Scenario %s produced no degraded/fault packets in any run.',name);
        end

        if progressFlag
            fprintf(' Scenario %s COMPLETE: %.2f s | mean RMS %.4f deg | mean P95 %.4f deg | mean SOC %.6f\n', ...
                upper(char(name)),summary.(key).elapsedS, ...
                summary.(key).mean(1),summary.(key).mean(6),summary.(key).mean(3));
        end
    end

    % Paired scenario-minus-nominal statistics. This is the preferred way to
    % determine whether a degradation meaningfully changes estimator accuracy.
    nominalKey=matlab.lang.makeValidName('nominal');
    if options.pairedSeeds && isfield(summary,nominalKey)
        nominalRuns=summary.(nominalKey).runs;
        for sidx=1:nScenarios
            name=scenarioNames(sidx);
            if lower(name)=="nominal",continue;end
            key=matlab.lang.makeValidName(char(name));
            if size(summary.(key).runs,1)~=size(nominalRuns,1),continue;end
            delta=summary.(key).runs-nominalRuns;
            comparison.deltaColumns=columns;
            comparison.deltaRuns=delta;
            comparison.meanDelta=mean(delta,1);
            comparison.stdDelta=std(delta,0,1);
            comparison.meanDelta95=meanConfidenceInterval(delta,0.95);
            comparison.fractionHigherRMS=mean(delta(:,1)>0);
            comparison.fractionHigherP95=mean(delta(:,6)>0);
            summary.(key).pairedVsNominal=comparison;
        end
    end

    summary.metadata.totalElapsedS=toc(campaignTimer);
    if progressFlag
        fprintf('\n============================================================\n');
        fprintf(' Sensor resilience Monte Carlo complete\n');
        fprintf(' Scenarios: %d | Runs/scenario: %d | Total runs: %d\n', ...
            nScenarios,nRuns,nScenarios*nRuns);
        fprintf(' Shared physical truth: YES | Paired seeds: %s\n',ternary(options.pairedSeeds,'YES','NO'));
        fprintf(' Execution: %s | workers: %d\n',ternary(useParallel,'parallel','serial'),poolInfo.workers);
        fprintf(' Truth/base rates: %.1f / %.1f Hz (unchanged)\n',sharedContext.truthRateHz,sharedContext.baseRateHz);
        fprintf(' Total elapsed time: %.2f s\n',summary.metadata.totalElapsedS);
        fprintf('============================================================\n');
    end
end

function row=compactMetrics(r)
    err=r.attitudeErrorDeg(:);
    row=[r.attitudeRMSDeg, r.attitudeFinalDeg, r.finalEPS.SOC, ...
         numel(r.FDIR.events), numel(r.modeManager.transitions), ...
         percentileNoToolbox(err,0.95), max(err), r.minEPSSOC, ...
         r.meanLoadW, r.meanGenerationW, r.invalidPackets, r.degradedOrFaultPackets];
end

function detected=detectScenarioEffect(name,r)
    name=lower(string(name));
    if name=="nominal"
        detected=true;
    else
        detected=r.degradedOrFaultPackets>0;
    end
end

function value=percentileNoToolbox(x,p)
    x=sort(x(isfinite(x)));
    if isempty(x),value=NaN;return;end
    if isscalar(x),value=x;return;end
    position=1+(numel(x)-1)*p;
    lo=floor(position);hi=ceil(position);
    if lo==hi
        value=x(lo);
    else
        value=x(lo)+(position-lo)*(x(hi)-x(lo));
    end
end

function ci=meanConfidenceInterval(data,confidence)
    n=size(data,1);
    mu=mean(data,1,'omitnan');
    sd=std(data,0,1,'omitnan');
    if n<=1
        ci=[mu;mu];
        return;
    end
    alpha=1-confidence;
    if exist('tinv','file')==2
        critical=tinv(1-alpha/2,n-1);
    else
        critical=sqrt(2)*erfinv(confidence);
    end
    half=critical*sd/sqrt(n);
    ci=[mu-half;mu+half];
end

function options=normalizeOptions(options)
    if ~isfield(options,'useParallel'),options.useParallel="auto";end
    if ~isfield(options,'parallelThreshold'),options.parallelThreshold=4;end
    if ~isfield(options,'startPool'),options.startPool=true;end
    if ~isfield(options,'pairedSeeds'),options.pairedSeeds=true;end
    if ~isfield(options,'baseSeed'),options.baseSeed=1000;end
    if ~isfield(options,'campaignDurationS'),options.campaignDurationS=180;end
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
        elseif requested=="true"||requested=="on"
            want=true;
        else
            want=false;
        end
    end
    if ~want,useParallel=false;return;end

    try
        available=license('test','Distrib_Computing_Toolbox')&&~isempty(ver('parallel'));
    catch
        available=false;
    end
    if ~available,useParallel=false;return;end

    try
        pool=gcp('nocreate');
        if isempty(pool)&&options.startPool,pool=parpool;end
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
    end
end

function out=ternary(condition,a,b)
    if condition,out=a;else,out=b;end
end
