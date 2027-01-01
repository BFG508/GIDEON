function tests = testProjectIntegrity
%==========================================================================
% testProjectIntegrity - Define static regression tests for integration
%                        defects identified during repository verification.
%
% Inputs:
%   None
%
% Outputs:
%   tests - MATLAB function-based test suite
%
% Coverage:
%   - Navigation filter does not consume true attitude/rate oracle inputs
%   - Repository paths do not depend on pwd or Windows-only separators
%   - Legacy arbitrary EKF noise-inflation constants do not reappear
%   - IGRF altitude is supplied in meters
%   - Post-2025 geomagnetic epochs remain portable without native IGRF-14
%   - Star-tracker inverse-variance weights are not normalized per tracker
%   - Primary MATLAB function names match their file names
%   - Aerospace Toolbox datetime boundaries use UTC-compatible wrappers
%   - Figure formats and raster DPI remain centrally configurable
%   - Monte Carlo campaigns expose progress and shared invariant caches
%==========================================================================

    tests=functiontests(localfunctions);
end

function setupOnce(testCase)
    cfg=setupGideon(1);
    testCase.TestData.root=cfg.root;
end

function testNavigationHasNoOracleInputs(testCase)
    s=fileread(fullfile(testCase.TestData.root,'mainEKFNavigation.m'));
    verifyEmpty(testCase,regexp(s,'predictEKFNavigation\([^\n]*qTrue','once'));
    verifyEmpty(testCase,regexp(s,'updateGNSS\([^\n]*qTrue','once'));
end

function testNoWorkingDirectoryPaths(testCase)
    files=[dir(fullfile(testCase.TestData.root,'*.m')); ...
           dir(fullfile(testCase.TestData.root,'**','*.m'))];
    [~,uniqueIdx]=unique(fullfile({files.folder},{files.name}),'stable');
    files=files(uniqueIdx);

    % Assemble forbidden legacy patterns dynamically so this regression test
    % does not trigger on its own source text while scanning every .m file.
    pwdPattern=['fullfile(' 'pwd'];
    legacyBlueMarblePattern=['data' char(92) 'blueMarble'];
    for k=1:numel(files)
        s=fileread(fullfile(files(k).folder,files(k).name));
        verifyFalse(testCase,contains(s,pwdPattern),files(k).name);
        verifyFalse(testCase,contains(s,legacyBlueMarblePattern),files(k).name);
    end
end

function testRepositoryUsesLowercaseDirectoryContract(testCase)
    root=testCase.TestData.root;
    required=["functions","config","data","tests","references","figures","scenarios"];
    % Build the historical names without embedding path-like mixed-case
    % literals that repository-wide path scans could mistake for live paths.
    legacy=["F"+"unctions","C"+"onfiguration","D"+"ata","T"+"ests", ...
            "D"+"ocumentation","F"+"igures","S"+"cenarios"];
    listing=dir(root);
    directoryNames=string({listing([listing.isdir]).name});
    for k=1:numel(required)
        verifyTrue(testCase,any(directoryNames==required(k)), ...
                   sprintf('Missing lowercase repository directory: %s',required(k)));
    end
    for k=1:numel(legacy)
        verifyFalse(testCase,any(directoryNames==legacy(k)), ...
                    sprintf('Legacy mixed-case directory must not exist: %s',legacy(k)));
    end
end

function testNoLegacyFilterInflation(testCase)
    a=fileread(fullfile(testCase.TestData.root,'functions','control','initializeEKFAttitude.m'));
    n=fileread(fullfile(testCase.TestData.root,'functions','control','initializeEKFNavigation.m'));
    verifyFalse(testCase,contains(a,'1e4'));
    verifyFalse(testCase,contains(a,'2e8'));
    verifyFalse(testCase,contains(n,'tuningFactor'));
end


function testGeomagneticAltitudeUsesMeters(testCase)
    root=testCase.TestData.root;
    s=fileread(fullfile(root,'functions','orbital','simulateGeomagneticField.m'));
    p=fileread(fullfile(root,'functions','environment','evaluateIGRF14.m'));
    verifyTrue(testCase,contains(s,'evaluateIGRF14(altM'));
    verifyFalse(testCase,contains(s,'altKm'));
    verifyFalse(testCase,contains(p,'altKm'));
end

function testSTRWeightsAreGloballyNormalizable(testCase)
    s=fileread(fullfile(testCase.TestData.root,'functions','sensors','STR','generateSTRMeasurements.m'));
    verifyFalse(testCase,contains(s,'invVarWeights = invVarWeights / sum(invVarWeights)'));
end

function testPrimaryFunctionsMatchFileNames(testCase)
    files=[dir(fullfile(testCase.TestData.root,'*.m')); ...
           dir(fullfile(testCase.TestData.root,'**','*.m'))];
    [~,uniqueIdx]=unique(fullfile({files.folder},{files.name}),'stable');
    files=files(uniqueIdx);
    for k=1:numel(files)
        path=fullfile(files(k).folder,files(k).name);
        s=fileread(path);
        tok=regexp(s,'^\s*function\s+(?:\[[^\]]+\]|\w+)\s*=\s*(\w+)(?:\s*\(|\s*$)|^\s*function\s+(\w+)(?:\s*\(|\s*$)','tokens','once','lineanchors');
        if isempty(tok),continue;end
        fn=tok{find(~cellfun(@isempty,tok),1)};
        [~,base]=fileparts(files(k).name);
        verifyEqual(testCase,fn,base,sprintf('Primary function mismatch in %s',path));
    end
end

function testStandaloneSensorMainsAndRunnerExist(testCase)
    root=testCase.TestData.root;
    expected={'mainCSS.m','mainFSS.m','mainHSNS.m','mainRunAll.m'};
    for k=1:numel(expected)
        verifyEqual(testCase,exist(fullfile(root,expected{k}),'file'),2, ...
                    sprintf('Missing executable entry point: %s',expected{k}));
    end

    runner=fileread(fullfile(root,'mainRunAll.m'));
    verifyTrue(testCase,contains(runner,"mainCSS"));
    verifyTrue(testCase,contains(runner,"mainFSS"));
    verifyTrue(testCase,contains(runner,"mainHSNS"));
    verifyTrue(testCase,contains(runner,"mainMonteCarloConsistency"));
    verifyTrue(testCase,contains(runner,"mainSensorResilienceMonteCarlo"));
    verifyTrue(testCase,contains(runner,"evalin('base'"));
end

function testAerospaceDatetimeBoundaries(testCase)
    root=testCase.TestData.root;
    % Only files that call Aerospace Toolbox routines with datetime inputs
    % are required to cross the explicit UTC compatibility boundary.
    files={fullfile(root,'functions','orbital','simulateGeomagneticField.m'), ...
           fullfile(root,'functions','orbital','computeOrbitAccelerations.m'), ...
           fullfile(root,'functions','orbital','eci2llaHistory.m')};
    for k=1:numel(files)
        s=fileread(files{k});
        verifyTrue(testCase,contains(s,'utcDatetimeForToolbox'),files{k});
    end

    geomag=fileread(files{1});
    geomagCompact=regexprep(geomag,'\s+','');
    verifyTrue(testCase,contains(geomagCompact,'decyear(dates)'));
    verifyTrue(testCase,contains(geomagCompact,'dates=utcDatetimeForToolbox'));

    orbit=fileread(files{2});
    orbitCompact=regexprep(orbit,'\s+','');
    verifyTrue(testCase,contains(orbitCompact,'currentTime=utcDatetimeForToolbox'));
end


function testMonteCarloProgressAndSharedCaching(testCase)
    root=testCase.TestData.root;
    resilience=fileread(fullfile(root,'functions','validation','runSensorResilienceMonteCarlo.m'));
    modular=fileread(fullfile(root,'functions','validation','runModularSensorScenario.m'));
    consistency=fileread(fullfile(root,'functions','validation','runMonteCarloConsistency.m'));

    verifyTrue(testCase,contains(resilience,'prepareModularScenarioCache'));
    verifyTrue(testCase,contains(resilience,'Run %d/%d START'));
    verifyTrue(testCase,contains(resilience,'Run %d/%d PASS'));
    verifyTrue(testCase,contains(resilience,'sharedTruth=true'));
    verifyTrue(testCase,contains(modular,'sharedContext'));
    verifyTrue(testCase,contains(modular,'100*k/N'));
    consistencyCompact=regexprep(consistency,'\s+','');
    verifyTrue(testCase,contains(consistencyCompact,'baseSTR=initializeSTR(2)'));
    % BBody is now precomputed once from the shared physical truth instead of
    % allocated as zeros and recomputed inside every Monte Carlo realization.
    verifyTrue(testCase,contains(consistencyCompact, ...
        'BBody=rotateVectorsByQuaternion(truth.qTrue,truth.bECI,"R2B")'));
    verifyTrue(testCase,contains(consistencyCompact,'truth,BBody,catalog'));
    verifyTrue(testCase,contains(consistency,'Run %d/%d PASS'));

    cacheFile=fullfile(root,'functions','validation','prepareModularScenarioCache.m');
    verifyEqual(testCase,exist(cacheFile,'file'),2);
end

function testFigureExportConfiguration(testCase)
    root=testCase.TestData.root;
    simulation=defaultSimulationConfig();

    verifyTrue(testCase,isfield(simulation,'plotting'));
    verifyTrue(testCase,isfield(simulation.plotting,'formats'));
    verifyTrue(testCase,isfield(simulation.plotting,'dpi'));
    verifyEqual(testCase,simulation.plotting.dpi,300);
    verifyEqual(testCase,simulation.plotting.formats,".png");

    activeBefore=figureExportConfig();
    cleanup=onCleanup(@()figureExportConfig(activeBefore));
    configured=figureExportConfig(struct('formats',["png",".jpg","pdf"],'dpi',240));
    verifyEqual(testCase,configured.formats,[".png", ".jpg", ".pdf"]);
    verifyEqual(testCase,configured.dpi,240);

    saveCode=fileread(fullfile(root,'functions','plotting','saveFigure.m'));
    verifyTrue(testCase,contains(saveCode,'-dpng'));
    verifyTrue(testCase,contains(saveCode,'-djpeg'));
    verifyTrue(testCase,contains(saveCode,'-dtiff'));
    verifyTrue(testCase,contains(saveCode,'-dsvg'));
    verifyTrue(testCase,contains(saveCode,'-dpdf'));
    verifyTrue(testCase,contains(saveCode,'-depsc'));
end


function testKnownRegressionSyntaxFixes(testCase)
    root=testCase.TestData.root;
    navPlot=fileread(fullfile(root,'functions','plotting','plotEKFNavigationResults.m'));
    verifyTrue(testCase,contains(navPlot, ...
        'PDiagHist,NEES,imuMeas,gnssMeas,qAttEst,saveFlag)'));

    consistency=fileread(fullfile(root,'functions','validation','runMonteCarloConsistency.m'));
    verifyTrue(testCase,contains(consistency,'[Consistency MC] Run %d/%d START'));
    verifyTrue(testCase,contains(consistency,'[Consistency MC] Run %d/%d PASS'));
    verifyFalse(testCase,contains(consistency,"fprintf('"+newline+"[Consistency MC]"));
end

function testFigureExportIsAtomicAndFormatIsolated(testCase)
    root=testCase.TestData.root;
    code=fileread(fullfile(root,'functions','plotting','saveFigure.m'));
    verifyTrue(testCase,contains(code,'tempname(figDir)'));
    verifyTrue(testCase,contains(code,'onCleanup'));
    verifyTrue(testCase,contains(code,'GIDEON:PartialFigureExport'));
    verifyTrue(testCase,contains(code,'Remaining formats will still be attempted'));
    verifyTrue(testCase,contains(code,"strcmp(extensionChar,'.fig')"));
end

function testResilienceCampaignAlignment(testCase)
    aging=configureResilienceScenario("aging",1001,180);
    verifyEqual(testCase,aging.simulation.durationS,180);
    verifyEqual(testCase,aging.sensors.MAG.common.degradation.lifeReference,180);
    verifyEqual(testCase,aging.sensors.FSS.common.degradation.lifeReference,180);
    verifyEqual(testCase,aging.sensors.IMU.gyro.common.degradation.lifeReference,180);

    reconfig=configureResilienceScenario("reconfiguration",1001,180);
    starts=[reconfig.sensors.STR(1).common.failure.startTimeS, ...
            reconfig.sensors.STR(2).common.failure.startTimeS, ...
            reconfig.sensors.FSS.common.failure.startTimeS, ...
            reconfig.sensors.MAG.common.failure.startTimeS, ...
            reconfig.sensors.CSS.common.failure.startTimeS];
    verifyEqual(testCase,starts,[45,54,75,105,135],'AbsTol',1e-12);
    verifyLessThanOrEqual(testCase,max(starts),reconfig.simulation.durationS);
end

function testResilienceUsesPairedSeedsAndOptionalParallelism(testCase)
    root=testCase.TestData.root;
    code=fileread(fullfile(root,'functions','validation','runSensorResilienceMonteCarlo.m'));
    verifyTrue(testCase,contains(code,'options.pairedSeeds'));
    verifyTrue(testCase,contains(code,'pairedVsNominal'));
    verifyTrue(testCase,contains(code,'parfor run=1:nRuns'));
    verifyTrue(testCase,contains(code,'configureResilienceScenario'));
    verifyTrue(testCase,contains(code,'attitudeP95Deg'));
end

function testMainRunnerUsesPreflight(testCase)
    root=testCase.TestData.root;
    runner=fileread(fullfile(root,'mainRunAll.m'));
    verifyTrue(testCase,contains(runner,'preflightGideon(cfg.root,true)'));
    verifyEqual(testCase,exist(fullfile(root,'functions','validation','preflightGideon.m'),'file'),2);
end

function testFiguresAreHiddenByDefault(testCase)
    root=fileparts(fileparts(mfilename('fullpath')));
    configCode=fileread(fullfile(root,'config','defaultSimulationConfig.m'));
    setupCode=fileread(fullfile(root,'setupGideon.m'));

    verifyTrue(testCase,contains(configCode,'simulation.plotting.visible = false'));
    verifyTrue(testCase,contains(setupCode,'''DefaultFigureVisible'''));

    oldVisibility=get(groot,'DefaultFigureVisible');
    cleanup=onCleanup(@()set(groot,'DefaultFigureVisible',oldVisibility));
    cfg=setupGideon(42,false);

    % MATLAB releases can return either a char vector ('off') or a
    % matlab.lang.OnOffSwitchState enumeration for this root property.
    % Normalise through string so the test checks behaviour, not API type.
    verifyFalse(testCase,cfg.plotting.visible);
    verifyEqual(testCase,string(get(groot,'DefaultFigureVisible')),"off");
end


function testPreflightParsesRepository(testCase)
    report=preflightGideon(testCase.TestData.root,false);
    verifyEqual(testCase,height(report),0);
end

function testQuickRegressionUsesCompactDurations(testCase)
    cfg=defaultSimulationConfig();
    verifyLessThan(testCase,cfg.quick.duration.ekfNavigationS,60*60);
    verifyLessThan(testCase,cfg.quick.duration.ekfAttitudeS,60*60);
    verifyLessThan(testCase,cfg.quick.duration.magS,4*60*60);
    verifyLessThan(testCase,cfg.quick.duration.gnssS,4*60*60);
    runner=fileread(fullfile(testCase.TestData.root,'mainRunAll.m'));
    verifyTrue(testCase,contains(runner,"GIDEONRunMode"));
    verifyTrue(testCase,contains(runner,'restoreRunMode'));
    nav=fileread(fullfile(testCase.TestData.root,'mainEKFNavigation.m'));
    verifyTrue(testCase,contains(nav,'resolveMainDuration'));
end


function testSensorPlotLabelsAndDimensionallyConsistentSummaries(testCase)
    root=testCase.TestData.root;
    css=fileread(fullfile(root,'functions','plotting','plotCSSResults.m'));
    fss=fileread(fullfile(root,'functions','plotting','plotFSSResults.m'));
    hsns=fileread(fullfile(root,'functions','plotting','plotHSNSResults.m'));

    % TeX labels must not be passed to sprintf with an invalid \D escape.
    verifyFalse(testCase,contains(css,"sprintf('\Deltas_"));
    verifyFalse(testCase,contains(fss,"sprintf('\Deltas_"));
    verifyFalse(testCase,contains(hsns,"sprintf('\Deltan_"));
    verifyTrue(testCase,contains(css,"['\Delta s_' axisLabels{i} ' [-]']"));
    verifyTrue(testCase,contains(fss,"['\Delta s_' axisLabels{i} ' [-]']"));
    verifyTrue(testCase,contains(hsns,"['\Delta n_' axisLabels{i} ' [-]']"));

    % HSNS summary keeps percent, degrees and kilometres on separate axes.
    verifyTrue(testCase,contains(hsns,"tiledlayout(2,2"));
    verifyTrue(testCase,contains(hsns,"'Availability [%]'"));
    verifyTrue(testCase,contains(hsns,"'Angular error [deg]'"));
    verifyTrue(testCase,contains(hsns,"'Exclusion margin [deg]'"));
    verifyTrue(testCase,contains(hsns,"'Altitude [km]'"));

    verifyEqual(testCase,exist(fullfile(root,'functions','plotting','computeAngularErrorStats.m'),'file'),2);
end

