function cfg = setupGideon(seed, verbose)
%==========================================================================
% setupGideon - Configure GIDEON paths, legacy RNG state, and run metadata.
%
% Inputs:
%   seed    - Master seed; optional, default = 42
%   verbose - Print setup banner; optional, default = true
%
% Outputs:
%   cfg - Root, derived independent RNG seeds, truth-rate and plotting data.
%
% Notes:
%   setupGideon preserves the historical behaviour of setting MATLAB's global
%   RNG to the master seed. Modular runners use the independent seeds returned
%   here / stored in createDefaultGideonConfig so measurement randomness cannot
%   change orbit or spacecraft truth.
%==========================================================================

    if nargin < 1 || isempty(seed), seed = 42; end
    if nargin < 2 || isempty(verbose), verbose = true; end

    rootDir = fileparts(mfilename('fullpath'));
    addpath(rootDir);
    addpath(genpath(fullfile(rootDir,'functions')));
    if exist(fullfile(rootDir,'config'),'dir'), addpath(genpath(fullfile(rootDir,'config'))); end
    if exist(fullfile(rootDir,'scenarios'),'dir'), addpath(genpath(fullfile(rootDir,'scenarios'))); end
    if exist(fullfile(rootDir,'tests'),'dir'), addpath(fullfile(rootDir,'tests')); end

    rng(seed,'twister');
    simulationConfig = defaultSimulationConfig();
    simulationConfig.seed = seed;
    simulationConfig.hardwareSeed = seed;
    simulationConfig.truthSeed = seed + 10000;
    simulationConfig.measurementSeed = seed + 100000;
    simulationConfig.failureSeed = seed + 200000;
    simulationConfig.actuatorSeed = seed + 300000;
    simulationConfig.navigationSeed = seed + 400000;

    runMode = "standalone";
    if isappdata(groot,'GIDEONRunMode')
        runMode = lower(string(getappdata(groot,'GIDEONRunMode')));
    end
    if runMode == "quick"
        simulationConfig.plotting.dpi = simulationConfig.quick.plotDPI;
    end
    exportConfig = figureExportConfig(simulationConfig.plotting);

    % Figure windows are disabled by default for batch/headless operation.
    % Invisible figures remain fully renderable and can be exported by
    % saveFigure/print without appearing on screen.
    if isfield(simulationConfig.plotting,'visible') && logical(simulationConfig.plotting.visible)
        figureVisibility = 'on';
    else
        figureVisibility = 'off';
    end
    set(groot,'DefaultFigureVisible',figureVisibility);

    cfg.root = rootDir;
    cfg.seed = seed;
    cfg.hardwareSeed = simulationConfig.hardwareSeed;
    cfg.truthSeed = simulationConfig.truthSeed;
    cfg.measurementSeed = simulationConfig.measurementSeed;
    cfg.failureSeed = simulationConfig.failureSeed;
    cfg.actuatorSeed = simulationConfig.actuatorSeed;
    cfg.navigationSeed = simulationConfig.navigationSeed;
    cfg.truthRate = simulationConfig.truthRateHz;
    cfg.runMode = runMode;
    cfg.quick = simulationConfig.quick;
    cfg.plotting = simulationConfig.plotting;
    cfg.plotting.formats = exportConfig.formats;
    cfg.plotting.dpi = exportConfig.dpi;
    cfg.plotting.visible = strcmp(figureVisibility,'on');

    if verbose
        fprintf('\n=== GIDEON setup ===\n');
        fprintf(' Root: %s\n',rootDir);
        fprintf(' Master/hardware seed: %d\n',seed);
        fprintf(' Truth / measurement / failure / actuator / navigation seeds: %d / %d / %d / %d / %d\n', ...
            cfg.truthSeed,cfg.measurementSeed,cfg.failureSeed,cfg.actuatorSeed,cfg.navigationSeed);
        fprintf(' Central truth rate: %.1f Hz\n',cfg.truthRate);
        fprintf(' Execution profile: %s\n',char(runMode));
        fprintf(' Figure formats: %s\n',char(strjoin(cfg.plotting.formats,', ')));
        fprintf(' Figure visibility: %s\n',figureVisibility);
        fprintf(' Raster figure DPI: %d\n',cfg.plotting.dpi);
    end
end
