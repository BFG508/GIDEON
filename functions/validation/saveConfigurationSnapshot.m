function filePath = saveConfigurationSnapshot(config, results, outputDirectory)
%==========================================================================
% saveConfigurationSnapshot - Save reproducibility metadata for a simulation
%                             run alongside its configuration/results.
%
% Inputs:
%   config          - Complete GIDEON configuration
%   results         - Optional scenario result structure
%   outputDirectory - Destination directory; optional
%
% Outputs:
%   filePath - Absolute path of the saved MAT snapshot
%
% Snapshot Contents:
%   Configuration, RNG seed, epoch, creation time, Git commit when available,
%   and optional simulation results.
%==========================================================================

    if nargin<2,results=[];end
    if nargin<3||isempty(outputDirectory),outputDirectory=fullfile(gideonRoot(),'Results');end
    if ~exist(outputDirectory,'dir'),mkdir(outputDirectory);end
    metadata.createdUTC=datetime('now','TimeZone','UTC');
    metadata.seed=config.simulation.seed;
    metadata.epoch=config.simulation.epoch;
    metadata.gitCommit="UNSPECIFIED";
    stamp=char(datetime('now','Format','yyyyMMdd_HHmmss'));
    filePath=fullfile(outputDirectory,['GIDEON_snapshot_',stamp,'.mat']);
    save(filePath,'config','metadata','results','-v7.3');
end
