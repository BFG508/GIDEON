function cache = prepareModularScenarioCache(config, truthSeed, verbose)
%==========================================================================
% prepareModularScenarioCache - Precompute the common physical orbit,
%                               environment, plant realization and catalog.
%==========================================================================

    if nargin<2||isempty(truthSeed)
        if isfield(config.simulation,'truthSeed'),truthSeed=config.simulation.truthSeed;else,truthSeed=424242;end
    end
    if nargin<3||isempty(verbose),verbose=true;end
    if verbose
        fprintf('\n============================================================\n');
        fprintf(' Preparing shared Monte Carlo physical context\n');
        fprintf('============================================================\n');
        fprintf(' Truth seed: %d\n',truthSeed);
    end
    tStart=tic;
    setupGideon(truthSeed,verbose);
    epoch=config.simulation.epoch;
    dt=1/config.simulation.baseRateHz;
    t=0:dt:config.simulation.durationS;

    orbitalElems=initializeOrbit(epoch,config.orbit);
    [scParams,attParams]=initializeSpacecraft(config.spacecraft);
    truth=generateGroundTruth(t,epoch,orbitalElems,scParams,attParams,config.simulation.truthRateHz);

    catalog=[];catalogMagLimit=NaN;
    if any(arrayfun(@(x)x.common.enabled,config.sensors.STR))
        catalogMagLimit=max(arrayfun(@(x)x.magnitudeLimit,config.sensors.STR));
        catalog=loadHipparcosStellarCatalog(catalogMagLimit);
        catalog=propagateHipparcosCatalog(catalog,epoch);
    end

    cache.t=t;cache.epoch=epoch;cache.truth=truth;cache.catalog=catalog;
    cache.catalogMagLimit=catalogMagLimit;cache.truthSeed=truthSeed;
    cache.baseRateHz=config.simulation.baseRateHz;
    cache.truthRateHz=config.simulation.truthRateHz;
    cache.durationS=config.simulation.durationS;
    cache.scParams=scParams;cache.attParams=attParams;
    cache.spacecraftConfig=config.spacecraft;cache.orbitConfig=config.orbit;
    cache.elapsedS=toc(tStart);
    if verbose
        fprintf(' Shared truth samples: %d\n',numel(t));
        if ~isempty(catalog),fprintf(' Shared Hipparcos stars: %d (M <= %.1f)\n',numel(catalog.hipID),catalogMagLimit);end
        fprintf(' Shared-context preparation: %.2f s\n',cache.elapsedS);
        fprintf('============================================================\n\n');
    end
end
