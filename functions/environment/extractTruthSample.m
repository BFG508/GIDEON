function sample = extractTruthSample(truth, k)
%==========================================================================
% extractTruthSample - Extract one instantaneous centralized truth sample.
%==========================================================================

    sample.rECI=truth.rECI(:,k);
    sample.vECI=truth.vECI(:,k);
    sample.qTrue=truth.qTrue(:,k);
    sample.omegaTrue=truth.omegaTrue(:,k);
    sample.forceTrueBody=truth.forceTrueBody(:,k);
    sample.bECI=truth.bECI(:,k);
    sample.sunPosECI=truth.sunPosECI(:,k);
    sample.epoch=truth.epoch+seconds(truth.t(k));
    if isfield(truth,'aNonGravECI'),sample.aNonGravECI=truth.aNonGravECI(:,k);end
    if isfield(truth,'rhoKgM3'),sample.rhoKgM3=truth.rhoKgM3(k);end
    if isfield(truth,'vRelECIMS'),sample.vRelECIMS=truth.vRelECIMS(:,k);end
    if isfield(truth,'illuminationFraction'),sample.illuminationFraction=truth.illuminationFraction(k);end
end
