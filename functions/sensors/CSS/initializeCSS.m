function CSS = initializeCSS()
%==========================================================================
% initializeCSS - Initialize a modular multi-head Coarse Sun Sensor array.
%
% Outputs:
%   CSS - Coarse Sun Sensor configuration containing an aggregate common
%         interface and independently mounted/configurable photodiode heads
%
% Configuration:
%   Six default heads are mounted along +/-X, +/-Y, and +/-Z Body axes. Each
%   head may be enabled, repositioned, reoriented, degraded, or failed
%   independently without changing the CSS measurement algorithm.
%==========================================================================

    CSS.common = initializeSensorCommon("CSS","CSS",10,[0;0;0],eye(3));
    CSS.common.powerW = 1.2;
    CSS.common.powerPriority = 2;

    boresights = [ 1, 0, 0; -1, 0, 0; 0, 1, 0; 0,-1, 0; 0, 0, 1; 0, 0,-1].';
    names = ["CSS_PX","CSS_NX","CSS_PY","CSS_NY","CSS_PZ","CSS_NZ"];
    positions = [0.40,-0.40,0,0,0,0; 0,0,0.40,-0.40,0,0; 0,0,0,0,0.50,-0.50];

    for k = 1:6
        dcmB2S = dcmFromBoresight(boresights(:,k),0);
        h = initializeSensorCommon(names(k),"CSS_HEAD",CSS.common.rate,positions(:,k),dcmB2S);
        h.powerW = CSS.common.powerW/6;
        h.powerPriority = CSS.common.powerPriority;
        h.degradation = CSS.common.degradation;
        h.failure = CSS.common.failure;

        CSS.heads(k).common = h;
        CSS.heads(k).fovDeg = 180;
        CSS.heads(k).areaM2 = 2.5e-4;
        CSS.heads(k).responsivityAW = 0.45;
        CSS.heads(k).solarIrradianceWM2 = gideonConstants().solarConstantWM2;
        CSS.heads(k).darkCurrentA = 2e-7;
        CSS.heads(k).biasA = 0;
        CSS.heads(k).noiseSigmaA = 5e-6;
        CSS.heads(k).maxCurrentA = 0.20;
        CSS.heads(k).quantizationBits = 14;
        CSS.heads(k).cosineErrorCoeff = 0.02;
    end

    CSS.reconstruction.minHeads = 2;
    CSS.reconstruction.minSignalA = 1e-6;
    CSS.reconstruction.baseAccuracyDeg = 1.5;
    CSS.reconstruction.rankDeficientSigmaDeg = 10;
end
