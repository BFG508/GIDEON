function orbitalElems = initializeOrbit(epoch, orbitConfig)
%==========================================================================
% initializeOrbit - Define physically constrained orbital elements.
%
% Inputs:
%   epoch       - UTC simulation start time
%   orbitConfig - Optional structure from defaultOrbitConfig.m
%
% Outputs:
%   orbitalElems - Keplerian elements and epoch
%==========================================================================

    if nargin < 1 || isempty(epoch)
        epoch = datetime(2026,1,1,0,0,0,'TimeZone','UTC');
    end
    if nargin < 2 || isempty(orbitConfig)
        orbitConfig = defaultOrbitConfig();
    end

    REarth = gideonConstants().rEarthM;
    if orbitConfig.randomize
        rpAlt = uniformRange(orbitConfig.random.perigeeAltitudeRangeM);
        raAlt = uniformRange(orbitConfig.random.apogeeAltitudeRangeM);
        if raAlt < rpAlt
            tmp=raAlt; raAlt=rpAlt; rpAlt=tmp;
        end
        rpAlt = max(rpAlt,orbitConfig.random.minimumPerigeeAltitudeM);
        raAlt = max(raAlt,rpAlt);
        inc = isotropicInclination(orbitConfig.random.inclinationRangeDeg);
        raan = uniformRange(orbitConfig.random.RAANRangeDeg);
        aop = uniformRange(orbitConfig.random.AOPRangeDeg);
        ta = uniformRange(orbitConfig.random.trueAnomalyRangeDeg);
    else
        rpAlt = orbitConfig.perigeeAltitudeM;
        raAlt = max(orbitConfig.apogeeAltitudeM,rpAlt);
        inc = orbitConfig.inclinationDeg;
        raan = orbitConfig.raanDeg;
        aop = orbitConfig.aopDeg;
        ta = orbitConfig.trueAnomalyDeg;
    end

    rp = REarth + rpAlt;
    ra = REarth + raAlt;
    SMA = 0.5*(rp+ra);
    ECC = (ra-rp)/(ra+rp);

    orbitalElems.SMA = SMA;
    orbitalElems.ECC = ECC;
    orbitalElems.INC = inc;
    orbitalElems.RAAN = mod(raan,360);
    orbitalElems.AOP = mod(aop,360);
    orbitalElems.TA = mod(ta,360);
    orbitalElems.epoch = epoch;
    orbitalElems.perigeeAltitudeM = rpAlt;
    orbitalElems.apogeeAltitudeM = raAlt;
end

function x=uniformRange(bounds)
    x=bounds(1)+(bounds(2)-bounds(1))*rand();
end

function value=isotropicInclination(bounds)
    lo=min(bounds); hi=max(bounds);
    cLo=cosd(lo); cHi=cosd(hi);
    c=cHi+rand()*(cLo-cHi);
    value=acosd(max(min(c,1),-1));
end
